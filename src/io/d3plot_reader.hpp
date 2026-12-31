#pragma once

#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fhy {
namespace d3plot_detail {

inline std::string volume(const std::string& base,std::size_t number) {
    if (!number) return base;
    return base+(number<10 ? "0" : "")+std::to_string(number);
}

inline void check_host() {
    static_assert(sizeof(float)==4 && sizeof(double)==8,"d3plot requires 32/64-bit reals");
    const std::uint16_t one=1;
    if (*reinterpret_cast<const unsigned char*>(&one)!=1)
        throw std::runtime_error("d3plot requires a little-endian host");
}

struct Input {
    std::ifstream file;
    std::uint64_t bytes;
    unsigned width;

    Input(const std::string& path,unsigned word_size) : file(path,std::ios::binary),width(word_size) {
        if (!file) throw std::runtime_error("Cannot open d3plot "+path);
        bytes=std::filesystem::file_size(path);
        if (bytes%width) throw std::runtime_error("Partial d3plot word in "+path);
    }
    template<class U>
    U get() {
        U x{};
        if (!file.read(reinterpret_cast<char*>(&x),sizeof(x)))
            throw std::runtime_error("Truncated d3plot record");
        return x;
    }
    std::int64_t integer() { return width==8 ? get<std::int64_t>() : get<std::int32_t>(); }
    double real() { return width==8 ? get<double>() : double(get<float>()); }
    void seek(std::uint64_t word) {
        if (word>bytes/width || !file.seekg(std::streamoff(word*width)))
            throw std::runtime_error("Invalid d3plot word offset");
    }
    std::string text(std::size_t count) {
        std::string value(count,' ');
        if (!file.read(value.data(),std::streamsize(count)))
            throw std::runtime_error("Truncated d3plot title");
        while (!value.empty() && (value.back()==' ' || !value.back())) value.pop_back();
        return value;
    }
};

} // namespace d3plot_detail

// Unpacked structural d3plot. Connectivity keeps the file's one-based node
// and part indices. Element histories stay flat, with the original strides
// NV3D, NV1D and NV2D (including any R12 extra history and strain slots).
struct D3plotState {
    double time{};
    std::vector<double> global, temperature, solids, beams, shells;
    std::vector<std::array<double,3>> coordinates, velocity, acceleration;
    std::vector<std::uint8_t> solid_alive, beam_alive, shell_alive;
};

class D3plotReader {
    using Input=d3plot_detail::Input;
    using Id=std::int64_t;
    std::string base;
    std::vector<std::pair<std::size_t,std::uint64_t>> frames;
    std::uint64_t stride=0;

    void geometry(Input& in) {
        in.seek(0);
        title=in.text(10*word_size);
        for (int i=10; i<64; ++i) control[i]=in.integer();
        const auto& h=control;
        if (h[11]!=1 || h[15]!=4 || h[17]!=6 || h[19]>1 || h[37] || h[40] || h[47] ||
            h[48] || h[49] || h[50] || h[54] || h[55] || h[57] ||
            h[20]!=1 || (h[21]!=0 && h[21]!=1) || (h[22]!=0 && h[22]!=1) ||
            (h[36]<0 && h[36]>=-10000))
            throw std::runtime_error("Unsupported d3plot layout (expected 3D structural, MDLOPT 0 or 2)");
        for (int i=15; i<64; ++i)
            if (i!=36 && (h[i]<0 || h[i]>std::numeric_limits<std::int32_t>::max()))
                throw std::runtime_error("Invalid d3plot control word "+std::to_string(i));
        const auto nn=h[16], ns=h[23], nb=h[28], nq=h[31], parts=h[51];
        const auto end=std::uint64_t(64+3*nn+9*ns+6*nb+5*nq+h[39]);
        if (end>in.bytes/word_size || !nn || std::uint64_t(parts)>in.bytes/word_size ||
            h[27]>1000000 || h[30]>1000000 || h[33]>1000000)
            throw std::runtime_error("Invalid d3plot geometry or record dimensions");
        stride=std::uint64_t(1+h[18]+nn*h[19]+3*nn*(h[20]+h[21]+h[22])+ns*h[27]+nb*h[30]+nq*h[33]+
                             (h[36]<0 ? ns+nb+nq : 0));
        reference.resize(std::size_t(nn));
        for (auto& p : reference) for (double& x : p) x=in.real();
        const auto cells=[&](auto& table,Id n) {
            table.resize(std::size_t(n));
            for (auto& row : table) for (auto& x : row) x=in.integer();
        };
        cells(ix8,ns); cells(ix2,nb); cells(ix4,nq);
        const auto ids=[&](auto& table,Id count,bool supplied) {
            table.resize(std::size_t(count));
            if (supplied) for (auto& x : table) x=in.integer();
            else std::iota(table.begin(),table.end(),Id(1));
        };
        bool arbitrary=false;
        if (h[39]) {
            arbitrary=in.integer()<0;
            for (int j=0; j<4; ++j) in.integer();
            if (in.integer()!=nn || in.integer()!=ns || in.integer()!=nb || in.integer()!=nq || in.integer()!=0)
                throw std::runtime_error("Inconsistent d3plot NARBS counts");
            const auto min_words=(arbitrary ? 16+3*parts : 10)+nn+ns+nb+nq;
            // R12 may retain three unused tables even for sequential PIDs.
            if (h[39]!=min_words && (arbitrary || h[39]!=min_words+3*parts))
                throw std::runtime_error("Inconsistent d3plot NARBS length");
            if (arbitrary) {
                for (int j=0; j<5; ++j) in.integer();
                if (in.integer()!=parts) throw std::runtime_error("Inconsistent d3plot NMMAT");
            }
        }
        ids(node_ids,nn,h[39]!=0); ids(solid_ids,ns,h[39]!=0);
        ids(beam_ids,nb,h[39]!=0); ids(shell_ids,nq,h[39]!=0);
        if (arbitrary) for (Id i=0; i<parts; ++i) in.integer(); // NORDER
        ids(part_ids,parts,arbitrary); // NSRMU, indexed by material number
        index_volume(in,0,end);
    }

    void index_volume(Input& in,std::size_t number,std::uint64_t start) {
        // Seek only to exact record boundaries. -999999 can occur as a
        // stress, and 512-word sector padding can hold many apparent frames.
        const auto words=in.bytes/word_size;
        if (number && !words) throw std::runtime_error("Empty d3plot state volume");
        for (auto p=start; p<words; p+=stride) {
            in.seek(p);
            const double t=in.real();
            if (t==-999999.) return; // remaining root bytes may contain part titles
            if (stride>words-p || !std::isfinite(t))
                throw std::runtime_error("Invalid or truncated d3plot state");
            frames.emplace_back(number,p);
            times.push_back(t);
        }
        if (number) throw std::runtime_error("Missing d3plot state EOF");
    }

public:
    unsigned word_size=4;
    std::string title;
    std::array<Id,64> control{};
    std::vector<Id> node_ids, solid_ids, beam_ids, shell_ids, part_ids;
    std::vector<std::array<double,3>> reference;
    std::vector<std::array<Id,9>> ix8;
    std::vector<std::array<Id,6>> ix2;
    std::vector<std::array<Id,5>> ix4;
    std::vector<double> times;

    explicit D3plotReader(const std::string& path) : base(path) {
        d3plot_detail::check_host();
        Input root(base,4);
        root.seek(11);
        if (root.integer()!=1) {
            word_size=root.width=8;
            if (root.bytes%8) throw std::runtime_error("Invalid I8R8 d3plot length");
        }
        geometry(root);
        for (std::size_t i=1;; ++i) {
            const auto file=d3plot_detail::volume(base,i);
            if (!std::filesystem::exists(file)) break;
            Input next(file,word_size);
            index_volume(next,i,0);
        }
    }

    std::size_t n_states() const { return frames.size(); }
    std::size_t last_volume() const { return frames.empty() ? 0 : frames.back().first; }

    D3plotState read(std::size_t i) const {
        const auto location=frames.at(i);
        Input in(d3plot_detail::volume(base,location.first),word_size);
        in.seek(location.second);
        D3plotState state;
        state.time=in.real();
        const auto values=[&](auto& v,std::size_t n) {
            v.resize(n);
            for (auto& x : v) x=in.real();
        };
        const auto points=[&](auto& v) {
            v.resize(reference.size());
            for (auto& p : v) for (double& x : p) x=in.real();
        };
        values(state.global,std::size_t(control[18]));
        points(state.coordinates);
        if (control[19]) values(state.temperature,reference.size());
        if (control[21]) points(state.velocity);
        if (control[22]) points(state.acceleration);
        values(state.solids,ix8.size()*std::size_t(control[27]));
        values(state.beams,ix2.size()*std::size_t(control[30]));
        values(state.shells,ix4.size()*std::size_t(control[33]));
        const auto flags=[&](auto& alive,std::size_t n) {
            alive.assign(n,1);
            // R12 writes floating-point material numbers for live cells.
            if (control[36]<0) for (auto& a : alive) a=in.real()!=0 ? 1 : 0;
        };
        flags(state.solid_alive,ix8.size());
        flags(state.shell_alive,ix4.size());
        flags(state.beam_alive,ix2.size());
        return state;
    }
};

} // namespace fhy
