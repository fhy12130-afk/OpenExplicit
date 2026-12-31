#pragma once
#include "io/k_reader.hpp"
#include "structural_exact.hpp"
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace m8 {
using namespace fhy;
using test_detail::require;

// Independent SI decks. Use disjoint, contiguous node ranges even at the
// coincident tied interface. All indices in the measurements are zero based.
struct Block {
    int first, nx, ny, nz;
    int index(int i,int j,int k) const { return first+i+(nx+1)*(j+(ny+1)*k); }
    int end() const { return index(nx,ny,nz)+1; }
    std::vector<int> x_face(int i) const {
        std::vector<int> ids;
        for (int k=0; k<=nz; ++k)
            for (int j=0; j<=ny; ++j) ids.push_back(index(i,j,k));
        return ids;
    }
    std::vector<int> z_face(int k) const {
        std::vector<int> ids;
        for (int j=0; j<=ny; ++j)
            for (int i=0; i<=nx; ++i) ids.push_back(index(i,j,k));
        return ids;
    }
};

struct Deck {
    std::ostringstream cards;
    int nodes=0, elements=0;

    Deck(double dt,double tend,int form=2) {
        cards << std::setprecision(17)
              << "*KEYWORD\n*CONTROL_TIMESTEP\n" << dt << ",0\n*CONTROL_TERMINATION\n" << tend
              << ",0\n*SECTION_SOLID\n1," << form << "\n*MAT_ELASTIC\n1,7850,2e11,.3\n*PART\n1,1,1\n";
    }

    Block block(int pid,int nx,int ny,int nz,Vec<double> origin,Vec<double> extent) {
        const Block b{nodes,nx,ny,nz};
        cards << "*NODE\n";
        for (int k=0; k<=nz; ++k) for (int j=0; j<=ny; ++j) for (int i=0; i<=nx; ++i)
            cards << ++nodes << ',' << origin.x+extent.x*i/nx << ',' << origin.y+extent.y*j/ny
                  << ',' << origin.z+extent.z*k/nz << '\n';
        cards << "*ELEMENT_SOLID\n";
        for (int k=0; k<nz; ++k) for (int j=0; j<ny; ++j) for (int i=0; i<nx; ++i) {
            cards << ++elements << ',' << pid;
            for (int h=k; h<=k+1; ++h)
                cards << ',' << b.index(i,j,h)+1 << ',' << b.index(i+1,j,h)+1
                      << ',' << b.index(i+1,j+1,h)+1 << ',' << b.index(i,j+1,h)+1;
            cards << '\n';
        }
        return b;
    }

    void clamp(const std::vector<int>& ids) {
        cards << "*BOUNDARY_SPC_NODE\n";
        for (int n : ids) cards << n+1 << ",0,1,1,1\n";
    }

    void drive(const std::vector<int>& ids,int dof,double displacement) {
        cards << "*BOUNDARY_PRESCRIBED_MOTION_NODE\n";
        for (int n : ids) cards << n+1 << ',' << dof << ",2,1,1\n";
        // The brief gives the end displacements. A 10 ms half cosine avoids
        // a step in prescribed velocity at either end of the loading history.
        cards << "*DEFINE_CURVE\n1\n";
        for (int k=0; k<=1000; ++k)
            cards << .01*k/1000 << ',' << .5*displacement*(1-std::cos(std::acos(-1.)*k/1000)) << '\n';
    }
};

struct Files {
    std::filesystem::path dir=std::filesystem::temp_directory_path()/
        ("openexplicit-m8-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Files() { require(std::filesystem::create_directory(dir),"M8 temp directory"); }
    ~Files() { std::error_code ec; std::filesystem::remove_all(dir,ec); }
    std::string checkpoint() const { return (dir/"restart.bin").string(); }
    template<class T>
    StructuralModel<T> load(const Deck& d) const {
        const auto path=(dir/"case.k").string();
        std::ofstream out(path);
        out << d.cards.str() << "*END\n";
        out.close();
        require(bool(out),"writing M8 deck");
        const auto report=check_k_deck(path);
        require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),"M8 preflight");
        auto m=load_k_deck<T>(path);
        require(m.solid.node_count()==d.nodes && m.solid.element_count()==d.elements,"M8 connectivity");
        return m;
    }
};
} // namespace m8
