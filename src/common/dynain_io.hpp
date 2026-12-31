#pragma once

#include "checkpoint.hpp"
#include <cmath>
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <limits>
#include <sstream>
#include <utility>

namespace fhy {
namespace dynain_detail {

inline int element_id(const std::string& line) {
    // Right-aligned integers normally have whitespace between them. Also
    // accept zero-padded cards whose columns run together.
    const std::size_t widths[] = {0,10,8,16};
    for (std::size_t width : widths) {
        if (line.size() < 5*width) continue;
        auto text = width ? line.substr(0,5*width) : line;
        if (width)
            for (int i = 4; i > 0; --i) text.insert(i*width,1,' ');
        std::istringstream card(text);
        int id, nint, nhisv, large, iveflg;
        if (card >> id >> nint >> nhisv >> large >> iveflg &&
            (card.eof() || std::isspace(card.peek())) &&
            nint == 1 && nhisv == 8 && large == 1 && iveflg == 1) return id;
    }
    return 0;
}

// strtod consumes the exponent sign, but leaves the sign of a touching
// next field (e.g. "1.932719375E+05-2.220684766E+04") for the next call.
inline bool numbers(const char* p, double* values, int count) {
    for (int i = 0; i < count; ++i) {
        char* end;
        values[i] = std::strtod(p,&end);
        if (end == p || !std::isfinite(values[i])) return false;
        if (*end && *end != '-' && *end != '+' && !std::isspace(static_cast<unsigned char>(*end)))
            return false;
        p = end;
    }
    return p[std::strspn(p," \t\r")] == '\0';
}

inline bool read_row(std::string& line, double* values) {
    for (char& c : line)
        if (c == 'd' || c == 'D') c = 'E';
    // Split full-width fields first. A full-width positive mantissa might
    // otherwise be read as the final digits of the preceding exponent.
    if (line.size() >= 80 && line.find_first_not_of(" \t\r",80) == std::string::npos) {
        char field[17]{};
        int i = 0;
        for (; i < 5; ++i) {
            std::memcpy(field,line.data()+16*i,16);
            if (!numbers(field,values+i,1)) break;
        }
        if (i == 5) return true;
    }
    return numbers(line.c_str(),values,5);
}

inline void write_value(std::ostream& out, double value) {
    if (!std::isfinite(value)) throw std::runtime_error("Nonfinite dynain field");
    char field[32];
    int n = std::snprintf(field,sizeof(field),"%16.9E",value);
    // A negative number with a three-digit exponent needs an extra column.
    if (n > 16) n = std::snprintf(field,sizeof(field),"%16.8E",value);
    if (n != 16) throw std::runtime_error("Cannot format dynain field");
    out.write(field,16);
}

// Rebuild the force consumed by the first kick after an ASCII state import.
// A zero-duration evaluation uses the imported stress, viscosity and mode
// forces without changing the material history or advancing the clock.
template<class T>
void refresh_kc_resistance(Checkpoint<T>& s, const Mesh<T>& m, const SolverConfig& c) {
    m.require_one_point_hex();
    const Material<T> mat(c);
    auto a = s.host_fields(m,nullptr);
    std::fill(s.f.begin(),s.f.end(),T(0));
    double low = DBL_MAX;
    for (int e = 0; e < a.ne; ++e) {
        Vec<T> force[8];
        const double length = a.template evaluate<false,true>(e,mat,0.,force);
        if (!(length > 0) || !std::isfinite(length))
            throw std::runtime_error("Invalid geometry in dynain state");
        low = std::min(low,length);
        a.assemble(e,force,s.assembly == AssemblyMode::Gather);
    }
    if (low < DBL_MAX) s.step.stable_dt = low/double(mat.cp);
    else if (!s.step.stable_dt) lump_mass(m,mat,s.step.stable_dt);
    s.stamp(m,c);
    s.validate(a.nn,a.ne);
}

// A stress card has no nodal coordinates, velocities or clock. Overlay a
// matching checkpoint to retain these, or start at t=0 on the supplied mesh.
// Require one record per element (EID = internal index + 1), in any order.
template<class T>
void read_solid_history(Checkpoint<T>& next, const Mesh<T>& mesh,
                              const SolverConfig& cfg, const std::string& path) {
    mesh.validate();
    cfg.validate();
    const bool fresh = !next.step.step && !next.topology_hash && !next.setup_hash;
    if (cfg.material != MaterialModel::KCConcrete || (!fresh && next.material != cfg.material))
        throw std::invalid_argument("dynain requires K&C concrete");
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open dynain: " + path);
    const int ne = mesh.element_count();
    if (fresh) {
        next.material = cfg.material;
        next.assembly = cfg.assembly;
        next.until_cfl = cfg.cfl_every;
    }
    next.resize(mesh.node_count(),ne);
    std::vector<unsigned char> seen(ne);
    bool active = false;
    int e = -1, row = 0, eroded_id = 0;
    double v[15];
    std::string line;
    std::size_t lineno = 0;
    auto invalid = [&](const char* why) {
        return std::runtime_error(path + ":" + std::to_string(lineno) + ": " + why);
    };
    while (std::getline(in,line)) {
        ++lineno;
        const auto begin = line.find_first_not_of(" \t\r");
        if (begin == std::string::npos) continue;
        if (line[begin] == '*') {
            if (e >= 0 || eroded_id) throw invalid("Incomplete solid record");
            auto key = line.substr(begin,line.find_first_of(" \t,\r",begin)-begin);
            for (char& c : key) c = char(std::toupper(static_cast<unsigned char>(c)));
            active = key == "*INITIAL_STRESS_SOLID";
            continue;
        }
        if (!active) continue;
        if (line[begin] == '$') {
            std::istringstream comment(line.substr(begin+1));
            std::string a, b;
            if (comment >> a >> b && a == "OpenExplicit" && b == "eroded") {
                if (e >= 0 || eroded_id || !(comment >> eroded_id) || eroded_id < 1)
                    throw invalid("Invalid erosion marker");
            }
            continue;
        }
        const auto comment = line.find('$');
        if (comment != std::string::npos) line.resize(comment);
        if (e < 0) {
            const int id = dynain_detail::element_id(line);
            if (id < 1)
                throw invalid("Expected EID NINT=1 NHISV=8 LARGE=1 IVEFLG=1");
            if (id > ne || seen[id-1] || (eroded_id && id != eroded_id))
                throw invalid("Unknown, duplicate or mismatched element ID");
            e = id-1;
            seen[e] = 1;
            next.alive[e] = !eroded_id;
            eroded_id = 0;
            row = 0;
            continue;
        }
        if (!dynain_detail::read_row(line,v+5*row)) throw invalid("Expected five finite values");
        if (++row != 3) continue;
        for (int j = 0; j < 15; ++j)
            if (j != 7 && std::abs(v[j]) > std::numeric_limits<T>::max())
                throw invalid("Value outside selected precision");
        if (v[6] < 0 || v[6] > 2 || v[9] < 0 || v[12] < 0 || v[13] > 0 || !(T(v[14]) > 0))
            throw invalid("Invalid damage, compaction or volume history");
        // Lambda is authoritative. Delta is a rounded output derived from it.
        for (int j = 0; j < 6; ++j) next.stress[j*ne+e] = next.alive[e] ? T(v[j]) : T(0);
        next.ie[e] = v[7];
        next.kc_visc_p[e] = T(v[8]);
        next.kc_V_prev[e] = T(v[9]);
        next.kc_ev_p[e] = T(v[10]);
        next.kc_eta_slope[e] = T(v[11]);
        next.kc_lam[e] = T(v[12]);
        next.kc_ev_min[e] = T(v[13]);
        next.kc_V0[e] = T(v[14]);
        e = -1;
    }
    if (in.bad() || e >= 0 || eroded_id || std::find(seen.begin(),seen.end(),0) != seen.end())
        throw invalid("Incomplete *INITIAL_STRESS_SOLID data");
    if (!fresh) next.check_inputs(mesh,cfg);
}

} // namespace dynain_detail

template<class T>
void apply_dynain_solid_state(Checkpoint<T>& state, const Mesh<T>& mesh,
                              const SolverConfig& cfg, const std::string& path) {
    Checkpoint<T> next=state;
    dynain_detail::read_solid_history(next,mesh,cfg,path);
    dynain_detail::refresh_kc_resistance(next,mesh,cfg);
    state=std::move(next);
}

template<class T>
void write_dynain_solid_state(const std::string& path, const Checkpoint<T>& state,
                              const Mesh<T>& mesh, const SolverConfig& cfg) {
    mesh.validate();
    cfg.validate();
    if (cfg.material != MaterialModel::KCConcrete)
        throw std::invalid_argument("dynain requires K&C concrete");
    state.check_inputs(mesh,cfg);
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot create dynain: " + path);
    out << "*KEYWORD\n*INITIAL_STRESS_SOLID\n";
    const int ne = mesh.element_count();
    for (int e = 0; e < ne; ++e) {
        // LS-DYNA ignores this comment. It preserves the deletion flag for
        // OpenExplicit while keeping the dead element's IE and all 15 slots.
        if (!state.alive[e]) out << "$ OpenExplicit eroded " << e+1 << '\n';
        const int header[] = {e+1,1,8,1,1};
        for (int n : header) out << std::setw(10) << n;
        out << '\n';
        const double values[] = {
            state.stress[e], state.stress[ne+e], state.stress[2*ne+e],
            state.stress[3*ne+e], state.stress[4*ne+e], state.stress[5*ne+e],
            kc_delta(cfg.kc,state.kc_lam[e]), state.ie[e], state.kc_visc_p[e], state.kc_V_prev[e],
            state.kc_ev_p[e], state.kc_eta_slope[e], state.kc_lam[e], state.kc_ev_min[e], state.kc_V0[e]
        };
        for (int j = 0; j < 15; ++j) {
            dynain_detail::write_value(out,values[j]);
            if (j%5 == 4) out << '\n';
        }
    }
    out << "*END\n";
    out.close();
    if (!out) throw std::runtime_error("dynain write failed: " + path);
}

} // namespace fhy
