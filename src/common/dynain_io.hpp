#pragma once

#include "structural_model.hpp"
#include "mixed_solid.hpp"
#include "contact_setup.hpp"
#include "io/k_preprocessor.hpp"
#include <filesystem>
#include <fstream>
#include <cstdint>
#include <cmath>
#include <initializer_list>
#include <locale>
#include <unordered_set>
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

namespace dynain_detail {
inline void write_position(std::ostream& out,int id,Vec<double> x);
}

template<class T>
void write_dynain_solid_state(const std::string& path, const Checkpoint<T>& state,
                              const Mesh<T>& mesh, const SolverConfig& cfg, bool nodes=false) {
    mesh.validate();
    cfg.validate();
    if (cfg.material != MaterialModel::KCConcrete)
        throw std::invalid_argument("dynain requires K&C concrete");
    state.check_inputs(mesh,cfg);
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot create dynain: " + path);
    out.imbue(std::locale::classic());
    out << "*KEYWORD\n";
    if (nodes) {
        out << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "$ OpenExplicit dynain v1\n*NODE\n";
        const auto nn=mesh.X0.size();
        for (std::size_t i=0; i<nn; ++i)
            dynain_detail::write_position(out,int(i)+1,{double(mesh.X0[i])+state.u[i],
                mesh.origin_y+mesh.Y0[i]+state.u[nn+i],double(mesh.Z0[i])+state.u[2*nn+i]});
    }
    out << "*INITIAL_STRESS_SOLID\n";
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

namespace dynain_detail {

// Each integration point starts a fresh 5E16 card, including after a
// partial final row. The order of components is xx, yy, zz, xy, yz, zx.
inline void history_values(std::ostream& out,const double* v,int count) {
    for (int i=0; i<count; ++i) {
        write_value(out,v[i]);
        if (i%5==4 || i+1==count) out << '\n';
    }
}

inline void history_header(std::ostream& out,std::initializer_list<int> fields) {
    for (int v : fields) out << std::setw(10) << v;
    out << '\n';
}

// R12 orders Gauss points around each face. The kernel uses binary r/s/t.
inline int ip_index(int p,int count) { return count==8 && (p&2) ? p^1 : p; }

template<class T>
void write_solid_ip(std::ostream& out,const SolverConfig& cfg,const State<T>& h,
                    HistoryPoint<const T> ext={}) {
    const bool kc=cfg.material==MaterialModel::KCConcrete;
    bool modes=false;
    for (const auto& q : h.Q) modes=modes || q.x!=0 || q.y!=0 || q.z!=0;
    // Solver bookkeeping is separate from material history. LS-DYNA
    // ignores these comments and consumes only the ordinary LARGE cards.
    const bool reference=(cfg.material==MaterialModel::SoilFoam || finite_solid(cfg.material)) &&
                         cfg.eos_model()==EosModel::None && h.kc.V0>0;
    if (reference || h.failed || h.hg || modes || (!kc && (h.ie || h.kc.visc_p))) {
        out << "$ OpenExplicit solid " << h.ie << ' ' << h.hg << ' ' << h.failed << ' ' << h.kc.visc_p;
        if (modes) for (const auto& q : h.Q) out << ' ' << q.x << ' ' << q.y << ' ' << q.z;
        if (reference) out << ' ' << h.kc.V0;
        out << '\n';
    }
    double v[38]{};
    std::copy_n(h.stress,6,v);
    v[6]=h.epsp;
    int n=7;
    if (kc) {
        const auto& k=h.kc;
        v[6]=kc_delta(cfg.kc,k.lam);
        const double a[]={h.ie,k.visc_p,k.V_prev,k.ev_p,k.eta_slope,k.lam,k.ev_min,k.V0};
        std::copy_n(a,8,v+n);
        n+=8;
    } else if (cfg.material==MaterialModel::CSCM) {
        const auto& c=h.cscm;
        const double a[]={c.V0,c.kappa,c.evp,c.dt,c.dc,c.damage,c.rt,c.rc,c.at,c.ac};
        std::copy_n(a,10,v+n);
        std::copy_n(c.vp,6,v+n+10);
        std::copy_n(c.strain,6,v+n+16);
        std::copy_n(c.back,6,v+n+22);
        n+=28;
    } else if (cfg.material==MaterialModel::J2Plastic) {
        // Five independent components of trace-free kinematic backstress.
        for (int j=0; j<6; ++j) if (j!=2) v[n++]=h.back[j];
    }
    for (int i=0;i<cfg.history_size();++i) v[n++]=ext[i];
    history_values(out,v,n);
}

template<class T>
void global_tensor(T* s,const BeamFrame<T>& r) {
    rotate_tensor(s,{r.x.x,r.y.x,r.z.x},{r.x.y,r.y.y,r.z.y},{r.x.z,r.y.z,r.z.z});
}

template<class T>
void write_beam(std::ostream& out,int eid,const BeamMaterial<T>& mat,const BeamState<T>& h,
                HistoryPoint<const T> ext={}) {
    const int width=ext.base ? 5 : 0;
    if (mat.axial()) {
        const auto& f=h.fiber[0];
        const bool cable=mat.elform==6;
        // RULE=1, NPTS=1, LOCAL=1 (matches LS-DYNA R12 springback layout).
        // A truss carries axial stress; a cable/discrete beam carries F11.
        history_header(out,{eid,1,1,1,1,2+width,0});
        double v[14]={cable ? f.stress.x*mat.A : f.stress.x,0,0,0,0,0,f.epsp,f.back.x,h.reference};
        for (int i=0;i<width;++i) v[9+i]=ext[i];
        history_values(out,v,9+width);
        return;
    }
    const int count=mat.fiber_count();
    history_header(out,{eid,2,count,0,1,5+width,12});
    for (int k=0; k<count; ++k) {
        const auto& f=h.point(k);
        T sig[]={f.stress.x,0,0,f.stress.y,0,f.stress.z};
        const T transverse=-f.back.x/T(2);
        T alpha[]={f.back.x,transverse,transverse,f.back.y,0,f.back.z};
        global_tensor(sig,h.frame);
        global_tensor(alpha,h.frame);
        double v[17]={sig[0],sig[1],sig[2],sig[3],sig[4],sig[5],f.epsp,
                          alpha[0],alpha[1],alpha[3],alpha[4],alpha[5]};
        for (int i=0;i<width;++i) v[12+i]=ext.ip(k)[i];
        history_values(out,v,12+width);
    }
    double axes[12];
    for (int a=0; a<2; ++a) {
        const auto& r=h.end[a];
        const double v[]={r.y.x,r.y.y,r.y.z,r.z.x,r.z.y,r.z.z};
        std::copy_n(v,6,axes+6*a);
    }
    history_values(out,axes,12);
}

template<class T>
void write_shell(std::ostream& out,int eid,const StructuralModel<T>& m,const StructuralState<T>& s,
                 int index,const Vec<T>* pos,bool package) {
    const auto& e=m.shells[index];
    const auto& h=s.shell_state[index];
    const int width=shell_history_width(m,index);
    const auto ext=s.point(m.solid.element_count()+int(m.beams.size())+index,width);
    const shell_detail::Geometry<T> g(pos,e.count);
    if (!(g.area>0)) throw std::invalid_argument("Degenerate dynain shell");
    out << "$ OpenExplicit shell " << h.hg.x << ' ' << h.hg.y << ' ' << h.hg.z << ' '
        << h.bend.x << ' ' << h.bend.y << ' ' << h.bend.z;
    for (T v : h.drill) out << ' ' << v;
    if (width==Laminate::slots) out << ' ' << h.ip[0].back[0]; // reference step for TFAIL
    out << '\n';
    // EID, NPLANE, NTHICK, NHISV, NTENSR, LARGE.
    history_header(out,{eid,1,e.nip,5+width,0,1});
    for (int j=0; j<e.nip; ++j) {
        auto ip=shell_point(m,s,index,j);
        global_tensor(ip.stress,g.frame);
        global_tensor(ip.back,g.frame);
        const auto* p=ip.stress;
        const auto* b=ip.back;
        double v[13+Laminate::slots]={shell_rule(m,index,j).z,p[0],p[1],p[2],p[3],p[4],p[5],
                                     ip.epsp,b[0],b[1],b[3],b[4],b[5]};
        for (int i=0;i<width;++i) v[13+i]=ext.ip(j)[i];
        if (package) {
            // R12 LARGE=1 starts HISV on a separate card after EPS.
            history_values(out,v,8);
            history_values(out,v+8,5+width);
        } else history_values(out,v,13+width);
    }
}

inline void write_position(std::ostream& out,int id,Vec<double> x) {
    if (id<=0 || id>99999999) throw std::invalid_argument("NID outside dynain I8 range");
    char buf[64];
    if (!std::isfinite(x.x) || !std::isfinite(x.y) || !std::isfinite(x.z) ||
        std::snprintf(buf,sizeof buf,"%8d%16.8E%16.8E%16.8E",id,x.x,x.y,x.z)!=56)
        throw std::invalid_argument("Invalid dynain coordinates");
    // Keep the R12 card exactly I8+3E16.8. A comment preserves sub-field
    // precision for small strokes superposed on large world coordinates.
    const auto residual=[&](int j,double value) {
        char field[17]{};
        std::memcpy(field,buf+8+16*j,16);
        return value-std::strtod(field,nullptr);
    };
    const auto dx=residual(0,x.x),dy=residual(1,x.y),dz=residual(2,x.z);
    if (dx || dy || dz) out << "$ OpenExplicit offset " << dx << ' ' << dy << ' ' << dz << '\n';
    out << buf << '\n';
}

} // namespace dynain_detail

// A springback include. Retain the topology, parts, sections and materials
// in the receiving deck. Its new displacement and time origins are zero.
template<class T>
void write_structural_dynain(const std::string& path,const StructuralModel<T>& m,
                             const StructuralState<T>& s,int deletion_sid=0) {
    const bool package=deletion_sid>0;
    const auto& x=m.solid;
    const auto ns=x.X0.size(), nb=m.beam_x.size(), es=x.nodes.size()/8;
    if (ns!=s.solid_u.size() || nb!=s.beam_u.size() || es!=s.solid_state.size() ||
        m.beams.size()!=s.beam_state.size() || m.shells.size()!=s.shell_state.size() ||
        m.discrete.size()!=s.discrete_state.size() || m.rigid_bodies.size()!=s.rigid_bodies.size())
        throw std::invalid_argument("Inconsistent structural dynain fields");
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot create dynain: "+path);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "*KEYWORD\n$ OpenExplicit dynain " << (package ? "v2" : "v1") << "\n*NODE\n";
    const auto external=[](const std::vector<int>& ids,std::size_t i,std::size_t base=0) {
        if (!ids.empty()) return ids.at(i);
        if (base+i>=std::size_t(INT_MAX)) throw std::length_error("dynain ID overflow");
        return int(base+i+1);
    };
    const auto emit=[&](int id,auto ref,auto u) {
        dynain_detail::write_position(out,id,{double(ref.x)+u.x,x.origin_y+ref.y+u.y,double(ref.z)+u.z});
    };
    for (std::size_t i=0; i<ns; ++i)
        emit(external(m.solid_node_ids,i),Vec<T>{x.X0[i],x.Y0.at(i),x.Z0.at(i)},s.solid_u[i]);
    std::vector<unsigned char> shared(nb);
    for (const auto pair : m.shared_nodes) shared.at(pair.beam)=1;
    for (std::size_t i=0; i<nb; ++i)
        if (!shared[i]) emit(external(m.beam_node_ids,i,ns),m.beam_x[i],s.beam_u[i]);
    std::size_t base=ns+nb;
    for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
        const auto& b=m.rigid_bodies[i];
        const RigidMesh empty;
        const auto& ids=m.rigid_meshes.empty() ? empty.node_ids : m.rigid_meshes.at(i).node_ids;
        std::unordered_set<int> attached;
        if (!ids.empty()) {
            for (int a : b.solid_nodes) attached.insert(m.solid_node_ids.at(a));
            for (int a : b.beam_nodes) attached.insert(m.beam_node_ids.at(a));
        }
        for (std::size_t j=0; j<b.points.size(); ++j) {
            const auto pos=b.points[j].x;
            const int id=external(ids,j,base);
            if (attached.count(id)) continue;
            emit(id,pos,rigid_point_motion(m,s,i,pos).u);
        }
        base+=b.points.size();
    }
    for (std::size_t j=0; j<m.plate_mesh.points.size(); ++j) {
        const auto pos=m.plate_mesh.points[j];
        emit(external(m.plate_mesh.node_ids,j,base),pos,plate_point_motion(m,s,pos).u);
    }
    for (const auto& p : m.extra_nodes) emit(p.first,p.second,Vec<double>{});
    for (std::size_t e=0; e<m.discrete.size(); ++e) {
        const auto& h=s.discrete_state[e];
        out << "$ OpenExplicit discrete " << external(m.discrete_ids,e) << ' '
            << h.extension << ' ' << h.plastic;
        const int kind=m.discrete[e].kind;
        if (kind==3 || kind==6 || kind==7) out << ' ' << h.force;
        out << '\n';
    }
    auto deletion=[&](const char* kind,const auto& alive,const auto& ids,std::size_t count) {
        if (count!=alive.size()) throw std::invalid_argument("Missing dynain deletion flags");
        if (std::find(alive.begin(),alive.end(),0)==alive.end()) return;
        // R12 *DELETE_ELEMENT_* Card 1b is ESID. Legacy standalone
        // springback includes (v1) used a list of EIDs directly.
        if (package) out << "*SET_" << kind << '\n' << std::setw(10) << deletion_sid << '\n';
        else out << "*DELETE_ELEMENT_" << kind << '\n';
        for (std::size_t e=0; e<count; ++e)
            if (!alive[e]) out << std::setw(10) << external(ids,e) << '\n';
        if (package) out << "*DELETE_ELEMENT_" << kind << '\n' << std::setw(10) << deletion_sid++ << '\n';
    };
    deletion("SOLID",s.solid_alive,m.solid_ids,es);
    deletion("BEAM",s.beam_alive,m.beam_ids,m.beams.size());
    deletion("SHELL",s.shell_alive,m.shell_ids,m.shells.size());
    std::size_t offset=0;
    bool started=false;
    for (std::size_t e=0; e<es; ++e) {
        const int n=solid_extra_ips(x.form(int(e)));
        if (s.solid_alive[e]) {
            if (!started) out << "*INITIAL_STRESS_SOLID\n";
            started=true;
            const auto& cfg=m.material(int(e));
            const bool kc=cfg.material==MaterialModel::KCConcrete;
            const int nh=kc ? 8 : cfg.material==MaterialModel::J2Plastic ? 5 :
                         cfg.material==MaterialModel::CSCM ? 28 : 0;
            const auto ext=s.point(int(e),cfg.history_size());
            dynain_detail::history_header(out,{external(m.solid_ids,e),n ? n : 1,nh+cfg.history_size(),1,int(kc)});
            if (!n) dynain_detail::write_solid_ip(out,cfg,s.solid_state[e],ext);
            for (int p=0; p<n; ++p)
                dynain_detail::write_solid_ip(out,cfg,s.solid_ip_state.at(offset+dynain_detail::ip_index(p,n)),
                                             ext.ip(dynain_detail::ip_index(p,n)));
        }
        offset+=n;
    }
    started=false;
    for (std::size_t e=0; e<m.beams.size(); ++e) if (s.beam_alive[e]) {
        if (!started) out << "*INITIAL_STRESS_BEAM\n";
        started=true;
        dynain_detail::write_beam(out,external(m.beam_ids,e),m.beams[e].mat,s.beam_state[e],
                                  s.point(int(es+e),m.beam_jc.count(int(e)) ? 5 : 0));
    }
    started=false;
    for (std::size_t e=0; e<m.shells.size(); ++e) if (s.shell_alive[e]) {
        if (!started) out << "*INITIAL_STRESS_SHELL\n";
        started=true;
        const auto& h=m.shells[e];
        Vec<T> pos[4]{};
        const int a=h.node[0];
        for (int j=1; j<h.count; ++j) {
            const int b=h.node[j];
            pos[j]=(m.beam_x.at(b)-m.beam_x.at(a))+(s.beam_u[b]-s.beam_u[a]);
        }
        dynain_detail::write_shell(out,external(m.shell_ids,e),m,s,int(e),pos,package);
    }
    out << "*END\n";
    out.close();
    if (!out) throw std::runtime_error("dynain write failed: "+path);
}

namespace dynain_detail {

// Resolve nested include paths with the same search list, parameter scopes
// and cycle checks as the deck reader. Retain fixed-column text verbatim.
// Only a file with local definitions needs its own scope on re-emission.
inline int write_base_model(const std::filesystem::path& dir,const std::string& deck) {
    using namespace k_detail;
    struct Fragment {
        std::string body, key;
        std::vector<std::pair<std::size_t,std::size_t>> children;
        bool local=false, parameter_local=false, skip=true, dynain=false, package=false;
        int sid_row=0;
    };
    DeckSource src(deck);
    DeckLocation loc;
    std::vector<Fragment> parts(1);
    std::unordered_set<int> used_sets;
    std::string line;
    while (src.read(line,loc)) {
        auto& part=parts.at(loc.file);
        const auto dollar=line.find('$');
        if (dollar!=std::string::npos) {
            const auto tag=trim(Text(line).substr(dollar+1));
            if (tag=="OpenExplicit dynain v1") part.dynain=true;
            if (tag=="OpenExplicit dynain v2") part.dynain=part.package=true;
            line.resize(dollar);
        }
        const auto row=trim(line);
        if (row.empty()) {
            // A blank material card can select defaults in LS-DYNA.
            if (!part.skip && dollar==std::string::npos) part.body+='\n';
            continue;
        }
        if (row.front()=='*') {
            const Keyword k(row.substr(0,row.find_first_of(" \t,")));
            const auto& key=k.name;
            if (key=="*END") { src.close(); continue; }
            part.key=key;
            const bool set=key.find("*SET_")==0;
            part.skip=key=="*KEYWORD" || key=="*NODE" || key=="*INTERFACE_SPRINGBACK_LSDYNA" ||
                key.find("*INITIAL_VELOCITY")==0 || key.find("*INITIAL_STRESS_")==0 ||
                (part.package && set) ||
                (part.dynain && key.find("*DELETE_ELEMENT_")==0) || key.find("*INCLUDE")==0;
            part.sid_row=set && !part.skip ? 1+int(k.heading) : 0;
            part.parameter_local=k.local;
            if (k.local && (key=="*PARAMETER" || key=="*PARAMETER_EXPRESSION")) part.local=true;
        } else {
            if (part.sid_row && --part.sid_row==0) {
                const auto comma=line.find(',');
                auto value=trim(Text(line).substr(0,comma==std::string::npos ? 10 : comma));
                value=value.substr(0,value.find_first_of(" \t"));
                if (!value.empty()) {
                    const auto id=Expression(value,src.variables).evaluate();
                    if (id>0 && id<=INT_MAX) used_sets.insert(int(id));
                }
            }
            if (part.key=="*INCLUDE") {
                src.include(line,loc);
                part.children.emplace_back(part.body.size(),parts.size());
                parts.emplace_back();
                continue;
            }
            if (part.key=="*INCLUDE_PATH" || part.key=="*INCLUDE_PATH_RELATIVE")
                src.add_path(line,loc,part.key=="*INCLUDE_PATH_RELATIVE");
            if (part.key=="*PARAMETER" || part.key=="*PARAMETER_EXPRESSION")
                src.variables.define(line,part.key=="*PARAMETER_EXPRESSION",part.parameter_local);
        }
        if (!part.skip) { part.body+=line; part.body+='\n'; }
    }
    const auto name=[](std::size_t i) {
        return i ? "base_model_"+std::to_string(i)+".k" : std::string("base_model.k");
    };
    std::vector<std::filesystem::path> files={dir/"dynain",dir/"velocities.k",dir/"continue_in_lsdyna.k"};
    for (std::size_t i=0; i<parts.size(); ++i)
        if (!i || parts[i].local) files.push_back(dir/name(i));
    for (std::size_t i=0; i<files.size(); ++i) if (std::filesystem::exists(files[i])) {
        for (const auto& input : src.files)
            if (std::filesystem::equivalent(input,files[i]))
                throw std::invalid_argument("Restart package would overwrite deck input: "+input);
        for (std::size_t j=0; j<i; ++j)
            if (std::filesystem::exists(files[j]) && std::filesystem::equivalent(files[i],files[j]))
                throw std::invalid_argument("Aliased restart package files");
    }
    const auto emit=[&](auto& self,std::ostream& out,std::size_t i)->void {
        const auto& f=parts[i];
        std::size_t pos=0;
        for (const auto& child : f.children) {
            out.write(f.body.data()+pos,std::streamsize(child.first-pos));
            if (parts[child.second].local) out << "*INCLUDE\n" << name(child.second) << '\n';
            else self(self,out,child.second);
            pos=child.first;
        }
        out.write(f.body.data()+pos,std::streamsize(f.body.size()-pos));
    };
    for (std::size_t i=0; i<parts.size(); ++i) if (!i || parts[i].local) {
        std::ofstream out(dir/name(i));
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out << "*KEYWORD\n";
        emit(emit,out,i);
        out << "*END\n";
        out.close();
    }
    // Reserve separate IDs for solid, beam and shell deletion sets.
    for (int id=1; id<=99999997; ++id)
        if (!used_sets.count(id) && !used_sets.count(id+1) && !used_sets.count(id+2)) return id;
    throw std::length_error("No available deletion set IDs");
}

// Prefer decimals where they retain more significant digits, otherwise
// use an explicit exponent. Never let a sign spill into the next field.
inline void write_velocity(std::ostream& out,int id,Vec<double> v,Vec<double> w) {
    const double values[]={v.x,v.y,v.z,w.x,w.y,w.z};
    char cards[6][32]{};
    double residual[6]{};
    bool extra=false;
    for (int j=0; j<6; ++j) {
        if (!std::isfinite(values[j])) throw std::invalid_argument("Nonfinite restart velocity");
        int digits=10;
        while (digits && std::snprintf(cards[j],sizeof cards[j],"%10.*G",digits,values[j])!=10) --digits;
        if (!digits) throw std::runtime_error("Cannot encode restart velocity");
        const double rounded=std::strtod(cards[j],nullptr);
        if (!std::isfinite(rounded)) throw std::invalid_argument("Velocity exceeds card range");
        residual[j]=values[j]-rounded;
        extra=extra || residual[j]!=0;
    }
    // Preserve sub-card precision for a return to OpenExplicit.
    if (extra) {
        out << "$ OpenExplicit dv";
        for (double d : residual) out << ' ' << d;
        out << '\n';
    }
    out << std::setw(10) << id;
    for (const auto& field : cards) out.write(field,10);
    out << '\n';
}

template<class T>
void write_velocities(const std::filesystem::path& path,const StructuralModel<T>& m,const StructuralState<T>& s) {
    using structural_detail::rigid_detail::fp64;
    std::ofstream out(path);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "*KEYWORD\n$ OpenExplicit velocities v1\n";
    // Recomputing rho times the *deformed* volume changes the momentum,
    // especially for crushed or deleted cells. Keep inertia by external EID.
    const auto inertia=[&](int kind,int eid,T mass,double scale) {
        if (!(mass>0 && scale>=1 && std::isfinite(mass*scale)))
            throw std::invalid_argument("Invalid restart mass or scale");
        out << "$ OpenExplicit inertia " << kind << ' ' << eid << ' ' << mass << ' ' << scale << '\n';
    };
    for (std::size_t i=0; i<s.solid_alive.size(); ++i)
        inertia(1,m.solid_ids.at(i),reference_solid_mass(m,i),s.solid_scale.at(i));
    for (std::size_t i=0; i<s.beam_alive.size(); ++i)
        inertia(2,m.beam_ids.at(i),reference_beam_mass(m,i),s.beam_scale.at(i));
    for (std::size_t i=0; i<s.shell_alive.size(); ++i)
        inertia(3,m.shell_ids.at(i),reference_shell_mass(m,s,i),s.shell_scale.at(i));
    if (!m.contacts.empty()) {
        contact3d::Workspace<T> contacts;
        contacts.build(m);
        for (std::size_t i=0; i<contacts.nodes.size(); ++i) {
            const auto& n=contacts.nodes[i];
            if (n.point.body>=0) continue;
            const int id=contacts.external_node(m,int(i));
            const auto original=m.restart_contact_reference.find(id);
            const auto x=original==m.restart_contact_reference.end() ? n.ref : original->second;
            out << "$ OpenExplicit penalty " << id << ' ' << x.x << ' ' << x.y << ' ' << x.z << '\n';
        }
        for (std::size_t i=0; i<s.contact_springs.size(); ++i) {
            const auto& h=s.contact_springs[i];
            if (h.face<0) continue;
            const auto& q=contacts.queries.at(i);
            out << "$ OpenExplicit spring " << q.group << ' ' << contacts.nodes.at(q.node).point.body
                << ' ' << contacts.external_node(m,q.node);
            for (int n : contacts.faces.at(h.face).node) out << ' ' << contacts.external_node(m,n);
            out << ' ' << h.side << ' ' << h.slip.x << ' ' << h.slip.y << ' ' << h.slip.z << '\n';
        }
    }
    out << "*INITIAL_VELOCITY_NODE\n";
    std::unordered_set<int> done;
    const auto emit=[&](int id,Vec<double> v,Vec<double> w) {
        if (done.insert(id).second) write_velocity(out,id,v,w);
    };
    // Prefer the rigid field at attached points, then six-DOF nodes over
    // their translational mirrors. Emit a shared NID just once.
    for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
        const auto& spec=m.rigid_bodies[i];
        const auto w=s.rigid_bodies.at(i).omega;
        for (std::size_t j=0; j<spec.points.size(); ++j)
            emit(m.rigid_meshes.at(i).node_ids.at(j),rigid_point_motion(m,s,i,spec.points[j].x).v,w);
        for (int n : spec.solid_nodes) emit(m.solid_node_ids.at(n),fp64(s.solid_v.at(n)),w);
        for (int n : spec.beam_nodes) emit(m.beam_node_ids.at(n),fp64(s.beam_v.at(n)),w);
    }
    for (std::size_t j=0; j<m.plate_mesh.points.size(); ++j)
        emit(m.plate_mesh.node_ids.at(j),plate_point_motion(m,s,m.plate_mesh.points[j]).v,
             {0,0,double(s.contact.plate.omega_z)});
    for (std::size_t i=0; i<m.beam_x.size(); ++i)
        emit(m.beam_node_ids.at(i),fp64(s.beam_v.at(i)),fp64(s.beam_omega.at(i)));
    for (std::size_t i=0; i<m.solid.X0.size(); ++i)
        emit(m.solid_node_ids.at(i),fp64(s.solid_v.at(i)),{});
    out << "*END\n";
    out.close();
}

} // namespace dynain_detail

// An updated-reference dynamic stage. Curves and termination belong to the
// new stage, whose time origin is zero. The original deck is never modified.
template<class T>
void write_structural_restart_package(const std::filesystem::path& dir,const std::string& deck_path,
                                      const StructuralModel<T>& m,const StructuralState<T>& s) {
    if (dir.empty() || deck_path.empty()) throw std::invalid_argument("Missing restart directory or source deck");
    std::filesystem::create_directories(dir);
    const int sid=dynain_detail::write_base_model(dir,deck_path);
    write_structural_dynain((dir/"dynain").string(),m,s,sid);
    dynain_detail::write_velocities(dir/"velocities.k",m,s);
    std::ofstream out(dir/"continue_in_lsdyna.k");
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.imbue(std::locale::classic());
    out << "*KEYWORD\n$ OpenExplicit dynamic stage from t = "
        << std::setprecision(std::numeric_limits<double>::max_digits10) << s.step.time
        << "\n$ Stage clock resets to zero. Original curves and termination retained.\n"
        << "*INCLUDE\nbase_model.k\n*INCLUDE\ndynain\n*INCLUDE\nvelocities.k\n*END\n";
    out.close();
}

} // namespace fhy
