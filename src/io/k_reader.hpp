#pragma once

#include "common/mixed_solid.hpp"
#include "common/dynain_io.hpp"
#include "multiphysics/config.hpp"
#include "k_preprocessor.hpp"
#include <algorithm>
#include <array>
#include <cfloat>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace fhy {

struct DeckInfo {
    std::vector<std::string> input_files;
    std::string title;
    std::size_t raw_node_count = 0, deformable_solid_count = 0, rigid_solid_count = 0;
    std::size_t beam_count = 0, imported_solid_stress_count = 0, imported_beam_stress_count = 0;
    std::size_t rigid_beam_count = 0, imported_shell_stress_count = 0;
    std::size_t shell_count = 0, rigid_shell_count = 0, discrete_count = 0, mass_count = 0;
    double wrpang = 20;
    int esort = 0, intgrd = 0;
};

namespace k_detail {

struct Card {
    DeckLocation source{};
    std::array<double,8> values{};
    int count=0;
    double operator[](std::size_t i) const { return values[i]; }
};

inline bool parameter(Text s, const Parameters& vars, double& value) {
    if (s.size()<2) return false;
    const Text name = s.substr(s[1]=='-' ? 2 : 1);
    if (name.empty() || !std::all_of(name.begin(),name.end(),name_char)) return false;
    value = vars.value(s);
    return true;
}

inline bool number(Text s, int& value, const Parameters& vars={}) {
    s = trim(s);
    if (s.empty()) { value = 0; return true; }
    if (s.front()=='&') {
        double v = 0;
        if (!parameter(s,vars,v) || v<INT_MIN || v>INT_MAX || std::trunc(v)!=v) return false;
        value = int(v);
        return true;
    }
    if (s.front()=='+') s.remove_prefix(1);
    const auto end = s.data()+s.size();
    const auto r = std::from_chars(s.data(),end,value);
    return r.ec==std::errc{} && r.ptr==end;
}

inline bool number(Text s, double& value, const Parameters& vars={}) {
    s = trim(s);
    if (s.empty()) { value = 0; return true; }
    if (s.front()=='&') return parameter(s,vars,value);
    char buf[64];
    if (s.size()>=sizeof buf) return false;
    std::memcpy(buf,s.data(),s.size());
    for (std::size_t i=0; i<s.size(); ++i)
        if (buf[i]=='D' || buf[i]=='d') buf[i]='E';
    buf[s.size()] = 0;
    char* end;
    value = std::strtod(buf,&end);
    return end==buf+s.size() && std::isfinite(value);
}

// Never split a fixed card on whitespace first. A full-width mantissa, sign
// or node ID can touch the preceding column. Commas preserve empty columns.
template<class V>
int fields(Text line, V* out, int capacity, std::size_t width, const Parameters& vars={}) {
    const bool comma = line.find(',')!=Text::npos;
    if (!comma && width) {
        Text rest = line;
        int i = 0;
        while (i<capacity && !rest.empty()) {
            const auto n = std::min(width,rest.size());
            if (!number(rest.substr(0,n),out[i],vars)) break;
            rest.remove_prefix(n);
            ++i;
        }
        if (rest.empty() || i==capacity) return i;
        std::fill_n(out,capacity,V{});
    }
    int i = 0;
    while (i<capacity && !line.empty()) {
        if (!comma) line = trim(line);
        if (line.empty()) break;
        const auto p = comma ? line.find(',') : line.find_first_of(" \t");
        if (!number(line.substr(0,p),out[i],vars)) throw std::runtime_error("Invalid numeric field");
        ++i;
        if (p==Text::npos) break;
        line.remove_prefix(p+1);
        if (comma && line.empty() && i<capacity) out[i++] = V{};
    }
    return i;
}

inline int integer(double v) {
    if (v<INT_MIN || v>INT_MAX || v!=std::floor(v))
        throw std::runtime_error("Expected a 32-bit integer");
    return int(v);
}

inline double scale(double v) { return v==0 ? 1. : v; }

template<class V>
using Table = std::unordered_map<int,V>;

template<class V>
const V& lookup(const Table<V>& map, int id, const char* name) {
    const auto it = map.find(id);
    if (it==map.end())
        throw std::runtime_error(std::string("Unknown ")+name+" ID "+std::to_string(id));
    return it->second;
}

struct Node {
    Vec<double> x;
    int rigid=-1, point=-1;
    bool springback=false;
    int solid = -1, beam = -1; // -1 unused, 0 marked, then local index
};
struct Solid {
    int pid, n[8], eid;
    DeckLocation source{};
    SolidForm form = SolidForm::Hex8_1Pt;
    int material = 0;
};
struct Beam { int eid, pid, a, b, guide; DeckLocation source{}; };
struct Shell {
    int eid, pid, n[4], count;
    DeckLocation source;
    std::array<double,4> thickness{};
};
struct Discrete {
    int eid, pid, a, b, vid;
    double factor, preload, offset;
    DeckLocation source;
};
struct Mass { int eid, id, pid; double value; bool set; DeckLocation source; };
struct Section { Card header, data; };
struct BeamRule {
    Card header, dims{};
    std::vector<Card> fibers;
};
struct Part { int section, mid, eosid, hg; DeckLocation source{}; int tmid=0; };
enum class Kind { Elastic, Plastic, Piecewise, KC, Rigid, Cap, Cable, S01, S02, S03, S04, S05, S06, S07, S08,
                  JohnsonCook, SoilFoam, MohrCoulomb, DruckerPrager, GeologicCap,
                  MooneyRivlin, Ogden, Crushable, LowDensity, Brittle, Composite };
struct Mat { Kind kind; Card a, b, c, d{}; };
struct BoundaryCard { bool set, motion, rigid; Card data; };
inline void concrete(KCParams& k, const Mat& mat) {
    k.rho = mat.a[1];
    k.nu = mat.a[2];
    const auto& b = mat.b;
    const double fc = -b[1];
    if (fc>0 && std::abs(fc-k.fc)>1.) {
        const double factor = fc/k.fc;
        k.fc = fc;
        k.ft = b[0]>0 ? b[0] : k.ft*std::pow(factor,2./3.);
        k.a0 *= factor; k.a0y *= factor; k.a0f *= factor;
        k.a2 /= factor; k.a2y /= factor; k.a2f /= factor;
    } else if (b[1]>0) {
        k.ft = b[0]; k.a0 = b[1]; k.a1 = b[2]; k.a2 = b[3];
        k.b1 = b[4]; k.omega = b[5]; k.a1f = b[6];
    }
    if (mat.c[3]>0) k.wc = .0254*(39.3701/mat.c[3]);
}

template<class T>
BeamMaterial<T> beam_material(const Mat& mat, const SolverConfig& law) {
    const bool jc=mat.kind==Kind::JohnsonCook;
    if (mat.kind!=Kind::Elastic && mat.kind!=Kind::Plastic && mat.kind!=Kind::Piecewise && !jc)
        throw std::runtime_error("Expected MAT_001, MAT_003, MAT_015 or MAT_024 for beam or shell");
    const auto& a = mat.a;
    const bool plastic = mat.kind!=Kind::Elastic;
    BeamMaterial<T> b;
    b.rho = T(a[1]); b.E = T(jc ? law.young : a[2]); b.nu = T(jc ? law.poisson : a[3]);
    b.sigy = plastic ? T(law.sigy) : T(1e30);
    b.etan = plastic ? T(law.etan) : T(0);
    b.beta = plastic ? T(law.beta) : T(0);
    b.fs_fail = jc ? T(0) : plastic && law.fs_fail>0 ? T(law.fs_fail) : T(1e30);
    b.validate();
    return b;
}

template<class T>
class Reader {
    DeckSource source;
    bool inspect_geometry;
    DeckLocation where;
    DeckCheckReport* report = nullptr;
    std::string line;
    int eroded = 0;
    StructuralModel<T> model;
    DeckInfo info;
    Table<int> node_ids, solid_ids, beam_ids;
    std::vector<Node> nodes;
    std::vector<Solid> solids;
    std::vector<Beam> beams;
    std::vector<Shell> shells, rigid_shells;
    std::vector<Discrete> discretes;
    std::vector<Mass> masses;
    std::unordered_set<int> shell_eids, discrete_eids, mass_eids;
    Table<Part> parts;
    Table<Mat> materials;
    Table<EosConfig> equations;
    Table<JohnsonCookConfig> johnson;
    Table<GeotechConfig> soils;
    Table<RubberConfig> rubbers;
    Table<PlyConfig> plies;
    struct LayerCard { int mid; double h,angle; };
    Table<std::vector<LayerCard>> stacks;
    Table<Laminate> laminates;
    Table<Section> beam_sections, shell_sections, discrete_sections;
    Table<BeamRule> rules;
    Table<Card> hourglass;
    Table<Erosion> erosion;
    std::set<int> compact_erosion;
    Table<CSCMParams> caps;
    Table<DynamicStrength> beam_strength;
    Table<TimeCurve> curves;
    struct ThermalCards { Card data, properties; };
    Table<ThermalCards> thermal;
    Table<Card> expansion, degradation;
    Card thermal_step{};
    enum class Scalar { InitialTemp, Temperature, Constant, Variable, Convection, Radiation,
                        InitialPore, Pressure };
    struct ScalarCard { Scalar kind; bool set; Card data; };
    std::vector<ScalarCard> scalar_cards;
    struct FaceCard { SurfaceLoad::Kind kind; bool set; Card data; };
    std::vector<FaceCard> face_cards;
    Table<std::vector<Card>> segment_sets;
    Table<int> blast_ids;
    std::vector<int> blast_origins;
    struct Velocity {
        enum Kind { Set, Point, Generation } kind;
        Card a, b{}, exempt{};
    };
    std::vector<Velocity> velocities;
    Table<Card> boxes;
    std::vector<std::pair<bool,Card>> node_loads;
    Table<std::vector<int>> node_sets, part_sets, beam_sets, shell_sets;
    std::vector<BoundaryCard> boundaries;
    Table<int> solid_sections;
    Table<std::vector<int>> solid_sets;
    std::vector<int> history_sets[4];
    std::vector<int> section_ids;
    std::set<int> deleted_parts, deleted_solids, deleted_beams;
    Card damping{}, gravity{}, gravity_x{}, gravity_z{};
    struct FrequencyCard {
        std::string key;
        DeckLocation header;
        std::vector<Card> rows;
    };
    std::vector<FrequencyCard> frequency_cards;
    int gravity_psid = 0;
    DeckLocation gravity_source{};
    std::vector<Card> rigid_loads, rigid_merges, extra_nodes, extra_sets, section_planes;
    std::vector<std::pair<Card,Card>> cnrbs;
    std::vector<DeckLocation> contact_sources;
    struct SolidHistory { int eid; bool alive; unsigned char nh; State<T> state; DeckLocation source; };
    struct BeamHistory { int npts; bool axial; std::vector<double> data; DeckLocation source; };
    struct ShellHistory {
        int nip;
        double z[Laminate::capacity]{};
        T reference_step{};
        ShellState<T> state{};
        DeckLocation source;
    };
    std::vector<SolidHistory> early_stress;
    Table<std::vector<State<T>>> solid_points;
    Table<BeamHistory> beam_stress;
    Table<ShellHistory> shell_stress;
    // Only cards with an extended payload allocate data here. Keys remain
    // external until deleted parts and the final material ordering are known.
    Table<std::vector<T>> solid_ext, beam_ext, shell_ext;
    struct DiscreteHistory { T extension, plastic, force; bool has_force; };
    Table<DiscreteHistory> discrete_history;
    std::set<std::size_t> springback_files, deletion_set_files;
    std::set<std::size_t> velocity_files;
    Table<std::pair<T,double>> inertia[3]; // solid, beam, shell by external EID
    std::set<int> eroded_solids, eroded_beams, eroded_shells, deleted_shells;
    std::string aux_kind;
    double aux[17]{};
    int aux_count=0;

    template<class V>
    bool number(Text s, V& v) const { return k_detail::number(s,v,source.variables); }

    template<class V>
    int fields(Text s, V* v, int count, std::size_t width) const {
        return k_detail::fields(s,v,count,width,source.variables);
    }

    bool data() const { return !line.empty() && line.front()!='*'; }

    // Optional precision and history data in a generated velocities.k.
    void restart_comment(Text text) {
        const auto split=text.find(' ');
        if (split==Text::npos) return;
        const auto kind=text.substr(0,split);
        const auto payload=text.substr(split+1);
        if (kind=="inertia") {
            double v[4]{};
            if (fields(payload,v,4,0)!=4 || v[0]<1 || v[0]>3 || v[1]<=0 ||
                !(T(v[2])>0 && v[3]>=1 && std::isfinite(T(v[2])*v[3])) ||
                !inertia[integer(v[0])-1].emplace(integer(v[1]),std::make_pair(T(v[2]),v[3])).second)
                throw std::runtime_error("Invalid restart inertia");
        } else if (kind=="penalty") {
            double v[4]{};
            if (fields(payload,v,4,0)!=4 || v[0]<=0 ||
                !model.restart_contact_reference.emplace(integer(v[0]),Vec<double>{v[1],v[2],v[3]}).second)
                throw std::runtime_error("Invalid restart contact reference");
        } else if (kind=="spring") {
            double v[11]{};
            if (fields(payload,v,11,0)!=11 || std::abs(v[7])!=1 ||
                !std::isfinite(T(v[8])) || !std::isfinite(T(v[9])) || !std::isfinite(T(v[10])))
                throw std::runtime_error("Invalid restart contact spring");
            model.restart_springs.push_back({integer(v[0]),integer(v[1]),integer(v[2]),
                {integer(v[3]),integer(v[4]),integer(v[5]),integer(v[6])},
                integer(v[7]),{v[8],v[9],v[10]}});
        } else if (kind=="dv") {
            aux_kind="dv";
            if (fields(payload,aux,6,0)!=6)
                throw std::runtime_error("Invalid restart velocity residual");
        }
    }

    // Keep one look-ahead card. Retain leading spaces on every data line.
    void next(bool stress=false) {
        aux_kind.clear();
        while (source.read(line,where)) {
            const auto comment = line.find('$');
            if (comment!=std::string::npos) {
                const auto s = trim(Text(line).substr(comment+1));
                if (s=="OpenExplicit velocities v1") velocity_files.insert(where.file);
                else if (velocity_files.count(where.file) && s.substr(0,13)=="OpenExplicit ")
                    restart_comment(s.substr(13));
                else if (s=="OpenExplicit dynain v1" || s=="OpenExplicit dynain v2") {
                    springback_files.insert(where.file);
                    if (s=="OpenExplicit dynain v2") deletion_set_files.insert(where.file);
                } else if (s.substr(0,13)=="OpenExplicit " && springback_files.count(where.file)) {
                    const auto text=s.substr(13);
                    const auto space=text.find(' ');
                    const auto kind=text.substr(0,space);
                    if (space!=Text::npos && (kind=="offset" || kind=="solid" || kind=="shell" || kind=="discrete")) {
                        aux_kind=kind;
                        aux_count=fields(text.substr(space+1),aux,17,0);
                        for (int j=0; j<aux_count; ++j)
                            if (!std::isfinite(T(aux[j]))) throw std::runtime_error("Invalid dynain extra history");
                        if (kind=="discrete") {
                            if ((aux_count!=3 && aux_count!=4) || aux[0]<=0 ||
                                !discrete_history.emplace(integer(aux[0]),DiscreteHistory{T(aux[1]),T(aux[2]),
                                  aux_count==4 ? T(aux[3]) : T(0),aux_count==4}).second)
                                throw std::runtime_error("Invalid discrete history");
                        }
                    }
                }
                if (stress) {
                    constexpr Text tag = "OpenExplicit eroded ";
                    if (s.substr(0,tag.size())==tag &&
                        (eroded || !number(s.substr(tag.size()),eroded) || eroded<=0))
                        throw std::runtime_error("Invalid erosion marker");
                }
                line.resize(comment);
            }
            const auto first = line.find_first_not_of(" \t");
            if (first==std::string::npos) continue;
            if (first && line[first]=='*') line.erase(0,first);
            if (!source.continuation(line,where)) return;
        }
    }

    void require_data() const {
        if (!data()) throw std::runtime_error("Missing or incomplete keyword card");
    }

    Card card(int n=8, int minimum=1) {
        require_data();
        Card result{};
        result.source = where;
        result.count=fields(line,result.values.data(),n,10);
        if (result.count<minimum) throw std::runtime_error("Incomplete card");
        next();
        return result;
    }

    void read_nodes() {
        for (; data(); next()) {
            int id = 0;
            Vec<double> x{};
            const Text s = line;
            if (s.size()<56 || s.find(',')!=Text::npos ||
                !number(s.substr(0,8),id) || !number(s.substr(8,16),x.x) ||
                !number(s.substr(24,16),x.y) || !number(s.substr(40,16),x.z)) {
                double v[4]{};
                if (fields(s,v,4,0)!=4) throw std::runtime_error("Expected NID and XYZ");
                id = integer(v[0]);
                x = {v[1],v[2],v[3]};
            }
            const bool springback=springback_files.count(where.file)!=0;
            if (springback && aux_kind=="offset") {
                if (aux_count!=3) throw std::runtime_error("Invalid dynain coordinate residual");
                x=x+Vec<double>{aux[0],aux[1],aux[2]};
            }
            if (nodes.size()>=INT_MAX || id<=0) throw std::runtime_error("Invalid node ID");
            const auto entry=node_ids.emplace(id,int(nodes.size()));
            if (entry.second) nodes.push_back({x});
            auto& n=nodes[entry.first->second];
            if (!entry.second && springback==n.springback) throw std::runtime_error("Duplicate node ID");
            if (springback) { n.x=x; n.springback=true; }
        }
    }

    void read_solids(bool tet) {
        for (; data(); next()) {
            const auto loc = where;
            int v[10]{};
            const auto payload = rtrim(line);
            const int width = payload.size()>=90 || payload.size()==20 || payload.size()==60 ? 10 : 8;
            int n = fields(payload,v,10,width);
            if (n==2) {
                next();
                require_data();
                const auto len = rtrim(line).size();
                n += fields(line,v+2,8,len>=80 || len==40 ? 10 : 8);
            }
            if (n==6 || (tet && n==10 && !v[6] && !v[7] && !v[8] && !v[9])) {
                std::fill(v+6,v+10,v[5]);
                n = 10;
            }
            if (n!=10 || v[0]<=0 || v[1]<=0 || solids.size()>=INT_MAX/8 ||
                (tet && (v[6]!=v[7] || v[6]!=v[8] || v[6]!=v[9] ||
                         (v[6]!=v[5] && v[4]!=v[5]))) ||
                !solid_ids.emplace(v[0],int(solids.size())).second)
                throw std::runtime_error("Invalid solid connectivity, duplicate EID or CSR overflow");
            solids.push_back({v[1],{},v[0],loc});
            std::copy_n(v+2,8,solids.back().n);
        }
    }

    void read_beams() {
        for (; data(); next()) {
            int v[5]{};
            if (fields(line,v,5,8)<4 || v[0]<=0 || beams.size()>=INT_MAX/2 ||
                !beam_ids.emplace(v[0],int(beams.size())).second)
                throw std::runtime_error("Invalid beam connectivity or duplicate EID");
            beams.push_back({v[0],v[1],v[2],v[3],v[4],where});
        }
    }

    void read_shells(bool thickness) {
        for (; data(); next()) {
            int v[6]{};
            if (fields(line,v,6,8)<5 || v[0]<=0 || v[1]<=0 || shells.size()>=INT_MAX/4 ||
                !shell_eids.insert(v[0]).second)
                throw std::runtime_error("Invalid shell connectivity or duplicate EID");
            if (!v[5]) v[5]=v[4];
            Shell e{v[0],v[1],{v[2],v[3],v[4],v[5]},v[4]==v[5] ? 3 : 4,where};
            if (thickness) {
                next();
                require_data();
                const auto s=rtrim(line);
                if (!fields(s,e.thickness.data(),4,s.size()%16==0 ? 16 : 10))
                    throw std::runtime_error("Missing shell corner thickness");
            }
            shells.push_back(e);
        }
    }

    // Mixed-width element records cannot be parsed with a uniform I8/F10
    // stride. Keep the exact column boundaries, including empty VID and PF.
    template<std::size_t N>
    void element_record(const int (&width)[N], double (&v)[N], int minimum) const {
        Text rest=rtrim(line);
        if (rest.find(',')==Text::npos) {
            int i=0;
            while (i<int(N) && !rest.empty()) {
                const auto n=std::min(rest.size(),std::size_t(width[i]));
                if (!number(rest.substr(0,n),v[i])) break;
                rest.remove_prefix(n);
                ++i;
            }
            if (rest.empty() && i>=minimum) return;
            std::fill_n(v,N,0.);
        }
        if (fields(line,v,int(N),0)<minimum) throw std::runtime_error("Incomplete element record");
    }

    void read_discrete() {
        const int widths[]={8,8,8,8,8,16,8,16};
        for (; data(); next()) {
            double v[8]{};
            element_record(widths,v,4);
            if (v[0]<=0 || v[1]<=0 || v[2]==v[3] || discretes.size()>=INT_MAX/2 ||
                !discrete_eids.insert(integer(v[0])).second)
                throw std::runtime_error("Invalid discrete element");
            discretes.push_back({integer(v[0]),integer(v[1]),integer(v[2]),integer(v[3]),
                                 integer(v[4]),scale(v[5]),v[6],v[7],where});
        }
    }

    void read_masses(bool set) {
        const int widths[]={8,8,16,8};
        for (; data(); next()) {
            double v[4]{};
            element_record(widths,v,3);
            if (v[0]<=0 || v[1]<=0 || !(v[2]>0 && std::isfinite(T(v[2]))) ||
                !mass_eids.insert(integer(v[0])).second)
                throw std::runtime_error("Invalid concentrated mass");
            masses.push_back({integer(v[0]),integer(v[1]),integer(v[3]),v[2],set,where});
        }
    }

    // Normal and LARGE keyword cards, including the older eight-column
    // headers. Free-field input can break a record across arbitrary rows.
    int stress_header(int* h,int minimum) {
        const auto s=rtrim(line);
        const int width=s.size()>=std::size_t(10*minimum) && s.size()%10==0 ? 10 :
                        s.size()>=std::size_t(8*minimum) && s.size()%8==0 ? 8 : 0;
        const int n=fields(s,h,8,width);
        if (n<minimum || h[0]<=0) throw std::runtime_error("Invalid initial stress header");
        return n;
    }

    void stress_payload(double* v,int count,int large) {
        for (int used=0; used<count;) {
            if (used) next();
            require_data();
            const int n=fields(rtrim(line),v+used,count-used,large ? 16 : 10);
            if (n<=0) throw std::runtime_error("Missing initial stress values");
            used+=n;
        }
        for (int j=0; j<count; ++j)
            if (std::abs(v[j])>std::numeric_limits<T>::max())
                throw std::runtime_error("Initial stress exceeds selected precision");
    }

    void import_solid(int e, const SolidHistory& h) {
        const auto part = parts.find(solids[e].pid);
        if (part!=parts.end()) {
            const auto mat = materials.find(part->second.mid);
            if (mat!=materials.end() && mat->second.kind==Kind::Rigid) return;
        }
        auto& alive = model.initial_solid_alive;
        if (alive.size()!=solids.size()) {
            alive.resize(solids.size(),2); // unseen, replaced by 1 at compaction
            model.initial_solid_data.resize(solids.size());
        }
        if (alive[e]!=2) throw std::runtime_error("Duplicate solid stress EID");
        // Keep NHISV in the temporary import flag until material binding.
        // 2 continues to mean unseen. No auxiliary bitmap on legacy decks.
        alive[e]=static_cast<unsigned char>((h.nh<<2) | (h.alive ? 1 : 0));
        model.initial_solid_data[e]=h.state;
    }

    State<T> read_solid_ip(int nh,int large,bool live,T* extra,int width) {
        next();
        State<T> s{};
        if (aux_kind=="solid") {
            const bool reference=aux_count==5 || aux_count==17;
            if ((!reference && aux_count!=4 && aux_count!=16) || (aux[2]!=0 && aux[2]!=1))
                throw std::runtime_error("Invalid solid mode history");
            s.ie=aux[0]; s.hg=aux[1]; s.failed=aux[2]; s.kc.visc_p=T(aux[3]);
            if (aux_count>=16) for (int i=0; i<4; ++i)
                s.Q[i]={T(aux[4+3*i]),T(aux[5+3*i]),T(aux[6+3*i])};
            if (reference) {
                s.kc.V0=T(aux[aux_count-1]);
                if (!(s.kc.V0>0)) throw std::runtime_error("Invalid solid volume history");
            }
        }
        double v[38]{};
        stress_payload(v,7+nh+width,large);
        for (int j=0; j<width; ++j) extra[j]=T(v[7+nh+j]);
        if (live) for (int j=0; j<6; ++j) s.stress[j]=T(v[j]);
        if (v[6]<0) throw std::runtime_error("Negative effective plastic strain");
        if (nh==8) {
            if (v[6]>2 || v[9]<0 || v[12]<0 || v[13]>0 || v[14]<0)
                throw std::runtime_error("Invalid solid damage or compaction history");
            s.ie=v[7];
            s.kc={T(v[12]),T(v[13]),T(v[10]),T(v[14]),T(v[8]),T(v[9]),T(v[11])};
        } else {
            s.epsp=T(v[6]);
            if (nh==5) {
                for (int j=0; j<6; ++j) if (j!=2) s.back[j]=T(v[j<2 ? 7+j : 6+j]);
                s.back[2]=-s.back[0]-s.back[1];
            } else if (nh==28) {
                auto& c=s.cscm;
                c.V0=T(v[7]); c.kappa=T(v[8]); c.evp=T(v[9]);
                c.dt=T(v[10]); c.dc=T(v[11]); c.damage=T(v[12]);
                if (c.V0<0 || c.dt<0 || c.dt>1 || c.dc<0 || c.dc>1 || c.damage<0 || c.damage>1)
                    throw std::runtime_error("Invalid CSCM history");
                c.rt=T(v[13]); c.rc=T(v[14]); c.at=T(v[15]); c.ac=T(v[16]);
                for (int j=0; j<6; ++j) {
                    c.vp[j]=T(v[17+j]); c.strain[j]=T(v[23+j]); c.back[j]=T(v[29+j]);
                }
            }
        }
        return s;
    }

    void read_solid_stress() {
        while (data()) {
            int a[8]{};
            stress_header(a,2);
            const int count=a[1],nh=a[2];
            if ((count!=1 && count!=2 && count!=8) ||
                (nh!=0 && nh!=1 && nh!=2 && nh!=3 && nh!=5 && nh!=6 && nh!=8 &&
                 nh!=9 && nh!=11 && nh!=15 && nh!=27 && nh!=28 && nh!=31) ||
                (a[3]!=0 && a[3]!=1) || (a[4]!=0 && a[4]!=1) || (nh==11 && a[4]!=1) ||
                a[5] || a[6] || a[7])
                throw std::runtime_error("Unsupported initial solid stress layout");
            SolidHistory h{a[0],!eroded,static_cast<unsigned char>(nh),{},where};
            if (eroded && eroded!=h.eid) throw std::runtime_error("Erosion marker EID mismatch");
            eroded=0;
            // Five entries may be either the independent J2 backstress
            // components or M13 history. Resolve them after the MID lookup.
            const int base=nh==11 || (nh==8 && a[4]) ? 8 : nh>=28 ? 28 :
                           nh==5 || nh==8 ? 5 : nh<=1 ? nh : 0;
            const int width=nh-base;
            T* extra=nullptr;
            if (width) {
                auto& raw=solid_ext[h.eid];
                raw.resize(count*width);
                extra=raw.data();
            }
            if (count==1) h.state=read_solid_ip(base,a[3],h.alive,extra,width);
            else {
                auto& points=solid_points[h.eid];
                if (!points.empty()) throw std::runtime_error("Duplicate solid stress EID");
                points.resize(count);
                for (int p=0; p<count; ++p) {
                    const int j=dynain_detail::ip_index(p,count);
                    auto& ip=points[j];
                    ip=read_solid_ip(base,a[3],h.alive,extra ? extra+j*width : nullptr,width);
                    solid_detail::accumulate(h.state,ip,T(1)/T(count));
                }
                h.state.kc.V0=points.front().kc.V0;
            }
            const auto it=solid_ids.find(h.eid);
            if (it!=solid_ids.end()) import_solid(it->second,h);
            else early_stress.push_back(h);
            next(true);
        }
        if (eroded) throw std::runtime_error("Orphaned erosion marker");
    }

    void read_beam_stress() {
        while (data()) {
            int a[8]{};
            stress_header(a,7);
            const bool axial=(a[1]==0 || a[1]==1) && (a[2]==0 || a[2]==1) && a[3]==1 &&
                             (a[5]==0 || a[5]==2 || a[5]==7) && (a[6]==0 || a[6]==12);
            const bool fibers=a[1]==2 && a[2]>=1 && a[2]<=32 && a[3]==0 &&
                              (a[5]==0 || a[5]==5 || a[5]==10) && a[6]==12;
            if ((!axial && !fibers) || a[4]!=1 || a[7])
                throw std::runtime_error("Unsupported beam stress layout");
            const auto inserted=beam_stress.try_emplace(a[0]);
            if (!inserted.second) throw std::runtime_error("Duplicate beam stress EID");
            auto& h=inserted.first->second;
            h.source=where;
            h.npts=a[2];
            h.axial=axial;
            next();
            if (axial) {
                std::vector<double> raw(7+a[5]+a[6]);
                stress_payload(raw.data(),int(raw.size()),1);
                h.data.assign(raw.begin(),raw.begin()+7+std::min(a[5],2));
                if (a[5]==7) for (int j=9; j<14; ++j) beam_ext[a[0]].push_back(T(raw[j]));
            } else {
                const int stride=7+a[5];
                std::vector<double> raw(stride*a[2]+12);
                stress_payload(raw.data(),int(raw.size()),1);
                h.data.assign(12*a[2]+12,0.0);
                for (int k=0; k<a[2]; ++k) {
                    std::copy_n(raw.data()+k*stride,std::min(stride,12),h.data.data()+12*k);
                    for (int j=12; j<stride; ++j) beam_ext[a[0]].push_back(T(raw[k*stride+j]));
                }
                std::copy_n(raw.data()+stride*a[2],12,h.data.data()+12*a[2]);
            }
            next();
        }
    }

    void read_shell_stress() {
        while (data()) {
            int a[8]{};
            const int fields_read=stress_header(a,3);
            // Accept the shorthand without NTENSR as well as R12 Card 1.
            const int large=fields_read==5 ? a[4] : a[5];
            const int width=std::max(5,a[3])-5;
            if (a[1]!=1 || a[2]<1 || a[2]>(width==Laminate::slots ? Laminate::capacity : 9) ||
                (a[3]!=0 && a[3]!=5 && a[3]!=10 && a[3]!=14 && a[3]!=5+Laminate::slots) ||
                (fields_read>5 && a[4]) || (large!=0 && large!=1) || a[6] || a[7])
                throw std::runtime_error("Unsupported shell stress layout");
            const auto inserted=shell_stress.try_emplace(a[0]);
            if (!inserted.second) throw std::runtime_error("Duplicate shell stress EID");
            auto& h=inserted.first->second;
            h.source=where;
            h.nip=a[2];
            auto& s=h.state;
            if (aux_kind=="shell") {
                if (aux_count==11 && width==Laminate::slots && aux[10]>=0) h.reference_step=T(aux[10]);
                else if (aux_count!=10) throw std::runtime_error("Invalid shell mode history");
                s.hg={T(aux[0]),T(aux[1]),T(aux[2])};
                s.bend={T(aux[3]),T(aux[4]),T(aux[5])};
                for (int j=0; j<4; ++j) s.drill[j]=T(aux[6+j]);
            }
            double raw_z[Laminate::capacity]{};
            T ext[Laminate::capacity][Laminate::slots]{};
            ShellPoint<T> raw_s[Laminate::capacity]{};
            int order[Laminate::capacity]{};
            for (int k=0; k<h.nip; ++k) {
                next();
                double v[13+Laminate::slots]{};
                stress_payload(v,8+a[3],large);
                for (int j=0; j<width; ++j) ext[k][j]=T(v[13+j]);
                if (std::abs(v[0])>1 || v[7]<0)
                    throw std::runtime_error("Invalid shell layer or plastic strain");
                raw_z[k]=v[0];
                order[k]=k;
                auto& p=raw_s[k];
                for (int j=0; j<6; ++j) {
                    p.stress[j]=T(v[1+j]);
                    if (j!=2) p.back[j]=T(v[j<2 ? 8+j : 7+j]);
                }
                p.back[2]=-p.back[0]-p.back[1];
                p.epsp=T(v[7]);
            }
            std::sort(order,order+h.nip,[&](int lhs,int rhs){ return raw_z[lhs]<raw_z[rhs]; });
            for (int k=0; k<h.nip; ++k) {
                if (k && raw_z[order[k]]<=raw_z[order[k-1]])
                    throw std::runtime_error("Invalid shell layer or plastic strain");
                h.z[k]=raw_z[order[k]];
                if (k<9) s.ip[k]=raw_s[order[k]];
                for (int j=0;j<width;++j) shell_ext[a[0]].push_back(ext[order[k]][j]);
            }
            next();
        }
    }

    void read_curve() {
        const auto h = card(6);
        const auto id = integer(h[0]);
        if (id<=0 || curves.count(id)) {
            where=h.source;
            throw std::runtime_error("Invalid or duplicate curve ID");
        }
        auto& c = curves[id];
        require_data();
        for (; data(); next()) {
            double v[2]{};
            if (fields(line,v,2,20)!=2) throw std::runtime_error("Expected a curve point");
            const double time = scale(h[2])*(v[0]+h[4]), value = scale(h[3])*(v[1]+h[5]);
            if (!std::isfinite(time) || !std::isfinite(value) ||
                (!c.empty() && time<=c.back().time))
                throw std::runtime_error("Invalid or unsorted time curve");
            c.push_back({time,value});
        }
    }

    // Eight I10 fields are usual, but comma-delimited lists need not be
    // wrapped after every eighth ID. Never silently discard the tail.
    template<class Emit>
    void read_ids(Emit add) {
        std::vector<int> row;
        for (; data(); next()) {
            if (line.size()>=INT_MAX) throw std::length_error("ID list too long");
            row.resize(line.size()+1);
            const int n = fields(line,row.data(),int(row.size()),10);
            for (int i=0; i<n; ++i) if (row[i]) add(row[i]);
        }
    }

    void read_set(Table<std::vector<int>>& sets) {
        auto& ids = sets[integer(card(1)[0])]; // ignore SOLVER (e.g. MECH)
        read_ids([&](int id) { ids.push_back(id); });
    }

    void read_delete(std::set<int>& ids,const Table<std::vector<int>>* sets=nullptr) {
        require_data();
        read_ids([&](int id) {
            if (id<0) throw std::runtime_error("Invalid deletion ID");
            if (sets) {
                const auto& elements=lookup(*sets,id,"deletion set");
                ids.insert(elements.begin(),elements.end());
            } else ids.insert(id);
        });
    }

    void read_material(Kind kind) {
        const auto a = card(kind==Kind::KC ? 3 : kind==Kind::Elastic || kind==Kind::Rigid ? 4 : 8,2);
        const bool piece = kind==Kind::Piecewise;
        const bool extra=kind==Kind::KC || kind==Kind::Rigid || kind==Kind::Plastic || piece;
        const auto b = extra && data() ? card() : Card{};
        const auto c = (kind==Kind::KC || piece) && data() ? card() : Card{};
        const auto d = piece && data() ? card() : Card{};
        const auto id=integer(a[0]);
        if (id<=0 || !materials.emplace(id,Mat{kind,a,b,c,d}).second) {
            where=a.source;
            throw std::runtime_error("Invalid or duplicate material ID");
        }
        if ((piece || kind==Kind::Plastic) && b[piece ? 4 : 3]!=0)
            throw std::runtime_error("Only VP=0 is supported");
    }

    // The ten-point tables use 10F8 rather than the usual 8F10. Also
    // accept compact free-field rows and writers that split each row.
    int compaction_rows(std::initializer_list<double*> columns, GeotechConfig* soil=nullptr) {
        struct Row { double v[11]{}; int n{}; };
        std::vector<Row> rows;
        for (; data(); next()) {
            if (rows.size()>=2*columns.size()+(soil ? 1u : 0u))
                throw std::runtime_error("Unexpected compaction table row");
            auto& row=rows.emplace_back();
            const auto s=rtrim(line);
            row.n=fields(s,row.v,11,s.size()%8==0 && s.size()<=80 ? 8 : 10);
            if (row.n>10) throw std::runtime_error("Compaction row exceeds ten entries");
        }
        std::size_t first=0;
        if (soil && rows.size()%2) {
            const auto& flags=rows.front();
            soil->vcr=flags.v[0]; soil->ref=flags.v[1]; soil->lcur=integer(flags.v[2]);
            first=1;
            if (soil->lcur && rows.size()==1) return 0;
        }
        const auto n=rows.size()-first;
        if (n!=columns.size() && n!=2*columns.size())
            throw std::runtime_error("Incomplete compaction table");
        int count=0;
        for (auto col : columns) {
            const auto& a=rows[first++];
            std::copy_n(a.v,a.n,col);
            int size=a.n;
            if (n==2*columns.size()) {
                const auto& b=rows[first++];
                size+=b.n;
                if (size>10) throw std::runtime_error("Compaction table exceeds ten points");
                std::copy_n(b.v,b.n,col+a.n);
            }
            if (count && count!=size) throw std::runtime_error("Inconsistent compaction table lengths");
            count=size;
        }
        // Preserve the uncompressed end point of a reverse-ordered table.
        // Omitted entries after that point are often explicit zeros.
        const auto* strain=*columns.begin();
        while (count>2 && (!strain[0] || !strain[count-2] || std::abs(strain[0])<std::abs(strain[count-2])) &&
               std::all_of(columns.begin(),columns.end(),[&](const double* a) { return a[count-1]==0.; }))
            --count;
        return count;
    }

    void read_eos(EosModel type) {
        const auto a=card(8,2);
        const int id=integer(a[0]);
        EosConfig e{};
        e.model=type;
        if (type==EosModel::LinearPolynomial) {
            std::copy_n(a.values.begin()+1,7,e.c);
            const auto b=data() ? card(2) : Card{};
            e.e0=b[0]; e.v0=scale(b[1]);
        } else if (type==EosModel::Gruneisen) {
            e.sound=a[1]; e.s1=a[2]; e.s2=a[3]; e.s3=a[4];
            e.gamma=a[5]; e.a=a[6]; e.e0=a[7];
            e.v0=data() ? scale(card(1)[0]) : 1.;
        } else {
            e.gamma=a[1]; e.e0=a[2]; e.v0=scale(a[3]);
            e.count=compaction_rows({e.ev,e.p,e.t,e.k});
            if (e.count>1 && e.ev[0]<e.ev[e.count-1])
                for (double* v : {e.ev,e.p,e.t,e.k}) std::reverse(v,v+e.count);
        }
        const auto after=where;
        where=a.source;
        if (data()) throw std::runtime_error("Unexpected EOS data");
        e.validate();
        if (id<=0 || !equations.emplace(id,e).second)
            throw std::runtime_error("Invalid or duplicate EOSID");
        where=after;
    }

    // A blank column and an explicit zero have different meanings for
    // the optional friction-law fields (zero friction is a valid input).
    static bool blank_column(Text row,std::size_t index) {
        if (row.find(',')==Text::npos)
            return row.size()>10*index && trim(row.substr(10*index,10)).empty();
        for (std::size_t i=0; i<index; ++i) {
            const auto pos=row.find(',');
            if (pos==Text::npos) return true;
            row.remove_prefix(pos+1);
        }
        return trim(row.substr(0,row.find(','))).empty();
    }

    void read_strength(Kind kind) {
        const bool reserved=blank_column(line,4);
        const auto a=card(8,3);
        const int mid=integer(a[0]);
        if (mid<=0 || !materials.emplace(mid,Mat{kind,a,{},{}}).second)
            throw std::runtime_error("Invalid or duplicate material ID");
        if (!(a[1]>0)) throw std::runtime_error("Material requires positive density");
        if (kind==Kind::JohnsonCook) {
            const auto b=card(), c=data() ? card() : Card{}, d=data() ? card() : Card{};
            const auto after=where;
            where=a.source;
            if (a[2]<0 || a[3]<0 || !(a[2]>0 || a[3]>0) ||
                (a[3]>0 && !(a[4]>-1 && a[4]<.5)))
                throw std::runtime_error("MAT_015 requires G with EOS or E and PR");
            if (a[6]!=0 || a[7]!=0 || d[1]!=0)
                throw std::runtime_error("MAT_015 supports the standard logarithmic rate law only");
            auto& j=johnson[mid];
            j.a=b[0]; j.b=b[1]; j.n=b[2]; j.c=b[3]; j.m=b[4];
            if (b[5] || j.m) j.tm=b[5];
            if (b[6]) j.tr=b[6];
            j.epso=scale(b[7]);
            j.cp=c[0]; j.pc=c[1]; j.spall=c[2];
            j.d1=c[4]; j.d2=c[5]; j.d3=c[6]; j.d4=c[7]; j.d5=d[0];
            if (d[3]) j.efmin=d[3];
            j.validate();
            where=after;
        } else {
            if (!(a[2]>0)) throw std::runtime_error("Soil model requires positive elastic modulus");
            auto& g=soils[mid];
            if (kind==Kind::SoilFoam) {
                g.kun=a[3]; g.a0=a[4]; g.a1=a[5]; g.a2=a[6]; g.pc=a[7];
                g.count=compaction_rows({g.eps,g.p},&g);
            } else if (kind==Kind::GeologicCap) {
                if (!(a[3]>0)) throw std::runtime_error("MAT_025 requires positive shear modulus");
                g.alpha=a[4]; g.theta=a[5]; g.gamma=a[6]; g.beta=a[7];
                const auto b=card(8,4);
                g.r=b[0]; g.d=b[1]; g.w=b[2]; g.x0=b[3]; g.c=b[4]; g.nplot=integer(b[5]);
                if (data()) g.toff=card(1)[0];
            } else {
                if (!(a[3]>-1 && a[3]<.5) || a.count<6)
                    throw std::runtime_error("Expected G, PR, PHI, CVAL and PSI");
                // Free-field decks can omit the unused fifth column.
                const int start=a.count<8 && !reserved ? 4 : 5;
                g.phi=a[start]; g.cval=a[start+1]; g.psi=a[start+2];
                if (data()) {
                    const bool default_cutoff=blank_column(line,0);
                    const auto b=card();
                    // R12 MAT_173 Card 2 starts with NVOID and NPLANES.
                    // Its all-default row leaves the natural tensile apex.
                    if (kind==Kind::MohrCoulomb && b.count==8 && !nonzero(b)) {
                        if (data()) {
                            const auto c=card();
                            for (int i=0;i<c.count;++i)
                                if (c[i]!=(i==7 ? 1. : 0.))
                                    throw std::runtime_error("Only default MAT_173 Card 3 is supported");
                        }
                    } else {
                        // Retain the compact OpenExplicit TVAL,ET convention,
                        // including the distinction between blank and zero.
                        if (!default_cutoff) g.tval=b[0];
                        g.et=b[1];
                    }
                }
            }
        }
        if (data()) throw std::runtime_error("Unexpected material data");
    }

    static bool nonzero(const Card& c,int start=0) {
        for (int i=start;i<c.count;++i) if (c[i]!=0) return true;
        return false;
    }

    void read_finite(Kind kind) {
        const bool default_hu=kind==Kind::LowDensity && blank_column(line,5);
        const auto a=card(8,3);
        const int mid=integer(a[0]);
        const auto added=materials.emplace(mid,Mat{kind,a,{},{}});
        if (!added.second || mid<=0 || !(a[1]>0))
            throw std::runtime_error("Invalid material ID, duplicate ID or nonpositive density");
        auto& mat=added.first->second;
        if (kind==Kind::LowDensity && (a.count<6 || default_hu)) mat.a.values[5]=1.;
        if (kind==Kind::MooneyRivlin || kind==Kind::Ogden) {
            auto& r=rubbers[mid];
            if (!(a[2]>-1 && a[2]<.5))
                throw std::runtime_error("Rubber requires -1 < PR < 0.5");
            if (kind==Kind::MooneyRivlin) {
                r.a=a[3]; r.b=a[4];
                if (nonzero(a,5) || (data() && nonzero(card())))
                    throw std::runtime_error("MAT_027 requires direct A and B");
            } else {
                // The direct-parameter cards contain a row of moduli then
                // a row of exponents. N=0 infers the number of active terms.
                const auto coefficients=[&](double* row) {
                    require_data();
                    double v[9]{};
                    if (fields(rtrim(line),v,9,10)>8)
                        throw std::runtime_error("MAT_077_O requires 1..8 direct coefficient pairs");
                    std::copy_n(v,8,row);
                    next();
                };
                coefficients(r.mu);
                coefficients(r.alpha);
                r.n=integer(a[3]);
                int active=0;
                for (int i=0;i<8;++i) if (r.mu[i] || r.alpha[i]) active=i+1;
                if (!r.n) r.n=active;
                if (r.n<1 || r.n>8 || r.n!=active || nonzero(a,4))
                    throw std::runtime_error("MAT_077_O requires 1..8 direct coefficient pairs");
            }
            r.bulk=(r.n ? 2. : 1.)*r.shear()*(1+a[2])/(3*(1-2*a[2]));
            r.validate();
        } else if (data()) mat.b=card();
        if (data()) throw std::runtime_error("Unexpected finite material card");
    }

    // Optional cards may disappear when an exporter strips blank lines.
    // Locate the strength row by its five required nonzero strengths.
    void read_ply(bool tsai_wu) {
        const auto a=card(8,4), b=card(8,3);
        const int mid=integer(a[0]);
        const auto added=materials.emplace(mid,Mat{Kind::Composite,a,b,{}});
        if (mid<=0 || !added.second) throw std::runtime_error("Invalid or duplicate ply MID");
        if (b[4] || b[5]) throw std::runtime_error("Composite requires AOPT=0, 2WAY=0");
        Card rows[4]{};
        int n=0;
        for (;;) {
            const auto row=card();
            rows[n]=row;
            if (row[0] && row[1]>0 && row[2]>0 && row[3]>0 && row[4]>0) break;
            if (++n==4) throw std::runtime_error("Missing composite strength card");
        }
        const auto& s=rows[n];
        const Card d=n>=1 ? rows[n-1] : Card{};
        const Card v=n>=2 ? rows[n-2] : Card{};
        if (n==3) added.first->second.c=rows[0]; // MANGLE for a plain *PART
        if (s[5] && s[5]!=54 && s[5]!=55) throw std::runtime_error("Expected CRIT=54 or 55");
        auto& p=plies[mid];
        p.tsai_wu=s[5] ? s[5]==55 : tsai_wu;
        p.rho=a[1]; p.ea=a[2]; p.eb=a[3]; p.prba=a[5];
        p.gab=b[0]; p.gbc=b[1]; p.gca=b[2];
        p.dfailm=v[6]; p.dfails=v[7];
        p.tfail=d[0]; p.dfailt=d[5]; p.dfailc=std::abs(d[6]);
        p.xc=std::abs(s[0]); p.xt=s[1]; p.yc=s[2]; p.yt=s[3]; p.sc=s[4]; p.beta=s[6];
        p.validate();
        while (data()) if (nonzero(card()))
            throw std::runtime_error("Unsupported optional composite damage card");
    }

    void read_stack() {
        auto a=card();
        const int pid=integer(a[0]), form=a[1] ? integer(a[1]) : 2;
        if (pid<=0 || parts.count(pid)) throw std::runtime_error("Invalid or duplicate composite PID");
        if ((form!=2 && form!=4) || a[2]<0 || a[3] || a[4] || nonzero(a,6))
            throw std::runtime_error("Expected a centered composite shell with ELFORM=2 or 4");
        auto& stack=stacks[pid];
        double h=0;
        while (data()) {
            const auto row=card(8,2);
            if (row[3] || row[7]) throw std::runtime_error("Thermal composite plies are unsupported");
            for (int i : {0,4}) {
                if (i && !nonzero(row,i)) break;
                if (!(row[i]>0 && row[i+1]>0) || stack.size()>=Laminate::capacity)
                    throw std::runtime_error("Expected 1..16 positive MID, THICK, B composite layers");
                stack.push_back({integer(row[i]),row[i+1],row[i+2]});
                h+=row[i+1];
            }
        }
        if (stack.empty()) throw std::runtime_error("Missing composite layers");
        // Real SECIDs are strictly positive. Keep the generated section in
        // the same lookup used for shell geometry and contact thickness.
        parts.emplace(pid,Part{-pid,stack.front().mid,0,integer(a[5]),a.source});
        a.values[1]=form;
        Card thickness_card{};
        thickness_card.values[0]=h;
        shell_sections.emplace(-pid,Section{a,thickness_card});
    }

    void read_cap(bool automatic) {
        const auto a=card(8,2);
        const int mid=integer(a[0]);
        if (mid<=0 || !materials.emplace(mid,Mat{Kind::Cap,a,{},{}}).second)
            throw std::runtime_error("Invalid or duplicate CSCM MID");
        std::vector<Card> rows;
        while (data()) rows.push_back(card());
        if (rows.empty()) throw std::runtime_error("Missing CSCM properties");
        auto& p=caps[mid];
        p.incre=a[3]; p.irate=integer(a[4]); p.erode=a[5];
        p.recov=a[6]; p.itract=integer(a[7]);
        // The PRED line may be blank and omitted by a keyword writer.
        if (automatic || rows.size()<=2) {
            if (rows.size()>2) throw std::runtime_error("Unexpected CSCM_CONCRETE data");
            if (rows.size()==2) p.pred=rows.front()[0];
            const auto& f=rows.back();
            p.generate(f[0],f[1],integer(f[2]));
        } else {
            // Standard explicit deck: PRED, TXC, Rubin, cap, damage, rate.
            // Also accept a reserved all-zero card and split Rubin factors.
            if (rows.size()<4 || rows.size()>8) throw std::runtime_error("Incomplete CSCM cards");
            std::size_t i=rows[0][1]!=0 ? 0 : 1;
            if (i) p.pred=rows[0][0];
            if (rows[i][0]==0 && rows[i][1]==0) ++i;
            const auto& f=rows.at(i++);
            p.G=f[0]; p.K=f[1]; p.alpha=f[2]; p.theta=f[3]; p.lambda=f[4];
            p.beta=f[5]; p.NH=scale(f[6]); p.CH=f[7];
            const auto& l=rows.at(i++);
            p.alpha1=l[0]; p.theta1=l[1]; p.lambda1=l[2]; p.beta1=l[3];
            const bool split=l[4]==0 && rows.size()>=i+3;
            const auto& r=split ? rows.at(i++) : l;
            const int j=split ? 0 : 4;
            p.alpha2=r[j]; p.theta2=r[j+1]; p.lambda2=r[j+2]; p.beta2=r[j+3];
            const auto& k=rows.at(i++);
            p.R=k[0]; p.X0=k[1]; p.W=k[2]; p.D1=k[3]; p.D2=k[4];
            const auto& d=rows.at(i++);
            p.B=d[0]; p.Gfc=d[1]; p.D=d[2]; p.Gft=d[3]; p.Gfs=d[4];
            p.pwrc=d[5]; p.pwrt=d[6]; p.pmod=d[7];
            if (i<rows.size()) {
                const auto& v=rows[i++];
                p.eta0c=v[0]; p.nc=v[1]; p.eta0t=v[2]; p.nt=v[3];
                const bool separate=i<rows.size() && v[4]==0 && v[5]==0;
                const auto& over=separate ? rows[i++] : v;
                const int k0=separate ? 0 : 4;
                p.overc=over[k0]; p.overt=over[k0+1]; p.sratio=over[k0+2]; p.repow=over[k0+3];
            }
            if (i!=rows.size()) throw std::runtime_error("Unexpected CSCM data");
        }
        p.validate();
    }

    void read_erosion() {
        const auto a=card(), b=data() ? card() : Card{};
        auto value=[&](double x) { return x==a[1] ? 0. : x; };
        auto& e=erosion[integer(a[0])];
        e.mxpres=value(a[2]); e.mneps=value(a[3]);
        e.effeps=value(a[4]); e.voleps=value(a[5]);
        // Legacy compact K&C decks placed VOLEPS directly before MXEPS.
        if (a.count==5 && a[4]>1 && b[3]>0) compact_erosion.insert(integer(a[0]));
        e.numfip=scale(value(a[6])); e.ncs=scale(value(a[7]));
        e.mnpres=value(b[0]); e.sigp1=value(b[1]); e.sigvm=value(b[2]);
        e.mxeps=value(b[3]); e.epssh=value(b[4]); e.failtm=value(b[7]);
        if (value(b[5]) || value(b[6]) || e.ncs<1 || integer(e.ncs)>10)
            throw std::runtime_error("Unsupported SIGTH, IMPULSE or NCS in MAT_ADD_EROSION");
    }

    void read_blast(const std::string& key, DeckLocation header) {
        std::string reason;
        while (data()) {
            const auto a=card(8,2), b=data() ? card() : Card{};
            const int id=integer(a[0]);
            // Accept DEATH in field 7 of the M6 deck layout or in field 6
            // when followed by the R12 positive-phase flag (0 or 1).
            const double death=b[6]!=0 && (b[6]!=1 || b[5]==0) ? b[6] : b[5];
            Blast charge{a[1],{a[2],a[3],a[4]},a[5],a[6] ? integer(a[6]) : 2,
                         a.count<8 ? 2 : integer(a[7]),b[0],b[1],b[2],b[3],death};
            if (charge.mode!=1 && charge.mode!=2) {
                reason="BLAST="+std::to_string(charge.mode);
                break;
            }
            blast_origins.push_back(integer(b[4]));
            charge.validate();
            if (id<=0 || !blast_ids.emplace(id,int(model.applied.blasts.size())).second)
                throw std::runtime_error("Invalid or duplicate BID");
            model.applied.blasts.push_back(charge);
        }
        const auto saved=where;
        where=header;
        classify(key,reason.empty() ? KeywordSupport::Supported : KeywordSupport::UnsupportedBlocker,reason);
        where=saved;
    }

    void make_velocities() {
        if (velocities.empty()) return;
        using V=Vec<double>;
        model.solid_v.resize(model.solid.node_count());
        model.beam_v.resize(model.beam_x.size());
        model.beam_omega.resize(model.beam_x.size());
        auto assign=[&](int i,V v,V w,bool generated=false) {
            const auto& n=nodes[i];
            if (n.solid>=0) model.solid_v[n.solid]={T(v.x),T(v.y),T(v.z)};
            if (n.beam>=0) {
                model.beam_v[n.beam]={T(v.x),T(v.y),T(v.z)};
                model.beam_omega[n.beam]={T(w.x),T(w.y),T(w.z)};
            }
            if (n.rigid>=0) {
                auto& p=model.rigid_bodies[n.rigid].points[n.point];
                p.velocity=v; p.spin=w;
                p.explicit_spin=generated ? V{} : w;
            }
        };
        auto node=[&](int id) { return lookup(node_ids,id,"initial velocity node"); };
        auto triplet=[](const Card& a,int i) { return V{a[i],a[i+1],a[i+2]}; };
        for (const auto& rec : velocities) {
            const auto& a=rec.a;
            const auto& b=rec.b;
            where=a.source;
            const int id=integer(a[0]);
            if (rec.kind==Velocity::Point) {
                // Generated stage velocities already contain omega cross r.
                // Keep spin for rotary inertia without adding it twice.
                assign(node(id),triplet(a,1),triplet(a,4),velocity_files.count(a.source.file)!=0);
                continue;
            }
            if (rec.kind==Velocity::Set) {
                const auto* box=a[2] ? &lookup(boxes,integer(a[2]),"velocity box") : nullptr;
                auto apply=[&](int i) {
                    const auto& x=nodes[i].x;
                    if (box && (x.x<(*box)[1] || x.x>(*box)[2] || x.y<(*box)[3] ||
                        x.y>(*box)[4] || x.z<(*box)[5] || x.z>(*box)[6])) return;
                    assign(i,triplet(b,0),triplet(b,3));
                };
                if (!id) {
                    for (int i=0; i<int(nodes.size()); ++i) apply(i);
                } else {
                    for (int nid : lookup(node_sets,id,"velocity set")) apply(node(nid));
                }
                if (a[1]) {
                    for (int nid : lookup(node_sets,integer(a[1]),"velocity exempt set"))
                        assign(node(nid),triplet(rec.exempt,0),triplet(rec.exempt,3));
                }
                continue;
            }
            V center=triplet(b,0), w=triplet(b,3);
            if (b[3]==-999) {
                center=nodes[node(integer(b[4]))].x;
                w=nodes[node(integer(b[5]))].x-center;
            }
            const double norm=std::sqrt(dot(w,w));
            if (a[2] && !(norm>0)) throw std::runtime_error("Zero initial rotation axis");
            w=w*(norm>0 ? a[2]/norm : 0.);
            auto set=[&](int i) { assign(i,triplet(a,3)+cross(w,nodes[i].x-center),w,true); };
            const int type=integer(a[1]);
            if (type==0 || id==0) {
                for (int i=0; i<int(nodes.size()); ++i) set(i);
            } else if (type==3) {
                for (int nid : lookup(node_sets,id,"initial velocity set")) set(node(nid));
            } else {
                std::set<int> pids;
                if (type==2) pids.insert(id);
                else if (type==1) {
                    const auto& ps=lookup(part_sets,id,"initial velocity part set");
                    pids.insert(ps.begin(),ps.end());
                } else throw std::runtime_error("Invalid initial velocity STYP");
                for (int pid : pids) {
                    lookup(parts,pid,"velocity part");
                    if (a[6] && body_index.count(root_pid(pid)))
                        for (int i : members[body(pid)]) set(i);
                }
                auto solid=[&](const Solid& e) {
                    if (pids.count(e.pid))
                        for (int j=0; j<solid_corners(e.form); ++j) set(e.n[j]);
                };
                auto beam=[&](const Beam& e) {
                    if (pids.count(e.pid)) { set(e.a); set(e.b); }
                };
                for (const auto& e : solids) solid(e);
                for (const auto& e : rigid_solids) solid(e);
                for (const auto& e : beams) beam(e);
                for (const auto& e : rigid_beams) beam(e);
                auto shell=[&](const Shell& e) {
                    if (pids.count(e.pid)) for (int j=0; j<e.count; ++j) set(e.n[j]);
                };
                for (const auto& e : shells) shell(e);
                for (const auto& e : rigid_shells) shell(e);
                for (const auto& e : discretes) if (pids.count(e.pid)) { set(e.a); set(e.b); }
                for (const auto& e : masses) if (pids.count(e.pid)) {
                    if (e.set) {
                        for (int nid : lookup(node_sets,e.id,"mass node set")) set(node(nid));
                    } else set(node(e.id));
                }
            }
        }
    }

    void make_loads() {
        auto& out=model.applied;
        Table<std::vector<int>> shell_at;
        if (!face_cards.empty()) {
            for (int e=0; e<int(model.shells.size()); ++e) {
                const auto& sh=model.shells[e];
                for (int j=0; j<sh.count; ++j) shell_at[sh.node[j]].push_back(e);
            }
        }
        for (std::size_t i=0; i<blast_origins.size(); ++i)
            if (blast_origins[i]) out.blasts[i].origin=nodes[lookup(node_ids,blast_origins[i],"burst node")].x;
        Table<int> indices;
        auto history=[&](double value) {
            const int id=integer(value);
            const auto it=indices.emplace(id,int(out.curves.size()));
            if (it.second) out.curves.push_back(curve(value));
            return it.first->second;
        };
        for (const auto& load : face_cards) {
            const auto& a=load.data;
            where=a.source;
            SurfaceLoad f;
            f.kind=load.kind;
            const bool wave=f.kind==SurfaceLoad::Kind::BlastWave;
            if (wave) {
                f.history=lookup(blast_ids,integer(a[0]),"blast");
                if (a[load.set?2:5]) throw std::runtime_error("ALE blast loading is unsupported");
                f.scale=scale(a[load.set?3:6]);
            } else if (f.kind==SurfaceLoad::Kind::Pressure) {
                const int k=load.set ? 1 : 0;
                f.history=history(a[k]); f.scale=scale(a[k+1]); f.start=a[k+2];
            } else {
                f.normal=a[1]==0; f.shear=a[2]==0;
            }
            auto segment=[&](const Card& row,int k) {
                where=row.source;
                const Node* corner[4];
                bool solid=true;
                for (int j=0; j<4; ++j) {
                    const int id=integer(row[k+j]);
                    corner[j]=(j==3 && !id) ? corner[2] : &nodes[lookup(node_ids,id,"segment node")];
                    if (corner[j]->solid<0) solid=false;
                }
                // Prefer the actual pressure skin on a shared solid face.
                // A triangle can cover half a quad. NRB remains solid-only.
                bool shell=false;
                const auto it=shell_at.find(corner[0]->beam);
                if (it!=shell_at.end() && f.kind!=SurfaceLoad::Kind::Impedance) {
                    for (int i : it->second) {
                        const auto& sh=model.shells[i];
                        const auto* end=sh.node+sh.count;
                        shell=true;
                        for (const auto* n : corner)
                            if (std::find(sh.node,end,n->beam)==end) shell=false;
                        if (shell) break;
                    }
                }
                f.body=(solid || shell) ? -1 : corner[0]->rigid;
                for (int j=0; j<4; ++j) {
                    if (!solid && !shell && (f.body<0 || f.body!=corner[j]->rigid))
                        throw std::runtime_error("Segment requires a shell, solid nodes or one rigid body");
                    f.node[j]=shell ? model.solid.node_count()+corner[j]->beam :
                              solid ? corner[j]->solid : corner[j]->point;
                }
                out.faces.push_back(f);
            };
            if (load.set) {
                const int id=integer(a[wave ? 1 : 0]);
                for (const auto& row : lookup(segment_sets,id,"segment set")) segment(row,0);
            } else segment(a,wave ? 1 : 3);
        }
        if (node_loads.empty()) return;
        std::vector<int> rb(nodes.size(),-1);
        for (int i=0; i<int(members.size()); ++i)
            for (int n : members[i]) rb[n]=i;
        for (const auto& rec : node_loads) {
            const auto& a=rec.second;
            where=a.source;
            const int axis=rigid_axis(a[1]), id=integer(a[0]);
            if (a[4]) throw std::runtime_error("LOAD_NODE requires global axes");
            auto apply=[&](int nid) {
                const int index=lookup(node_ids,nid,"load node");
                const auto& n=nodes[index];
                if (rb[index]>=0) {
                    auto& spec=model.rigid_bodies[rb[index]];
                    spec.loads.push_back({axis,curve(a[2],scale(a[3])),n.x,true});
                } else {
                    const int i=n.beam>=0 ? model.solid.node_count()+n.beam :
                                axis<3 ? n.solid : -1;
                    if (i<0) throw std::runtime_error("LOAD_NODE requires an active degree of freedom");
                    out.nodes.push_back({i,axis,history(a[2]),scale(a[3])});
                }
            };
            if (rec.first) {
                for (int nid : lookup(node_sets,id,"node set")) apply(nid);
            } else apply(id);
        }
    }

    void read_contact(const std::string& key, int id) {
        auto& c=model.contacts.emplace_back();
        c.id=id;
        c.automatic=key.find("_AUTOMATIC_")!=std::string::npos;
        c.eroding=key.find("_ERODING_")!=std::string::npos;
        if (key=="*CONTACT_TIED_SHELL_EDGE_TO_SURFACE") c.kind=ContactKind::TiedEdge;
        else if (key=="*CONTACT_TIED_NODES_TO_SURFACE") c.kind=ContactKind::TiedNodes;
        else if (key=="*CONTACT_TIED_SURFACE_TO_SURFACE") c.kind=ContactKind::TiedSurface;
        else if (key.find("_NODES_TO_SURFACE")!=std::string::npos) c.kind=ContactKind::Nodes;
        else if (key.find("_SINGLE_SURFACE")!=std::string::npos) c.kind=ContactKind::Single;
        const bool single=c.kind==ContactKind::Single;
        const bool nodal=c.kind==ContactKind::Nodes || c.kind==ContactKind::TiedNodes;
        line.resize(rtrim(line).size()); // legacy two-field PID pair with fixed-width padding
        const auto a=card(8,single ? 1 : 2);
        contact_sources.push_back(a.source);
        c.ssid=integer(a[0]); c.msid=integer(a[1]);
        c.sstyp=a.count>=3 ? integer(a[2]) : nodal ? 4 : 3;
        c.mstyp=a.count>=4 ? integer(a[3]) : 3;
        if (single && c.ssid==0) c.sstyp=5;
        c.sboxid=integer(a[4]); c.mboxid=integer(a[5]);
        c.spr=integer(a[6]); c.mpr=integer(a[7]);
        if (c.sstyp<0 || c.sstyp>5 || (c.sstyp==4 && !nodal && c.kind!=ContactKind::TiedEdge) ||
            (!single && (c.mstyp<0 || c.mstyp>5 || c.mstyp==4))) {
            where=a.source;
            throw std::runtime_error("Unsupported contact SSTYP or MSTYP");
        }
        if (data()) {
            const auto b=card();
            c.fs=b[0]; c.fd=b[1]; c.dc=b[2]; c.vc=b[3]; c.vdc=b[4];
            c.penchk=b[5]; c.bt=b[6]; if (b[7]>0) c.dt=b[7];
        }
        if (data()) {
            const auto d=card();
            c.sfs=scale(d[0]); c.sfm=scale(d[1]); c.sst=d[2]; c.mst=d[3];
            c.sfst=scale(d[4]); c.sfmt=scale(d[5]); c.fsf=scale(d[6]); c.vsf=scale(d[7]);
        }
        if (!data()) return;
        auto soft=card();
        if (c.eroding && soft[1]==std::trunc(soft[1]) && soft[2]==std::trunc(soft[2]) &&
            !soft[3] && !soft[4] && !soft[5] && !soft[6] && !soft[7]) {
            c.isym=integer(soft[0]); c.erosop=integer(soft[1]); c.iadj=integer(soft[2]);
            if (!data()) return;
            soft=card();
        } else if (!c.eroding && !soft[0] && !soft[1] && data()) {
            // Legacy plate decks may insert an empty filler before Card A.
            const auto fifth=card(2);
            if (fifth[0]==1 || fifth[0]==2) soft=fifth;
        }
        c.soft=integer(soft[0]);
        if (soft[1]>0) c.sofscl=soft[1];
    }

    void classify(const std::string& key, KeywordSupport support, const std::string& reason={}) {
        if (report) {
            report->keywords.push_back({key,source.files.at(where.file),where.line,support,reason});
            if (support==KeywordSupport::UnsupportedBlocker)
                report->unsupported_blockers.push_back(report->keywords.back());
            else if (support==KeywordSupport::Supported) ++report->supported[key];
            else ++report->compat_ignored[key];
        } else if (support==KeywordSupport::UnsupportedBlocker) {
            throw std::runtime_error("Unsupported physics keyword "+key+
                                     (reason.empty() ? "" : " "+reason)+
                                     " (run --check-deck for compatibility report)");
        }
    }

    void read_section(const std::string& key, DeckLocation header) {
        require_data();
        const bool beam = key=="*SECTION_BEAM";
        const bool shell = key=="*SECTION_SHELL";
        auto a=card(beam || shell ? 8 : 2);
        const int id=integer(a[0]), form=a[1]==0 ? (shell ? 2 : 1) : integer(a[1]);
        a.values[1]=form;
        const auto next_line=where;
        where=header;
        if (id<=0) throw std::runtime_error("Invalid section ID");
        const bool supported=shell ? (form==2 || form==4) :
            beam ? (form==1 || form==2 || form==3 || form==6) :
                   (form==1 || form==2 || form==10 || form==13 || form==15);
        if (!supported) {
            classify(key,KeywordSupport::UnsupportedBlocker,"ELFORM="+std::to_string(form));
            where=next_line;
            return;
        }
        classify(key,KeywordSupport::Supported);
        where=next_line;
        if (beam || shell) {
            const auto b=data() ? card() : Card{};
            if (beam && !b.count && !(form==1 && a[3]<0))
                throw std::runtime_error("Missing beam section dimensions");
            if (!(beam ? beam_sections : shell_sections).emplace(id,Section{a,b}).second)
                throw std::runtime_error("Duplicate section ID");
        } else solid_sections[id] = form;
    }

    void read_integration() {
        BeamRule r{};
        r.header=card(5);
        const int id=integer(r.header[0]), nip=integer(r.header[1]), type=integer(r.header[3]);
        if (id<=0 || nip<0 || nip>32 || (type!=0 && type!=1 && type!=5))
            throw std::runtime_error("Expected up to 32 beam fibers or ICST=1 or 5");
        if (type) r.dims=card(8,4);
        else {
            if (!nip) throw std::runtime_error("Missing beam fibers");
            for (int j=0; j<nip; ++j) r.fibers.push_back(card(4,3));
        }
        if (!rules.emplace(id,std::move(r)).second) throw std::runtime_error("Duplicate beam IRID");
    }

    void database_card(const std::string& key) {
        auto& d=model.database;
        const char* const names[]={"*DATABASE_GLSTAT","*DATABASE_MATSUM","*DATABASE_SPCFORC",
            "*DATABASE_RCFORC","*DATABASE_RBDOUT","*DATABASE_NODOUT","*DATABASE_SECFORC","*DATABASE_ELOUT"};
        if (key.find("*DATABASE_HISTORY_")==0) {
            std::vector<int>* const out[]={&d.nodes,&d.solids,&d.beams,&d.shells};
            const char* const kinds[]={"NODE","SOLID","BEAM","SHELL"};
            for (int i=0; i<4; ++i) {
                const auto name=std::string("*DATABASE_HISTORY_")+kinds[i];
                const bool set=key==name+"_SET";
                if (!set && key!=name) continue;
                auto& ids=set ? history_sets[i] : *out[i];
                read_ids([&](int id){ ids.push_back(id); });
                return;
            }
            return;
        }
        const double dt=card(1)[0];
        if (dt<0) throw std::runtime_error("Output interval must be nonnegative");
        if (key=="*DATABASE_BINARY_D3PLOT") model.plot_dt=dt;
        for (int i=0; i<8; ++i) if (key==names[i]) d.dt[i]=dt;
    }

    void resolve_history() {
        auto& d=model.database;
        std::vector<int>* const out[]={&d.nodes,&d.solids,&d.beams,&d.shells};
        const Table<std::vector<int>>* const sets[]={&node_sets,&solid_sets,&beam_sets,&shell_sets};
        for (int i=0; i<4; ++i) {
            auto& ids=*out[i];
            for (int sid : history_sets[i]) {
                const auto& group=lookup(*sets[i],sid,"history set");
                ids.insert(ids.end(),group.begin(),group.end());
            }
            std::sort(ids.begin(),ids.end());
            ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        }
    }

    void read_physics(const std::string& key) {
        auto& p=model.multiphysics;
        // Missing fields and explicit zero differ for FWORK and the principal
        // permeabilities (zero in one direction means no flow).
        if (key=="*CONTROL_SOLUTION") {
            p.soln=integer(card(1)[0]);
            if (p.soln<0 || p.soln>2) throw std::runtime_error("Expected SOLN=0, 1 or 2");
        } else if (key=="*CONTROL_THERMAL_SOLVER") {
            const bool missing=blank_column(line,6);
            const auto a=card(7);
            p.atype=integer(a[0]); p.ptype=integer(a[1]); p.solver=integer(a[2]);
            if (a[3]) p.cgtol=a[3];
            p.gpt=integer(a[4]); p.eqheat=scale(a[5]);
            if (!missing && a.count>6) p.fwork=a[6];
            if (p.solver<0 || p.solver>2 || p.gpt<0 || p.cgtol<=0 || p.eqheat<=0 ||
                p.fwork<0 || p.fwork>1)
                throw std::runtime_error("Invalid thermal solver, tolerance, EQHEAT or FWORK");
        } else if (key=="*CONTROL_THERMAL_TIMESTEP") {
            thermal_step=card();
            const auto& a=thermal_step;
            p.ts=integer(a[0]); p.tip=scale(a[1]); p.its=a[2]; p.tmin=a[3]; p.tmax=a[4];
            p.dtemp=a[5]; p.tscp=a[6];
            if ((p.ts!=0 && p.ts!=1) || p.tip<.5 || p.tip>1 || p.its<0 || p.tmin<0 ||
                p.tmax<0 || (p.tmax && p.tmin>p.tmax) || p.dtemp<0 || p.tscp<0)
                throw std::runtime_error("Invalid thermal time step or TIP outside [0.5,1]");
        } else if (key=="*MAT_THERMAL_ISOTROPIC") {
            const auto a=card(8,2), b=card(2,2);
            if (a[0]<=0 || a[1]<=0 || b[0]<=0 || b[1]<0 ||
                !thermal.emplace(integer(a[0]),ThermalCards{a,b}).second) {
                where=a.source;
                throw std::runtime_error("Invalid or duplicate thermal material (TMID, TRO, HC, TC)");
            }
        } else if (key=="*MAT_ADD_THERMAL_EXPANSION" || key=="*MAT_ADD_THERMAL_DEGRADATION") {
            const auto a=card(7,2);
            auto& table=key=="*MAT_ADD_THERMAL_EXPANSION" ? expansion : degradation;
            if (!table.emplace(integer(a[0]),a).second)
                throw std::runtime_error("Duplicate thermal property on part");
        } else if (key=="*CONTROL_PORE_FLUID") {
            const auto a=card(6);
            p.pore=true; p.pore_atype=integer(a[0]); p.wtype=integer(a[1]);
            if (a[2]) p.rho_w=a[2];
            if (a[3]) p.k_w=a[3];
            if (a[4]) p.grav=a[4];
            p.sigv0=a[5];
            if ((p.wtype!=0 && p.wtype!=1) || p.rho_w<=0 || p.k_w<=0 || p.grav<=0 || p.sigv0<0)
                throw std::runtime_error("Invalid pore fluid parameters or WTYPE outside 0..1");
        } else if (key=="*MAT_ADD_PERMEABILITY") {
            const bool missing_y=blank_column(line,2), missing_z=blank_column(line,3);
            const bool missing_biot=blank_column(line,5), missing_visc=blank_column(line,6);
            const auto a=card(8,5);
            Permeability law;
            law.perm[0]=a[1];
            law.perm[1]=missing_y ? a[1] : a[2];
            law.perm[2]=missing_z ? a[1] : a[3];
            law.porosity=a[4];
            if (!missing_biot && a.count>5) law.biot=a[5];
            if (!missing_visc && a.count>6) law.visc=a[6];
            law.ks=a[7];
            if (a[0]<=0 || a[1]<0 || a[2]<0 || a[3]<0 || law.porosity<=0 || law.porosity>=1 ||
                law.biot<0 || law.biot>1 || law.visc<=0 || law.ks<0 ||
                !p.permeability.emplace(integer(a[0]),law).second) {
                where=a.source;
                throw std::runtime_error("Invalid or duplicate permeability, porosity or Biot parameters");
            }
        } else {
            const bool set=key.find("_SET")!=std::string::npos;
            Scalar kind;
            if (key=="*INITIAL_TEMPERATURE_NODE" || key=="*INITIAL_TEMPERATURE_SET")
                kind=Scalar::InitialTemp;
            else if (key=="*BOUNDARY_TEMPERATURE_NODE" || key=="*BOUNDARY_TEMPERATURE_SET")
                kind=Scalar::Temperature;
            else if (key=="*LOAD_THERMAL_CONSTANT_NODE") kind=Scalar::Constant;
            else if (key=="*LOAD_THERMAL_VARIABLE_NODE") kind=Scalar::Variable;
            else if (key=="*BOUNDARY_CONVECTION_SET") kind=Scalar::Convection;
            else if (key=="*BOUNDARY_RADIATION_SET") kind=Scalar::Radiation;
            else if (key=="*INITIAL_PORE_PRESSURE_SET") kind=Scalar::InitialPore;
            else if (key=="*BOUNDARY_PORE_PRESSURE_SET") kind=Scalar::Pressure;
            else return;
            while (data()) scalar_cards.push_back({kind,set,card(6,2)});
        }
    }

    // Resolve after all includes, parts, sets and curves are available. Keep
    // external node indices until partition() has compacted the solid mesh.
    void resolve_physics() {
        auto& p=model.multiphysics;
        if (!p.thermal() && !p.pore) return;
        if (p.soln==1 && p.pore)
            throw std::runtime_error("Pore fluid coupling requires structural DOFs (SOLN=0 or 2)");
        if (p.thermal() && thermal_step[7]) {
            where=thermal_step.source;
            p.lcts=curve(thermal_step[7]);
            for (auto point:p.lcts) if (point.value<=0)
                throw std::runtime_error("LCTS requires positive time steps");
        }
        const auto value=[&](double id,double mult) -> TimeCurve {
            if (!id) return {{0,mult}};
            auto c=curve(id,scale(mult));
            for (auto point:c) if (!std::isfinite(point.value))
                throw std::runtime_error("Nonfinite scaled multiphysics curve");
            return c;
        };
        std::vector<unsigned char> domain(nodes.size());
        std::set<int> active;
        for (const auto& e:solids) {
            if (deleted_parts.count(e.pid) || deleted_solids.count(e.eid)) continue;
            where=e.source;
            const auto& part=lookup(parts,e.pid,"part");
            if (materials.count(part.mid) && materials.at(part.mid).kind==Kind::Rigid) continue;
            where=part.source;
            const int tmid=part.tmid ? part.tmid : part.mid;
            const bool hot=p.thermal() && (part.tmid || thermal.count(tmid));
            if (active.insert(e.pid).second && hot) {
                const auto& law=lookup(thermal,tmid,"thermal material");
                auto& out=p.thermal_material[e.pid];
                out.rho=law.data[1]; out.cp=law.properties[0]; out.k=law.properties[1];
                where=law.data.source;
                if (law.data[2] || law.data[3]) out.generation=value(law.data[2],law.data[3]);
                for (int i=0;i<4;++i) out.t[i]=law.data[4+i];
            }
            const unsigned char mask=static_cast<unsigned char>((hot ? 1 : 0) |
                                                               (p.permeability.count(e.pid) ? 2 : 0));
            where=e.source;
            for (int nid:e.n) if (nid) domain[lookup(node_ids,nid,"solid node")]|=mask;
        }
        if (p.thermal()) {
            if (p.thermal_material.empty()) throw std::runtime_error("No thermally active solid part");
            for (const auto& row:expansion) {
                const auto& a=row.second;
                where=a.source;
                auto& mat=thermal_part(row.first);
                mat.alpha[0]=value(a[1],a[2]);
                for (int i=1;i<3;++i) {
                    const int k=2*i+1;
                    mat.alpha[i]=a[k] || a[k+1] ? value(a[k],a[k+1]) : mat.alpha[0];
                }
            }
            for (const auto& row:degradation) {
                const auto& a=row.second;
                where=a.source;
                auto& mat=thermal_part(row.first);
                mat.modulus=curve(a[1]); mat.yield=a[2] ? curve(a[2]) : mat.modulus;
                for (auto point:mat.modulus) if (point.value<=0)
                    throw std::runtime_error("Thermal modulus factors must be positive");
                for (auto point:mat.yield) if (point.value<0)
                    throw std::runtime_error("Negative thermal strength factor");
            }
        }
        if (p.pore) {
            if (p.permeability.empty()) throw std::runtime_error("Missing *MAT_ADD_PERMEABILITY");
            for (const auto& row:p.permeability) {
                if (!active.count(row.first))
                    throw std::runtime_error("Permeability requires an active solid part");
                const double storage=pore_storage(p,row.second);
                if (!(storage>0 && std::isfinite(storage)))
                    throw std::runtime_error("Expected positive finite Biot storage");
            }
        }
        for (const auto& row:scalar_cards) {
            const auto& a=row.data;
            where=a.source;
            const int id=integer(a[0]);
            const auto kind=row.kind;
            const bool pore=kind==Scalar::InitialPore || kind==Scalar::Pressure;
            if (pore ? !p.pore : !p.thermal()) continue;
            const auto node=[&](int nid) {
                const int i=lookup(node_ids,nid,"scalar node");
                if (!(domain[i]&(pore ? 2 : 1)))
                    throw std::runtime_error("Scalar load or boundary outside active solid domain");
                return i;
            };
            if (kind==Scalar::Convection || kind==Scalar::Radiation) {
                ThermalFace face;
                face.radiation=kind==Scalar::Radiation;
                const int k=face.radiation ? 2 : 1;
                if (face.radiation) face.type=integer(a[1]);
                face.coefficient=value(a[k],a[k+1]); face.ambient=value(a[k+2],a[k+3]);
                for (auto pt:face.coefficient) if (pt.value<0 || (face.radiation && pt.value>1))
                    throw std::runtime_error("Invalid convection coefficient or emissivity");
                for (auto pt:face.ambient) if (pt.value<0)
                    throw std::runtime_error("Expected absolute ambient temperature");
                for (const auto& s:lookup(segment_sets,id,"thermal segment set")) {
                    where=s.source;
                    face.count=(!s[3] || s[3]==s[2]) ? 3 : 4;
                    for (int i=0;i<face.count;++i) {
                        const int n=node(integer(s[i]));
                        if (std::find(face.node,face.node+i,n)!=face.node+i)
                            throw std::runtime_error("Repeated thermal segment node");
                        face.node[i]=n;
                    }
                    p.surfaces.push_back(face);
                }
                continue;
            }
            const bool pressure_curve=kind==Scalar::Pressure && a.count>=3;
            const bool variable=kind==Scalar::Temperature || kind==Scalar::Variable || pressure_curve;
            auto data=variable ? value(a[1],a[2]) : TimeCurve{{0,a[1]}};
            int loc=0;
            if (pore) {
                // Optional HEAD=1 converts pressure head in metres to Pa.
                const int head=integer(a[pressure_curve ? 3 : 2]);
                if (head!=0 && head!=1) throw std::runtime_error("Expected HEAD=0 or 1");
                if (head) for (auto& pt:data) pt.value*=p.rho_w*p.grav;
            } else if (kind==Scalar::Temperature || kind==Scalar::InitialTemp) {
                loc=integer(a[variable ? 3 : 2]);
                for (auto pt:data) if (pt.value<0)
                    throw std::runtime_error("Expected absolute nodal temperature");
            }
            auto& out=kind==Scalar::InitialTemp ? p.initial_temp : kind==Scalar::Temperature ?
                p.temp_bc : kind==Scalar::InitialPore ? p.initial_pore :
                kind==Scalar::Pressure ? p.pore_bc : p.heat;
            if (row.set) {
                for (int nid:lookup(node_sets,id,"scalar node set")) out.push_back({node(nid),data,loc});
            } else out.push_back({node(id),std::move(data),loc});
        }
    }

    ThermalMaterial& thermal_part(int pid) {
        auto& table=model.multiphysics.thermal_material;
        const auto it=table.find(pid);
        if (it==table.end()) throw std::runtime_error("Expected thermally active part ID "+std::to_string(pid));
        return it->second;
    }

    void compact_scalar_nodes() {
        auto& p=model.multiphysics;
        for (auto* rows:{&p.initial_temp,&p.temp_bc,&p.heat,&p.initial_pore,&p.pore_bc})
            for (auto& item:*rows) item.node=nodes[item.node].solid;
        for (auto& face:p.surfaces)
            for (int j=0;j<face.count;++j) face.node[j]=nodes[face.node[j]].solid;
    }

    static bool frequency_card(const std::string& key) {
        return key=="*DAMPING_FREQUENCY_RANGE" || key=="*DAMPING_PART_STIFFNESS" ||
               key=="*FREQUENCY_DOMAIN_RESPONSE_SPECTRUM";
    }

    // Parse after part sets and LCIDs have been resolved. Record unsupported
    // options as blockers in the same compatibility report as unknown cards.
    void resolve_frequency() {
        bool global=false;
        auto& c=model.implicit;
        auto& spec=c.spectral;
        for (const auto& item:frequency_cards) {
            where=item.header;
            try {
                const auto& a=item.rows.front();
                if (item.key=="*DAMPING_FREQUENCY_RANGE") {
                    if (item.rows.size()!=1 || a.count<3 || a[0]<0 || a[1]<=0 || a[2]<=a[1] ||
                        a[4] || a[5] || a[6] || a[7])
                        throw std::runtime_error("Expected CDAMP>=0, 0<FLOW<FHIGH, optional PSID only");
                    const double w1=6.28318530717958647693*a[1], w2=6.28318530717958647693*a[2];
                    const double beta=2*a[0]/(w1+w2), alpha=beta*w1*w2;
                    if (!std::isfinite(alpha+beta)) throw std::runtime_error("Invalid Rayleigh coefficients");
                    const int psid=integer(a[3]);
                    if (!psid) {
                        if (global) throw std::runtime_error("Duplicate global damping range");
                        global=true;
                        model.cfg.rayleigh_alpha=alpha;
                        model.cfg.rayleigh_beta=beta;
                    } else {
                        const auto& ids=lookup(part_sets,psid,"damping part set");
                        if (ids.empty()) throw std::runtime_error("Empty damping part set");
                        for (int pid:ids) {
                            lookup(parts,pid,"damping part");
                            if (!model.part_rayleigh_alpha.emplace(pid,alpha).second ||
                                !model.part_rayleigh_beta.emplace(pid,beta).second)
                                throw std::runtime_error("Overlapping part damping specifications");
                        }
                    }
                } else if (item.key=="*DAMPING_PART_STIFFNESS") {
                    for (const auto& row:item.rows) {
                        if (row.count<2 || row[1]>0 || row[2] || row[3] || row[4] ||
                            row[5] || row[6] || row[7])
                            throw std::runtime_error("Expected PID, COEF=-beta (s); positive COEF uses unsupported nonclassical damping");
                        const int pid=integer(row[0]);
                        lookup(parts,pid,"damping part");
                        if (!model.part_rayleigh_beta.emplace(pid,-row[1]).second)
                            throw std::runtime_error("Duplicate part stiffness damping");
                    }
                } else {
                    // Standard single-point relative acceleration spectrum.
                    // Cards 1, 4 and 5a. Unsupported optional cards must not
                    // shift a load table or direction into another field.
                    if (!spec.spectrum.empty() || item.rows.size()!=3 || a[4] ||
                        (a[5]!=0 && a[5]!=2) || a[6] || a[7])
                        throw std::runtime_error("Expected one relative SRSS (0) or CQC (2) spectrum, no restart");
                    const auto& b=item.rows[1];
                    const auto& f=item.rows[2];
                    if (b[1] || b[2] || b[3] || b[4] || b[5] || b[6] || b[7] ||
                        (f[0]!=1 && f[0]!=6) || f[1]<1 || f[1]>3 || f[3]<0 || f[4] || f[5] || f[6])
                        throw std::runtime_error("Expected DAMPF and base acceleration (LCTYP=1 or 6, DOF=1..3)");
                    if (c.arc_length() || c.buckling_modes || c.imass || (c.enabled && c.imflag!=1) ||
                        model.multiphysics.thermal() || model.multiphysics.pore)
                        throw std::runtime_error("Spectrum requires structural vibration modes");
                    spec.first_mode=a[0]?integer(a[0]):1;
                    spec.last_mode=integer(a[1]);
                    spec.min_hz=a[2];
                    spec.max_hz=a[3];
                    spec.cqc=a[5]==2;
                    spec.cqc_damping=b[0];
                    spec.period=f[0]==6;
                    spec.direction={{0,0,0}};
                    spec.direction[integer(f[1])-1]=1;
                    spec.interpolation=integer(f[7]);
                    spec.spectrum=curve(f[2],scale(f[3]));
                    spec.validate();
                    c.enabled=true;
                    c.imflag=1;
                    if (!c.neig) c.neig=spec.last_mode ? spec.last_mode : 12;
                    if (c.neig<spec.first_mode || (spec.last_mode && spec.last_mode>c.neig))
                        throw std::runtime_error("Requested spectrum modes exceed NEIG");
                }
                classify(item.key,KeywordSupport::Supported);
            } catch (const std::exception& e) {
                classify(item.key,KeywordSupport::UnsupportedBlocker,e.what());
            }
        }
    }

    void block(const std::string& key, DeckLocation header) {
        auto& cfg = model.cfg;
        if (key=="*TITLE") { require_data(); info.title = source.variables.expand(trim(line),true); }
        else if (key=="*NODE") read_nodes();
        else if (key=="*ELEMENT_SOLID" || key=="*ELEMENT_SOLID_TET4") read_solids(key=="*ELEMENT_SOLID_TET4");
        else if (key=="*ELEMENT_BEAM") read_beams();
        else if (key=="*ELEMENT_SHELL" || key=="*ELEMENT_SHELL_THICKNESS")
            read_shells(key=="*ELEMENT_SHELL_THICKNESS");
        else if (key=="*ELEMENT_DISCRETE") read_discrete();
        else if (key=="*ELEMENT_MASS" || key=="*ELEMENT_MASS_NODE_SET")
            read_masses(key=="*ELEMENT_MASS_NODE_SET");
        else if (key=="*INITIAL_STRESS_SOLID") read_solid_stress();
        else if (key=="*INITIAL_STRESS_BEAM") read_beam_stress();
        else if (key=="*INITIAL_STRESS_SHELL") read_shell_stress();
        else if (key=="*PART_COMPOSITE") read_stack();
        else if (key=="*PART") {
            const auto a = card(8,3);
            if (!parts.emplace(integer(a[0]),Part{integer(a[1]),integer(a[2]),integer(a[3]),
                                                   integer(a[4]),a.source,integer(a[7])}).second) {
                where=a.source;
                throw std::runtime_error("Duplicate part ID");
            }
        } else if (key=="*SECTION_SOLID" || key=="*SECTION_BEAM" || key=="*SECTION_SHELL") {
            read_section(key,header);
        } else if (key=="*INTEGRATION_BEAM") read_integration();
        else if (key=="*SECTION_DISCRETE") {
            const auto a=card(6), b=data() ? card(2) : Card{};
            if (a[0]<=0 || !discrete_sections.emplace(integer(a[0]),Section{a,b}).second)
                throw std::runtime_error("Invalid or duplicate discrete section");
        } else if (key=="*CONTROL_SHELL") {
            const auto a=card(2);
            info.wrpang=a[0] ? a[0] : 20.;
            info.esort=integer(a[1]);
            if (info.esort!=0 && info.esort!=1)
                throw std::runtime_error("Only C0 triangle sorting (ESORT=0/1) is supported");
            if (data()) info.intgrd=integer(card(2)[1]);
            if (info.intgrd!=0 && info.intgrd!=1)
                throw std::runtime_error("Expected Gauss or Lobatto quadrature (INTGRD=0/1)");
        } else if (key=="*HOURGLASS") {
            auto a = card(6);
            // Some compact decks omit HGID and start with IHQ, QM.
            if (a[1]!=std::floor(a[1])) a.values = {0,a[0],a[1],a[2],a[3],a[4]};
            hourglass[integer(a[0])] = a;
        } else if (key=="*MAT_ELASTIC" || key=="*MAT_001") read_material(Kind::Elastic);
        else if (key=="*MAT_JOHNSON_COOK" || key=="*MAT_015") read_strength(Kind::JohnsonCook);
        else if (key=="*MAT_SOIL_AND_FOAM" || key=="*MAT_005") read_strength(Kind::SoilFoam);
        else if (key=="*MAT_MOHR_COULOMB" || key=="*MAT_173") read_strength(Kind::MohrCoulomb);
        else if (key=="*MAT_DRUCKER_PRAGER" || key=="*MAT_193") read_strength(Kind::DruckerPrager);
        else if (key=="*MAT_GEOLOGIC_CAP_MODEL" || key=="*MAT_025") read_strength(Kind::GeologicCap);
        else if (key=="*MAT_MOONEY-RIVLIN_RUBBER" || key=="*MAT_027") read_finite(Kind::MooneyRivlin);
        else if (key=="*MAT_OGDEN_RUBBER" || key=="*MAT_077_O") read_finite(Kind::Ogden);
        else if (key=="*MAT_CRUSHABLE_FOAM" || key=="*MAT_063") read_finite(Kind::Crushable);
        else if (key=="*MAT_LOW_DENSITY_FOAM" || key=="*MAT_057") read_finite(Kind::LowDensity);
        else if (key=="*MAT_BRITTLE_DAMAGE" || key=="*MAT_096") read_finite(Kind::Brittle);
        else if (key=="*MAT_ENHANCED_COMPOSITE_DAMAGE" || key=="*MAT_054" || key=="*MAT_055")
            read_ply(key=="*MAT_055");
        else if (key=="*EOS_LINEAR_POLYNOMIAL" || key=="*EOS_001" || key=="*EOS_1")
            read_eos(EosModel::LinearPolynomial);
        else if (key=="*EOS_GRUNEISEN" || key=="*EOS_004" || key=="*EOS_4")
            read_eos(EosModel::Gruneisen);
        else if (key=="*EOS_TABULATED_COMPACTION" || key=="*EOS_008" || key=="*EOS_8")
            read_eos(EosModel::TabulatedCompaction);
        else if (key=="*MAT_PLASTIC_KINEMATIC" || key=="*MAT_003") read_material(Kind::Plastic);
        else if (key=="*MAT_PIECEWISE_LINEAR_PLASTICITY" || key=="*MAT_024") read_material(Kind::Piecewise);
        else if (key=="*MAT_CSCM" || key=="*MAT_159") read_cap(false);
        else if (key=="*MAT_CSCM_CONCRETE" || key=="*MAT_159_CONCRETE") read_cap(true);
        else if (key=="*MAT_CONCRETE_DAMAGE_REL3" || key=="*MAT_072R3") read_material(Kind::KC);
        else if (key=="*MAT_RIGID" || key=="*MAT_020") read_material(Kind::Rigid);
        else if (key=="*MAT_CABLE_DISCRETE_BEAM" || key=="*MAT_071") read_material(Kind::Cable);
        else if (key=="*MAT_SPRING_ELASTIC" || key=="*MAT_S01") read_material(Kind::S01);
        else if (key=="*MAT_DAMPER_VISCOUS" || key=="*MAT_S02") read_material(Kind::S02);
        else if (key=="*MAT_SPRING_ELASTOPLASTIC" || key=="*MAT_S03") read_material(Kind::S03);
        else if (key=="*MAT_SPRING_GENERAL_NONLINEAR" || key=="*MAT_S06") read_material(Kind::S06);
        else if (key=="*MAT_SPRING_MAXWELL" || key=="*MAT_S07") read_material(Kind::S07);
        else if (key=="*MAT_SPRING_NONLINEAR_ELASTIC" || key=="*MAT_S04") read_material(Kind::S04);
        else if (key=="*MAT_DAMPER_NONLINEAR_VISCOUS" || key=="*MAT_S05") read_material(Kind::S05);
        else if (key=="*MAT_SPRING_INELASTIC" || key=="*MAT_S08") read_material(Kind::S08);
        else if (key=="*MAT_ADD_EROSION") read_erosion();
        else if (key=="*DEFINE_CURVE") read_curve();
        else if (key=="*DEFINE_BOX") {
            const auto b=card(7,7);
            if (!boxes.emplace(integer(b[0]),b).second) throw std::runtime_error("Duplicate box ID");
        } else if (key=="*INITIAL_VELOCITY_NODE") {
            while (data()) {
                Card a;
                a.source=where;
                a.count=fields(line,a.values.data(),7,10);
                if (a.count<2) throw std::runtime_error("Incomplete velocity card");
                if (aux_kind=="dv") {
                    if (a.count!=7) throw std::runtime_error("Incomplete restart velocity card");
                    for (int j=0; j<6; ++j) a.values[j+1]+=aux[j];
                }
                velocities.push_back({Velocity::Point,a});
                next();
            }
        } else if (key=="*INITIAL_VELOCITY") {
            const auto a=card(5), b=card(6);
            if (a[4]) throw std::runtime_error("Only global initial velocity axes supported");
            velocities.push_back({Velocity::Set,a,b,a[1] && data() ? card(6) : Card{}});
        } else if (key=="*INITIAL_VELOCITY_GENERATION") {
            while (data()) {
                const auto a=card(), b=data() ? card(7) : Card{};
                if (a[7] || b[6] || (a[6]!=0 && a[6]!=1))
                    throw std::runtime_error("Expected global initial velocity, IVATN=0/1, PHASE=0");
                velocities.push_back({Velocity::Generation,a,b});
            }
        } else if (key=="*SET_SEGMENT" || key=="*SET_SEGMENT_LIST") {
            auto& faces=segment_sets[integer(card(1)[0])];
            require_data();
            while (data()) faces.push_back(card(4,2)); // tied edges may contain just two NIDs
        } else if (key=="*LOAD_BLAST_ENHANCED") read_blast(key,header);
        else if (key=="*LOAD_BLAST_SEGMENT" || key=="*LOAD_BLAST_SEGMENT_SET") {
            const bool set=key=="*LOAD_BLAST_SEGMENT_SET";
            while (data()) face_cards.push_back({SurfaceLoad::Kind::BlastWave,set,card(7,set?2:4)});
        } else if (key=="*LOAD_SEGMENT" || key=="*LOAD_SEGMENT_SET") {
            const bool set=key=="*LOAD_SEGMENT_SET";
            while (data()) face_cards.push_back({SurfaceLoad::Kind::Pressure,set,card(7,set?2:6)});
        } else if (key=="*BOUNDARY_NON_REFLECTING") {
            while (data()) face_cards.push_back({SurfaceLoad::Kind::Impedance,true,card(3)});
        } else if (key=="*LOAD_NODE_POINT" || key=="*LOAD_NODE_SET") {
            while (data()) node_loads.emplace_back(key=="*LOAD_NODE_SET",card(8,3));
        } else if (key=="*SET_NODE_LIST" || key=="*SET_NODE") read_set(node_sets);
        else if (key=="*SET_PART_LIST" || key=="*SET_PART") read_set(part_sets);
        else if (key=="*SET_SHELL_LIST" || key=="*SET_SHELL") read_set(shell_sets);
        else if (key=="*SET_BEAM" || key=="*SET_BEAM_LIST") read_set(beam_sets);
        else if (key=="*SET_SOLID" || key=="*SET_SOLID_LIST") read_set(solid_sets);
        else if (key=="*DELETE_PART") read_delete(deleted_parts);
        else if (key=="*DELETE_ELEMENT_SOLID")
            read_delete(springback_files.count(where.file) ? eroded_solids : deleted_solids,
                        deletion_set_files.count(where.file) ? &solid_sets : nullptr);
        else if (key=="*DELETE_ELEMENT_BEAM")
            read_delete(springback_files.count(where.file) ? eroded_beams : deleted_beams,
                        deletion_set_files.count(where.file) ? &beam_sets : nullptr);
        else if (key=="*DELETE_ELEMENT_SHELL")
            read_delete(springback_files.count(where.file) ? eroded_shells : deleted_shells,
                        deletion_set_files.count(where.file) ? &shell_sets : nullptr);
        else if (key=="*BOUNDARY_SPC_SET" || key=="*BOUNDARY_SPC_NODE") {
            while (data()) boundaries.push_back({key=="*BOUNDARY_SPC_SET",false,false,card()});
        } else if (key=="*BOUNDARY_PRESCRIBED_MOTION_SET" ||
                   key=="*BOUNDARY_PRESCRIBED_MOTION_NODE" ||
                   key=="*BOUNDARY_PRESCRIBED_MOTION_RIGID") {
            while (data()) boundaries.push_back({key=="*BOUNDARY_PRESCRIBED_MOTION_SET",true,
                key=="*BOUNDARY_PRESCRIBED_MOTION_RIGID",card(8,4)});
        } else if (frequency_card(key)) {
            FrequencyCard f{key,header,{}};
            while (data()) {
                double values[9]{};
                Card row{};
                row.source=where;
                row.count=fields(line,values,9,10);
                if (!row.count || row.count>8) throw std::runtime_error("Malformed frequency card");
                std::copy_n(values,8,row.values.begin());
                f.rows.push_back(row);
                next();
            }
            frequency_cards.push_back(std::move(f));
        } else if (key=="*DAMPING_GLOBAL") damping = card(2);
        else if (key=="*LOAD_BODY_X") gravity_x = card(2);
        else if (key=="*LOAD_BODY_Y") gravity = card(2);
        else if (key=="*LOAD_BODY_Z") gravity_z = card(2);
        else if (key=="*LOAD_BODY_PARTS") {
            gravity_source=where;
            gravity_psid=integer(card(1)[0]);
        } else if (key=="*LOAD_RIGID_BODY") {
            while (data()) rigid_loads.push_back(card(8,3));
        } else if (key=="*CONSTRAINED_RIGID_BODIES") {
            while (data()) rigid_merges.push_back(card(2,2));
        } else if (key=="*CONSTRAINED_EXTRA_NODES_NODE" || key=="*CONSTRAINED_EXTRA_NODES_SET") {
            auto& extra = key=="*CONSTRAINED_EXTRA_NODES_NODE" ? extra_nodes : extra_sets;
            while (data()) extra.push_back(card(2,2));
        } else if (key=="*CONSTRAINED_NODAL_RIGID_BODY" || key=="*CONSTRAINED_NODAL_RIGID_BODY_SPC") {
            while (data()) {
                const auto a = card(8,3);
                cnrbs.emplace_back(a,key=="*CONSTRAINED_NODAL_RIGID_BODY_SPC" ? card() : Card{});
            }
        } else if (key.find("*CONTROL_IMPLICIT_")==0) {
            auto& c=model.implicit;
            const auto a=card();
            const auto integer_or=[&](int i,int fallback) { return a[i] ? integer(a[i]) : fallback; };
            if (key=="*CONTROL_IMPLICIT_GENERAL") {
                c.imflag=integer(a[0]); c.enabled=c.imflag!=0;
                c.dt0=a[1]; c.iform=integer_or(2,2); c.nsbs=integer(a[3]);
                c.igs=a.count>4 ? integer(a[4]) : 1;
                c.cnstn=integer(a[5]); c.form=integer(a[6]);
            } else if (key=="*CONTROL_IMPLICIT_AUTO") {
                c.iauto=integer(a[0]); c.iteopt=integer_or(1,11); c.itewin=integer_or(2,5);
                c.dtmin=a[3]; c.dtmax=a[4]; c.dtexp=a[5]; c.kfail=integer(a[6]); c.kcycle=integer(a[7]);
            } else if (key=="*CONTROL_IMPLICIT_SOLUTION") {
                c.nsolvr=integer_or(0,12); c.ilimit=integer_or(1,40); c.maxref=integer_or(2,15);
                if (a[3]) c.dctol=a[3];
                if (a[4]) c.ectol=a[4];
                if (a[5]) c.rctol=a[5];
                if (a[6]) c.lstol=a[6];
                c.abstol=a[7];
                if (c.arc_length() && data()) {
                    // Standard decks reserve Card 2 for output controls.
                    // Accept the compact form with just the arc row as well.
                    auto text=line;
                    auto arc=card();
                    if (data()) { text=line; arc=card(); }
                    else if (arc.count==8) arc=Card{}; // output controls only
                    c.arclen=arc[0]; c.arcmth=arc[1]?integer(arc[1]):1;
                    c.arcdmp=arc[2];
                    // Blank PSI retains the method default. An explicit
                    // numeric zero is meaningful even in spherical mode.
                    bool has_psi=arc.count>3;
                    Text row=text;
                    if (has_psi && row.find(',')!=Text::npos) {
                        for (int j=0;j<3;++j) row.remove_prefix(row.find(',')+1);
                        has_psi=!trim(row.substr(0,row.find(','))).empty();
                    } else if (has_psi && row.size()>30 && trim(row.substr(30,10)).empty())
                        has_psi=false;
                    c.arcpsi=c.arcmth==3?0:(has_psi?arc[3]:1);
                    c.arcalf=arc[4]; c.arctim=arc[5]; c.lsmtp=integer(arc[6]);
                }
            } else if (key=="*CONTROL_IMPLICIT_DYNAMICS") {
                c.imass=integer(a[0]); c.alpha=a[7];
                c.gamma_specified=a[1]!=0; c.beta_specified=a[2]!=0;
                c.gamma=a[1] ? a[1] : .5-c.alpha;
                c.beta=a[2] ? a[2] : .25*(1-c.alpha)*(1-c.alpha);
                c.tdybir=a[3]; c.tdydth=a[4]; c.tdybur=a[5]; c.irate=integer(a[6]);
            } else if (key=="*CONTROL_IMPLICIT_EIGENVALUE") {
                c.neig=integer(a[0]); c.center=a[1]; c.lflag=integer(a[2]); c.lftend=a[3];
                c.rflag=integer(a[4]); c.rhtend=a[5]; c.eigmth=integer(a[6]); c.shfscl=a[7];
            } else {
                c.buckling_modes=integer(a[0]); c.bckmth=integer(a[1]);
            }
        } else if (key=="*CONTROL_TIMESTEP") {
            const auto a = card(5);
            if (a[0]>0) cfg.dt = a[0];
            if (a[1]>0) cfg.tssfac = a[1];
            if (a[4]<0) model.dt2ms = a[4];
        } else if (key=="*CONTROL_TERMINATION") {
            const auto a = card(2);
            if (a[0]>0) cfg.tend = a[0];
            else if (a[1]>0 && a[1]<99999999) cfg.steps = a[1];
        } else if (key=="*CONTROL_BULK_VISCOSITY") {
            const auto a = card(2);
            cfg.q1 = a[0]; cfg.q2 = a[1];
        } else if (key=="*CONSTRAINED_BEAM_IN_SOLID") {
            const auto a = card(7);
            model.cbis = true;
            model.ncoup = a[6]>0 ? integer(a[6]) : 2;
        } else if (key=="*DATABASE_CROSS_SECTION_PLANE") {
            section_planes.push_back(card(7,7));
        } else if (key.find("*DATABASE_")==0) database_card(key);
        else if (key=="*INTERFACE_SPRINGBACK_LSDYNA") model.springback=true;
        else read_physics(key);
    }

    // *PART normally has an implicit title card. Compact decks sometimes
    // start immediately with PID, SECID and MID, including parameter IDs.
    bool part_data(bool composite=false) const {
        const auto s = trim(line);
        if (s.empty() || Text("0123456789+&").find(s.front())==Text::npos) return false;
        int ids[3]{};
        try {
            const int count=composite ? 2 : 3;
            return fields(line,ids,count,10)==count;
        } catch (const std::runtime_error&) {
            return false;
        }
    }

    void parse() {
        next();
        while (!line.empty()) {
            if (data()) throw std::runtime_error("Expected *KEYWORD");
            const Keyword key(Text(line).substr(0,line.find_first_of(" \t,")));
            const auto support = key.support();
            const auto& name = key.name;
            // Sections are classified after reading their ELFORM field.
            if (name!="*SECTION_SOLID" && name!="*SECTION_BEAM" && name!="*SECTION_SHELL" &&
                name!="*LOAD_BLAST_ENHANCED" && !frequency_card(name))
                classify(name,support);
            if (name=="*END") {
                if (!source.close()) break;
                next();
                continue;
            }
            const auto header = where;
            next(name=="*INITIAL_STRESS_SOLID");
            if (support==KeywordSupport::Supported && name!="*KEYWORD") {
                const bool contact=name.find("*CONTACT_")==0;
                int cid=0;
                if (data() && key.heading && (contact || name=="*DATABASE_CROSS_SECTION_PLANE")) {
                    // Both _ID and _TITLE consume exactly one heading. CID
                    // may touch the title in I10 format, or be absent.
                    const Text field=trim(Text(line).substr(0,10));
                    if (!number(field.substr(0,field.find_first_of(", \t")),cid)) cid=0;
                }
                if (name=="*DATABASE_CROSS_SECTION_PLANE") section_ids.push_back(cid);
                if (name=="*INTERFACE_SPRINGBACK_LSDYNA" && !data()) {
                    model.springback=true;
                    continue;
                }
                if (data() && (key.heading || (name=="*PART" && !part_data()) ||
                               (name=="*PART_COMPOSITE" && !part_data(true))))
                    next(name=="*INITIAL_STRESS_SOLID");
                if (!data() || header.file!=where.file) {
                    where = header;
                    throw std::runtime_error("Missing data for "+name);
                }
                if (name=="*INCLUDE") {
                    source.include(line,where);
                    next();
                    continue;
                }
                if (name=="*INCLUDE_PATH" || name=="*INCLUDE_PATH_RELATIVE") {
                    for (; data(); next()) source.add_path(line,where,name=="*INCLUDE_PATH_RELATIVE");
                } else if (name=="*PARAMETER" || name=="*PARAMETER_EXPRESSION") {
                    for (; data(); next()) source.variables.define(line,name=="*PARAMETER_EXPRESSION",key.local);
                } else if (contact) read_contact(name,cid);
                else block(name,header);
            }
            while (data()) next(); // Compat, blocker payloads and optional tails.
        }
        resolve_frequency();
        auto& implicit=model.implicit;
        if (implicit.arc_length() && !implicit.imflag) {
            implicit.enabled=true;
            implicit.imflag=1;
        }
        if (implicit.imflag<0 || implicit.imflag==2)
            implicit.switch_curve=curve(std::abs(double(implicit.imflag)));
        implicit.validate();
        resolve_physics();
        // Resolve only after all includes and forward references are known.
        // Run these checks in --check-deck as well as in the solver.
        for (auto& item : soils) {
            const auto& mat=materials.at(item.first);
            where=mat.a.source;
            auto& g=item.second;
            if (g.lcur) {
                const auto& table=lookup(curves,g.lcur,"MAT_005 compaction curve");
                if (table.size()>10) throw std::runtime_error("MAT_005 LCUR exceeds ten points");
                g.count=0;
                for (const auto& point : table) {
                    g.eps[g.count]=point.time;
                    g.p[g.count++]=point.value;
                }
            }
            g.validate(soil_model(mat.kind));
        }
        for (const auto& item : stacks) {
            where=parts.at(item.first).source;
            auto& lam=laminates[item.first];
            for (const auto& layer:item.second)
                lam.add(layer.mid,layer.h,layer.angle,lookup(plies,layer.mid,"MAT_054/055 ply"));
        }
        for (const auto& item : materials) {
            const auto& mat=item.second;
            if (mat.kind==Kind::Crushable || mat.kind==Kind::LowDensity || mat.kind==Kind::Brittle) {
                where=mat.a.source;
                SolverConfig cfg;
                finite_law(cfg,mat);
                cfg.validate();
            }
        }
        for (const auto& item : parts) {
            const auto& p=item.second;
            where=p.source;
            if (p.eosid) lookup(equations,p.eosid,"EOS");
            if (p.eosid && materials.count(p.mid) && materials.at(p.mid).kind>=Kind::MooneyRivlin)
                throw std::runtime_error("Finite materials and plies do not accept an independent EOS");
            if (johnson.count(p.mid) && !p.eosid && !materials.at(p.mid).a[3])
                throw std::runtime_error("MAT_015 without an EOS requires E and PR");
        }
    }

    static MaterialModel soil_model(Kind kind) {
        return kind==Kind::SoilFoam ? MaterialModel::SoilFoam :
               kind==Kind::MohrCoulomb ? MaterialModel::MohrCoulomb :
               kind==Kind::DruckerPrager ? MaterialModel::DruckerPrager : MaterialModel::GeologicCap;
    }

    static void elastic_moduli(SolverConfig& cfg, double g, double k) {
        if (!(g>0 && k>0)) throw std::runtime_error("Expected positive shear and bulk moduli");
        cfg.young=9*k*g/(3*k+g);
        cfg.poisson=(3*k-2*g)/(6*k+2*g);
    }

    void finite_law(SolverConfig& cfg,const Mat& mat) const {
        const auto& a=mat.a;
        const auto& b=mat.b;
        cfg.rho=a[1];
        if (mat.kind==Kind::MooneyRivlin || mat.kind==Kind::Ogden) {
            const auto& r=rubbers.at(integer(a[0]));
            cfg.material=r.n ? MaterialModel::Ogden : MaterialModel::MooneyRivlin;
            cfg.extended().rubber=r;
            elastic_moduli(cfg,r.shear(),r.bulk);
            return;
        }
        cfg.young=a[2]; cfg.poisson=a[3];
        if (mat.kind==Kind::Brittle) {
            if (b[0] || b[1] || b[2] || b[3] || b[4] || b[5] || b[7])
                throw std::runtime_error("MAT_096 supports unreinforced material with optional SIGY");
            cfg.material=MaterialModel::BrittleDamage;
            auto& law=cfg.extended().brittle;
            law.fn=a[4]; law.fs=a[5]; law.gf=a[6]; law.beta=a[7]; law.fc=b[6];
            return;
        }
        cfg.poisson=0;
        auto& law=cfg.extended().foam;
        if (mat.kind==Kind::Crushable) {
            if (a[3] || a[7] || nonzero(b,1))
                throw std::runtime_error("MAT_063 requires PR=0 and MODEL=0");
            cfg.material=MaterialModel::CrushableFoam;
            cfg.hardening=curve(a[4]);
            law.tc=a[5]; law.damp=a[6];
            if (b[0]) cfg.rate=curve(b[0]);
        } else {
            if (a[6] || nonzero(b,1))
                throw std::runtime_error("MAT_057 supports hysteresis and damping without creep");
            cfg.material=MaterialModel::LowDensityFoam;
            cfg.hardening=curve(a[3]);
            law.tc=a[4]; law.hu=a[5]; law.damp=a[7]; law.shape=scale(b[0]);
        }
    }

    void johnson_cook(SolverConfig& cfg, const Part& part) const {
        const auto& a=materials.at(part.mid).a;
        cfg.material=MaterialModel::JohnsonCook;
        cfg.extended().jc=johnson.at(part.mid);
        cfg.rho=a[1]; cfg.young=a[3]; cfg.poisson=a[4];
        cfg.sigy=cfg.extended().jc.a; cfg.etan=0; cfg.beta=1; cfg.fs_fail=0;
        if (part.eosid && a[2]>0)
            elastic_moduli(cfg,a[2],equations.at(part.eosid).bulk(cfg.rho));
    }

    void steel(const Mat& mat, SolverConfig& cfg) const {
        if (mat.kind!=Kind::Plastic && mat.kind!=Kind::Piecewise) return;
        const auto& a=mat.a;
        cfg.material=MaterialModel::J2Plastic;
        cfg.sigy=a[4]; cfg.etan=a[5]; cfg.beta=a[6];
        cfg.src=mat.b[0]; cfg.srp=mat.b[1];
        if (mat.kind==Kind::Plastic) {
            cfg.fs_fail=mat.b[2]>0 && mat.b[2]<1.e15 ? mat.b[2] : 0.;
        } else {
            cfg.beta=1;
            cfg.fs_fail=a[6]>0 ? a[6] : 0.;
            if (mat.b[3]) cfg.rate=curve(mat.b[3]);
            if (mat.b[2]) cfg.hardening=curve(mat.b[2]);
            else if (mat.d[0]) {
                for (int i=0; i<8 && mat.d[i]!=0; ++i)
                    cfg.hardening.push_back({mat.c[i],mat.d[i]});
            }
            if (!cfg.hardening.empty()) {
                cfg.sigy=cfg.hardening.front().value;
                cfg.etan=0;
            }
        }
    }

    SolverConfig solid_material(const Part& part) {
        auto cfg = model.cfg;
        const auto& mat = lookup(materials,part.mid,"material");
        const auto& a = mat.a;
        where=a.source;
        cfg.rho = a[1];
        if (part.eosid) cfg.extended().eos=equations.at(part.eosid);
        if (erosion.count(part.mid)) cfg.erosion=erosion.at(part.mid);
        if (mat.kind==Kind::KC) {
            cfg.material = MaterialModel::KCConcrete;
            concrete(cfg.kc,mat);
            cfg.poisson = cfg.kc.nu;
            if (mat.c[5]>0) cfg.rate=curve(mat.c[5]);
            auto& e=cfg.erosion;
            if (compact_erosion.count(part.mid)) { e.voleps=e.effeps; e.effeps=0; }
            cfg.enable_erosion=e.voleps>0 && e.mxeps>0 && e.ncs==1 && e.numfip==1;
            if (cfg.enable_erosion) {
                cfg.voleps=e.voleps; cfg.mxeps=e.mxeps;
                cfg.erosion.voleps=cfg.erosion.mxeps=0;
            }
        } else if (mat.kind==Kind::Cap) {
            cfg.material=MaterialModel::CSCM;
            cfg.cscm=caps.at(part.mid);
            const double g=cfg.cscm.G, k=cfg.cscm.K;
            cfg.young=9*k*g/(3*k+g);
            cfg.poisson=(3*k-2*g)/(6*k+2*g);
        } else if (mat.kind==Kind::JohnsonCook) {
            johnson_cook(cfg,part);
        } else if (mat.kind==Kind::Composite) {
            throw std::runtime_error("MAT_054/055 requires shell elements");
        } else if (mat.kind>=Kind::MooneyRivlin) {
            finite_law(cfg,mat);
        } else if (soils.count(part.mid)) {
            cfg.material=soil_model(mat.kind);
            cfg.extended().geo=soils.at(part.mid);
            if (mat.kind==Kind::SoilFoam) elastic_moduli(cfg,a[2],a[3]);
            else if (mat.kind==Kind::GeologicCap) elastic_moduli(cfg,a[3],a[2]);
            else {
                cfg.poisson=a[3];
                cfg.young=2*a[2]*(1+a[3]);
            }
        } else {
            cfg.young = a[2]; cfg.poisson = a[3];
            steel(mat,cfg);
        }
        if (part.hg || hourglass.size()==1) {
            where=part.source;
            const auto& hg = hourglass.size()==1 && (!part.hg || hourglass.count(0)) ?
                hourglass.begin()->second : lookup(hourglass,part.hg,"hourglass");
            where=hg.source;
            cfg.qm = hg[2]; cfg.q1 = hg[4]; cfg.q2 = hg[5];
        }
        cfg.validate();
        return cfg;
    }

    struct PlateMesh {
        Vec<double> lo{DBL_MAX,DBL_MAX,DBL_MAX}, hi{-DBL_MAX,-DBL_MAX,-DBL_MAX};
        std::set<double> x, z;
        double volume = 0;

        void add(Vec<double>* p) {
            const auto o = p[0];
            for (int j=0; j<8; ++j) {
                auto& q = p[j];
                lo.x = std::min(lo.x,q.x); hi.x = std::max(hi.x,q.x);
                lo.y = std::min(lo.y,q.y); hi.y = std::max(hi.y,q.y);
                lo.z = std::min(lo.z,q.z); hi.z = std::max(hi.z,q.z);
                if (x.size()<33) x.insert(q.x);
                if (z.size()<33) z.insert(q.z);
                q = q-o;
            }
            const double dv = geometry(p).volume;
            if (!(dv>0)) throw std::runtime_error("Invalid rigid Hex8 volume");
            volume += dv;
        }

        void finish(RigidPlate<T>& plate, const Mat& mat) const {
            const auto center = (hi+lo)*.5, size = hi-lo;
            plate.center = {T(center.x),T(center.y),T(center.z)};
            plate.bottom_y = T(lo.y);
            plate.half = {T(size.x*.5),T(size.y*.5),T(size.z*.5)};
            const double mass = volume*mat.a[1];
            plate.mass = T(mass);
            plate.Izz = T(mass*(size.x*size.x+size.y*size.y)/12.);
            plate.nx = std::clamp(int(x.size())-1,4,32);
            plate.nz = std::clamp(int(z.size())-1,4,32);
            if (mat.b[0]>0) plate.free_rz = mat.b[2]<4;
            plate.validate();
        }
    };

    // Keep each external EID until after condensation and sorting. Element
    // and history blocks may appear in either order, even in separate files.
    void connectivity(Solid& e, int section) {
        auto* n=e.n;
        const int form=solid_sections.count(section) ? solid_sections.at(section) : 1;
        if (n[4]==n[5] && n[5]==n[6] && n[6]==n[7]) {
            // Both [a,b,c,d,d,d,d,d] and [a,b,c,c,d,d,d,d] occur.
            if (n[2]==n[3]) n[3]=n[4];
            else if (n[4] && std::find(n,n+4,n[4])==n+4)
                throw std::runtime_error("Invalid five-node solid");
            e.form=form==13 ? SolidForm::Tet4_NodalPressure : SolidForm::Tet4_1Pt;
        } else if (n[4]==n[5] && n[6]==n[7]) {
            const int wedge[]={n[0],n[3],n[4],n[1],n[2],n[6]};
            std::copy_n(wedge,6,n);
            e.form=SolidForm::Wedge6_2Pt;
        } else if (n[2]==n[3] && n[6]==n[7]) {
            const int wedge[]={n[0],n[1],n[2],n[4],n[5],n[6]};
            std::copy_n(wedge,6,n);
            e.form=SolidForm::Wedge6_2Pt;
        } else {
            e.form=form==2 ? SolidForm::Hex8_8Pt : SolidForm::Hex8_1Pt;
        }
        const int count=solid_corners(e.form);
        Vec<double> p[8];
        for (int j=0; j<count; ++j) {
            n[j]=lookup(node_ids,n[j],"node");
            if (!inspect_geometry && std::find(n,n+j,n[j])!=n+j) throw std::runtime_error("Repeated solid corner");
            p[j]=nodes[n[j]].x-nodes[n[0]].x;
        }
        // Inverted, eroded geometry contributes mass only. Do not reorder
        // its faces when transferring the topology to another stage.
        if (eroded_solids.count(e.eid) && inertia[0].count(e.eid)) return;
        if (!inspect_geometry && count==6 && !(solid_geometry(e.form,p).volume>0)) {
            std::swap(n[1],n[2]); std::swap(n[4],n[5]);
            std::swap(p[1],p[2]); std::swap(p[4],p[5]);
        }
        if (!inspect_geometry && !(solid_geometry(e.form,p).length>0))
            throw std::runtime_error("Invalid solid geometry, EID "+std::to_string(e.eid));
    }

    // Body IDs are resolved once, before adding any point or tributary mass.
    Table<int> master, body_index;
    std::vector<std::vector<int>> members;
    std::vector<Solid> rigid_solids;
    std::vector<Beam> rigid_beams;

    int root_pid(int pid) const {
        for (std::size_t i=0; i<=master.size(); ++i) {
            const auto it=master.find(pid);
            if (it==master.end()) return pid;
            pid=it->second;
        }
        throw std::runtime_error("Cyclic rigid body merge");
    }

    int body(int pid) const {
        return lookup(body_index,root_pid(pid),"rigid body");
    }

    unsigned char constraints(const Card& b) {
        if (b[0]==0) return 0;
        where=b.source;
        if (b[0]!=1) throw std::runtime_error("Only global rigid SPC is supported");
        return rigid_locks(integer(b[1]),integer(b[2]));
    }

    // Resolve these connectivities before compacting either node space.
    // A discrete support needs its DOFs even if it has no tributary mass.
    void partition_surfaces_and_links(std::set<int>& rigid_pids) {
        std::size_t kept=0;
        for (auto e : shells) {
            if (deleted_parts.count(e.pid) || deleted_shells.count(e.eid)) continue;
            where=e.source;
            const auto& p=lookup(parts,e.pid,"shell part");
            const auto& sec=lookup(shell_sections,p.section,"shell section");
            const bool rigid=lookup(materials,p.mid,"shell material").kind==Kind::Rigid;
            if (stacks.count(e.pid) && std::any_of(e.thickness.begin(),e.thickness.end(),
                                                   [&](double h){ return h!=0.; }))
                throw std::runtime_error("Composite shell thickness comes from its layers");
            // ESORT=1 and the default both promote a repeated fourth corner
            // to the C0 triangle. ELFORM=4 also accepts three explicit NIDs.
            if (sec.header[1]==4) e.count=3;
            for (int j=0; j<e.count; ++j) {
                const int n=lookup(node_ids,e.n[j],"shell node");
                if (!inspect_geometry && std::find(e.n,e.n+j,n)!=e.n+j)
                    throw std::runtime_error("Repeated shell corner");
                e.n[j]=n;
                if (!rigid) nodes[n].beam=0;
            }
            if (e.count==3) e.n[3]=e.n[2];
            if (rigid) {
                rigid_pids.insert(e.pid);
                rigid_shells.push_back(e);
            } else shells[kept++]=e;
        }
        shells.resize(kept);
        kept=0;
        for (auto e : discretes) {
            if (deleted_parts.count(e.pid)) continue;
            where=e.source;
            e.a=lookup(node_ids,e.a,"discrete node");
            e.b=lookup(node_ids,e.b,"discrete node");
            nodes[e.a].beam=nodes[e.b].beam=0;
            discretes[kept++]=e;
        }
        discretes.resize(kept);
        for (const auto& m : masses) {
            if (deleted_parts.count(m.pid)) continue;
            where=m.source;
            auto add=[&](int nid) {
                const int n=lookup(node_ids,nid,"mass node");
                nodes[n].beam=0;
                model.point_masses.push_back({n,T(m.value),m.pid});
                model.point_mass_ids.push_back(m.eid);
            };
            if (m.set) {
                for (int nid : lookup(node_sets,m.id,"mass node set")) add(nid);
            } else add(m.id);
        }
        info.shell_count=shells.size();
        info.rigid_shell_count=rigid_shells.size();
        info.discrete_count=discretes.size();
        info.mass_count=model.point_masses.size();
    }

    // M3c searches only the upper skin of the entire deformable solid mesh.
    // Restrict that shortcut to its original rectangular +Y platen and Y
    // actuator. A free drop, mixed pair, or another interface needs 3D search.
    int legacy_plate(const std::set<int>& rigid_pids, PlateMesh& plate) {
        if (model.contacts.size()!=1 || rigid_pids.size()!=1 || rigid_solids.empty() ||
            !rigid_shells.empty() || !rigid_beams.empty() || !cnrbs.empty() ||
            !velocities.empty() || solids.empty() || !shells.empty()) return 0;
        const auto& c=model.contacts.front();
        if (!c.automatic || c.kind!=ContactKind::Surface || c.bt>0 || c.dt<model.cfg.tend ||
            c.sst || c.mst || c.dc || c.sfs!=1 || c.sfm!=1 || c.sboxid || c.mboxid) return 0;
        const int pid=*rigid_pids.begin();
        auto only=[&](int id,int type,int part) {
            if (type==3) return id==part;
            if (type!=2) return false;
            const auto it=part_sets.find(id);
            return it!=part_sets.end() && it->second.size()==1 && it->second.front()==part;
        };
        const int target=solids.front().pid;
        if (!((only(c.ssid,c.sstyp,pid) && only(c.msid,c.mstyp,target)) ||
              (only(c.msid,c.mstyp,pid) && only(c.ssid,c.sstyp,target)))) return 0;
        bool push=false;
        for (const auto& bc : boundaries) {
            const auto& a=bc.data;
            if (!bc.rigid || a[0]!=pid) continue;
            if (a[1]==2) push=true;
            else {
                const auto& motion=lookup(curves,integer(a[3]),"plate curve");
                for (auto p : motion) if (p.value!=0) return 0;
            }
        }
        for (const auto& a : rigid_loads) if (a[0]==pid) {
            if (a[1]==2) push=true;
            else if (a[1]<4) return 0;
        }
        if (!push) return 0;
        for (const auto& e : rigid_solids) {
            if (solid_corners(e.form)!=8) return 0;
            Vec<double> p[8]{};
            for (int a=0; a<8; ++a) p[a]=nodes[e.n[a]].x;
            plate.add(p);
        }
        const auto size=plate.hi-plate.lo;
        if (std::abs(size.x*size.y*size.z-plate.volume)>1.e-6*plate.volume) return 0;
        const double eps=1.e-6*std::max(size.x,std::max(size.y,size.z));
        for (const auto& e : solids) {
            if (e.pid!=target) return 0;
            for (int a=0; a<solid_corners(e.form); ++a)
                if (nodes[e.n[a]].x.y>plate.lo.y+eps) return 0;
        }
        model.plate_is_slave=only(c.ssid,c.sstyp,pid);
        return pid;
    }

    static void validate_jc_history(const T* h) {
        if (h[0]<0 || h[1]<0 || h[3]<0)
            throw std::runtime_error("Invalid MAT_015 initial history");
    }

    static void validate_gradient(const T* h) {
        double f[9]{};
        std::copy_n(h,9,f);
        const double j=rubber_detail::determinant(f);
        if (!(j>0 && std::isfinite(j)))
            throw std::runtime_error("Invalid deformation gradient history");
    }

    void bind_solid_history(int index,int nh,State<T>& h) {
        const auto& cell=solids[index];
        const auto& cfg=model.solid_materials.empty() ? model.cfg : model.solid_materials[cell.material];
        const int width=cfg.history_size();
        const auto it=solid_ext.find(cell.eid);
        const bool extended=it!=solid_ext.end();
        // A stress-only card is a valid cold start, including on mixed
        // meshes. A non-empty extension must match its material exactly.
        const int legacy=cfg.material==MaterialModel::KCConcrete ? 8 :
                         cfg.material==MaterialModel::CSCM ? 28 :
                         cfg.material==MaterialModel::J2Plastic ? 5 : 0;
        if (!extended && (!width || nh==legacy)) return;
        if (!width || nh!=legacy+width) throw std::runtime_error("NHISV and solid material differ");
        const int count=std::max(1,solid_extra_ips(cell.form));
        const auto points=solid_points.find(cell.eid);
        const int stored=points==solid_points.end() ? 1 : int(points->second.size());
        const bool five=!legacy && (nh==5 || nh==8);
        const int tail=width-(five ? 5 : 0);
        if ((stored!=1 && stored!=count) || (extended ? int(it->second.size()) : 0)!=stored*tail)
            throw std::runtime_error("Inconsistent solid point histories");
        auto& dest=model.initial_solid_ext[index];
        dest.resize(count*width);
        for (int j=0; j<count; ++j) {
            const int src=stored==1 ? 0 : j;
            T* out=dest.data()+width*j;
            if (five) {
                auto& state=stored==1 ? h : points->second[src];
                for (int k=0; k<5; ++k) out[k]=state.back[k<2 ? k : k+1];
                if (stored>1) std::fill_n(state.back,6,T(0));
            }
            if (tail) std::copy_n(it->second.data()+src*tail,tail,out+width-tail);
            if (cfg.material==MaterialModel::JohnsonCook) validate_jc_history(out);
            if (finite_solid(cfg.material)) validate_gradient(out);
            if (cfg.material>=MaterialModel::SoilFoam && cfg.material<=MaterialModel::GeologicCap) {
                const bool foam=cfg.material==MaterialModel::SoilFoam;
                const bool cap=cfg.material==MaterialModel::GeologicCap;
                if (out[foam || cap ? 1 : 0]<0 || (foam && out[0]<0) || (cap && out[2]<0))
                    throw std::runtime_error("Invalid initial soil history");
            }
            if (cfg.eos_model()!=EosModel::None && (out[width-1]<=0 || out[width-2]>0))
                throw std::runtime_error("Invalid EOS volume history");
        }
        if (five) std::fill_n(h.back,6,T(0));
        if (extended) solid_ext.erase(it);
    }

    int partition() {
        for (const auto& h : early_stress) {
            where=h.source;
            const auto it=solid_ids.find(h.eid);
            if (it!=solid_ids.end()) import_solid(it->second,h);
        }
        std::map<std::array<int,3>,int> material_index;
        std::set<int> rigid_pids;
        std::size_t kept=0;
        for (auto& e : solids) {
            if (deleted_parts.count(e.pid) || deleted_solids.count(e.eid)) continue;
            where=e.source;
            const auto& part=lookup(parts,e.pid,"part");
            where=part.source;
            const bool thermal_only=model.multiphysics.soln==1 && !materials.count(part.mid);
            const bool rigid=!thermal_only && lookup(materials,part.mid,"material").kind==Kind::Rigid;
            where=e.source;
            connectivity(e,part.section);
            if (rigid) {
                rigid_pids.insert(e.pid);
                rigid_solids.push_back(e);
                continue;
            }
            const auto inserted=material_index.emplace(std::array<int,3>{thermal_only ? -e.pid : part.mid,
                                                       part.hg,part.eosid},
                                                       int(model.solid_materials.size()));
            if (inserted.second) {
                if (thermal_only) {
                    // The common mesh stores physical inertia even when no
                    // constitutive law is needed by a SOLN=1 deck.
                    auto law=model.cfg;
                    law.rho=thermal_part(e.pid).rho;
                    model.solid_materials.push_back(std::move(law));
                } else model.solid_materials.push_back(solid_material(part));
            }
            e.material=inserted.first->second;
            for (int a=0; a<solid_corners(e.form); ++a) nodes[e.n[a]].solid=0;
            solids[kept++]=e;
        }
        solids.resize(kept);
        if (!model.solid_materials.empty()) model.cfg=model.solid_materials.front();
        // Existing single-material callers override m.cfg directly.
        if (model.solid_materials.size()==1) model.solid_materials.clear();
        const auto order=[](const Solid& a, const Solid& b) {
            return a.form!=b.form ? a.form<b.form : a.material<b.material;
        };
        if (!std::is_sorted(solids.begin(),solids.end(),order))
            std::stable_sort(solids.begin(),solids.end(),order);
        if (!model.initial_solid_alive.empty()) {
            const auto states=std::move(model.initial_solid_data);
            const auto alive=std::move(model.initial_solid_alive);
            model.initial_solid_data.assign(kept,{});
            model.initial_solid_alive.assign(kept,1);
            for (std::size_t e=0; e<kept; ++e) {
                const auto old=std::size_t(solid_ids.at(solids[e].eid));
                if (old>=alive.size() || alive[old]==2) {
                    // The dense preload array will be copied over all cells.
                    // Seed omitted EOS cells here, while we still know which
                    // zero stresses were explicitly supplied by the deck.
                    const auto& cfg=model.solid_materials.empty() ? model.cfg :
                                    model.solid_materials[solids[e].material];
                    if (cfg.eos_model()!=EosModel::None) {
                        const auto& eos=cfg.extended().eos;
                        const T p=T(eos.pressure(cfg.rho,eos.v0,eos.e0));
                        for (int j=0;j<3;++j) model.initial_solid_data[e].stress[j]=-p;
                    }
                    continue;
                }
                model.initial_solid_data[e]=states[old];
                model.initial_solid_alive[e]=static_cast<unsigned char>(alive[old]&1);
                const int nh=alive[old]>>2;
                if (nh>1) {
                    where=solids[e].source;
                    bind_solid_history(int(e),nh,model.initial_solid_data[e]);
                }
                ++info.imported_solid_stress_count;
            }
            if (!info.imported_solid_stress_count) {
                model.initial_solid_data.clear();
                model.initial_solid_alive.clear();
            }
        }
        solid_ids.clear();
        kept=0;
        for (std::size_t i=0; i<beams.size(); ++i) {
            auto& b=beams[i];
            if (deleted_parts.count(b.pid) || deleted_beams.count(b.eid)) continue;
            where=b.source;
            b.a=lookup(node_ids,b.a,"beam node");
            b.b=lookup(node_ids,b.b,"beam node");
            const auto& part=lookup(parts,b.pid,"beam part");
            where=part.source;
            if (lookup(materials,part.mid,"material").kind==Kind::Rigid) {
                rigid_pids.insert(b.pid);
                rigid_beams.push_back(b);
                continue;
            }
            nodes[b.a].beam=nodes[b.b].beam=0;
            beams[kept++]=b;
        }
        beams.resize(kept);
        partition_surfaces_and_links(rigid_pids);
        info.raw_node_count=nodes.size();
        info.deformable_solid_count=solids.size();
        info.rigid_solid_count=rigid_solids.size();
        info.beam_count=beams.size();
        info.rigid_beam_count=rigid_beams.size();
        if (solids.empty() && beams.empty() && rigid_solids.empty() && rigid_beams.empty() &&
            shells.empty() && rigid_shells.empty() && discretes.empty() && model.point_masses.empty())
            throw std::runtime_error("No active elements");

        PlateMesh plate;
        const int plate_pid=legacy_plate(rigid_pids,plate);
        bool coupled=false;
        if (plate_pid) {
            where=contact_sources.front();
            const auto& c=model.contacts.front();
            model.plate.mu=T(c.fs);
            model.plate.vdc=T(c.vdc);
            model.plate.sofscl=T(c.sofscl);
            plate.finish(model.plate,materials.at(parts.at(plate_pid).mid));
            model.contact=true;
            model.plate_contact_id=c.id;
            model.contacts.clear();
            // Keep the existing plate integrator for its supported Y/RZ
            // contact problem. Never discard other forces or attachments.
            for (const auto& e : rigid_solids) {
                for (int a=0; a<8; ++a) {
                    const auto& node=nodes[e.n[a]];
                    if (node.solid>=0 || node.beam>=0) coupled=true;
                }
            }
            for (const auto& a : rigid_loads) if (a[0]==plate_pid) coupled=true;
            for (const auto& a : extra_nodes) if (a[0]==plate_pid) coupled=true;
            for (const auto& a : extra_sets) if (a[0]==plate_pid) coupled=true;
            for (const auto& bc : boundaries) {
                const auto& a=bc.data;
                if (!bc.rigid || a[0]!=plate_pid) continue;
                if (a[2]==1 || a[7]>0 || (a[6]>0 && a[6]<model.cfg.tend)) coupled=true;
            }
            if (!node_loads.empty() || !face_cards.empty()) coupled=true;
            if (!coupled) rigid_pids.erase(plate_pid);
        }
        for (const auto& c : cnrbs) {
            where=c.first.source;
            const int pid=integer(c.first[0]);
            if (pid<=0 || pid==plate_pid || !rigid_pids.insert(pid).second)
                throw std::runtime_error("Invalid or duplicate CNRB PID");
            for (int nid : lookup(node_sets,integer(c.first[2]),"CNRB node set")) {
                auto& n=nodes[lookup(node_ids,nid,"rigid node")];
                if (n.solid<0) n.beam=0;
            }
        }
        for (const auto& pair : rigid_merges) {
            where=pair.source;
            const int parent=integer(pair[0]), child=integer(pair[1]);
            if (!rigid_pids.count(parent) || !rigid_pids.count(child) ||
                !master.emplace(child,parent).second)
                throw std::runtime_error("Invalid rigid master or slave");
        }
        for (int pid : rigid_pids) {
            if (root_pid(pid)!=pid) continue;
            body_index.emplace(pid,int(model.rigid_bodies.size()));
            auto& spec=model.rigid_bodies.emplace_back();
            spec.pid=pid;
            if (parts.count(pid) && materials.at(parts.at(pid).mid).kind==Kind::Rigid)
                spec.locks=constraints(materials.at(parts.at(pid).mid).b);
        }
        if (coupled) model.contact_body=body(plate_pid);
        return plate_pid;
    }

    void mesh() {
        auto& m = model.solid;
        const int es = int(solids.size());
        for (auto& n : nodes) {
            const Vec<T> x{T(n.x.x),T(n.x.y),T(n.x.z)};
            if (n.solid>=0) {
                n.solid = m.node_count();
                m.X0.push_back(x.x); m.Y0.push_back(x.y); m.Z0.push_back(x.z);
            }
            if (n.beam>=0) {
                n.beam = int(model.beam_x.size());
                model.beam_x.push_back(x);
                if (n.solid>=0) model.shared_nodes.push_back({n.solid,n.beam});
            }
        }
        for (auto& p : model.point_masses) p.node=nodes[p.node].beam;
        if (!es) return;
        const int ns = m.node_count();
        m.bc.resize(ns);
        m.nodes.assign(8*es,-1);
        model.solid_part_id.reserve(es);
        for (int e=0; e<es; ++e) {
            model.solid_part_id.push_back(solids[e].pid);
            model.solid_ids.push_back(solids[e].eid);
            if (!model.solid_materials.empty()) model.solid_material_id.push_back(solids[e].material);
            m.forms.push_back(solids[e].form);
            for (int j=0; j<solid_corners(solids[e].form); ++j) {
                const int n = nodes[solids[e].n[j]].solid;
                m.nodes[j*es+e] = n;
            }
        }
        if (std::all_of(m.forms.begin(),m.forms.end(),[](SolidForm f){ return f==SolidForm::Hex8_1Pt; }))
            m.forms.clear();
        m.build_adjacency();
        m.validate();
    }

    BeamMaterial<T> steel_material(const Part& part) {
        const int mid=part.mid;
        const auto& mat=lookup(materials,mid,"material");
        where=mat.a.source;
        SolverConfig law;
        law.young=mat.a[2];
        if (mat.kind==Kind::JohnsonCook) johnson_cook(law,part);
        else steel(mat,law);
        law.validate();
        auto b=beam_material<T>(mat,law);
        if (!beam_strength.count(mid))
            beam_strength[mid]={law.src,law.srp,
                structural_detail::append(model.beam_tables,law.hardening),
                structural_detail::append(model.beam_tables,law.rate)};
        b.dynamic=beam_strength.at(mid);
        return b;
    }

    template<class U>
    void integrate_section(BeamMaterial<U>& b, const BeamRule& rule) {
        where=rule.header.source;
        const auto& d=rule.dims;
        const int type=integer(rule.header[3]);
        if (!type) {
            // The manual rule is normalized to the TS1 x TT1 bounding box.
            // RA is the material fraction, WF is relative to the net area.
            b.A=b.b*b.h*U(scale(rule.header[2]));
            for (const auto& p : rule.fibers) {
                where=p.source;
                if (p[3] || std::abs(p[0])>1. || std::abs(p[1])>1. || p[2]<=0)
                    throw std::runtime_error("Expected normalized single-material beam fibers");
                b.fibers[b.nfiber++]={b.A*U(p[2]),b.b*U(.5*p[0]),b.h*U(.5*p[1])};
            }
            return;
        }
        // Integrate each non-overlapping flange and web with a 2x2 Gauss
        // rule. This preserves both bending inertias even for thin walls.
        const double width=d[0], tf=d[1], depth=d[2], tw=d[3], web=depth-2*tf;
        if (!(width>(type==1 ? tw : 2*tw) && tf>0 && tw>0 && web>0))
            throw std::runtime_error("Invalid I/box beam dimensions");
        b.b=U(width);
        b.h=U(depth);
        auto rect=[&](double w,double h,double y,double z) {
            const double g=.5/std::sqrt(3.);
            for (int j=0; j<4; ++j) {
                const U a=U(.25*w*h);
                b.fibers[b.nfiber++]={a,U(y+(j&2 ? g : -g)*w),U(z+(j&1 ? g : -g)*h)};
                b.A+=a;
            }
        };
        rect(width,tf,0,.5*(depth-tf));
        rect(width,tf,0,-.5*(depth-tf));
        if (type==1) {
            rect(tw,web,0,0);
            b.J=U((2*width*tf*tf*tf+web*tw*tw*tw)/3.);
        } else {
            rect(tw,web,.5*(width-tw),0);
            rect(tw,web,-.5*(width-tw),0);
            const double a=(width-tw)*(depth-tf);
            b.J=U(2*a*a/((width-tw)/tf+(depth-tf)/tw));
        }
    }

    template<class U>
    void section_properties(BeamMaterial<U>& b, const Section& sec) {
        const auto& a=sec.header;
        const auto& d=sec.data;
        where=a.source;
        b.elform=integer(a[1]);
        if (b.elform==1 || b.elform==2) b.shrf=U(scale(a[2]));
        if (b.elform==1) {
            // Older compact rebar decks supplied only a diameter. A full
            // card uses CST=0 for a rectangle and CST=1 for a tube.
            b.cst=(a.count<5 && !d[2] && a[3]>=0) ? 1 : integer(a[4]);
            if (a[3]<0 || b.cst==0) {
                b.b=U(d[0]);
                b.h=U(d[2]);
                if (a[3]<0) integrate_section(b,lookup(rules,integer(-a[3]),"beam integration"));
                else set_rectangular_quadrature(b,integer(a[3]));
            } else {
                b.D=U(d[0]);
                b.inner=U(d[2]);
            }
        } else if (b.elform==2) {
            b.A=U(d[0]); b.Iss=U(d[1]); b.Itt=U(d[2]); b.J=U(d[3]);
        } else if (b.elform==3) b.A=U(d[0]);
        else {
            // R12 discrete beam: VOL, INER, CID, CA, OFFSET. Keep VOL
            // separate from CA, including the compact one-field variant.
            b.A=U(d[3]>0 ? d[3] : d[0]);
            b.volume=U(d[0]>0 ? d[0] : 0);
        }
        b.validate();
    }

    SectionLaw section_law(int mid) const {
        const auto it=erosion.find(mid);
        return {johnson.at(mid),it==erosion.end() ? Erosion{} : it->second};
    }

    void make_beams() {
        model.beams.reserve(beams.size());
        model.beam_ids.reserve(beams.size());
        model.beam_part_id.reserve(beams.size());
        Table<BeamMaterial<T>> by_part;
        for (const auto& raw : beams) {
            where=raw.source;
            const auto& part = lookup(parts,raw.pid,"beam part");
            where=part.source;
            if (!by_part.count(raw.pid)) {
                const auto& mat=lookup(materials,part.mid,"material");
                const auto& sec=lookup(beam_sections,part.section,"beam section");
                BeamMaterial<T> b;
                if (sec.header[1]==6) {
                    if (mat.kind!=Kind::Cable) throw std::runtime_error("ELFORM=6 requires MAT_071");
                    const auto& a=mat.a;
                    where=a.source;
                    b.rho=T(a[1]); b.E=T(a[2]);
                    if (a[3]>0) b.cable=structural_detail::append(model.beam_tables,curve(a[3]));
                    b.f0=T(a[4]); b.tmax=T(a[5]); b.tramp=T(a[6]); b.lread=T(a[7]);
                } else b=steel_material(part);
                section_properties(b,sec);
                by_part.emplace(raw.pid,b);
            }
            BeamElement<T> b{nodes[raw.a].beam,nodes[raw.b].beam,by_part.at(raw.pid)};
            if (raw.guide>0 && !b.mat.axial()) {
                where=raw.source;
                const auto x = nodes[raw.a].x;
                const auto guide = nodes[lookup(node_ids,raw.guide,"beam director")].x-x;
                const auto chord = nodes[raw.b].x-x;
                const auto z = cross(chord,guide);
                if (dot(z,z)>1e-12*dot(chord,chord)*dot(guide,guide))
                    b.orient = {T(guide.x),T(guide.y),T(guide.z)};
            }
            if (johnson.count(part.mid)) model.beam_jc.emplace(int(model.beams.size()),section_law(part.mid));
            model.beams.push_back(b);
            model.beam_ids.push_back(raw.eid);
            model.beam_guide_ids.push_back(raw.guide);
            model.beam_part_id.push_back(raw.pid);
        }
    }

    void finish_histories() {
        // Sorting by topology/material has completed. Translate external
        // EIDs just once, independently of the order of include files.
        auto flags=[](const auto& ids,const auto& erased,auto& alive) {
            if (erased.empty()) return;
            if (alive.empty()) alive.assign(ids.size(),1);
            for (std::size_t i=0; i<ids.size(); ++i)
                if (erased.count(ids[i])) alive[i]=0;
        };
        flags(model.solid_ids,eroded_solids,model.initial_solid_alive);
        flags(model.beam_ids,eroded_beams,model.initial_beam_alive);
        flags(model.shell_ids,eroded_shells,model.initial_shell_alive);
        const auto restore_mass=[&](int kind,const auto& ids,auto& mass,auto& factor) {
            const auto& values=inertia[kind];
            if (values.empty()) return;
            if (values.size()!=ids.size()) throw std::runtime_error("Inconsistent restart inertia count");
            for (int id : ids) {
                const auto& entry=lookup(values,id,"restart inertia");
                mass.push_back(entry.first);
                factor.push_back(entry.second);
            }
        };
        restore_mass(0,model.solid_ids,model.restart_solid_mass,model.restart_solid_scale);
        restore_mass(1,model.beam_ids,model.restart_beam_mass,model.restart_beam_scale);
        restore_mass(2,model.shell_ids,model.restart_shell_mass,model.restart_shell_scale);
        if (!solid_points.empty()) {
            auto& ip=model.initial_solid_ip_data;
            for (std::size_t e=0; e<solids.size(); ++e) {
                const int count=solid_extra_ips(solids[e].form);
                auto it=solid_points.find(solids[e].eid);
                if (it!=solid_points.end()) {
                    const auto& points=it->second;
                    if (int(points.size())!=count) throw std::runtime_error("NINT and solid formulation differ");
                    ip.insert(ip.end(),points.begin(),points.end());
                    solid_points.erase(it);
                } else if (count) {
                    State<T> h{};
                    if (!model.initial_solid_data.empty()) h=model.initial_solid_data[e];
                    h.ie/=count;
                    ip.insert(ip.end(),count,h);
                }
            }
        }
        for (const auto& a : beam_stress)
            if (!beam_ids.count(a.first) && !deleted_beams.count(a.first)) {
                where=a.second.source;
                throw std::runtime_error("Unknown beam stress EID");
            }
        if (!beam_stress.empty()) for (std::size_t e=0; e<beams.size(); ++e) {
            auto& b=model.beams[e];
            auto& s=model.initial_beam_data.emplace_back(
                make_beam_state(b,model.beam_x[b.b]-model.beam_x[b.a]));
            const auto it=beam_stress.find(beams[e].eid);
            if (it==beam_stress.end()) continue;
            const auto& h=it->second;
            where=h.source;
            ++info.imported_beam_stress_count;
            if (h.axial!=b.mat.axial() || (!h.axial && h.npts!=b.mat.fiber_count()))
                throw std::runtime_error("NPTS and beam formulation differ");
            const auto extra=beam_ext.find(beams[e].eid);
            if (extra!=beam_ext.end()) {
                if (!model.beam_jc.count(int(e))) throw std::runtime_error("NHISV and beam material differ");
                auto& v=extra->second;
                for (int j=0; j<b.mat.fiber_count(); ++j) validate_jc_history(v.data()+5*j);
                model.initial_beam_ext.emplace(int(e),std::move(v));
            }
            if (h.axial) {
                const auto& v=h.data;
                const bool cable=b.mat.elform==6;
                if ((!cable && v[6]<0) || (v.size()>7 && !(v[8]>0)))
                    throw std::runtime_error("Invalid axial beam history");
                const T stress=T(cable ? v[0]/b.mat.A : v[0]);
                auto& f=s.fiber[0];
                f.stress.x=stress;
                f.epsp=cable ? T(0) : T(v[6]);
                if (v.size()>7) {
                    f.back.x=T(v[7]);
                    s.reference=T(v[8]);
                }
                if (cable) {
                    // A cable is a total-strain law. Freeze the attained
                    // prestress ramp and retain the original rest length.
                    const T eps=(s.length-s.reference)/s.reference;
                    const T sigma=b.mat.cable.begin==b.mat.cable.end ? b.mat.E*eps :
                        T(b.mat.cable.value(model.beam_tables.data(),eps));
                    if (stress>0 || b.mat.tramp>0 || v.size()==7)
                        b.mat.f0=std::max(T(0),(stress-sigma)*b.mat.A);
                    b.mat.tramp=0;
                }
            } else if (const auto* error=beam_detail::import_state(s,h.data.data(),h.npts))
                throw std::runtime_error(error);
        }
        for (const auto& a : shell_stress)
            if (!shell_eids.count(a.first) && !deleted_shells.count(a.first)) {
                where=a.second.source;
                throw std::runtime_error("Unknown shell stress EID");
            }
        if (!shell_stress.empty()) {
            model.initial_shell_data.resize(shells.size());
            for (std::size_t i=0; i<shells.size(); ++i) {
                const auto it=shell_stress.find(shells[i].eid);
                if (it==shell_stress.end()) continue;
                const auto& h=it->second;
                where=h.source;
                ++info.imported_shell_stress_count;
                const auto& e=model.shells[i];
                Vec<T> x[4]{};
                for (int j=1; j<e.count; ++j)
                    x[j]=model.beam_x[e.node[j]]-model.beam_x[e.node[0]];
                const shell_detail::Geometry<T> g(x,e.count);
                if (!(g.area>0)) throw std::runtime_error("Degenerate shell");
                auto& state=model.initial_shell_data[i];
                state=h.state;
                state.area=g.area;
                const auto extra=shell_ext.find(shells[i].eid);
                const int width=shell_history_width(model,int(i));
                if ((extra!=shell_ext.end() && int(extra->second.size())!=h.nip*width) ||
                    (width>=9 && (extra==shell_ext.end() || h.nip!=e.nip)))
                    throw std::runtime_error("NHISV and shell material differ");
                // Ply state, damage flags and finite deformation gradients
                // cannot be interpolated from a different integration rule.
                if (width>=9) {
                    for (int j=0;j<e.nip;++j)
                        if (std::abs(shell_rule(model,int(i),j).z-h.z[j])>1.e-8)
                            throw std::runtime_error("Incompatible shell layer positions");
                    auto& raw=extra->second;
                    if (width==Laminate::slots) {
                        for (int j=0;j<e.nip;++j) {
                            const T* v=raw.data()+width*j;
                            for (const auto k:{ply_detail::ef_t,ply_detail::ef_c,ply_detail::em_t,
                                              ply_detail::em_c,ply_detail::shear_failed,ply_detail::dead})
                                if (v[k]!=0 && v[k]!=1)
                                    throw std::runtime_error("Invalid ply failure flag");
                            if (j<9) state.ip[j]=ply_point<T>({v,1});
                        }
                        state.ip[0].back[0]=h.reference_step;
                    } else {
                        const auto& r=g.frame;
                        for (int j=0;j<e.nip;++j) {
                            validate_gradient(raw.data()+width*j);
                            rotate_tensor(state.ip[j].stress,r.x,r.y,r.z);
                        }
                    }
                    model.initial_shell_ext.emplace(int(i),std::move(raw));
                    continue;
                }
                for (int j=0; j<e.nip; ++j) {
                    // Interpolate imported layers in zeta. Clamp outside
                    // their interval, including uniform one-layer input.
                    const double z=shell_detail::layer(e.nip,j,e.lobatto).z;
                    int b=0;
                    while (b<h.nip-1 && h.z[b]<z) ++b;
                    const int a=b ? b-1 : b;
                    double w=a==b ? 0. : std::clamp((z-h.z[a])/(h.z[b]-h.z[a]),0.,1.);
                    if (std::abs(z-h.z[a])<1.e-8) w=0.;
                    if (std::abs(z-h.z[b])<1.e-8) w=1.;
                    if (extra!=shell_ext.end()) {
                        const auto& raw=extra->second;
                        auto& v=model.initial_shell_ext[int(i)];
                        for (int k=0; k<5; ++k) v.push_back(T((1-w)*raw[5*a+k]+w*raw[5*b+k]));
                        validate_jc_history(v.data()+5*j);
                    }
                    auto& p=state.ip[j];
                    const auto& lo=h.state.ip[a];
                    const auto& hi=h.state.ip[b];
                    p.epsp=T((1-w)*lo.epsp+w*hi.epsp);
                    for (int k=0; k<6; ++k) {
                        p.stress[k]=T((1-w)*lo.stress[k]+w*hi.stress[k]);
                        p.back[k]=T((1-w)*lo.back[k]+w*hi.back[k]);
                    }
                    const auto& r=g.frame;
                    rotate_tensor(p.stress,r.x,r.y,r.z);
                    rotate_tensor(p.back,r.x,r.y,r.z);
                }
            }
        }
        if (!discrete_history.empty()) {
            model.initial_discrete_plastic.resize(discretes.size());
            for (std::size_t i=0; i<discretes.size(); ++i) {
                const auto it=discrete_history.find(discretes[i].eid);
                if (it==discrete_history.end()) continue;
                auto& d=model.discrete[i];
                d.offset=it->second.extension;
                model.initial_discrete_plastic[i]=it->second.plastic;
                if (d.kind==3 || d.kind==6 || d.kind==7) {
                    if (!it->second.has_force) throw std::runtime_error("Missing spring restart force");
                    d.restarted=true;
                    d.start_force=it->second.force;
                }
            }
        }
    }

    double thickness(const Shell& e, const Section& sec) const {
        double sum=0;
        for (int j=0; j<e.count; ++j) {
            // At the one in-plane station h is the corner average.
            const double t=e.thickness[j] ? e.thickness[j] : e.thickness[0] ? e.thickness[0] :
                           sec.data[j] ? sec.data[j] : sec.data[0];
            if (!(t>0)) throw std::runtime_error("Missing or invalid shell thickness");
            sum+=t;
        }
        return sum/e.count;
    }

    void make_shells() {
        Table<ShellElement<T>> by_part;
        model.shells.reserve(shells.size());
        for (const auto& raw : shells) {
            const auto& p=parts.at(raw.pid);
            const auto& sec=shell_sections.at(p.section);
            const auto it=by_part.try_emplace(raw.pid);
            if (it.second) {
                auto& e=it.first->second;
                if (rubbers.count(p.mid)) {
                    SolverConfig cfg;
                    finite_law(cfg,materials.at(p.mid));
                    e.mat.E=T(cfg.young); e.mat.nu=T(cfg.poisson); e.mat.rho=T(cfg.rho);
                    e.mat.validate();
                } else if (!plies.count(p.mid)) e.mat=steel_material(p);
                e.lobatto=info.intgrd==1;
                where=sec.header.source;
                if (sec.header[2]) e.shrf=T(sec.header[2]);
                if (sec.header[3]) e.nip=integer(sec.header[3]);
                if (!(e.shrf>0 && (plies.count(p.mid) || (e.nip>=2 && e.nip<=9))))
                    throw std::runtime_error("Expected SHRF>0 and 2..9 shell integration points");
                if (p.hg || hourglass.size()==1) {
                    const auto& a=hourglass.size()==1 && (!p.hg || hourglass.count(0)) ?
                        hourglass.begin()->second : lookup(hourglass,p.hg,"shell hourglass");
                    if (a[1]) e.ihq=integer(a[1]);
                    if (a[2]) e.qh=T(a[2]);
                }
            }
            where=raw.source;
            auto e=it.first->second;
            const int index=int(model.shells.size());
            if (plies.count(p.mid)) {
                auto& l=model.laminates[index];
                if (stacks.count(raw.pid)) l=laminates.at(raw.pid);
                else l.add(p.mid,thickness(raw,sec),materials.at(p.mid).c[6],plies.at(p.mid));
                set_laminate(e,l);
            } else {
                e.h=T(thickness(raw,sec));
                if (rubbers.count(p.mid)) model.shell_rubber.emplace(index,rubbers.at(p.mid));
            }
            e.count=raw.count;
            for (int a=0; a<4; ++a) e.node[a]=nodes[raw.n[a]].beam;
            if (johnson.count(p.mid)) model.shell_jc.emplace(index,section_law(p.mid));
            model.shells.push_back(e);
            model.shell_ids.push_back(raw.eid);
            model.shell_part_id.push_back(raw.pid);
        }
    }

    void make_discrete() {
        Table<DiscreteElement<T>> by_part;
        model.discrete.reserve(discretes.size());
        auto pack=[&](double id) { return structural_detail::append(model.beam_tables,curve(id)); };
        for (const auto& raw : discretes) {
            where=raw.source;
            const auto it=by_part.try_emplace(raw.pid);
            if (it.second) {
                auto& e=it.first->second;
                const auto& p=lookup(parts,raw.pid,"discrete part");
                const auto& sec=lookup(discrete_sections,p.section,"discrete section");
                where=sec.header.source;
                e.dro=integer(sec.header[1]);
                if (e.dro<0 || e.dro>3) throw std::runtime_error("Expected DRO=0..3");
                const auto& mat=lookup(materials,p.mid,"discrete material");
                const auto& a=mat.a;
                where=a.source;
                if (mat.kind==Kind::S01 || mat.kind==Kind::S02) {
                    e.kind=mat.kind==Kind::S01 ? 1 : 2;
                    e.k=T(a[1]);
                } else if (mat.kind==Kind::S03) {
                    e.kind=3;
                    e.k=T(a[1]); e.kt=T(a[2]); e.fy=T(a[3]);
                } else if (mat.kind==Kind::S06) {
                    e.kind=6;
                    e.curve=pack(a[1]);
                    e.unloading=pack(a[2]);
                    e.beta=T(a[3]); e.tyi=T(a[4]); e.cyi=T(a[5]);
                } else if (mat.kind==Kind::S07) {
                    e.kind=7;
                    e.k=T(a[1]); e.ki=T(a[2]); e.beta=T(a[3]);
                    if (a[4]) e.tc=T(a[4]);
                    e.fc=T(a[5]); e.continuous=a[6]!=0;
                } else if (mat.kind==Kind::S04) {
                    e.kind=4;
                    e.curve=pack(a[1]);
                    if (a[2]) e.rate_scale=pack(a[2]);
                } else if (mat.kind==Kind::S05) {
                    e.kind=5;
                    e.curve=pack(a[1]);
                } else if (mat.kind==Kind::S08) {
                    e.kind=8;
                    e.curve=pack(a[1]);
                    e.k=T(a[2]);
                    e.ctf=integer(scale(a[3]));
                } else throw std::runtime_error("Expected spring or damper material");
            }
            where=raw.source;
            if (raw.vid) throw std::runtime_error("Only VID=0 is supported for discrete elements");
            auto e=it.first->second;
            e.a=nodes[raw.a].beam;
            e.b=nodes[raw.b].beam;
            e.scale=T(raw.factor);
            e.pf=T(raw.preload);
            e.offset=T(raw.offset);
            model.discrete.push_back(e);
            model.discrete_ids.push_back(raw.eid);
            model.discrete_part_id.push_back(raw.pid);
        }
    }

    TimeCurve curve(double id, double factor=1.) const {
        auto c = lookup(curves,integer(id),"curve");
        if (c.empty()) throw std::runtime_error("Empty time curve");
        for (auto& p : c) p.value *= factor;
        return c;
    }

    static int rigid_axis(double value) {
        const int dof=integer(value);
        if (dof<1 || dof==4 || dof>7) throw std::runtime_error("Unexpected rigid DOF");
        return dof<4 ? dof-1 : dof-2;
    }

    double rigid_volume(const Solid& e) const {
        Vec<double> p[8]{};
        for (int j=0; j<solid_corners(e.form); ++j)
            p[j]=nodes[e.n[j]].x-nodes[e.n[0]].x;
        return solid_geometry(e.form,p).volume;
    }

    // Recover connectivity from the same indices used for the mass and
    // inertia reduction. A rigid part can share points with deformable cells.
    void output_meshes(int plate_pid) {
        std::vector<int> ids(nodes.size());
        for (const auto& entry : node_ids) ids[entry.second]=entry.first;
        model.solid_node_ids.resize(model.solid.X0.size());
        model.beam_node_ids.resize(model.beam_x.size());
        model.rigid_meshes.resize(model.rigid_bodies.size());
        for (std::size_t i=0; i<model.rigid_meshes.size(); ++i) {
            auto& mesh=model.rigid_meshes[i];
            mesh.pid=model.rigid_bodies[i].pid;
            mesh.node_ids.resize(model.rigid_bodies[i].points.size());
        }
        auto& plate=model.plate_mesh;
        plate.pid=plate_pid;
        Table<int> indices;
        auto emit=[&](int eid, int pid, int type, const int* corner, int n) {
            auto& mesh=pid==plate_pid ? plate : model.rigid_meshes[body(pid)];
            RigidCell cell{eid,pid,type,{}};
            cell.nodes.reserve(n);
            for (int j=0; j<n; ++j) {
                const int index=corner[j];
                if (pid==plate_pid) {
                    const auto insert=indices.emplace(index,int(plate.points.size()));
                    if (insert.second) {
                        plate.node_ids.push_back(ids[index]);
                        plate.points.push_back(nodes[index].x);
                    }
                    cell.nodes.push_back(insert.first->second);
                } else cell.nodes.push_back(nodes[index].point);
            }
            mesh.cells.push_back(std::move(cell));
        };
        for (const auto& e : rigid_solids) {
            const int n=solid_corners(e.form);
            emit(e.eid,e.pid,n==4 ? 10 : n==6 ? 13 : 12,e.n,n);
        }
        for (const auto& e : rigid_shells) emit(e.eid,e.pid,e.count==3 ? 5 : 9,e.n,e.count);
        for (const auto& e : rigid_beams) {
            const int ends[]={e.a,e.b};
            emit(e.eid,e.pid,3,ends,2);
        }
        for (std::size_t i=0; i<nodes.size(); ++i) {
            const auto& n=nodes[i];
            if (n.solid>=0) model.solid_node_ids[n.solid]=ids[i];
            if (n.beam>=0) model.beam_node_ids[n.beam]=ids[i];
            if (n.rigid>=0) model.rigid_meshes[n.rigid].node_ids[n.point]=ids[i];
            if (n.solid<0 && n.beam<0 && n.rigid<0 && !indices.count(int(i)))
                model.extra_nodes.emplace_back(ids[i],n.x);
        }
    }

    void make_rigid(int plate_pid) {
        const auto nbody=model.rigid_bodies.size();
        members.resize(nbody);
        // Aggregate duplicate corners, including nodes on a merged interface.
        std::vector<Table<int>> point_index(nbody);
        std::set<int> loaded;
        if (gravity_psid) {
            where=gravity_source;
            const auto& ids=lookup(part_sets,gravity_psid,"gravity part set");
            loaded.insert(ids.begin(),ids.end());
        }
        auto add_point=[&](int i,int pid,int n,double dm,double rotary=0) {
            auto& spec=model.rigid_bodies[i];
            const auto added=point_index[i].emplace(n,int(spec.points.size()));
            if (added.second) {
                nodes[n].rigid=i;
                nodes[n].point=int(spec.points.size());
                spec.points.push_back({nodes[n].x,0,0});
                members[i].push_back(n);
            }
            auto& pt=spec.points[added.first->second];
            pt.mass+=dm;
            pt.rotary+=rotary;
            if (!gravity_psid || loaded.count(pid)) pt.grav_mass+=dm;
        };
        for (const auto& e : rigid_solids) {
            if (e.pid==plate_pid) continue;
            where=e.source;
            const int i=body(e.pid), count=solid_corners(e.form);
            const double rho=materials.at(parts.at(e.pid).mid).a[1];
            const double dm=rigid_volume(e)*rho/count;
            if (!(dm>0 && std::isfinite(dm))) throw std::runtime_error("Invalid rigid mass");
            for (int a=0; a<count; ++a) add_point(i,e.pid,e.n[a],dm);
        }
        for (const auto& e : rigid_beams) {
            const auto& part=parts.at(e.pid);
            where=part.source;
            BeamMaterial<double> section;
            section_properties(section,lookup(beam_sections,part.section,"beam section"));
            const double rho=materials.at(part.mid).a[1];
            where=e.source;
            const int i=body(e.pid);
            const auto chord=nodes[e.b].x-nodes[e.a].x;
            const double mass=rho*section.area()*std::sqrt(dot(chord,chord));
            if (!(mass>0 && std::isfinite(mass)))
                throw std::runtime_error("Invalid rigid beam section or mass");
            const double rotary=.5*mass*beam_gyration2(section);
            add_point(i,e.pid,e.a,.5*mass,rotary);
            add_point(i,e.pid,e.b,.5*mass,rotary);
            model.rigid_bodies[i].rotary_inertia+=mass*beam_gyration2(section);
        }
        for (const auto& e : rigid_shells) {
            where=e.source;
            const auto& p=parts.at(e.pid);
            const double h=thickness(e,shell_sections.at(p.section));
            const auto n=cross(nodes[e.n[2]].x-nodes[e.n[0]].x,nodes[e.n[3]].x-nodes[e.n[1]].x);
            const double area=.5*std::sqrt(dot(n,n));
            const double mass=area*h*materials.at(p.mid).a[1];
            if (!(mass>0 && std::isfinite(mass))) throw std::runtime_error("Invalid rigid shell mass");
            const double spin=mass*h*h/12;
            const int i=body(e.pid);
            for (int j=0; j<e.count; ++j) add_point(i,e.pid,e.n[j],mass/e.count,spin/e.count);
            model.rigid_bodies[i].rotary_inertia+=spin;
        }
        auto attach=[&](int i,int nid) {
            const int n=lookup(node_ids,nid,"rigid node");
            if (nodes[n].solid>=0 || nodes[n].beam>=0) members[i].push_back(n);
        };
        for (const auto& pair : cnrbs) {
            where=pair.first.source;
            const int pid=integer(pair.first[0]), i=body(pid);
            auto& spec=model.rigid_bodies[i];
            if (spec.pid==pid) spec.locks=constraints(pair.second);
            where=pair.first.source;
            for (int n : lookup(node_sets,integer(pair.first[2]),"CNRB node set")) attach(i,n);
        }
        for (const auto& a : extra_nodes) {
            where=a.source;
            attach(body(integer(a[0])),integer(a[1]));
        }
        for (const auto& a : extra_sets) {
            where=a.source;
            const int i=body(integer(a[0]));
            for (int n : lookup(node_sets,integer(a[1]),"extra node set")) attach(i,n);
        }
        std::vector<unsigned char> assigned(nbody ? nodes.size() : 0);
        for (std::size_t i=0; i<nbody; ++i) {
            auto& spec=model.rigid_bodies[i];
            auto& indices=members[i];
            std::sort(indices.begin(),indices.end());
            indices.erase(std::unique(indices.begin(),indices.end()),indices.end());
            if (indices.empty()) throw std::runtime_error("Empty rigid body");
            for (int n : indices) {
                if (assigned[n]++) throw std::runtime_error("Node belongs to multiple unmerged rigid bodies");
                if (nodes[n].beam>=0) spec.beam_nodes.push_back(nodes[n].beam);
                else if (nodes[n].solid>=0) spec.solid_nodes.push_back(nodes[n].solid);
            }
        }
        for (const auto& a : rigid_loads) {
            where=a.source;
            const int i=body(integer(a[0]));
            model.rigid_bodies[i].loads.push_back({rigid_axis(a[1]),curve(a[2],scale(a[3]))});
        }
    }

    ContactPoint contact_point(int n) const {
        const auto& p=nodes[n];
        if (p.rigid>=0) return {p.point,p.rigid};
        if (p.solid>=0) return {p.solid,-1};
        if (p.beam>=0) return {p.beam,-2};
        throw std::runtime_error("Contact node has no active degree of freedom");
    }

    double contact_bulk(int pid) const {
        const auto& a=materials.at(parts.at(pid).mid).a;
        return a[2]>0 && a[3]<.5 ? a[2]/(3*(1-2*a[3])) : 0.;
    }

    ContactFace contact_shell(const Shell& e,int index) const {
        ContactFace face;
        face.shell=index;
        face.thickness=thickness(e,shell_sections.at(parts.at(e.pid).section));
        if (index>=0 && (model.laminates.count(index) || model.shell_rubber.count(index))) {
            const auto& mat=model.shells.at(index).mat;
            face.bulk=mat.E/(3.*(1.-2.*mat.nu));
        } else face.bulk=contact_bulk(e.pid);
        face.count=e.count;
        for (int j=0; j<4; ++j) face.p[j]=index<0 ?
            contact_point(e.n[j]) : ContactPoint{nodes[e.n[j]].beam,-2};
        return face;
    }

    void rigid_contact_skin() {
        // Corner-point masses alone lose both element connectivity and
        // original PIDs after *CONSTRAINED_RIGID_BODIES merges.
        std::set<std::pair<int,int>> points;
        std::map<std::array<int,4>,std::pair<int,ContactFace>> skin;
        for (const auto& e : rigid_solids) {
            const int count=solid_corners(e.form);
            const auto* faces=contact_faces(count);
            const int nf=count==8 ? 6 : count==6 ? 5 : 4;
            const double bulk=contact_bulk(e.pid), volume=rigid_volume(e);
            for (int a=0; a<count; ++a) points.emplace(e.pid,e.n[a]);
            for (int i=0; i<nf; ++i) {
                std::array<int,4> key{};
                ContactFace face;
                face.bulk=bulk;
                face.volume=volume;
                for (int j=0; j<4; ++j) {
                    key[j]=e.n[faces[i][j]];
                    face.p[j]=contact_point(key[j]);
                }
                if (key[2]==key[3]) { face.count=3; key[3]=-1; }
                std::sort(key.begin(),key.end());
                const auto entry=skin.try_emplace(key,e.pid,face);
                if (!entry.second) skin.erase(entry.first); // paired internal face
            }
        }
        for (const auto& item : skin) model.rigid_contact_faces.push_back(item.second);
        for (const auto& e : rigid_shells) {
            for (int j=0; j<e.count; ++j) points.emplace(e.pid,e.n[j]);
            model.rigid_contact_faces.emplace_back(e.pid,contact_shell(e,-1));
        }
        for (const auto& e : rigid_beams) {
            points.emplace(e.pid,e.a);
            points.emplace(e.pid,e.b);
        }
        for (const auto& p : points)
            model.rigid_contact_nodes.emplace_back(p.first,contact_point(p.second));
    }

    void make_contacts() {
        if (model.contacts.empty()) return;
        rigid_contact_skin();
        // Resolve set IDs after element sorting, NID compaction and body
        // merges. Part and part-set selectors stay symbolic until setup.
        const auto uses=[&](int type) {
            return std::any_of(model.contacts.begin(),model.contacts.end(),[&](const ContactSpec& c) {
                return c.sstyp==type || (c.kind!=ContactKind::Single && c.mstyp==type);
            });
        };
        const bool segments=uses(0);
        Table<ContactFace> shell_by_id;
        Table<std::vector<int>> shell_at;
        Table<std::vector<const Solid*>> rigid_at;
        if (segments || uses(1)) {
            auto add=[&](const Shell& e,int index) {
                shell_by_id.emplace(e.eid,contact_shell(e,index));
                if (segments)
                    for (int j=0; j<e.count; ++j) shell_at[e.n[j]].push_back(e.eid);
            };
            for (int i=0; i<int(shells.size()); ++i) add(shells[i],i);
            for (const auto& e : rigid_shells) add(e,-1);
            if (segments) for (const auto& e : rigid_solids)
                for (int j=0; j<solid_corners(e.form); ++j) rigid_at[e.n[j]].push_back(&e);
        }
        auto side=[&](ContactSpec& c,bool slave) {
            const int type=slave ? c.sstyp : c.mstyp, id=slave ? c.ssid : c.msid;
            if (type==5) return;
            if (type==2) { lookup(part_sets,id,"contact part set"); return; }
            if (type==3) { lookup(parts,id,"contact part"); return; }
            (slave ? c.explicit_slave : c.explicit_master)=true;
            auto& points=slave ? c.slave_nodes : c.master_nodes;
            auto& faces=slave ? c.slave_faces : c.master_faces;
            if (type==4) {
                for (int n : lookup(node_sets,id,"contact node set"))
                    points.push_back(contact_point(lookup(node_ids,n,"contact node")));
            } else if (type==1) {
                for (int eid : lookup(shell_sets,id,"contact shell set"))
                    faces.push_back(lookup(shell_by_id,eid,"contact shell"));
            } else for (const auto& row : lookup(segment_sets,id,"contact segment set")) {
                where=row.source;
                int n[4]{}, count=0;
                for (int j=0; j<4; ++j) if (row[j]) {
                    const int index=lookup(node_ids,integer(row[j]),"contact segment node");
                    if (std::find(n,n+count,index)==n+count) n[count++]=index;
                }
                if (count==2 && slave && c.kind==ContactKind::TiedEdge) {
                    points.push_back(contact_point(n[0]));
                    points.push_back(contact_point(n[1]));
                    continue;
                }
                if (count<3) throw std::runtime_error("Contact segment requires three or four nodes");
                if (count==3) n[3]=n[2];
                ContactFace face;
                const auto it=shell_at.find(n[0]);
                if (it!=shell_at.end()) for (int eid : it->second) {
                    const auto& candidate=shell_by_id.at(eid);
                    bool match=true;
                    for (int j=1; j<count; ++j) {
                        const auto adj=shell_at.find(n[j]);
                        if (adj==shell_at.end() ||
                            std::find(adj->second.begin(),adj->second.end(),eid)==adj->second.end())
                            match=false;
                    }
                    if (match) { face=candidate; break; }
                }
                const auto rigid=rigid_at.find(n[0]);
                if (!face.thickness && rigid!=rigid_at.end()) for (const auto* e : rigid->second) {
                    const auto* end=e->n+solid_corners(e->form);
                    if (std::all_of(n+1,n+count,[&](int k) {
                            return std::find(e->n,end,k)!=end;
                        })) {
                        face.bulk=contact_bulk(e->pid);
                        face.volume=rigid_volume(*e);
                        break;
                    }
                }
                face.count=count;
                // Keep the supplied winding, even for a reversed or split shell.
                for (int j=0; j<4; ++j) face.p[j]=face.shell>=0 ?
                    ContactPoint{nodes[n[j]].beam,-2} : contact_point(n[j]);
                faces.push_back(face);
            }
        };
        for (std::size_t i=0; i<model.contacts.size(); ++i) {
            auto& c=model.contacts[i];
            where=contact_sources[i];
            side(c,true);
            where=contact_sources[i];
            if (c.kind!=ContactKind::Single) side(c,false);
        }
    }

    void make_sections() {
        // M4 emits paired concrete and rebar cuts at the same Y. Coalesce
        // only those pairs covering the whole domain into the legacy output.
        std::vector<SectionPlane> axial;
        std::size_t index=0;
        for (const auto& a : section_planes) {
            where=a.source;
            const Vec<double> point{a[1],a[2],a[3]}, head{a[4],a[5],a[6]};
            const int secid=section_ids[index];
            ++index;
            SectionPlane p{point,head-point,integer(a[0]),secid>0 ? secid : int(index)};
            if (!(dot(p.normal,p.normal)>0)) throw std::runtime_error("Zero section normal");
            const bool y=!p.normal.x && !p.normal.z && p.normal.y>0;
            if (p.psid && !part_sets.count(p.psid)) {
                // Old decks with paired Y cuts used 1/2 as output labels
                // without defining any part sets.
                if (!y || !part_sets.empty() || (p.psid!=1 && p.psid!=2) ||
                    std::none_of(section_planes.begin(),section_planes.end(),[&](const Card& b) {
                        return b[0]==3-p.psid && std::abs(b[2]-p.point.y)<=1e-6;
                    })) throw std::runtime_error("Unknown cross-section part set");
                p.psid=0;
            }
            if (y) axial.push_back(p);
            else model.section_planes.push_back(p);
        }
        std::stable_sort(axial.begin(),axial.end(),[](const SectionPlane& a,const SectionPlane& b) {
            return a.point.y<b.point.y;
        });
        for (std::size_t i=0; i<axial.size();) {
            std::size_t j=i;
            std::set<int> ids;
            bool all=false;
            while (j<axial.size() && axial[j].point.y-axial[i].point.y<=1e-6) {
                const int psid=axial[j++].psid;
                if (!psid) all=true;
                else {
                    const auto& parts_on_cut=part_sets.at(psid);
                    ids.insert(parts_on_cut.begin(),parts_on_cut.end());
                }
            }
            auto hit=[&](int pid){ return ids.count(pid)!=0; };
            if (all || (j==i+2 && !model.beams.empty() && !model.solid_part_id.empty() &&
                        std::all_of(model.solid_part_id.begin(),model.solid_part_id.end(),hit) &&
                        std::all_of(model.beam_part_id.begin(),model.beam_part_id.end(),hit))) {
                model.section_y.push_back(axial[i].point.y);
                model.database.section_ids.push_back(axial[i].secid);
            } else {
                for (std::size_t k=i; k<j; ++k) model.section_planes.push_back(axial[k]);
            }
            i=j;
        }
        for (const auto& plane : model.section_planes) model.database.section_ids.push_back(plane.secid);
    }

    void controls(int rigid_pid) {
        if (damping[0]>0) {
            where=damping.source;
            model.damping_global=curve(damping[0]);
        }
        else if (damping[1]>0) model.cfg.damping = damping[1];
        const auto acceleration=[&](const Card& a, TimeCurve& target) {
            if (a[0]>0) {
                where=a.source;
                target=curve(a[0],-scale(a[1]));
            }
        };
        acceleration(gravity_x,model.load_body_x);
        acceleration(gravity,model.load_body_y);
        acceleration(gravity_z,model.load_body_z);
        model.load_body_psid=gravity_psid;
        make_sections();
        make_rigid(model.contact_body>=0 ? 0 : rigid_pid);
        output_meshes(model.contact_body>=0 ? 0 : rigid_pid);
        resolve_history();
        make_contacts();
        make_velocities();
        make_loads();
        model.part_sets=std::move(part_sets);
        model.solid_bc.resize(model.solid.node_count());
        model.beam_bc.resize(model.beam_x.size());
        std::vector<unsigned char> rigid_masks(members.empty() ? 0 : nodes.size());
        for (const auto& bc : boundaries) {
            const auto& v = bc.data;
            where=v.source;
            const int id = integer(v[0]);
            if (bc.rigid) {
                if (id!=rigid_pid || model.contact_body>=0) {
                    auto& spec=model.rigid_bodies[body(id)];
                    const int vad=integer(v[2]);
                    if (vad<0 || vad>2) throw std::runtime_error("Invalid rigid VAD");
                    spec.motions.push_back({rigid_axis(v[1]),vad,curve(v[3],scale(v[4])),
                                            v[7],v[6]>0 ? v[6] : DBL_MAX});
                }
                if (id==rigid_pid && v[1]==2 && v[2]!=1) {
                    if (v[2]==2) model.plate_uy = curve(v[3],scale(v[4]));
                    else if (v[2]==0) model.plate_vy = curve(v[3],scale(v[4]));
                    else throw std::runtime_error("Expected rigid displacement or velocity");
                }
                continue;
            }
            int axis = 0;
            unsigned char mask = 0;
            TimeCurve c;
            if (bc.motion) {
                const int dof = integer(v[1]);
                if (dof<1 || dof==4 || dof>7 || (v[2]!=2 && v[2]!=0))
                    throw std::runtime_error("Unsupported prescribed nodal motion");
                axis = dof<=3 ? dof-1 : dof-2;
                c = curve(v[3],scale(v[4]));
            } else {
                for (int i=0; i<6; ++i)
                    if (v[i+2]!=0) mask |= static_cast<unsigned char>(1<<i);
            }
            const auto apply = [&](int nid) {
                const int i=lookup(node_ids,nid,"boundary node");
                const auto& n=nodes[i];
                if (bc.motion) {
                    if (n.solid>=0 && axis<3) model.solid_motion.push_back({n.solid,axis,c,v[2]==0});
                    if (n.beam>=0) model.beam_motion.push_back({n.beam,axis,c,v[2]==0});
                } else {
                    if (n.solid>=0) model.solid_bc[n.solid] |= static_cast<unsigned char>(mask&7);
                    if (n.beam>=0) model.beam_bc[n.beam] |= mask;
                    if (!rigid_masks.empty()) rigid_masks[i] |= mask;
                    if (bc.set) {
                        model.database.spc_sets[id].push_back(nid);
                        model.database.spc_masks[id].push_back(mask);
                    }
                }
            };
            if (bc.set) {
                for (int n : lookup(node_sets,id,"node set")) apply(n);
            } else apply(id);
        }
        // A rigid kick bypasses nodal kicks. Preserve DOFs fixed uniformly
        // on the whole cluster, without promoting a single pin to a clamp.
        for (std::size_t i=0; i<members.size(); ++i) {
            unsigned char common=63;
            for (int n : members[i]) common &= rigid_masks[n];
            model.rigid_bodies[i].locks |= common;
        }
    }

public:
    explicit Reader(const std::string& path,bool inspect=false) : source(path), inspect_geometry(inspect) {}

    std::runtime_error error(const std::exception& e) const {
        return std::runtime_error(source.files.at(where.file)+":"+std::to_string(where.line)+": "+e.what());
    }

    DeckCheckReport check() {
        DeckCheckReport result;
        report = &result;
        try {
            parse();
        } catch (const std::exception& e) {
            throw error(e);
        }
        result.raw_node_count = nodes.size();
        result.raw_solid_count = solids.size();
        result.raw_beam_count = beams.size();
        result.raw_shell_count = shells.size();
        result.raw_discrete_count = discretes.size();
        result.raw_mass_count = masses.size();
        result.raw_element_count = solids.size()+beams.size()+shells.size()+discretes.size()+masses.size();
        result.part_count = parts.size();
        result.curve_count = curves.size();
        result.files = std::move(source.files);
        return result;
    }

    StructuralModel<T> run(DeckInfo* summary) {
        try {
            parse();
            const int rigid_pid = partition();
            mesh();
            compact_scalar_nodes();
            make_beams();
            make_shells();
            make_discrete();
            finish_histories();
            controls(rigid_pid);
            model.cfg.validate();
            model.title=info.title;
            if (summary) {
                info.input_files=std::move(source.files);
                *summary=std::move(info);
            }
            return std::move(model);
        } catch (const std::exception& e) {
            throw error(e);
        }
    }
};

} // namespace k_detail

template<class T>
StructuralModel<T> load_k_deck(const std::string& path, DeckInfo* info=nullptr) {
    return k_detail::Reader<T>(path).run(info);
}

inline DeckCheckReport check_k_deck(const std::string& path) {
    return k_detail::Reader<double>(path).check();
}

} // namespace fhy
