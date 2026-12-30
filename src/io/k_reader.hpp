#pragma once

#include "common/structural_model.hpp"
#include <array>
#include <charconv>
#include <set>
#include <string_view>

namespace fhy {

struct DeckInfo {
    std::string title;
    std::size_t raw_node_count = 0, deformable_solid_count = 0, rigid_solid_count = 0;
    std::size_t beam_count = 0, imported_solid_stress_count = 0, imported_beam_stress_count = 0;
};

namespace k_detail {

using Text = std::string_view;
using Card = std::array<double,8>;

inline Text rtrim(Text s) {
    while (!s.empty() && (s.back()==' ' || s.back()=='\t')) s.remove_suffix(1);
    return s;
}

inline Text trim(Text s) {
    while (!s.empty() && (s.front()==' ' || s.front()=='\t')) s.remove_prefix(1);
    return rtrim(s);
}

inline bool number(Text s, int& value) {
    s = trim(s);
    if (s.empty()) { value = 0; return true; }
    if (s.front()=='+') s.remove_prefix(1);
    const auto end = s.data()+s.size();
    const auto r = std::from_chars(s.data(),end,value);
    return r.ec==std::errc{} && r.ptr==end;
}

inline bool number(Text s, double& value) {
    s = trim(s);
    if (s.empty()) { value = 0; return true; }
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
int fields(Text line, V* out, int limit, std::size_t width) {
    const bool comma = line.find(',')!=Text::npos;
    if (!comma && width) {
        Text rest = line;
        int i = 0;
        while (i<limit && !rest.empty()) {
            const auto n = std::min(width,rest.size());
            if (!number(rest.substr(0,n),out[i])) break;
            rest.remove_prefix(n);
            ++i;
        }
        if (rest.empty() || i==limit) return i;
        std::fill_n(out,limit,V{});
    }
    int i = 0;
    while (i<limit && !line.empty()) {
        if (!comma) line = trim(line);
        if (line.empty()) break;
        const auto p = comma ? line.find(',') : line.find_first_of(" \t");
        if (!number(line.substr(0,p),out[i])) throw std::runtime_error("Invalid numeric field");
        ++i;
        if (p==Text::npos) break;
        line.remove_prefix(p+1);
        if (comma && line.empty() && i<limit) out[i++] = V{};
    }
    return i;
}

// Accept 8- and 10-column integer cards, including the optional trailing
// fields. Check NINT, NHISV, LARGE and IVEFLG before consuming the history.
inline int solid_history_id(Text line) {
    line = rtrim(line);
    const int widths[] = {10,8,0};
    for (int w : widths) {
        if (w && (line.size()<std::size_t(5*w) || line.size()%w)) continue;
        int h[5]{};
        if (fields(line,h,5,w)==5 && h[0]>0 && h[1]==1 && h[2]==8 &&
            h[3]==1 && h[4]==1) return h[0];
    }
    throw std::runtime_error("Invalid EID or unsupported initial stress layout");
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
    int solid = -1, beam = -1; // -1 unused, 0 marked, then local index
};
struct Solid { int pid, n[8]; };
struct Beam { int eid, pid, a, b, guide; };
struct Part { int section, mid, hg; };
enum class Kind { Elastic, Plastic, KC, Rigid };
struct Mat { Kind kind; Card a, b, c; };
struct BoundaryCard { bool set, motion, rigid; Card data; };
struct SolidHistory { int eid; bool alive; double data[15]; };
struct BeamHistory { int eid; double data[60]; };

// The solver uses one material for the solid domain and one prescribed
// rigid plate. A beam, in contrast, carries its own section and material.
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
BeamMaterial<T> beam_material(const Mat& mat, double diameter) {
    if (mat.kind!=Kind::Elastic && mat.kind!=Kind::Plastic)
        throw std::runtime_error("Expected elastic or plastic kinematic beam");
    const auto& a = mat.a;
    const bool plastic = mat.kind==Kind::Plastic;
    BeamMaterial<T> b;
    b.rho = T(a[1]); b.E = T(a[2]); b.nu = T(a[3]); b.D = T(diameter);
    b.sigy = plastic ? T(a[4]) : T(1e30);
    b.etan = T(a[5]); b.beta = T(a[6]);
    b.fs_fail = plastic && mat.b[2]>0 ? T(mat.b[2]) : T(1e30);
    b.validate();
    return b;
}

template<class T>
class Reader {
    std::vector<char> buffer;
    std::ifstream input;
    std::string line;
    std::size_t line_no = 0;
    int eroded = 0;
    StructuralModel<T> model;
    DeckInfo info;
    Table<int> node_ids, solid_ids, beam_ids;
    std::vector<Node> nodes;
    std::vector<Solid> solids;
    std::vector<Beam> beams;
    Table<Part> parts;
    Table<Mat> materials;
    Table<double> diameters;
    Table<Card> hourglass;
    Table<std::pair<double,double>> erosion;
    Table<TimeCurve> curves;
    Table<std::vector<int>> node_sets, part_sets, beam_sets;
    std::vector<BoundaryCard> boundaries;
    Card damping{}, gravity{};
    std::vector<SolidHistory> early_stress;
    std::vector<BeamHistory> early_beam_stress;

    bool data() const { return !line.empty() && line.front()!='*'; }

    // Keep one look-ahead card. Retain leading spaces on every data line.
    void next(bool stress=false) {
        while (std::getline(input,line)) {
            ++line_no;
            if (!line.empty() && line.back()=='\r') line.pop_back();
            const auto comment = line.find('$');
            if (comment!=std::string::npos) {
                if (stress) {
                    const auto s = trim(Text(line).substr(comment+1));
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
            return;
        }
        if (input.bad()) throw std::runtime_error("Read failed");
        line.clear();
    }

    void require_data() const {
        if (!data()) throw std::runtime_error("Missing or incomplete keyword card");
    }

    Card card(int n=8) {
        require_data();
        Card values{};
        fields(line,values.data(),n,10);
        next();
        return values;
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
            if (nodes.size()>=INT_MAX || id<=0 || !node_ids.emplace(id,int(nodes.size())).second)
                throw std::runtime_error("Invalid or duplicate node ID");
            nodes.push_back({x});
        }
    }

    void read_solids() {
        for (; data(); next()) {
            int v[10]{};
            const auto payload = rtrim(line);
            const int width = payload.size()>=90 || payload.size()==20 ? 10 : 8;
            int n = fields(payload,v,10,width);
            if (n==2) {
                next();
                require_data();
                n += fields(line,v+2,8,rtrim(line).size()>=80 ? 10 : 8);
            }
            if (n!=10 || v[0]<=0 || solids.size()>=INT_MAX/8 ||
                !solid_ids.emplace(v[0],int(solids.size())).second)
                throw std::runtime_error("Invalid Hex8 connectivity, duplicate EID or CSR overflow");
            solids.push_back({v[1],{}});
            std::copy_n(v+2,8,solids.back().n);
        }
    }

    void read_beams() {
        for (; data(); next()) {
            int v[5]{};
            if (fields(line,v,5,8)<4 || v[0]<=0 || beams.size()>=INT_MAX/2 ||
                !beam_ids.emplace(v[0],int(beams.size())).second)
                throw std::runtime_error("Invalid beam connectivity or duplicate EID");
            beams.push_back({v[0],v[1],v[2],v[3],v[4]});
        }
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
        const auto v = h.data;
        for (int j=0; j<15; ++j)
            if (j!=7 && std::abs(v[j])>std::numeric_limits<T>::max())
                throw std::runtime_error("Solid history exceeds selected precision");
        if (v[6]<0 || v[6]>2 || v[9]<0 || v[12]<0 || v[13]>0)
            throw std::runtime_error("Invalid solid damage or compaction history");
        auto& s = model.initial_solid_data[e];
        alive[e] = h.alive ? 1 : 0;
        if (h.alive) for (int j=0; j<6; ++j) s.stress[j] = T(v[j]);
        s.ie = v[7];
        s.kc = {T(v[12]),T(v[13]),T(v[10]),T(v[14]),T(v[8]),T(v[9]),T(v[11])};
    }

    void read_solid_stress() {
        while (data()) {
            SolidHistory h{solid_history_id(line),!eroded,{}};
            if (eroded && eroded!=h.eid) throw std::runtime_error("Erosion marker EID mismatch");
            eroded = 0;
            for (int j=0; j<3; ++j) {
                next();
                require_data();
                if (fields(line,h.data+5*j,5,16)!=5)
                    throw std::runtime_error("Expected five solid history values");
            }
            // Normally the history goes straight into the final state array.
            // Only forward references need to retain the 15 raw values.
            const auto it = solid_ids.find(h.eid);
            if (it!=solid_ids.end()) import_solid(it->second,h);
            else early_stress.push_back(h);
            next(true);
        }
        if (eroded) throw std::runtime_error("Orphaned erosion marker");
    }

    bool import_beam(const BeamHistory& h) {
        const auto it = beam_ids.find(h.eid);
        if (it==beam_ids.end()) return false;
        const auto& b = beams[it->second];
        const auto a = node_ids.find(b.a), z = node_ids.find(b.b);
        if (a==node_ids.end() || z==node_ids.end()) return false;
        auto& states = model.initial_beam_data;
        if (states.size()!=beams.size()) states.resize(beams.size());
        auto& s = states[it->second];
        if (s.length>0) throw std::runtime_error("Duplicate beam stress EID");
        // AX1..12 replace both end directors and the section orientation.
        // Only the chord and reference length are needed at import, so MAT,
        // SECTION and even the orientation node may follow the stress cards.
        const auto position = [&](int n) {
            const auto& x = nodes[n].x;
            return Vec<T>{T(x.x),T(x.y),T(x.z)};
        };
        s = make_beam_state(BeamElement<T>{},position(z->second)-position(a->second));
        if (const auto* error = beam_detail::import_state(s,h.data))
            throw std::runtime_error(error);
        ++info.imported_beam_stress_count;
        return true;
    }

    void read_beam_stress() {
        while (data()) {
            double v[8]{};
            const auto header = rtrim(line);
            const int width = header.size()>=70 && header.size()%10==0 ? 10 :
                              header.size()>=56 && header.size()%8==0 ? 8 : 0;
            if (fields(header,v,8,width)<7 || v[0]<1 || v[1]!=2 || v[2]!=4 ||
                v[3]!=0 || v[4]!=1 || v[5]!=5 || v[6]!=12 || v[7]!=0)
                throw std::runtime_error("Expected EID RULE=2 NPTS=4 LOCAL=0 LARGE=1 NHISV=5 NAXES=12");
            BeamHistory h{integer(v[0]),{}};
            int used = 0;
            while (used<60) {
                next();
                require_data();
                auto* dest = h.data+used;
                const int n = line.find(',')!=Text::npos || line.size()==80 ?
                    fields(line,dest,60-used,16) : beam_detail::card(line,dest,60-used,false);
                if (n<=0) throw std::runtime_error("Invalid beam stress data");
                used += n;
            }
            if (!import_beam(h)) early_beam_stress.push_back(h);
            next();
        }
    }

    void read_curve() {
        const auto h = card(6);
        auto& c = curves[integer(h[0])];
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

    void read_set(Table<std::vector<int>>& sets) {
        auto& ids = sets[integer(card(1)[0])]; // ignore SOLVER (e.g. MECH)
        for (; data(); next()) {
            int v[8]{};
            const int n = fields(line,v,8,10);
            for (int i=0; i<n; ++i) if (v[i]) ids.push_back(v[i]);
        }
    }

    void read_material(Kind kind) {
        const auto a = card(kind==Kind::KC ? 3 : kind==Kind::Plastic ? 7 : 4);
        const auto b = kind!=Kind::Elastic && data() ? card(kind==Kind::KC ? 7 : 3) : Card{};
        const auto c = kind==Kind::KC && data() ? card(5) : Card{};
        materials[integer(a[0])] = {kind,a,b,c};
    }

    void read_contact() {
        auto& plate = model.plate;
        card(2);
        const auto v = card(5);
        plate.mu = T(v[0]);
        plate.vdc = T(v[4]);
        if (data()) card(1); // SFS/SFM
        // SOFT/SOFSCL follow the basic cards. Also accept a filler card.
        if (data()) {
            auto soft = card(2);
            if (data()) {
                const auto fifth = card(2);
                if ((!soft[0] && !soft[1]) || (fifth[0]==1 || fifth[0]==2)) soft = fifth;
            }
            plate.sofscl = soft[1]>0 ? T(soft[1]) : T(.1);
        }
    }

    void block(Text key) {
        auto& cfg = model.cfg;
        if (key=="*TITLE") { require_data(); info.title = std::string(trim(line)); }
        else if (key=="*NODE") read_nodes();
        else if (key=="*ELEMENT_SOLID") read_solids();
        else if (key=="*ELEMENT_BEAM") read_beams();
        else if (key=="*INITIAL_STRESS_SOLID") read_solid_stress();
        else if (key=="*INITIAL_STRESS_BEAM") read_beam_stress();
        else if (key=="*PART") {
            const auto a = card(5);
            parts[integer(a[0])] = {integer(a[1]),integer(a[2]),integer(a[4])};
        } else if (key=="*SECTION_BEAM") {
            const int id = integer(card(1)[0]);
            diameters[id] = card(1)[0];
        } else if (key=="*HOURGLASS") {
            auto a = card(6);
            // Some compact decks omit HGID and start with IHQ, QM.
            if (a[1]!=std::floor(a[1])) a = {0,a[0],a[1],a[2],a[3],a[4]};
            hourglass[integer(a[0])] = a;
        } else if (key=="*MAT_ELASTIC" || key=="*MAT_001") read_material(Kind::Elastic);
        else if (key=="*MAT_PLASTIC_KINEMATIC" || key=="*MAT_003") read_material(Kind::Plastic);
        else if (key=="*MAT_CONCRETE_DAMAGE_REL3" || key=="*MAT_072R3") read_material(Kind::KC);
        else if (key=="*MAT_RIGID" || key=="*MAT_020") read_material(Kind::Rigid);
        else if (key=="*MAT_ADD_EROSION") {
            const auto a = card(6);
            const auto b = data() ? card(4) : Card{};
            // R12 lists VOLEPS after EFFEPS. Also accept the compact five-column card.
            erosion[integer(a[0])] = {a[5]>0 ? a[5] : a[4],b[3]};
        } else if (key=="*DEFINE_CURVE") read_curve();
        else if (key=="*SET_NODE_LIST") read_set(node_sets);
        else if (key=="*SET_PART_LIST") read_set(part_sets);
        else if (key=="*SET_BEAM_LIST") read_set(beam_sets);
        else if (key=="*BOUNDARY_SPC_SET" || key=="*BOUNDARY_SPC_NODE") {
            while (data()) boundaries.push_back({key=="*BOUNDARY_SPC_SET",false,false,card()});
        } else if (key=="*BOUNDARY_PRESCRIBED_MOTION_SET" ||
                   key=="*BOUNDARY_PRESCRIBED_MOTION_NODE" ||
                   key=="*BOUNDARY_PRESCRIBED_MOTION_RIGID") {
            while (data()) boundaries.push_back({key=="*BOUNDARY_PRESCRIBED_MOTION_SET",true,
                key=="*BOUNDARY_PRESCRIBED_MOTION_RIGID",card(5)});
        } else if (key=="*DAMPING_GLOBAL") damping = card(2);
        else if (key=="*LOAD_BODY_Y") gravity = card(2);
        else if (key=="*CONTROL_TIMESTEP") {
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
        } else if (key=="*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE") read_contact();
        else if (key=="*DATABASE_CROSS_SECTION_PLANE") {
            const auto a = card(7);
            if (a[5]!=a[2]) model.section_y.push_back(a[2]);
        }
    }

    void parse() {
        next();
        while (!line.empty()) {
            if (data()) throw std::runtime_error("Expected *KEYWORD");
            auto key = line.substr(0,line.find_first_of(" \t,"));
            for (char& c : key) c = char(std::toupper(static_cast<unsigned char>(c)));
            if (key=="*END") break;
            bool heading = key=="*PART";
            if (key.size()>=6 && key.compare(key.size()-6,6,"_TITLE")==0) {
                heading = true;
                key.resize(key.size()-6);
            } else if (key.size()>=3 && key.compare(key.size()-3,3,"_ID")==0) {
                heading = true;
                key.resize(key.size()-3);
            }
            next(key=="*INITIAL_STRESS_SOLID");
            if (heading && data()) next(key=="*INITIAL_STRESS_SOLID");
            block(key);
            while (data()) next(); // Skip unrelated output cards and optional tails.
        }
    }

    void solid_material(const Part& part) {
        auto& cfg = model.cfg;
        const auto& mat = lookup(materials,part.mid,"material");
        const auto& a = mat.a;
        cfg.rho = a[1];
        if (mat.kind==Kind::KC) {
            cfg.material = MaterialModel::KCConcrete;
            concrete(cfg.kc,mat);
            cfg.poisson = cfg.kc.nu;
            const auto limits = erosion[part.mid];
            if (limits.first>0) cfg.voleps = limits.first;
            if (limits.second>0) cfg.mxeps = limits.second;
            cfg.enable_erosion = limits.first>0 || limits.second>0;
        } else {
            cfg.young = a[2]; cfg.poisson = a[3];
            if (mat.kind==Kind::Plastic) {
                cfg.material = MaterialModel::J2Plastic;
                cfg.sigy = a[4]; cfg.etan = a[5]; cfg.beta = a[6];
            }
        }
        if (part.hg || hourglass.size()==1) {
            const auto& hg = hourglass.size()==1 && (!part.hg || hourglass.count(0)) ?
                hourglass.begin()->second : lookup(hourglass,part.hg,"hourglass");
            cfg.qm = hg[2]; cfg.q1 = hg[4]; cfg.q2 = hg[5];
        }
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

    // Resolve geometry by ID only after reading the deck, so PART, MAT,
    // NODE and ELEMENT blocks may occur in any order. Compress rigid solids
    // out of the states and connectivity in place, preserving deck order.
    int partition() {
        for (const auto& h : early_beam_stress)
            if (!import_beam(h)) throw std::runtime_error("Unknown beam stress EID or endpoint");
        for (const auto& h : early_stress) {
            const auto it = solid_ids.find(h.eid);
            if (it!=solid_ids.end()) import_solid(it->second,h);
        }
        solid_ids.clear();
        PlateMesh plate;
        int rigid_pid = 0, solid_pid = 0, es = 0;
        auto& states = model.initial_solid_data;
        auto& alive = model.initial_solid_alive;
        for (int i=0; i<int(solids.size()); ++i) {
            auto& e = solids[i];
            const auto& part = lookup(parts,e.pid,"part");
            const auto& mat = lookup(materials,part.mid,"material");
            if (e.pid<=0) throw std::runtime_error("Invalid part ID");
            for (int& n : e.n) n = lookup(node_ids,n,"node");
            if (mat.kind==Kind::Rigid) {
                if (rigid_pid && rigid_pid!=e.pid) throw std::runtime_error("Only one rigid plate is supported");
                rigid_pid = e.pid;
                Vec<double> p[8];
                for (int j=0; j<8; ++j) p[j] = nodes[e.n[j]].x;
                plate.add(p);
                ++info.rigid_solid_count;
                continue;
            }
            if (!solid_pid) {
                solid_pid = e.pid;
                solid_material(part);
            } else if (solid_pid!=e.pid && lookup(parts,solid_pid,"part").mid!=part.mid) {
                throw std::runtime_error("Only one deformable solid material is supported");
            }
            for (int n : e.n) nodes[n].solid = 0;
            if (!states.empty()) {
                const bool seen = i<int(alive.size()) && alive[i]!=2;
                if (seen) ++info.imported_solid_stress_count;
                if (es<int(alive.size())) {
                    alive[es] = seen ? alive[i] : 1;
                    if (es!=i) states[es] = seen ? states[i] : State<T>{};
                }
            }
            if (es!=i) solids[es] = e;
            ++es;
        }
        solids.resize(es);
        if (info.imported_solid_stress_count) {
            states.resize(es); alive.resize(es,1);
        } else {
            states.clear(); alive.clear();
        }
        if (rigid_pid) {
            model.contact = true;
            plate.finish(model.plate,lookup(materials,lookup(parts,rigid_pid,"part").mid,"material"));
        }
        for (auto& b : beams) {
            b.a = lookup(node_ids,b.a,"beam node");
            b.b = lookup(node_ids,b.b,"beam node");
            nodes[b.a].beam = nodes[b.b].beam = 0;
        }
        info.raw_node_count = nodes.size();
        info.deformable_solid_count = solids.size();
        info.beam_count = beams.size();
        if (solids.empty() && beams.empty()) throw std::runtime_error("No deformable elements");
        return rigid_pid;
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
            }
        }
        if (!es) return;
        const int ns = m.node_count();
        m.bc.resize(ns);
        m.nodes.resize(8*es);
        model.solid_part_id.reserve(es);
        for (int e=0; e<es; ++e) {
            model.solid_part_id.push_back(solids[e].pid);
            for (int j=0; j<8; ++j) {
                const int n = nodes[solids[e].n[j]].solid;
                m.nodes[j*es+e] = n;
            }
        }
        m.build_adjacency();
        m.validate();
    }

    void make_beams() {
        model.beams.reserve(beams.size());
        model.beam_ids.reserve(beams.size());
        model.beam_part_id.reserve(beams.size());
        for (const auto& raw : beams) {
            const auto& part = lookup(parts,raw.pid,"beam part");
            const auto mat = beam_material<T>(lookup(materials,part.mid,"material"),
                                               lookup(diameters,part.section,"beam section"));
            BeamElement<T> b{nodes[raw.a].beam,nodes[raw.b].beam,mat};
            if (raw.guide>0) {
                const auto x = nodes[raw.a].x;
                const auto guide = nodes[lookup(node_ids,raw.guide,"beam director")].x-x;
                const auto chord = nodes[raw.b].x-x;
                const auto z = cross(chord,guide);
                if (dot(z,z)>1e-12*dot(chord,chord)*dot(guide,guide))
                    b.orient = {T(guide.x),T(guide.y),T(guide.z)};
            }
            model.beams.push_back(b);
            model.beam_ids.push_back(raw.eid);
            model.beam_part_id.push_back(raw.pid);
        }
        if (!info.imported_beam_stress_count) return;
        auto& states = model.initial_beam_data;
        states.resize(beams.size());
        for (std::size_t e=0; e<beams.size(); ++e) {
            const auto& b = model.beams[e];
            if (!states[e].length)
                states[e] = make_beam_state(b,model.beam_x[b.b]-model.beam_x[b.a]);
        }
    }

    TimeCurve curve(double id, double factor=1.) const {
        auto c = lookup(curves,integer(id),"curve");
        if (c.empty()) throw std::runtime_error("Empty time curve");
        for (auto& p : c) p.value *= factor;
        return c;
    }

    void controls(int rigid_pid) {
        if (damping[0]>0) model.damping_global = curve(damping[0]);
        else if (damping[1]>0) model.cfg.damping = damping[1];
        if (gravity[0]>0) model.load_body_y = curve(gravity[0],-scale(gravity[1]));
        auto& cuts = model.section_y;
        std::sort(cuts.begin(),cuts.end());
        std::size_t count = 0;
        for (double y : cuts)
            if (!count || y-cuts[count-1]>1.e-6) cuts[count++] = y;
        cuts.resize(count);
        model.solid_bc.resize(model.solid.node_count());
        model.beam_bc.resize(model.beam_x.size());
        for (const auto& bc : boundaries) {
            const auto& v = bc.data;
            const int id = integer(v[0]);
            if (bc.rigid) {
                if (id==rigid_pid && v[1]==2) {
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
                const auto& n = nodes[lookup(node_ids,nid,"boundary node")];
                if (bc.motion) {
                    if (n.solid>=0 && axis<3) model.solid_motion.push_back({n.solid,axis,c,v[2]==0});
                    if (n.beam>=0) model.beam_motion.push_back({n.beam,axis,c,v[2]==0});
                } else {
                    if (n.solid>=0) model.solid_bc[n.solid] |= static_cast<unsigned char>(mask&7);
                    if (n.beam>=0) model.beam_bc[n.beam] |= mask;
                }
            };
            if (bc.set) {
                for (int n : lookup(node_sets,id,"node set")) apply(n);
            } else apply(id);
        }
    }

public:
    explicit Reader(const std::string& path) : buffer(1<<20) {
        input.rdbuf()->pubsetbuf(buffer.data(),std::streamsize(buffer.size()));
        input.open(path,std::ios::binary);
        if (!input) throw std::runtime_error("Cannot open deck: "+path);
    }

    StructuralModel<T> run(const std::string& path, DeckInfo* summary) {
        try {
            parse();
            const int rigid_pid = partition();
            mesh();
            make_beams();
            controls(rigid_pid);
            model.cfg.validate();
            if (summary) *summary = std::move(info);
            return std::move(model);
        } catch (const std::exception& e) {
            throw std::runtime_error(path+":"+std::to_string(line_no)+": "+e.what());
        }
    }
};

} // namespace k_detail

template<class T>
StructuralModel<T> load_k_deck(const std::string& path, DeckInfo* info=nullptr) {
    return k_detail::Reader<T>(path).run(path,info);
}

} // namespace fhy
