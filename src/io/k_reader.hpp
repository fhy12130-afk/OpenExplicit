#pragma once

#include "common/mixed_solid.hpp"
#include "common/structural_model.hpp"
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
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fhy {

struct DeckInfo {
    std::string title;
    std::size_t raw_node_count = 0, deformable_solid_count = 0, rigid_solid_count = 0;
    std::size_t beam_count = 0, imported_solid_stress_count = 0, imported_beam_stress_count = 0;
    std::size_t rigid_beam_count = 0;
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
int fields(Text line, V* out, int limit, std::size_t width, const Parameters& vars={}) {
    const bool comma = line.find(',')!=Text::npos;
    if (!comma && width) {
        Text rest = line;
        int i = 0;
        while (i<limit && !rest.empty()) {
            const auto n = std::min(width,rest.size());
            if (!number(rest.substr(0,n),out[i],vars)) break;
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
        if (!number(line.substr(0,p),out[i],vars)) throw std::runtime_error("Invalid numeric field");
        ++i;
        if (p==Text::npos) break;
        line.remove_prefix(p+1);
        if (comma && line.empty() && i<limit) out[i++] = V{};
    }
    return i;
}

// Accept 8- and 10-column integer cards, including the optional trailing
// fields. Check NINT, NHISV, LARGE and IVEFLG before consuming the history.
inline int solid_history_id(Text line, const Parameters& vars={}) {
    line = rtrim(line);
    const int widths[] = {10,8,0};
    for (int w : widths) {
        if (w && (line.size()<std::size_t(5*w) || line.size()%w)) continue;
        int h[5]{};
        if (fields(line,h,5,w,vars)==5 && h[0]>0 && h[1]==1 && h[2]==8 &&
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
    int rigid=-1, point=-1;
    int solid = -1, beam = -1; // -1 unused, 0 marked, then local index
};
struct Solid {
    int pid, n[8], eid;
    DeckLocation source{};
    SolidForm form = SolidForm::Hex8_1Pt;
    int material = 0;
};
struct Beam { int eid, pid, a, b, guide; DeckLocation source{}; };
struct Part { int section, mid, hg; DeckLocation source{}; };
enum class Kind { Elastic, Plastic, Piecewise, KC, Rigid, Cap };
struct Mat { Kind kind; Card a, b, c, d{}; };
struct BoundaryCard { bool set, motion, rigid; Card data; };
struct SolidHistory { int eid; bool alive; double data[15]; DeckLocation source{}; };
struct BeamHistory { int eid; double data[60]; DeckLocation source{}; };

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
BeamMaterial<T> beam_material(const Mat& mat, double diameter, const SolverConfig& law) {
    if (mat.kind!=Kind::Elastic && mat.kind!=Kind::Plastic && mat.kind!=Kind::Piecewise)
        throw std::runtime_error("Expected elastic or plastic kinematic beam");
    const auto& a = mat.a;
    const bool plastic = mat.kind!=Kind::Elastic;
    BeamMaterial<T> b;
    b.rho = T(a[1]); b.E = T(a[2]); b.nu = T(a[3]); b.D = T(diameter);
    b.sigy = plastic ? T(law.sigy) : T(1e30);
    b.etan = plastic ? T(law.etan) : T(0);
    b.beta = plastic ? T(law.beta) : T(0);
    b.fs_fail = plastic && law.fs_fail>0 ? T(law.fs_fail) : T(1e30);
    b.validate();
    return b;
}

template<class T>
class Reader {
    DeckSource source;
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
    Table<Part> parts;
    Table<Mat> materials;
    Table<double> diameters;
    Table<Card> hourglass;
    Table<Erosion> erosion;
    std::set<int> compact_erosion;
    Table<CSCMParams> caps;
    Table<DynamicStrength> beam_strength;
    Table<TimeCurve> curves;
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
    Table<std::vector<int>> node_sets, part_sets, beam_sets;
    std::vector<BoundaryCard> boundaries;
    Table<int> solid_sections;
    Table<std::vector<int>> solid_sets;
    std::set<int> deleted_parts, deleted_solids, deleted_beams;
    Card damping{}, gravity{}, gravity_x{}, gravity_z{};
    int gravity_psid = 0;
    DeckLocation gravity_source{};
    std::vector<Card> rigid_loads, rigid_merges, extra_nodes, extra_sets, section_planes;
    std::vector<std::pair<Card,Card>> cnrbs;
    bool has_contact = false;
    Card contact_pair{};
    std::vector<SolidHistory> early_stress;
    std::vector<BeamHistory> early_beam_stress;

    template<class V>
    bool number(Text s, V& v) const { return k_detail::number(s,v,source.variables); }

    template<class V>
    int fields(Text s, V* v, int count, std::size_t width) const {
        return k_detail::fields(s,v,count,width,source.variables);
    }

    bool data() const { return !line.empty() && line.front()!='*'; }

    // Keep one look-ahead card. Retain leading spaces on every data line.
    void next(bool stress=false) {
        while (source.read(line,where)) {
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
            if (nodes.size()>=INT_MAX || id<=0 || !node_ids.emplace(id,int(nodes.size())).second)
                throw std::runtime_error("Invalid or duplicate node ID");
            nodes.push_back({x});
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
            SolidHistory h{solid_history_id(line,source.variables),!eroded,{},where};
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
            BeamHistory h{integer(v[0]),{},where};
            int used = 0;
            while (used<60) {
                next();
                require_data();
                auto* dest = h.data+used;
                const int n = line.find_first_of(",&")!=Text::npos || line.size()==80 ?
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

    void read_delete(std::set<int>& ids) {
        require_data();
        read_ids([&](int id) {
            if (id<0) throw std::runtime_error("Invalid deletion ID");
            ids.insert(id);
        });
    }

    void read_material(Kind kind) {
        const auto a = card(kind==Kind::KC ? 3 : kind==Kind::Elastic || kind==Kind::Rigid ? 4 : 8,2);
        const auto b = kind!=Kind::Elastic && data() ? card() : Card{};
        const bool piece = kind==Kind::Piecewise;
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
                assign(node(id),triplet(a,1),triplet(a,4));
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
            }
        }
    }

    void make_loads() {
        auto& out=model.applied;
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
                bool deformable=true;
                for (int j=0; j<4; ++j) {
                    const int id=integer(row[k+j]);
                    corner[j]=(j==3 && !id) ? corner[2] : &nodes[lookup(node_ids,id,"segment node")];
                    if (corner[j]->solid<0) deformable=false;
                }
                f.body=deformable ? -1 : corner[0]->rigid;
                for (int j=0; j<4; ++j) {
                    if (!deformable && (f.body<0 || f.body!=corner[j]->rigid))
                        throw std::runtime_error("Segment requires solid nodes or a single rigid body");
                    f.node[j]=deformable ? corner[j]->solid : corner[j]->point;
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
                    const int i=n.solid>=0 && axis<3 ? n.solid :
                                n.beam>=0 ? model.solid.node_count()+n.beam : -1;
                    if (i<0) throw std::runtime_error("LOAD_NODE requires an active degree of freedom");
                    out.nodes.push_back({i,axis,history(a[2]),scale(a[3])});
                }
            };
            if (rec.first) {
                for (int nid : lookup(node_sets,id,"node set")) apply(nid);
            } else apply(id);
        }
    }

    void read_contact() {
        if (has_contact) throw std::runtime_error("Multiple contact interfaces are unsupported");
        has_contact = true;
        auto& plate = model.plate;
        contact_pair = card(2);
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
        double v[2]{};
        fields(line,v,2,10);
        const int id = integer(v[0]), form = v[1]==0 ? 1 : integer(v[1]);
        if (id<=0) throw std::runtime_error("Invalid section ID");
        const bool beam = key=="*SECTION_BEAM";
        where = header;
        if (form!=1 && (beam || (form!=2 && form!=10 && form!=13 && form!=15))) {
            classify(key,KeywordSupport::UnsupportedBlocker,"ELFORM="+std::to_string(form));
            return;
        }
        classify(key,KeywordSupport::Supported);
        next();
        if (beam) diameters[id] = card(1)[0];
        else solid_sections[id] = form;
    }

    void block(const std::string& key, DeckLocation header) {
        auto& cfg = model.cfg;
        if (key=="*TITLE") { require_data(); info.title = source.variables.expand(trim(line),true); }
        else if (key=="*NODE") read_nodes();
        else if (key=="*ELEMENT_SOLID" || key=="*ELEMENT_SOLID_TET4") read_solids(key=="*ELEMENT_SOLID_TET4");
        else if (key=="*ELEMENT_BEAM") read_beams();
        else if (key=="*INITIAL_STRESS_SOLID") read_solid_stress();
        else if (key=="*INITIAL_STRESS_BEAM") read_beam_stress();
        else if (key=="*PART") {
            const auto a = card(5,3);
            if (!parts.emplace(integer(a[0]),Part{integer(a[1]),integer(a[2]),integer(a[4]),a.source}).second) {
                where=a.source;
                throw std::runtime_error("Duplicate part ID");
            }
        } else if (key=="*SECTION_SOLID" || key=="*SECTION_BEAM") {
            read_section(key,header);
        } else if (key=="*HOURGLASS") {
            auto a = card(6);
            // Some compact decks omit HGID and start with IHQ, QM.
            if (a[1]!=std::floor(a[1])) a.values = {0,a[0],a[1],a[2],a[3],a[4]};
            hourglass[integer(a[0])] = a;
        } else if (key=="*MAT_ELASTIC" || key=="*MAT_001") read_material(Kind::Elastic);
        else if (key=="*MAT_PLASTIC_KINEMATIC" || key=="*MAT_003") read_material(Kind::Plastic);
        else if (key=="*MAT_PIECEWISE_LINEAR_PLASTICITY" || key=="*MAT_024") read_material(Kind::Piecewise);
        else if (key=="*MAT_CSCM" || key=="*MAT_159") read_cap(false);
        else if (key=="*MAT_CSCM_CONCRETE" || key=="*MAT_159_CONCRETE") read_cap(true);
        else if (key=="*MAT_CONCRETE_DAMAGE_REL3" || key=="*MAT_072R3") read_material(Kind::KC);
        else if (key=="*MAT_RIGID" || key=="*MAT_020") read_material(Kind::Rigid);
        else if (key=="*MAT_ADD_EROSION") read_erosion();
        else if (key=="*DEFINE_CURVE") read_curve();
        else if (key=="*DEFINE_BOX") {
            const auto b=card(7,7);
            if (!boxes.emplace(integer(b[0]),b).second) throw std::runtime_error("Duplicate box ID");
        } else if (key=="*INITIAL_VELOCITY_NODE") {
            while (data()) velocities.push_back({Velocity::Point,card(7,2)});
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
            while (data()) faces.push_back(card(4,3));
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
        } else if (key=="*SET_NODE_LIST") read_set(node_sets);
        else if (key=="*SET_PART_LIST") read_set(part_sets);
        else if (key=="*SET_BEAM_LIST") read_set(beam_sets);
        else if (key=="*SET_SOLID") read_set(solid_sets);
        else if (key=="*DELETE_PART") read_delete(deleted_parts);
        else if (key=="*DELETE_ELEMENT_SOLID") read_delete(deleted_solids);
        else if (key=="*DELETE_ELEMENT_BEAM") read_delete(deleted_beams);
        else if (key=="*BOUNDARY_SPC_SET" || key=="*BOUNDARY_SPC_NODE") {
            while (data()) boundaries.push_back({key=="*BOUNDARY_SPC_SET",false,false,card()});
        } else if (key=="*BOUNDARY_PRESCRIBED_MOTION_SET" ||
                   key=="*BOUNDARY_PRESCRIBED_MOTION_NODE" ||
                   key=="*BOUNDARY_PRESCRIBED_MOTION_RIGID") {
            while (data()) boundaries.push_back({key=="*BOUNDARY_PRESCRIBED_MOTION_SET",true,
                key=="*BOUNDARY_PRESCRIBED_MOTION_RIGID",card(8,4)});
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
        } else if (key=="*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE") read_contact();
        else if (key=="*DATABASE_CROSS_SECTION_PLANE") {
            section_planes.push_back(card(7,7));
        }
    }

    // *PART normally has an implicit title card. Compact decks sometimes
    // start immediately with PID, SECID and MID, including parameter IDs.
    bool part_data() const {
        const auto s = trim(line);
        if (s.empty() || Text("0123456789+&").find(s.front())==Text::npos) return false;
        int ids[3]{};
        try {
            return fields(line,ids,3,10)==3;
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
            if (name!="*SECTION_SOLID" && name!="*SECTION_BEAM" && name!="*LOAD_BLAST_ENHANCED")
                classify(name,support);
            if (name=="*END") {
                if (!source.close()) break;
                next();
                continue;
            }
            const auto header = where;
            next(name=="*INITIAL_STRESS_SOLID");
            if (support==KeywordSupport::Supported && name!="*KEYWORD") {
                if (data() && (key.heading || (name=="*PART" && !part_data())))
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
                } else block(name,header);
            }
            while (data()) next(); // Compat, blocker payloads and optional tails.
        }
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
            if (std::find(n,n+j,n[j])!=n+j) throw std::runtime_error("Repeated solid corner");
            p[j]=nodes[n[j]].x-nodes[n[0]].x;
        }
        if (count==6 && !(solid_geometry(e.form,p).volume>0)) {
            std::swap(n[1],n[2]); std::swap(n[4],n[5]);
            std::swap(p[1],p[2]); std::swap(p[4],p[5]);
        }
        if (!(solid_geometry(e.form,p).length>0))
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

    int partition() {
        for (const auto& h : early_beam_stress) {
            where=h.source;
            if (!deleted_beams.count(h.eid) && !import_beam(h))
                throw std::runtime_error("Unknown beam stress EID or endpoint");
        }
        for (const auto& h : early_stress) {
            where=h.source;
            const auto it=solid_ids.find(h.eid);
            if (it!=solid_ids.end()) import_solid(it->second,h);
        }
        std::map<std::pair<int,int>,int> material_index;
        std::set<int> rigid_pids;
        std::size_t kept=0;
        for (auto& e : solids) {
            if (deleted_parts.count(e.pid) || deleted_solids.count(e.eid)) continue;
            where=e.source;
            const auto& part=lookup(parts,e.pid,"part");
            where=part.source;
            const auto& mat=lookup(materials,part.mid,"material");
            where=e.source;
            connectivity(e,part.section);
            if (mat.kind==Kind::Rigid) {
                rigid_pids.insert(e.pid);
                rigid_solids.push_back(e);
                continue;
            }
            const auto inserted=material_index.emplace(std::make_pair(part.mid,part.hg),
                                                       int(model.solid_materials.size()));
            if (inserted.second) model.solid_materials.push_back(solid_material(part));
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
                if (old>=alive.size() || alive[old]==2) continue;
                model.initial_solid_data[e]=states[old];
                model.initial_solid_alive[e]=alive[old];
                ++info.imported_solid_stress_count;
            }
            if (!info.imported_solid_stress_count) {
                model.initial_solid_data.clear();
                model.initial_solid_alive.clear();
            }
        }
        solid_ids.clear();
        kept=0;
        auto& history=model.initial_beam_data;
        info.imported_beam_stress_count=0;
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
            if (i<history.size()) {
                history[kept]=history[i];
                if (history[kept].length>0) ++info.imported_beam_stress_count;
            }
            beams[kept++]=b;
        }
        beams.resize(kept);
        if (info.imported_beam_stress_count) history.resize(kept);
        else history.clear();
        info.raw_node_count=nodes.size();
        info.deformable_solid_count=solids.size();
        info.rigid_solid_count=rigid_solids.size();
        info.beam_count=beams.size();
        info.rigid_beam_count=rigid_beams.size();
        if (solids.empty() && beams.empty() && rigid_solids.empty() && rigid_beams.empty())
            throw std::runtime_error("No active elements");

        int plate_pid=0;
        bool coupled=false;
        if (has_contact) {
            where=contact_pair.source;
            std::set<int> candidates;
            for (const auto& e : rigid_solids) candidates.insert(e.pid);
            if (candidates.size()==1) plate_pid=*candidates.begin();
            else for (int k=0; k<2; ++k) {
                const int pid=integer(contact_pair[k]);
                if (candidates.count(pid)) plate_pid=pid;
            }
            if (!plate_pid || solids.empty()) throw std::runtime_error("Expected rigid contact plate");
            // Keep the existing plate integrator for its supported Y/RZ
            // contact problem. Never discard other forces or attachments.
            PlateMesh plate;
            for (const auto& e : rigid_solids) if (e.pid==plate_pid) {
                where=e.source;
                if (solid_corners(e.form)!=8) throw std::runtime_error("Expected Hex8 contact plate");
                Vec<double> p[8];
                for (int a=0; a<8; ++a) {
                    const auto& node=nodes[e.n[a]];
                    if (node.solid>=0 || node.beam>=0) coupled=true;
                    p[a]=node.x;
                }
                plate.add(p);
            }
            model.contact=true;
            plate.finish(model.plate,materials.at(parts.at(plate_pid).mid));
            for (const auto& a : rigid_merges)
                if (a[0]==plate_pid || a[1]==plate_pid) coupled=true;
            for (const auto& a : rigid_loads) if (a[0]==plate_pid) coupled=true;
            for (const auto& a : extra_nodes) if (a[0]==plate_pid) coupled=true;
            for (const auto& a : extra_sets) if (a[0]==plate_pid) coupled=true;
            for (const auto& bc : boundaries) {
                const auto& a=bc.data;
                if (!bc.rigid || a[0]!=plate_pid) continue;
                if (a[2]==1 || a[7]>0 || (a[6]>0 && a[6]<model.cfg.tend)) coupled=true;
                if (a[1]!=2) {
                    const auto& c=lookup(curves,integer(a[3]),"plate curve");
                    for (auto point : c) if (point.value!=0) coupled=true;
                }
            }
            if (!node_loads.empty() || !velocities.empty() || !face_cards.empty()) coupled=true;
            if (!coupled) rigid_pids.erase(plate_pid);
        }
        for (const auto& c : cnrbs) {
            where=c.first.source;
            const int pid=integer(c.first[0]);
            if (pid<=0 || pid==plate_pid || !rigid_pids.insert(pid).second)
                throw std::runtime_error("Invalid or duplicate CNRB PID");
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
            if (parts.count(pid)) spec.locks=constraints(materials.at(parts.at(pid).mid).b);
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
            }
        }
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
                SolverConfig law;
                law.young=mat.a[2];
                steel(mat,law);
                law.validate();
                auto b=beam_material<T>(mat,lookup(diameters,part.section,"beam section"),law);
                if (!beam_strength.count(part.mid))
                    beam_strength[part.mid]={law.src,law.srp,
                        structural_detail::append(model.beam_tables,law.hardening),
                        structural_detail::append(model.beam_tables,law.rate)};
                b.dynamic=beam_strength.at(part.mid);
                by_part.emplace(raw.pid,b);
            }
            BeamElement<T> b{nodes[raw.a].beam,nodes[raw.b].beam,by_part.at(raw.pid)};
            if (raw.guide>0) {
                where=raw.source;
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

    static int rigid_axis(double value) {
        const int dof=integer(value);
        if (dof<1 || dof==4 || dof>7) throw std::runtime_error("Unexpected rigid DOF");
        return dof<4 ? dof-1 : dof-2;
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
            Vec<double> p[8];
            for (int j=0; j<count; ++j) p[j]=nodes[e.n[j]].x-nodes[e.n[0]].x;
            const double rho=materials.at(parts.at(e.pid).mid).a[1];
            const double dm=solid_geometry(e.form,p).volume*rho/count;
            if (!(dm>0 && std::isfinite(dm))) throw std::runtime_error("Invalid rigid mass");
            for (int a=0; a<count; ++a) add_point(i,e.pid,e.n[a],dm);
        }
        for (const auto& e : rigid_beams) {
            const auto& part=parts.at(e.pid);
            where=part.source;
            BeamMaterial<double> section;
            section.D=lookup(diameters,part.section,"beam section");
            const double rho=materials.at(part.mid).a[1];
            where=e.source;
            const int i=body(e.pid);
            const auto chord=nodes[e.b].x-nodes[e.a].x;
            const double mass=rho*section.area()*std::sqrt(dot(chord,chord));
            if (!(section.D>0 && mass>0 && std::isfinite(mass)))
                throw std::runtime_error("Invalid rigid beam section or mass");
            const double rotary=.5*mass*beam_gyration2(section);
            add_point(i,e.pid,e.a,.5*mass,rotary);
            add_point(i,e.pid,e.b,.5*mass,rotary);
            model.rigid_bodies[i].rotary_inertia+=mass*beam_gyration2(section);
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
                if (nodes[n].solid>=0) spec.solid_nodes.push_back(nodes[n].solid);
                if (nodes[n].beam>=0) spec.beam_nodes.push_back(nodes[n].beam);
            }
        }
        for (const auto& a : rigid_loads) {
            where=a.source;
            const int i=body(integer(a[0]));
            model.rigid_bodies[i].loads.push_back({rigid_axis(a[1]),curve(a[2],scale(a[3]))});
        }
    }

    void make_sections() {
        // M4 emits paired concrete and rebar cuts at the same Y. Coalesce
        // only those pairs covering the whole domain into the legacy output.
        std::vector<SectionPlane> axial;
        for (const auto& a : section_planes) {
            where=a.source;
            const Vec<double> point{a[1],a[2],a[3]}, head{a[4],a[5],a[6]};
            SectionPlane p{point,head-point,integer(a[0])};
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
            } else {
                for (std::size_t k=i; k<j; ++k) model.section_planes.push_back(axial[k]);
            }
            i=j;
        }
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
        make_velocities();
        make_loads();
        model.part_sets=std::move(part_sets);
        model.solid_bc.resize(model.solid.node_count());
        model.beam_bc.resize(model.beam_x.size());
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
    explicit Reader(const std::string& path) : source(path) {}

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
        result.raw_element_count = solids.size()+beams.size();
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
            make_beams();
            controls(rigid_pid);
            model.cfg.validate();
            if (summary) *summary = std::move(info);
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
