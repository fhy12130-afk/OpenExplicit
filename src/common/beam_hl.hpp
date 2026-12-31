#pragma once

#include "j2.hpp"
#include <cmath>
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <unordered_map>

namespace fhy {

// CST=1, QR=2. Local x follows the chord. orient points towards local y.
template<class T>
struct BeamMaterial {
    T E = T(160e9), nu = T(.3), rho = T(7800), sigy = T(410e6), etan = T(1.5e9);
    T beta = T(.5), fs_fail = T(.14), D = T(.016);
    DynamicStrength dynamic{};

    FHY_HD T area() const { return T(.78539816339744830962)*D*D; }
    FHY_HD T shear() const { return E/(T(2)*(T(1)+nu)); }
    FHY_HD T hardening() const { return E*(etan/(E-etan)); }
    FHY_HD bool failed(T epsp) const { return fs_fail > 0 && epsp >= fs_fail; }

    void validate() const {
        const T vals[] = {E,nu,rho,sigy,etan,beta,fs_fail,D};
        for (T v : vals)
            if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite beam material");
        if (!(E > 0 && nu > -1 && nu < T(.5) && rho > 0 && sigy > 0 && etan >= 0 &&
              etan < E && beta >= 0 && beta <= 1 && fs_fail >= 0 && D > 0 && area() > 0 &&
              std::isfinite(dynamic.src) && std::isfinite(dynamic.srp) &&
              std::isfinite(area()) && std::isfinite(shear()) && std::isfinite(hardening())))
            throw std::invalid_argument("Invalid beam material or diameter");
    }
};

template<class T>
struct BeamElement {
    int a, b;
    BeamMaterial<T> mat{};
    Vec<T> orient{};
};

template<class T>
struct BeamFiber {
    Vec<T> stress{}, back{}; // 11, 12, 13. alpha22 = alpha33 = -alpha11/2
    T epsp{};
};

template<class T>
struct BeamFrame {
    Vec<T> x, y, z;
    FHY_HD Vec<T> local(Vec<T> v) const { return {dot(x,v),dot(y,v),dot(z,v)}; }
    FHY_HD Vec<T> global(Vec<T> v) const { return x*v.x + y*v.y + z*v.z; }
};

template<class T>
struct BeamState {
    BeamFiber<T> fiber[4]{};
    BeamFrame<T> frame{}, end[2]{};
    T length{};
};

template<class T>
struct BeamForces {
    Vec<T> force[2], moment[2]; // resisting force and moment at each end
};

template<class T>
FHY_HD inline Vec<T> beam_fiber_offset(const BeamMaterial<T>& m, int k) {
    const T d = m.D/T(4);
    return {0,k & 2 ? d : -d,k & 1 ? d : -d};
}

// Exact backward-Euler plane-stress return. d has engineering shears. The
// axial plastic correction uses E, the shear correction uses 3G. Taking
// one common radial scaling for both would violate consistency for nu != .5.
template<class T>
FHY_HD inline void beam_return(BeamFiber<T>& f, Vec<T> d, const BeamMaterial<T>& m,
                               double dt=1., const TimePoint* points=nullptr) {
    if (m.failed(f.epsp)) { f.stress = {}; return; }
    if (dt <= 0) return;
    const T G = m.shear(), H = m.hardening();
    // In a uniaxial fiber the axial strain is the equivalent strain.
    const double rate = m.dynamic.rate_sensitive()
        ? sqrt(double(d.x)*d.x+(double(d.y)*d.y+double(d.z)*d.z)/3.)/dt : 0.;
    const T scale = T(m.dynamic.factor(points,rate));
    const Vec<T> trial = f.stress + Vec<T>{m.E*d.x,G*d.y,G*d.z};
    const Vec<T> r{trial.x-T(1.5)*scale*f.back.x,trial.y-scale*f.back.y,trial.z-scale*f.back.z};
    const T Y = scale*(m.dynamic.tabulated() ? T(m.dynamic.flow(points,f.epsp))
                                           : m.sigy+m.beta*H*f.epsp);
    const T q = root(r.x*r.x + T(3)*(r.y*r.y+r.z*r.z));
    f.stress = trial;
    if (!(q > Y)) return;

    if (m.dynamic.tabulated()) {
        // MAT_024 is isotropic. Solve the two plane-stress denominators
        // with a common multiplier, even when the return crosses a knot.
        const T three_g = T(3)*G;
        T dp;
        if (r.y == 0 && r.z == 0) {
            dp = T(m.dynamic.increment(points,f.epsp,q,m.E,scale));
        } else {
            T lo = 0, hi = q/(m.E < three_g ? m.E : three_g);
            for (int i=0; i<std::numeric_limits<T>::digits+2; ++i) {
                const T p = (lo+hi)*T(.5);
                const T y = scale*T(m.dynamic.flow(points,double(f.epsp)+p));
                const T nx = r.x/(y+m.E*p), v = y+three_g*p;
                const T ny = r.y/v, nz = r.z/v;
                if (nx*nx+T(3)*(ny*ny+nz*nz) > T(1)) lo = p;
                else hi = p;
            }
            dp = hi;
        }
        const T y = scale*T(m.dynamic.flow(points,double(f.epsp)+dp));
        const T u = y/(y+m.E*dp), v = y/(y+three_g*dp);
        f.stress = {r.x*u,r.y*v,r.z*v};
        f.epsp += dp;
        if (m.failed(f.epsp)) f.stress = {};
        return;
    }

    // F(dp) = (r1/(Y+a dp))^2 + 3 |rt/(Y+b dp)|^2 - 1.
    // Monotone, convex on dp>=0. Newton from the lower bound never
    // overshoots, including pure kinematic and perfectly plastic limits.
    const T a = m.E+scale*H, b = T(3)*G+scale*H;
    T dp = (q-Y)/(a > b ? a : b);
    // A second lower bound matters for predominantly axial loading when
    // 3G is much larger than E. Pure axial loading is then exact at once.
    const T axial = ((r.x < 0 ? -r.x : r.x)-Y)/a;
    if (axial > dp) dp = axial;
    for (int i = 0; i < 24; ++i) {
        const T u = Y+a*dp, v = Y+b*dp;
        const T nx = r.x/u, ny = r.y/v, nz = r.z/v;
        const T xx = nx*nx, ss = T(3)*(ny*ny+nz*nz);
        const T res = xx+ss-T(1);
        if (res <= T(4)*std::numeric_limits<T>::epsilon()) break;
        dp += res/(T(2)*(xx*a/u+ss*b/v));
    }
    const T kin = (T(1)-m.beta)*H;
    const T ax = dp*(r.x/(Y+a*dp)), sy = dp*(r.y/(Y+b*dp)), sz = dp*(r.z/(Y+b*dp));
    f.back = f.back + Vec<T>{T(2)/T(3)*kin*ax,kin*sy,kin*sz};
    f.epsp += dp;
    f.stress = m.failed(f.epsp) ? Vec<T>{} :
               trial - Vec<T>{m.E*ax,T(3)*G*sy,T(3)*G*sz};
}

// Isotropic lumped rotary inertia, using the bending radius of gyration.
template<class T>
FHY_HD inline T beam_gyration2(const BeamMaterial<T>& m) { return m.D*m.D/T(16); }

template<class T>
FHY_HD inline double beam_dt(const BeamMaterial<T>& m, T length) {
    // 2/omega_max of the two-node lumped element. Bending and axial
    // modes coincide, Jp/A = 2 I/A. The shear mode couples translation
    // difference and mean rotation and bounds the step for long elements.
    const double L = length, G = m.shear();
    const double longitudinal = m.E > 2*G ? m.E : 2*G;
    const double transverse = G*(1 + L*L/(4*double(beam_gyration2(m))));
    return L*root(double(m.rho)/(longitudinal > transverse ? longitudinal : transverse));
}

namespace beam_detail {

template<class T>
FHY_HD inline Vec<T> unit(Vec<T> x) { return x*(T(1)/root(dot(x,x))); }

template<class T>
FHY_HD inline BeamFrame<T> triad(Vec<T> x, Vec<T> guide) {
    const Vec<T> z = unit(cross(x,guide));
    return {x,cross(z,x),z};
}

// Project the mean end directors onto the plane normal to the chord.
template<class T>
FHY_HD inline BeamFrame<T> section(Vec<T> x, const BeamFrame<T>& a, const BeamFrame<T>& b) {
    Vec<T> y = (a.y+b.y) + cross(a.z+b.z,x);
    const Vec<T> z = cross(x,y);
    if (dot(z,z) < T(1e-12)) {
        // Opposed directors. Continue with a single material director.
        const Vec<T> p = cross(a.z,x);
        y = dot(p,p) > T(.25) ? p : a.y;
    }
    return triad(x,y);
}

template<class T>
struct Spin {
    Vec<T> axis;
    T sn, cs;
    FHY_HD explicit Spin(Vec<T> r) {
        const T angle = root(dot(r,r));
        axis = angle > 0 ? r*(T(1)/angle) : Vec<T>{};
        sn = T(sin(double(angle)));
        cs = T(cos(double(angle)));
    }
    FHY_HD Vec<T> rotate(Vec<T> v) const {
        return v*cs + cross(axis,v)*sn + axis*((T(1)-cs)*dot(axis,v));
    }
    FHY_HD BeamFrame<T> update(const BeamFrame<T>& a) const {
        return triad(unit(rotate(a.x)),rotate(a.y));
    }

    // Logarithm of Q_new^T exp(dt*omega) Q_old. This removes the entire
    // rigid rotation before linearizing the small local deformation.
    FHY_HD Vec<T> relative(const BeamFrame<T>& old, const BeamFrame<T>& next) const {
        const auto x = next.local(rotate(old.x));
        const auto y = next.local(rotate(old.y));
        const auto z = next.local(rotate(old.z));
        const Vec<T> vee{y.z-z.y,z.x-x.z,x.y-y.x};
        const T c = x.x+y.y+z.z-T(1), s = root(dot(vee,vee));
        if (c >= 0 && s < T(1e-5)) return vee*T(.5);
        const T angle = T(atan2(double(s),double(c)));
        if (s > T(1e-5)) return vee*(angle/s);
        // Near pi the skew part vanishes. Recover the axis from R+I.
        Vec<T> d = x.x >= y.y && x.x >= z.z ? x+Vec<T>{1,0,0} :
                   y.y >= z.z ? y+Vec<T>{0,1,0} : z+Vec<T>{0,0,1};
        return unit(d)*(dot(d,vee) < 0 ? -angle : angle);
    }
};

} // namespace beam_detail

template<class T>
BeamState<T> make_beam_state(const BeamElement<T>& beam, Vec<T> chord) {
    beam.mat.validate();
    BeamState<T> s{};
    s.length = root(dot(chord,chord));
    if (!(s.length > 0 && std::isfinite(s.length)))
        throw std::invalid_argument("Invalid reference beam chord");
    const auto x = beam_detail::unit(chord);
    auto y = beam.orient;
    if (dot(y,y) == 0)
        y = std::abs(x.y) < T(.9) ? Vec<T>{0,1,0} : Vec<T>{1,0,0};
    const auto z = cross(x,y);
    if (!(dot(z,z) > T(1e-12)*dot(y,y)) || !std::isfinite(dot(z,z)))
        throw std::invalid_argument("Invalid beam director");
    s.frame = s.end[0] = s.end[1] = beam_detail::triad(x,y);
    return s;
}

// One axial station, four circular section fibers. At zero dt only
// reconstruct the resistances, e.g. on entry from an ASCII dynain file.
template<class T>
FHY_HD inline double advance_beam(const BeamElement<T>& beam, Vec<T> chord,
                                  Vec<T> wa, Vec<T> wb, double dt,
                                  BeamState<T>& s, unsigned char& alive, BeamForces<T>& out,
                                  const TimePoint* points=nullptr) {
    out = {};
    if (!alive) return DBL_MAX;
    const T L = root(dot(chord,chord));
    if (!(L > 0 && L <= std::numeric_limits<T>::max() && s.length > 0)) return 0;
    Vec<T> strain{}, curvature{};
    if (dt > 0) {
        const beam_detail::Spin<T> a(wa*T(dt)), b(wb*T(dt));
        s.end[0] = a.update(s.end[0]);
        s.end[1] = b.update(s.end[1]);
        const auto next = beam_detail::section(chord*(T(1)/L),s.end[0],s.end[1]);
        const auto da = a.relative(s.frame,next), db = b.relative(s.frame,next);
        const auto mean = (da+db)*T(.5);
        const T inv = T(2)/(s.length+L);
        curvature = (db-da)*inv;
        strain = {(L-s.length)*inv,-mean.z,mean.y};
        s.length = L;
        s.frame = next;
    }
    const auto& m = beam.mat;
    Vec<T> force{}, moment{};
    int count = 0;
    for (int k = 0; k < 4; ++k) {
        auto& f = s.fiber[k];
        const auto r = beam_fiber_offset(m,k);
        if (dt > 0) beam_return(f,strain+cross(curvature,r),m,dt,points);
        if (m.failed(f.epsp)) { f.stress = {}; continue; }
        ++count;
        force = force + f.stress;
        moment = moment + cross(r,f.stress);
    }
    if (!count) { alive = 0; return DBL_MAX; }
    const T weight = m.area()*T(.25);
    const auto F = s.frame.global(force)*weight, M = s.frame.global(moment)*weight;
    const auto couple = cross(F,chord)*T(.5);
    out = {{F*T(-1),F},{couple-M,couple+M}};
    return beam_dt(m,L);
}

namespace beam_detail {

// Accept space/comma separated cards, D exponents, and fixed-width
// records without separators, including adjacent negative fields.
inline int card(std::string line, double* values, int max_count, bool header) {
    for (char& c : line) {
        if (c == 'D' || c == 'd') c = 'E';
        if (c == ',') c = ' ';
    }
    line.resize(line.find_last_not_of(" \t\r")+1);
    const auto parse = [&](const std::string& text, int index) {
        char* end;
        const auto start = text.c_str();
        const double v = std::strtod(start,&end);
        if (start == end || *end || !std::isfinite(v)) return false;
        values[index] = v;
        return true;
    };
    for (int w = header ? 10 : 16; w >= (header ? 8 : 16); w -= 2) {
        const int n = int(line.size()/w);
        if (line.size()%w || n > max_count || (header && n < 7)) continue;
        int i = 0;
        for (; i < n && parse(line.substr(i*w,w),i); ++i) {}
        if (i == n) return n;
    }
    const char* p = line.c_str();
    int n = 0;
    while (*p) {
        if (n >= max_count) return -1;
        char* end;
        values[n] = std::strtod(p,&end);
        if (end == p || !std::isfinite(values[n]) ||
            (*end && *end != '-' && *end != '+' && !std::isspace(static_cast<unsigned char>(*end))))
            return -1;
        ++n;
        p = end;
    }
    return n;
}

// AX1..12 are the two transverse director vectors at each end (Hughes-Liu
// nodal fibers). Keep each end's orientation, rather than replacing both
// with the section average. Accept either node-major or director-major sets.
template<class T>
bool read_axes(BeamState<T>& s, const double* ax) {
    Vec<T> v[4];
    for (int k = 0; k < 4; ++k) {
        v[k] = {T(ax[3*k]),T(ax[3*k+1]),T(ax[3*k+2])};
        if (!(std::abs(dot(v[k],v[k])-1) < .005)) return false;
    }
    const int pairs[] = {1,2};
    for (int p : pairs) {
        if (std::abs(dot(v[0],v[p])) > .005 || std::abs(dot(v[3-p],v[3])) > .005) continue;
        const auto xa = unit(cross(v[0],v[p])), xb = unit(cross(v[3-p],v[3]));
        if (!(dot(xa,s.frame.x) > 0 && dot(xb,s.frame.x) > 0)) continue;
        s.end[0] = triad(xa,v[0]);
        s.end[1] = triad(xb,v[3-p]);
        s.frame = section(s.frame.x,s.end[0],s.end[1]);
        return true;
    }
    return false;
}

// Shared by the standalone dynain overlay and the streaming keyword reader.
// The caller supplies the reference frame reconstructed from the element chord.
template<class T>
const char* import_state(BeamState<T>& s, const double* data) {
    if (!beam_detail::read_axes(s,data+48)) return "Invalid beam end directors";
    const auto& q = s.frame;
    for (int k = 0; k < 4; ++k) {
        const auto v = data+12*k;
        if (v[6] < 0) return "Negative effective plastic strain";
        T sigma[] = {T(v[0]),T(v[1]),T(v[2]),T(v[3]),T(v[4]),T(v[5])};
        T alpha[] = {T(v[7]),T(v[8]),T(-v[7]-v[8]),T(v[9]),T(v[10]),T(v[11])};
        rotate_tensor(sigma,q.x,q.y,q.z);
        rotate_tensor(alpha,q.x,q.y,q.z);
        for (int j = 0; j < 6; ++j)
            if (!std::isfinite(sigma[j]) || !std::isfinite(alpha[j]) || !std::isfinite(T(v[6])))
                return "Beam state exceeds selected precision";
        s.fiber[k] = {{sigma[0],sigma[3],sigma[5]},{alpha[0],alpha[3],alpha[5]},T(v[6])};
    }
    return nullptr;
}

} // namespace beam_detail

// Import a complete beam set from a mixed dynain. Coordinates in beam_x
// must be those of the exported configuration. EIDs default to index+1.
// Parse transactionally, so a malformed record preserves the caller's state.
template<class T>
void apply_dynain_beam_state(std::vector<BeamState<T>>& state,
                             const std::vector<BeamElement<T>>& beams,
                             const std::vector<Vec<T>>& beam_x, const std::string& path,
                             const std::vector<int>& element_ids = {}) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open dynain: "+path);
    if (!element_ids.empty() && element_ids.size() != beams.size())
        throw std::invalid_argument("Mismatched beam EID table");
    std::unordered_map<int,int> pending;
    for (int i = 0; i < int(beams.size()); ++i) {
        const int id = element_ids.empty() ? i+1 : element_ids[i];
        if (id < 1 || !pending.emplace(id,i).second)
            throw std::invalid_argument("Invalid or duplicate beam EID");
    }
    std::vector<BeamState<T>> next(beams.size());
    int e = -1, used = 0, lineno = 0;
    double data[60]; // four sets of 6 stress, epsp, 5 history, then 12 axes
    std::string line;
    bool active = false;
    auto invalid = [&](const char* why) {
        return std::runtime_error(path+":"+std::to_string(lineno)+": "+why);
    };
    while (std::getline(in,line)) {
        ++lineno;
        const auto comment = line.find('$');
        if (comment != std::string::npos) line.resize(comment);
        const auto i = line.find_first_not_of(" \t\r");
        if (i == std::string::npos) continue;
        if (line[i] == '*') {
            if (e >= 0) throw invalid("Incomplete initial beam data");
            auto key = line.substr(i,line.find_first_of(" \t,\r",i)-i);
            for (char& c : key) c = char(std::toupper(static_cast<unsigned char>(c)));
            active = key == "*INITIAL_STRESS_BEAM";
            continue;
        }
        if (!active) continue;
        if (e < 0) {
            double h[8]{};
            if (beam_detail::card(line,h,8,true) < 7 || h[0] < 1 || h[0] > 2147483647 ||
                std::floor(h[0]) != h[0] || h[1]!=2 || h[2]!=4 || h[3]!=0 || h[4]!=1 ||
                h[5]!=5 || h[6]!=12 || h[7]!=0)
                throw invalid("Expected EID RULE=2 NPTS=4 LOCAL=0 LARGE=1 NHISV=5 NAXES=12");
            const auto it = pending.find(int(h[0]));
            if (it == pending.end()) throw invalid("Unknown or duplicate beam EID");
            e = it->second;
            pending.erase(it);
            used = 0;
            continue;
        }
        // Continuous 5F16 rows may straddle two 12-value fiber records.
        const int n = beam_detail::card(line,data+used,60-used,false);
        if (n < 1) throw invalid("Invalid beam field count or number");
        used += n;
        if (used != 60) continue;
        const auto& b = beams[e];
        auto& s = next[e];
        s = make_beam_state(b,beam_x.at(b.b)-beam_x.at(b.a));
        if (const auto* error = beam_detail::import_state(s,data)) throw invalid(error);
        e = -1;
    }
    if (in.bad() || e >= 0 || !pending.empty()) throw invalid("Incomplete *INITIAL_STRESS_BEAM");
    state.swap(next);
}

} // namespace fhy
