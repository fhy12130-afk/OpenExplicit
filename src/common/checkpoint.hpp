#pragma once

#include "fields.hpp"
#include "output_schedule.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <string>
#include <type_traits>

namespace fhy {
namespace checkpoint_detail {

// Let Step::next apply the same clipping and half-kick rules at a physical
// output time as at tend. A fixed number of cycles keeps the original grid.
FHY_HD inline bool advance_bar(Step& s,const SolverInputs& cfg,const OutputSchedule& schedule) {
    if (!schedule.enabled || cfg.steps) return s.next(cfg);
    SolverInputs clipped=cfg;
    double dt=0;
    schedule.clip(s.time,clipped.tend,dt);
    return s.next(clipped);
}

// The top actuator follows the prescribed displacement. The assembled
// resistance is work-conjugate to u (both negative under compression).
struct BarWork {
    double resistance=0, displacement=0, initial_ke=0, external=0;
    FHY_HD void record(double force, double u, double ke, bool initial) {
        // The nodal value includes FP32 rounding. Seed the initial pair
        // without counting the pre-existing deformation on restart.
        if (initial) initial_ke=ke;
        else external+=.5*(resistance+force)*(u-displacement);
        displacement=u;
        resistance=force;
    }
    // The prescribed speed also accelerates the top's lumped mass.
    FHY_HD double total(double ke) const { return external+(ke-initial_ke); }
};

template<class T>
std::vector<int> actuator_nodes(const Mesh<T>& m, const OutputSchedule& schedule) {
    std::vector<int> top;
    if (schedule.enabled & OutputSchedule::databases)
        for (int i=0; i<m.node_count(); ++i)
            if (m.bc[i]&Top) top.push_back(i);
    return top;
}

template<class T>
bool free_work_needed(const Mesh<T>& m,const SolverConfig& cfg,const OutputSchedule& schedule) {
    return (schedule.enabled & OutputSchedule::databases) &&
           (cfg.damping || cfg.rayleigh_alpha || !m.load_x.empty() || !m.load_y.empty() || !m.load_z.empty());
}

// For free DOFs, power is load minus the damping force times the mean
// velocity during this kick. The actuator already accounts for fixed axes.
template<class T>
FHY_HD void bar_move(const Fields<T>& a,int n,Vec<T> resistance,const Step& s,T damping,
                     double* free_work) {
    const auto before=free_work ? a.v.get(n) : Vec<T>{};
    a.move(n,resistance,s,damping);
    if (!free_work) return;
    const auto after=a.v.get(n);
    const auto mask=a.bc[n];
    const double c=double(a.mass[n])*damping;
    double power=0;
    if (!(mask&LockX)) power+=((a.load_x ? a.load_x[n] : 0.)-c*before.x)*(double(before.x)+after.x);
    if (!(mask&(Top|Bottom))) power+=((a.load_y ? a.load_y[n] : 0.)-c*before.y)*(double(before.y)+after.y);
    if (!(mask&LockZ)) power+=((a.load_z ? a.load_z[n] : 0.)-c*before.z)*(double(before.z)+after.z);
    free_work[n]+=.5*s.kick*power;
}

// Version 1 uses little-endian IEEE fields on the supported platforms.
struct Hash {
    std::uint64_t value = 14695981039346656037ULL;

    void add(const void* data, std::size_t bytes) {
        const auto* p = static_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < bytes; ++i)
            value = (value ^ p[i]) * 1099511628211ULL;
    }

    template<class U>
    void add(const std::vector<U>& v) { add(v.data(),v.size()*sizeof(U)); }

    void add(const RubberConfig& r) {
        // Preserve the original v6 input fingerprint for quadratic volume laws.
        add(&r,(r.inv_d2 || r.inv_d3) ? sizeof(r) : offsetof(RubberConfig,inv_d2));
    }
};

template<class T>
std::uint64_t topology(const Mesh<T>& m) {
    Hash hash;
    hash.add(m.nodes);
    hash.add(m.bc);
    return hash.value;
}

// The target time, output cadence and assembly may change on restart.
// Protect the reference geometry, CSR order, loads and integration inputs.
template<class T>
std::uint64_t setup(const Mesh<T>& m, const SolverConfig& c) {
    Hash hash;
    hash.add(m.X0); hash.add(m.Y0); hash.add(m.Z0);
    hash.add(m.node_corner_ptr); hash.add(m.node_corner_idx);
    const std::vector<T>* const loads[] = {&m.load_x, &m.load_y, &m.load_z};
    for (auto v : loads) {
        const std::uint64_t size = v->size();
        hash.add(&size,sizeof(size));
        hash.add(*v);
    }
    const double input[] = {c.young,c.poisson,c.rho,c.qm,c.q1,c.q2,c.damping,c.delta,
                            c.ramp,c.tssfac,c.dt,double(c.cfl_every),double(c.profile)};
    hash.add(input,sizeof(input));
    if (c.rayleigh_alpha || c.rayleigh_beta) {
        const double rayleigh[]={c.rayleigh_alpha,c.rayleigh_beta};
        hash.add(rayleigh,sizeof(rayleigh));
    }
    if (c.material == MaterialModel::J2Plastic) {
        const double plastic[] = {c.sigy,c.etan,c.beta};
        hash.add(plastic,sizeof(plastic));
    } else if (c.material == MaterialModel::KCConcrete) {
        static_assert(sizeof(KCParams) == 75*sizeof(double), "Hash requires no padding");
        hash.add(&c.kc,sizeof(c.kc));
        const double erosion[] = {c.voleps,c.mxeps,double(c.enable_erosion)};
        hash.add(erosion,sizeof(erosion));
    }
    if (c.material==MaterialModel::CSCM) {
        static_assert(sizeof(CSCMParams)==43*sizeof(double),"Unpadded CSCM data");
        hash.add(&c.cscm,sizeof(c.cscm));
    }
    if (c.history_size()) {
        if (c.material==MaterialModel::JohnsonCook) hash.add(&c.extended().jc,sizeof(c.extended().jc));
        if (rubber_model(c.material)) hash.add(c.extended().rubber);
        if (foam_model(c.material)) hash.add(&c.extended().foam,sizeof(FoamConfig));
        if (c.material==MaterialModel::BrittleDamage) hash.add(&c.extended().brittle,sizeof(BrittleConfig));
        if (c.material>=MaterialModel::SoilFoam && c.material<=MaterialModel::GeologicCap) {
            // Exclude any alignment padding following the final int.
            hash.add(&c.extended().geo,offsetof(GeotechConfig,nplot)+sizeof(c.extended().geo.nplot));
        }
        if (c.eos_model()!=EosModel::None) hash.add(&c.extended().eos,sizeof(c.extended().eos));
    }
    if (c.src || c.srp || c.fs_fail || !c.rate.empty() || !c.hardening.empty()) {
        const double strength[]={c.src,c.srp,c.fs_fail,double(c.rate.size()),double(c.hardening.size())};
        hash.add(strength,sizeof(strength));
        hash.add(c.rate); hash.add(c.hardening);
    }
    static_assert(sizeof(Erosion)==12*sizeof(double),"Unpadded erosion parameters");
    if (c.erosion.active() || c.erosion.numfip!=1 || c.erosion.ncs!=1)
        hash.add(&c.erosion,sizeof(c.erosion));
    return hash.value;
}

struct Header {
    char magic[8];
    std::uint32_t version, precision_bytes, material_model, assembly_mode, nn, ne;
    std::uint64_t topology_hash, setup_hash;
};

static_assert(sizeof(Header) == 48 && sizeof(Step) == 56 && sizeof(int) == 4,
              "Checkpoint v1 requires fixed-width fields without padding");
static_assert(std::is_trivially_copyable<Step>::value, "Checkpoint clock must be POD");

} // namespace checkpoint_detail

template<class T>
struct Checkpoint {
    static_assert(std::is_same<T,float>::value || std::is_same<T,double>::value, "FP32 or FP64");
    using Input = const Checkpoint*;
    using Output = Checkpoint*;

    Step step{};
    int until_cfl = 0;
    MaterialModel material = MaterialModel::Elastic;
    AssemblyMode assembly = AssemblyMode::Gather;
    std::uint64_t topology_hash = 0, setup_hash = 0;
    std::vector<T> u, v, corner, f, stress, Q, epsp, back;
    std::vector<double> ie, hg;
    std::vector<unsigned char> alive;
    std::vector<T> kc_lam, kc_ev_min, kc_ev_p, kc_V0;
    std::vector<T> kc_visc_p, kc_V_prev, kc_eta_slope;
    std::vector<CSCMState<T>> cscm;

    void resize(std::size_t nn, std::size_t ne, bool can_fail=false) {
        const bool plastic = material == MaterialModel::J2Plastic;
        const bool cap = material == MaterialModel::CSCM;
        u.resize(3*nn); v.resize(3*nn);
        corner.resize(assembly == AssemblyMode::Gather ? 24*ne : 0);
        f.resize(assembly == AssemblyMode::Atomic ? 3*nn : 0);
        stress.resize(6*ne); Q.resize(12*ne);
        ie.resize(ne); hg.resize(ne);
        epsp.resize(plastic || cap ? ne : 0); back.resize(plastic ? 6*ne : 0);
        const auto nk = material == MaterialModel::KCConcrete ? ne : 0;
        alive.resize(can_fail || cap || nk ? ne : 0,1);
        cscm.resize(cap ? ne : 0);
        kc_lam.resize(nk); kc_ev_min.resize(nk); kc_ev_p.resize(nk); kc_V0.resize(nk);
        kc_visc_p.resize(nk); kc_V_prev.resize(nk); kc_eta_slope.resize(nk);
    }

    Fields<T> host_fields(const Mesh<T>& m, const T* mass) {
        const int nn = m.node_count(), ne = m.element_count();
        const bool gather = assembly == AssemblyMode::Gather;
        return {nn, ne, m.nodes.data(), m.node_corner_ptr.data(), m.node_corner_idx.data(),
                m.bc.data(), m.X0.data(), m.Y0.data(), m.Z0.data(), mass,
                m.load_x.empty() ? nullptr : m.load_x.data(),
                m.load_y.empty() ? nullptr : m.load_y.data(),
                m.load_z.empty() ? nullptr : m.load_z.data(),
                planes(u.data(),nn), planes(v.data(),nn),
                gather ? Axes<T>{} : planes(f.data(),nn),
                gather ? planes(corner.data(),8*ne) : Axes<T>{},
                stress.data(), Q.data(), ie.data(), hg.data(), epsp.data(), back.data(),
                alive.empty() ? nullptr : alive.data(),
                kc_lam.data(), kc_ev_min.data(), kc_ev_p.data(), kc_V0.data(),
                kc_visc_p.empty() ? nullptr : kc_visc_p.data(),
                kc_V_prev.data(), kc_eta_slope.data(), cscm.data()};
    }

    void stamp(const Mesh<T>& m, const SolverConfig& c) {
        topology_hash = checkpoint_detail::topology(m);
        setup_hash = checkpoint_detail::setup(m,c);
    }

    void validate(std::size_t nn, std::size_t ne, bool initial_frame=false) const {
        const bool plastic = material == MaterialModel::J2Plastic;
        const bool cap = material == MaterialModel::CSCM;
        if (!nn || !ne || u.size() != 3*nn || v.size() != 3*nn ||
            corner.size() != (assembly == AssemblyMode::Gather ? 24*ne : 0) ||
            f.size() != (assembly == AssemblyMode::Atomic ? 3*nn : 0) ||
            stress.size() != 6*ne || Q.size() != 12*ne || ie.size() != ne || hg.size() != ne ||
            epsp.size() != (plastic || cap ? ne : 0) || back.size() != (plastic ? 6*ne : 0) ||
            cscm.size() != (cap ? ne : 0))
            throw std::runtime_error("Invalid checkpoint field sizes");
        if ((!alive.empty() || cap || material == MaterialModel::KCConcrete) && alive.size()!=ne)
            throw std::runtime_error("Invalid checkpoint deletion count");
        for (auto flag : alive)
            if (flag>1) throw std::runtime_error("Invalid checkpoint deletion flag");
        for (const auto& a : cscm) {
            if (!(a.V0>0 && std::isfinite(a.V0) && std::isfinite(a.kappa) && std::isfinite(a.evp) &&
                  a.damage>=0 && a.damage<=1 && a.dc>=0 && a.dc<=1 && a.dt>=0 && a.dt<=1 &&
                  std::isfinite(a.rt) && std::isfinite(a.rc) && std::isfinite(a.at) && std::isfinite(a.ac)))
                throw std::runtime_error("Invalid CSCM history");
            for (int i=0; i<6; ++i)
                if (!(std::isfinite(a.vp[i]) && std::isfinite(a.strain[i]) && std::isfinite(a.back[i])))
                    throw std::runtime_error("Nonfinite CSCM stress or strain");
        }
        const auto nk = material == MaterialModel::KCConcrete ? ne : 0;
        if (kc_lam.size() != nk || kc_ev_min.size() != nk ||
            kc_ev_p.size() != nk || kc_V0.size() != nk || kc_visc_p.size() != nk ||
            kc_V_prev.size() != nk || kc_eta_slope.size() != nk)
            throw std::runtime_error("Invalid K&C field sizes");
        for (std::size_t i = 0; i < nk; ++i)
            if (!(kc_V0[i] > 0 && kc_lam[i] >= 0 && kc_ev_min[i] <= 0) ||
                !std::isfinite(kc_V0[i]) || !std::isfinite(kc_ev_min[i]) ||
                !std::isfinite(kc_lam[i]) || !std::isfinite(kc_ev_p[i]) ||
                !std::isfinite(kc_visc_p[i]) || !std::isfinite(kc_eta_slope[i]) ||
                !(kc_V_prev[i] >= 0 && std::isfinite(kc_V_prev[i])))
                throw std::runtime_error("Invalid K&C history");
        const bool fresh = (nk || initial_frame) && step.step == 0 && step.time == 0 && step.dt == 0 &&
                           step.kick == 0 && step.stable_dt > 0 && until_cfl > 0;
        if (!fresh && !(step.step > 0 && std::floor(step.step) == step.step && step.time > 0 &&
              step.dt > 0 && step.stable_dt > 0 && step.kick > 0 && until_cfl > 0))
            throw std::runtime_error("Invalid checkpoint clock");
        const double clock[] = {step.step, step.time, step.dt, step.stable_dt, step.kick,
                                step.prescribed_u, step.prescribed_v};
        for (double x : clock)
            if (!std::isfinite(x)) throw std::runtime_error("Nonfinite checkpoint clock");
    }

    void check_inputs(const Mesh<T>& m, const SolverConfig& c) const {
        if (material != c.material || until_cfl > c.cfl_every ||
            alive.size() != (c.deletable() ? std::size_t(m.element_count()) : 0) ||
            topology_hash != checkpoint_detail::topology(m) ||
            setup_hash != checkpoint_detail::setup(m,c))
            throw std::runtime_error("Checkpoint mesh, material or integration settings mismatch");
        validate(m.node_count(),m.element_count(),true);
    }

    // Only the first kick consumes this field. A nodal sum has no unique
    // inverse, so put it in one incident slot; evaluation replaces every slot.
    std::vector<T> convert_resistance(const Mesh<T>& m) const {
        const int nn = m.node_count(), nc = int(m.nodes.size());
        const bool to_gather = assembly == AssemblyMode::Atomic;
        std::vector<T> out(3ULL*(to_gather ? nc : nn));
        for (int n = 0; n < nn; ++n) {
            const int begin = m.node_corner_ptr[n], end = m.node_corner_ptr[n+1];
            for (int j = 0; j < 3; ++j) {
                const std::size_t node = std::size_t(j)*nn + n, base = std::size_t(j)*nc;
                if (to_gather && begin < end) out[base + m.node_corner_idx[begin]] = f[node];
                if (!to_gather)
                    for (int k = begin; k < end; ++k)
                        out[node] += corner[base + m.node_corner_idx[k]];
            }
        }
        return out;
    }
};

template<class T>
struct BarOutput {
    OutputSchedule schedule{};
    RuntimeControl* control=nullptr; // host only, polled at completed step/batch boundaries
    bool plot_energy=false;
    virtual bool needs_full_state() const { return true; }
    virtual ~BarOutput() = default;
    virtual void append(const Checkpoint<T>& state,unsigned mask,double external_work)=0;
};

namespace checkpoint_detail {

// Use a single field order for both directions. No vector metadata or pointers
// go to disk. All array extents come from the caller's validated mesh.
template<class State, class IO>
void payload(State& s, IO transfer) {
    transfer(&s.step,sizeof(s.step));
    transfer(&s.until_cfl,sizeof(s.until_cfl));
    auto field = [&](auto& v) {
        if (!v.empty()) transfer(v.data(),v.size()*sizeof(v[0]));
    };
    field(s.u); field(s.v); field(s.corner); field(s.f);
    field(s.stress); field(s.Q); field(s.ie); field(s.hg); field(s.epsp); field(s.back);
    // Model-specific v1 suffix. Legacy models have no bytes here.
    field(s.alive); field(s.kc_lam); field(s.kc_ev_min); field(s.kc_ev_p); field(s.kc_V0);
    field(s.kc_visc_p); field(s.kc_V_prev); field(s.kc_eta_slope);
    field(s.cscm);
}

} // namespace checkpoint_detail

template<class T>
void save_checkpoint(const std::string& path, const Checkpoint<T>& s) {
    using namespace checkpoint_detail;
    // sw1 may run after initialization and before the first kick.
    s.validate(s.u.size()/3,s.ie.size(),true);
    const Header h{{'F','H','Y','C','K','P','T','1'},1,sizeof(T),
                   std::uint32_t(s.material),std::uint32_t(s.assembly),
                   std::uint32_t(s.u.size()/3),std::uint32_t(s.ie.size()),
                   s.topology_hash,s.setup_hash};
    std::ofstream out(path,std::ios::binary);
    if (!out) throw std::runtime_error("Cannot create checkpoint: " + path);
    Hash hash;
    auto write = [&](const void* p, std::size_t bytes) {
        hash.add(p,bytes);
        out.write(static_cast<const char*>(p),std::streamsize(bytes));
    };
    write(&h,sizeof(h));
    payload(s,write);
    out.write(reinterpret_cast<const char*>(&hash.value),sizeof(hash.value));
    out.close();
    if (!out) throw std::runtime_error("Checkpoint write failed: " + path);
}

template<class T>
Checkpoint<T> load_checkpoint(const std::string& path, const Mesh<T>& m, const SolverConfig& c) {
    using namespace checkpoint_detail;
    m.validate();
    std::ifstream in(path,std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open checkpoint: " + path);
    Hash hash;
    auto read = [&](void* p, std::size_t bytes) {
        if (!in.read(static_cast<char*>(p),std::streamsize(bytes)))
            throw std::runtime_error("Truncated checkpoint: " + path);
        hash.add(p,bytes);
    };
    Header h{};
    read(&h,sizeof(h));
    if (std::memcmp(h.magic,"FHYCKPT1",8) || h.version != 1 || h.precision_bytes != sizeof(T) ||
        h.material_model != std::uint32_t(c.material) || h.assembly_mode > 1 ||
        h.nn != std::uint32_t(m.node_count()) || h.ne != std::uint32_t(m.element_count()))
        throw std::runtime_error("Invalid checkpoint header or incompatible precision, model or size");
    Checkpoint<T> s;
    s.material = c.material;
    s.assembly = AssemblyMode(h.assembly_mode);
    s.topology_hash = h.topology_hash;
    s.setup_hash = h.setup_hash;
    s.resize(h.nn,h.ne,c.deletable());
    payload(s,read);
    std::uint64_t footer;
    if (!in.read(reinterpret_cast<char*>(&footer),sizeof(footer)) || footer != hash.value ||
        in.peek() != std::char_traits<char>::eof() || in.bad())
        throw std::runtime_error("Invalid checkpoint checksum or length: " + path);
    s.check_inputs(m,c);
    return s;
}

} // namespace fhy
