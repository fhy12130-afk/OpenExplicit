#include "unified_solver.hpp"
#include "arc_length.hpp"
#include "eigen_solver.hpp"
#include "eigen_output.hpp"
#include "spectral_solver.hpp"
#include <chrono>

namespace fhy {
namespace implicit_detail {

template<class T>
std::array<Vector,6> influence(const DofMap& d,const structural_detail::Workspace<T>& w,
                               const StructuralState<T>& s) {
    std::array<Vector,6> r;
    for (auto& v:r) v.resize(d.count);
    for (int i=0;i<d.body(d.nr);++i) {
        V x{};
        if (i<d.ns) x=rigid::fp64(w.x[i]+s.solid_u[i]);
        else if (i<d.body(0)) x=rigid::fp64(w.model.beam_x[i-d.ns]+s.beam_u[i-d.ns]);
        else x=s.rigid_centers[i-d.body(0)]+s.rigid_bodies[i-d.body(0)].u_cm;
        x.y+=w.model.solid.origin_y;
        for (int k=0;k<6;++k) {
            if (d(i,k)<0) continue;
            const int j=d.free[d(i,k)];
            if (j<0) continue;
            r[k][j]=1;
            if (k<3) for (int a=0;a<3;++a) r[a+3][j]=axis(cross(unit(a),x),k);
        }
    }
    return r;
}

template<class T>
std::vector<EigenMode> analyze(structural_detail::Workspace<T>& w,const StructuralState<T>& s,
                               int count,bool buckle,bool residual,bool write) {
    const auto& m=w.model;
    const auto& c=m.implicit;
    DofMap d(w,s,s.step.time);
    auto trial=s;
    const auto a=assemble(d,w,s,trial,Vector(d.size),0,0,!buckle,true,!buckle,c.consistent_mass);
    // Remove disconnected rows after erosion, retaining the mass of active
    // adjacent material. A free-free body still has its rigid modes.
    if (residual) {
        const auto diag=d.matrix(a.k).diagonal();
        std::vector<int> remap(d.count,-1);
        d.count=0;
        for (std::size_t i=0;i<diag.size();++i) if (diag[i]!=0) remap[i]=d.count++;
        for (int& j:d.free) if (j>=0) j=remap[j];
        for (auto& row:d.projection) {
            const auto old=row;
            row.n=0;
            for (int j=0;j<old.n;++j) row.add(remap[old.col[j]],old.value[j]);
        }
    }
    const auto k=d.matrix(a.k,a.kg,!buckle && !residual && c.igs?1:0);
    std::vector<EigenMode> modes;
    if (buckle) modes=solve_buckling(k,d.matrix(a.kg),count);
    else {
        const auto mass=d.matrix(a.mass);
        modes=solve_modal(k,mass,c.spectral.active()?std::min(count,d.count):count,c.center,c.lflag?c.lftend:0,c.rflag?c.rhtend:0);
        const auto directions=influence(d,w,s);
        modal_participation(modes,mass,directions);
        if (write && c.spectral.active())
            run_spectral(w,s,d,k,mass,modes,directions,a.damping);
    }
    if (write && !c.eigout.empty()) write_eigout(c.eigout,modes,buckle,m.title,s.step.time);
    if (write && !c.d3eigv.empty()) {
        auto expand=[&](const Vector& shape,StructuralState<T>& frame) {
            const auto x=d.expand(shape);
            frame.contact.plate.uy=0; frame.contact.plate.theta_z=0;
            for (int i=0;i<d.ns;++i) {
                frame.solid_u[i]=rigid::cast<T>(d.get(x,i));
                frame.solid_v[i]={};
            }
            for (int i=0;i<d.nb;++i) {
                frame.beam_u[i]=rigid::cast<T>(d.get(x,d.ns+i));
                frame.beam_rotation[i]=rigid::cast<T>(d.get(x,d.ns+i,3));
                frame.beam_v[i]={}; frame.beam_omega[i]={};
            }
            for (int i=0;i<d.nr;++i) {
                auto& b=frame.rigid_bodies[i];
                b.v_cm={}; b.omega={}; b.u_cm=d.get(x,d.body(i)); b.angle=d.get(x,d.body(i),3);
            }
        };
        write_d3eigv(c.d3eigv,m,s,modes,buckle,expand);
    }
    return modes;
}

// Thermal-only analysis owns its clock. No mechanical kick, tangent,
// wave-speed restriction or fictitious constraint is needed.
template<class T>
StructuralResult<T> thermal_only(const StructuralModel<T>& m,const StructuralState<T>* initial,
                                 StructuralOutput<T>* out,const ImplicitGpuOps* gpu) {
    const auto start=std::chrono::steady_clock::now();
    structural_detail::Workspace<T> w(m,initial,1);
    w.result.solid_mass=w.solid_phys;
    w.result.beam_mass=w.beam_phys;
    auto& s=w.result.state;
    const auto& c=m.multiphysics;
    const auto schedule=out?out->schedule:OutputSchedule{};
    unsigned written=schedule.enabled;
    record(w,out,written,false);
    while (!s.step.finished(m.cfg)) {
        if (out && out->control && out->control->poll([&](bool stop) {
            record(w,out,OutputSchedule::sense|(stop?schedule.enabled&~written:0u),stop);
        })) break;
        const double t=s.step.time;
        double dt=scalar_fem::thermal_dt(c,t,m.cfg.dt>0?m.cfg.dt:m.cfg.tend);
        double end=t+dt;
        if (!m.cfg.steps) {
            if (m.cfg.tend-end<=16*DBL_EPSILON*m.cfg.tend) end=m.cfg.tend;
            schedule.clip(t,end,dt);
        }
        dt=end-t;
        advance_thermal(m,s,dt,end,gpu);
        ++s.step.step;
        s.step.time=end; s.step.kick=s.step.dt=dt;
        ++s.unified.implicit_steps;
        s.unified.implicit_dt=dt;
        w.clock.step=s.step;
        const bool done=s.step.finished(m.cfg);
        written=schedule.due(t,s.step,done);
        record(w,out,written,done || (m.cfg.sample_every && int(s.step.step)%m.cfg.sample_every==0));
    }
    if (gpu) w.result.device_bytes=gpu->device_bytes();
    w.result.implicit_solver=(c.solver==2 || (!c.solver && (gpu || m.solid.node_count()>18000)))?"pcg":"ldl";
    w.result.loop_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return w.finish();
}

struct Segment { double end; bool implicit; };

inline std::vector<Segment> partition(const ImplicitConfig& c,double start,double end) {
    if (c.imflag==1 || !c.enabled || c.imflag==0) return {{end,c.enabled && c.imflag==1}};
    const auto& f=c.switch_curve;
    std::vector<double> events;
    for (std::size_t i=1;i<f.size();++i) {
        const auto a=f[i-1], b=f[i];
        if ((a.value>.5)==(b.value>.5)) continue;
        const double t=a.time+(b.time-a.time)*((.5-a.value)/(b.value-a.value));
        if (t>start && t<end) events.push_back(t);
    }
    events.push_back(end);
    std::vector<Segment> segments;
    const structural_detail::Curve curve{0,int(f.size())};
    for (double t:events) if (t>start) {
        const bool use=curve.value(f.data(),start+.5*(t-start))>.5;
        if (!segments.empty() && use==segments.back().implicit) segments.back().end=t;
        else segments.push_back({t,use});
        start=t;
    }
    return segments;
}

template<class T>
bool has_loads(const StructuralModel<T>& m) {
    if (!m.applied.nodes.empty() || !m.applied.faces.empty() || !m.beam_load.empty() ||
        !m.beam_torque.empty() || !m.solid.load_x.empty() || !m.solid.load_y.empty() ||
        !m.solid.load_z.empty() || !m.load_body_x.empty() || !m.load_body_y.empty() ||
        !m.load_body_z.empty() || !m.solid_motion.empty() || !m.beam_motion.empty()) return true;
    for (const auto& b:m.rigid_bodies) if (!b.loads.empty() || !b.motions.empty()) return true;
    return false;
}
} // namespace implicit_detail

template<class T>
void post_modal(const StructuralModel<T>& m,StructuralResult<T>& r) {
    const int count=m.implicit.post_modal;
    if (!count) return;
    structural_detail::Workspace<T> w(m,nullptr,1);
    auto& intact=w.result.state;
    // V0 supplies the crack-band length and the viscosity time scale.
    // It is mesh data, even for the undamaged comparison.
    auto clear_point=[](auto& h) {
        const T volume=h.kc.V0;
        h={};
        h.kc.V0=volume;
    };
    for (auto& h:intact.solid_state) clear_point(h);
    for (auto& h:intact.solid_ip_state) clear_point(h);
    auto pristine=[&](int e,int n,int width) {
        auto points=intact.history_view().point(e,width);
        for (int p=0;p<n;++p) {
            auto h=points.ip(p);
            for (int k=0;k<width;++k) h[k]=0;
            if (width!=Laminate::slots) h[0]=h[4]=h[8]=1;
        }
    };
    for (const auto& entry:m.initial_solid_ext) {
        const int e=entry.first;
        if (e<0 || e>=m.solid.element_count()) throw std::invalid_argument("Invalid imported solid ID");
        if (finite_solid(m.material(e).material))
            pristine(e,std::max(1,solid_extra_ips(m.solid.form(e))),m.material(e).history_size());
    }
    for (const auto& entry:m.initial_shell_ext) {
        const int e=entry.first;
        if (e<0 || e>=int(m.shells.size())) throw std::invalid_argument("Invalid imported shell ID");
        const int id=m.solid.element_count()+int(m.beams.size())+e;
        if (m.laminates.count(e)) pristine(id,m.shells[e].nip,Laminate::slots);
        if (m.shell_rubber.count(e)) pristine(id,m.shells[e].nip,9);
    }
    std::fill(intact.solid_alive.begin(),intact.solid_alive.end(),static_cast<unsigned char>(1));
    // Imported element histories belong to the final-state comparison
    // only. Rebuild local frames on the supplied reference mesh.
    for (std::size_t i=0;i<m.beams.size();++i) {
        const auto& beam=m.beams[i];
        intact.beam_state[i]=make_beam_state(beam,m.beam_x[beam.b]-m.beam_x[beam.a]);
        intact.beam_alive[i]=1;
    }
    for (std::size_t i=0;i<m.shells.size();++i) {
        auto& shell=intact.shell_state[i];
        const T area=shell.area;
        shell={};
        shell.area=area;
        intact.shell_alive[i]=1;
    }
    for (std::size_t i=0;i<m.discrete.size();++i) {
        auto spring=m.discrete[i];
        spring.restarted=false;
        intact.discrete_state[i]=make_discrete_state(spring,m.beam_x[spring.b]-m.beam_x[spring.a]);
    }
    r.intact_frequencies.clear();
    for (const auto& mode:implicit_detail::analyze(w,intact,count,false,true,false))
        r.intact_frequencies.push_back(mode.frequency);
    r.modes=implicit_detail::analyze(w,r.state,count,false,true,true);
    if (r.implicit_solver.empty()) r.implicit_solver="ldl";
}

template<class T>
StructuralResult<T> solve_unified(const StructuralModel<T>& m,const StructuralState<T>* initial,
                                  StructuralOutput<T>* output,StructuralBackend<T> explicit_solve,
                                  const ImplicitGpuOps* gpu) {
    using namespace implicit_detail;
    const auto start=std::chrono::steady_clock::now();
    const auto& c=m.implicit;
    c.validate();
    if (c.arc_length() && m.multiphysics.soln==1)
        throw std::invalid_argument("Thermal-only analysis cannot use arc length");
    if (m.multiphysics.soln==1) return thermal_only(m,initial,output,gpu);
    const bool buckle=c.imflag==1 && c.buckling_modes>0;
    const bool modal=c.imflag==1 && c.neig>0;
    if ((buckle || modal) && c.post_modal)
        throw std::invalid_argument("Use post-modal with a time integration deck");
    const bool preload=modal && !m.preload && !c.spectral.active() && has_loads(m) && m.cfg.tend>c.dt0 && !initial;
    // The explicit CFL makes the end time of a cycle-count run unknown.
    // Partition at every remaining crossing, then let the cumulative
    // clock stop the last active segment, even inside a curve interval.
    const bool count_switch=m.cfg.steps>0 && (c.imflag<0 || c.imflag==2);
    StructuralResult<T> r;
    bool first=true,completed=true;
    if (m.preload && (!initial || initial->step.time<m.preload->cfg.tend)) {
        auto prior=*m.preload;
        if (prior.preload || prior.implicit.imflag!=1 || prior.implicit.imass ||
            prior.implicit.neig || prior.implicit.arc_length() || prior.cfg.steps ||
            m.solid.nodes!=prior.solid.nodes || m.solid_node_ids!=prior.solid_node_ids ||
            m.beam_node_ids!=prior.beam_node_ids || (!modal && !(m.cfg.tend>prior.cfg.tend)))
            throw std::invalid_argument("Invalid static preload or incompatible second procedure");
        prior.database.enabled=m.database.enabled;
        prior.cfg.threads=m.cfg.threads;
        prior.cfg.sample_every=m.cfg.sample_every;
        prior.implicit.solver=c.solver;
        prior.implicit.validate();
        StructuralState<T> resumed;
        if (initial) {
            if (initial->setup_hash!=structural_detail::fingerprint(m))
                throw std::invalid_argument("Incompatible first-step restart");
            resumed=*initial;
            resumed.setup_hash=structural_detail::fingerprint(prior);
        }
        structural_detail::Workspace<T> w(prior,initial?&resumed:nullptr,1);
        w.result.solid_mass=w.solid_phys;
        w.result.beam_mass=w.beam_phys;
        // Outputs and in-flight checkpoints identify the complete deck.
        auto& s=w.result.state;
        s.setup_hash=structural_detail::fingerprint(m);
        s.unified.arc=c.arc_length();
        s.unified.preloaded_arc=c.arc_length();
        completed=implicit_segment(w,prior.cfg.tend,output,gpu,false,true);
        r=w.finish();
        if (!completed) return r;
        first=false;
    }
    const double begin=first?(initial?initial->step.time:0.):r.state.step.time;
    const double end=count_switch?DBL_MAX:m.cfg.tend;
    auto segments=partition(c,begin,end);
    if (segments.empty()) throw std::invalid_argument("Restart target already reached");
    for (const auto& segment:segments) {
        const StructuralState<T>* state=first?initial:&r.state;
        StructuralResult<T> part;
        if (segment.implicit) {
            structural_detail::Workspace<T> w(m,state,1);
            w.result.solid_mass=w.solid_phys;
            w.result.beam_mass=w.beam_phys;
            for (auto shared:m.shared_nodes) w.result.solid_mass[shared.solid]=w.beam_phys[shared.beam];
            if (modal && !preload) {
                loads(DofMap(w,w.result.state,begin),w,w.result.state,begin);
                if (first) record(w,output,output?output->schedule.enabled:0,true);
            } else if (c.arc_length()) completed=arc_segment(w,output,gpu);
            else completed=implicit_segment(w,segment.end,output,gpu,buckle,first);
            if (completed && (buckle || modal)) {
                w.result.modes=analyze(w,w.result.state,buckle?c.buckling_modes:c.neig,buckle,false,true);
                w.result.implicit_solver="ldl";
            }
            part=w.finish();
        } else {
            // Disable dispatch only on this local view. The callback is the
            // original CPU or GPU explicit stream including its CFL clock.
            auto phase=m;
            phase.implicit.enabled=false;
            phase.implicit.post_modal=0;
            phase.cfg.phase_boundary=count_switch && segment.end<DBL_MAX;
            if (!count_switch || phase.cfg.phase_boundary) phase.cfg.tend=segment.end;
            part=explicit_solve(phase,state,output);
            completed=part.state.step.finished(phase.cfg);
        }
        if (!first) {
            r.samples.insert(r.samples.end(),part.samples.begin(),part.samples.end());
            part.samples=std::move(r.samples);
            if (part.implicit_solver.empty()) part.implicit_solver=r.implicit_solver;
            part.device_bytes=std::max(part.device_bytes,r.device_bytes);
            part.peak_normal_force=std::max(part.peak_normal_force,r.peak_normal_force);
            for (std::size_t i=0;i<part.peak_contact_force.size();++i) {
                const auto& a=r.peak_contact_force[i];
                auto& b=part.peak_contact_force[i];
                b.x=std::max(a.x,b.x); b.y=std::max(a.y,b.y); b.z=std::max(a.z,b.z);
                part.exposed_contacts[i]|=r.exposed_contacts[i];
            }
        }
        r=std::move(part);
        if (!completed || (count_switch && r.state.step.finished(m.cfg))) break;
        first=false;
    }
    if (completed && c.post_modal) post_modal(m,r);
    if (gpu) r.device_bytes=std::max(r.device_bytes,gpu->device_bytes());
    r.loop_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return r;
}

template StructuralResult<double> solve_unified(const StructuralModel<double>&,const StructuralState<double>*,
    StructuralOutput<double>*,StructuralBackend<double>,const ImplicitGpuOps*);
template StructuralResult<float> solve_unified(const StructuralModel<float>&,const StructuralState<float>*,
    StructuralOutput<float>*,StructuralBackend<float>,const ImplicitGpuOps*);
template void post_modal(const StructuralModel<double>&,StructuralResult<double>&);
template void post_modal(const StructuralModel<float>&,StructuralResult<float>&);
} // namespace fhy
