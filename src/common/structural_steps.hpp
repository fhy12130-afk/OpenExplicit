#pragma once

#include "structural_model.hpp"
#include "coupled_solid.hpp"
#include "contact_3d.hpp"
#include "structural_atomic.hpp"
#include "nodal_pressure.hpp"
#include <algorithm>
#include <cstdint>
#include <cmath>

namespace fhy {
namespace structural_detail {

struct Dofs {
    unsigned char mask = 0, velocity = 0;
    bool incremental_velocity=false;
    Curve curve[6]{};
};

struct Kick {
    double decay, impulse;
    Vec<double> gravity;
};

struct Control {
    OutputSchedule schedule{};
    unsigned pending=0;
    Step step{};
    Kick first{}, second{};
    double start = 0;
    double peak_normal_force = 0;
    int active = 1, failed = 0, slot = -1, count = 0;
};

template<class T>
struct Frame {
    Step step;
    Vec<T> u, force, moment;
    PlateState<T> plate;
    Vec<double> applied_force;
};

template<class T>
struct Nodes {
    const Vec<T> *x, *load;
    const Dofs* bc;
    const int *ptr, *idx;
    Vec<T> *u, *v, *force;
    const T* physical;
    T* mass;

    FHY_HD void constrain(int i, Vec<T>& vel, int offset, const TimePoint* p,
                          const Control& c) const {
        if (!bc[i].mask) return;
        for (int k=0; k<3; ++k) {
            if (!(bc[i].mask & (1 << (offset+k)))) continue;
            const Curve f = bc[i].curve[offset+k];
            // The supplied reference coordinates define the initial zero.
            // A nonzero displacement at t=0 is imposed in the first drift.
            const double previous = c.start==0 ? 0 : f.value(p,c.start);
            const T speed = T(((bc[i].velocity & (1 << (offset+k)))
                ? f.integral(p,c.start,c.step.time) : f.value(p,c.step.time)-previous)/c.step.dt);
            (k==0 ? vel.x : k==1 ? vel.y : vel.z) = speed;
        }
    }

    FHY_HD void drift(int i, const TimePoint* p, const Control& c) const {
        auto disp = u[i]+v[i]*T(c.step.dt);
        for (int k=0; k<3; ++k) {
            if (!(bc[i].mask & (1 << k))) continue;
            // After a static preload the displacement offset comes from
            // equilibrium. constrain() supplied the current interval mean.
            if (bc[i].incremental_velocity && (bc[i].velocity & (1<<k))) continue;
            const Curve f = bc[i].curve[k];
            (k==0 ? disp.x : k==1 ? disp.y : disp.z) = T((bc[i].velocity & (1<<k))
                ? f.integral(p,0,c.step.time) : f.value(p,c.step.time));
        }
        u[i] = disp;
    }
};

struct Cut {
    int e, upper; // bit mask of the corners above a material section
};

enum class Phase {
    Plan, LoadsFirst, LoadsSecond, KickFirst, KickSecond, ClearProjection, Predict, ProjectSolid, Impulse, ProjectBeam,
    Drift, ClearAssembly, Solids, Beams, Assemble, RestoreMass, BinClear, BinBuild, Contact, ContactApply,
    PartialPlate, PlateResult, Record, Reactions, ClearPressure, ProjectPressure, FinishPressure,
    RigidFirst, RigidDrift, RigidSecond, Shells, Discrete, Join, JoinMass, Sync,
    Prepare3D, Clear3D, Build3D, Detect3D, Order3D, Apply3D, Rigid3D, Subtotal3D, Sum3D
};

// Only time integration controls belong in the device clock. Dropping
// unused bar controls pays for the optional history pointers in this view.
struct ClockInputs {
    double dt, tend, steps, damping, tssfac, alpha;
    int sample_every;
    bool phase_boundary;
    ClockInputs()=default;
    explicit ClockInputs(const SolverInputs& c):dt(c.dt),tend(c.tend),steps(c.steps),
        damping(c.damping),tssfac(c.tssfac),alpha(c.rayleigh_alpha),sample_every(c.sample_every),phase_boundary(c.phase_boundary) {}
};

template<class T>
struct View {
    ClockInputs cfg;
    HistoryView<T> history;
    const StrengthEos* extensions;
    const SectionLaw* section_laws;
    const int* section_ids;
    const Laminate* laminates;
    const RubberConfig* shell_rubber;
    FHY_HD jc_detail::Section<T> section(int i) const {
        if (!section_ids || section_ids[i]<0) return {};
        return {section_laws+section_ids[i],history.point(es+i,5),clock->step.time};
    }
    const Material<T>* materials;
    const int* material_id;
    const SolidForm* forms;
    const int* ip_offset;
    State<T>* ip;
    PressureView pressure;
    LoadView applied;
    RigidView rigid;
    Control* clock;
    double floor_dt;
    bool atomic;
    int ns, nb, es, eb, probe;
    Nodes<T> solid, beam;
    const int* corners;
    const BeamElement<T>* elements;
    const TimePoint* curves;
    Curve damping, gravity_x, gravity_y, gravity_z, uy, vy;
    const T *solid_part, *beam_part;
    T* inertia;
    const Vec<T>* torque;
    Vec<T> *omega, *moment, *external;
    State<T>* hex;
    BeamState<T>* bar;
    unsigned char *alive, *bar_alive;
    double *solid_scale, *beam_scale, *stable;
    Vec<T>* corner_force;
    BeamForces<T>* end_force;
    CBISView<T> coupling;
    ContactView<T> contact;
    int nplanes;
    const Vec<double>* normals;
    const Cut* cuts;
    const int* cut_ptr;
    Frame<T>* output;
    SectionForce* sections;
    int nh, nd, shared_count;
    const ShellElement<T>* shells;
    const DiscreteElement<T>* discrete;
    ShellState<T>* shell_state;
    DiscreteState<T>* discrete_state;
    ShellForces<T>* shell_force;
    unsigned char* shell_alive;
    double* shell_scale;
    const T *shell_part, *point_mass;
    const int *shell_ptr, *shell_idx;
    const SharedNode* shared;
    const int *to_solid, *to_beam;
    double discrete_dt;
    contact3d::Engine<T> interfaces;
    DatabaseView dynamics;
    Vec<T>* rotation;
    // Optional packed coefficients. Element order is solid, beam, shell,
    // connector. Nodal order is solid, beam translations, beam rotations.
    const double *viscosity,*nodal_alpha;

    int wave_count() const { return es+eb+nh; }

    // A common NID has exactly one time integrator, on its six-DOF node.
    // Gather and scatter both finish before this disjoint pair reduction.
    FHY_HD void join(int i, bool restore) const {
        const auto n=shared[i];
        beam.mass[n.beam]+=solid.mass[n.solid];
        solid.mass[n.solid]=beam.mass[n.beam];
        if (!restore) {
            beam.force[n.beam]=beam.force[n.beam]+solid.force[n.solid];
            solid.force[n.solid]=beam.force[n.beam];
        }
    }

    FHY_HD Vec<T> extra_load(int i) const {
        if (!to_solid || to_solid[i]<0) return {};
        const int n=to_solid[i];
        Vec<T> f=solid.load ? solid.load[n] : Vec<T>{};
        if (external) f=f+external[n];
        if (applied.loads) f=f+rigid_detail::cast<T>(applied.loads[n].force);
        return f;
    }

    FHY_HD Kick half(double a, double b,double alpha=-1) const {
        const double d = damping.integral(curves,a,b,cfg.damping)+(b-a)*(alpha<0?cfg.alpha:alpha);
        // Exact exponential for the homogeneous damping term. The source
        // acceleration is held at its interval average on each half step.
        return {exp(-d), (b-a)*(d > 0 ? -expm1(-d)/d : 1.), {
                gravity_x.integral(curves,a,b)/(b-a),gravity_y.integral(curves,a,b)/(b-a),
                gravity_z.integral(curves,a,b)/(b-a)}};
    }

    FHY_HD void plan(bool reset) const {
        auto& c = *clock;
        auto& s = c.step;
        if (reset) { c.count=0; c.pending=0; }
        c.active = !c.failed && !c.pending && !s.finished(cfg);
        if (!c.active) return;
        c.start = s.time;
        const double prev = s.dt;
        s.dt = cfg.dt > 0 ? cfg.dt : cfg.tssfac*fmin(discrete_dt,s.stable_dt);
        if (viscosity) {
            const double limit=es || eb || nh ? fmin(discrete_dt,s.stable_dt) : discrete_dt;
            s.dt=fmin(s.dt,fmin(cfg.tssfac,1.)*limit);
        }
        double end = cfg.dt > 0 && s.dt==cfg.dt && s.time == s.step*cfg.dt ? (s.step+1)*cfg.dt : s.time+s.dt;
        if ((!cfg.steps || cfg.phase_boundary) && cfg.tend-end <= 8*DBL_EPSILON*cfg.tend) {
            if (end != cfg.tend) s.dt = cfg.tend-s.time;
            end = cfg.tend;
        }
        if (rigid.count) rigid.clip(s.time,end,s.dt);
        if (!cfg.steps) c.schedule.clip(s.time,end,s.dt);
        const double mid = s.time + .5*s.dt;
        if (!(s.dt > 0 && s.time < mid && mid < end && end <= DBL_MAX)) {
            c.failed = 1; c.active = 0;
            return;
        }
        c.first = half(s.time,mid);
        c.second = half(mid,end);
        s.time = end;
        s.kick = .5*(prev+s.dt);
        ++s.step;
        c.pending=c.schedule.due(c.start,s,s.finished(cfg));
        c.slot = ((cfg.sample_every && int(s.step)%cfg.sample_every==0) || s.finished(cfg) ||
                  (c.pending & OutputSchedule::databases))
                 ? c.count++ : -1;
        if (contact.plate && !contact.body) {
            const double old = contact.plate->uy;
            const double u = uy.begin != uy.end ? uy.value(curves,end)
                               : old+vy.integral(curves,c.start,end);
            // The plate stores a staggered angular velocity. Integrate its
            // damping from the preceding half step to the current midpoint.
            const Kick rz = half(c.start-.5*prev,mid);
            const double speed = uy.begin != uy.end
                ? (u-uy.value(curves,c.start))/s.dt : (u-old)/s.dt;
            if (dynamics.plate) {
                auto& p=dynamics.previous[rigid.count];
                p.velocity.y=contact.plate->vy;
                p.omega.z=contact.plate->omega_z;
                p.q[0]=cos(.5*contact.plate->theta_z);
                p.q[3]=sin(.5*contact.plate->theta_z);
                p.dt=s.dt;
                dynamics.plate[ns+2]=u-old;
                const double v0=contact.plate->vy, v1=vy.value(curves,end,speed);
                dynamics.plate[ns+1]+=.5*contact.config.mass*(v1-v0)*(v1+v0);
            }
            contact.advance(rz.impulse,s.dt,u,vy.value(curves,end,speed),rz.decay);
        }
    }

    // The work quadrature is independent of the requested sampling rate.
    // Integrate applied loads over the drift. Include imposed velocity
    // jumps and damping impulses in the work supplied by the environment.
    FHY_HD void work(DatabaseNode& db, Vec<double>& reaction, int mask, Kick k,
                     bool first, bool initial, double mass, Vec<T> old, Vec<T> now,
                     Vec<T> net, Vec<T> resistance) const {
        const auto v=first ? now : old;
        const double dt=initial ? 0 : .5*clock->step.dt;
        reaction={mask&1 ? -double(net.x) : 0., mask&2 ? -double(net.y) : 0.,
                  mask&4 ? -double(net.z) : 0.};
        if (initial) return;
        const auto constrained=[&](double a, double b, double f, int bit) {
            if (mask&bit) return .5*mass*(b-a)*(b+a);
            return ((k.decay-1)*mass*a+k.impulse*f)*(first ? b : a);
        };
        // net = load - resistance. Add back resistance for the unrestrained
        // axes; on restrained axes the motion actuator works against it.
        db.work+=dt*dot(rigid_detail::fp64(resistance),rigid_detail::fp64(v))+
                 constrained(old.x,now.x,net.x,1)+constrained(old.y,now.y,net.y,2)+
                 constrained(old.z,now.z,net.z,4);
    }

    FHY_HD void kick(int i, bool is_bar, Kick k, bool first, bool initial) const {
        const auto& n = is_bar ? beam : solid;
        if (nodal_alpha && !initial) {
            const double mid=clock->start+.5*clock->step.dt;
            k=half(first?clock->start:mid,first?mid:clock->step.time,nodal_alpha[is_bar?ns+i:i]);
        }
        const auto old=n.v[i];
        Vec<T> f = (n.load ? n.load[i] : Vec<T>{}) - n.force[i];
        if (applied.loads) f=f+rigid_detail::cast<T>(applied.loads[is_bar ? ns+i : i].force);
        if (is_bar && to_solid) f=f+extra_load(i);
        if (!is_bar && external) f = f+external[i];
        f.x += T(k.gravity.x)*n.physical[i];
        f.y += T(k.gravity.y)*n.physical[i];
        f.z += T(k.gravity.z)*n.physical[i];
        // A discrete anchor may have prescribed kinematics but no mass.
        if (!initial) {
            if (n.mass[i]>0) n.v[i] = n.v[i]*T(k.decay) + f*(T(k.impulse)/n.mass[i]);
            n.constrain(i,n.v[i],0,curves,*clock);
        }
        if (dynamics.nodes) {
            auto& db=dynamics.nodes[is_bar ? ns+i : i];
            // The two kicks bracket projection/constraints. Reuse the same
            // slot for v(t) and then the complete last-cycle delta-v / dt.
            if (initial) {
                const auto mask=n.bc[i].mask;
                const double inv=n.mass[i]>0 ? 1./n.mass[i] : 0.;
                db.acceleration={mask&1 ? 0. : f.x*inv,mask&2 ? 0. : f.y*inv,mask&4 ? 0. : f.z*inv};
            } else if (first) db.acceleration=rigid_detail::fp64(old);
            else db.acceleration=(rigid_detail::fp64(n.v[i])-db.acceleration)*(1./clock->step.dt);
            Vec<T> resistance=n.force[i];
            const int j=is_bar ? (to_solid ? to_solid[i] : -1) : i;
            if (external && j>=0) {
                resistance=resistance-external[j];
                if (!initial) dynamics.plate[j]-=.5*clock->step.dt*
                    dot(rigid_detail::fp64(external[j]),rigid_detail::fp64(first ? n.v[i] : old));
            }
            work(db,db.reaction,n.bc[i].mask,k,first,initial,n.mass[i],old,n.v[i],f,resistance);
        }
        if (is_bar) {
            if (nodal_alpha && !initial) {
                const double mid=clock->start+.5*clock->step.dt;
                k=half(first?clock->start:mid,first?mid:clock->step.time,nodal_alpha[ns+nb+i]);
            }
            const auto old_spin=omega[i];
            auto m = (torque ? torque[i] : Vec<T>{})-moment[i];
            if (applied.loads) m=m+rigid_detail::cast<T>(applied.loads[ns+i].torque);
            if (!initial) {
                if (inertia[i]>0) omega[i] = omega[i]*T(k.decay) + m*(T(k.impulse)/inertia[i]);
                n.constrain(i,omega[i],3,curves,*clock);
            }
            if (dynamics.nodes) {
                auto& db=dynamics.nodes[ns+i];
                work(db,db.moment,n.bc[i].mask>>3,k,first,initial,inertia[i],old_spin,omega[i],m,moment[i]);
            }
        }
    }

    // Scaling only adds mass. In particular an eroded element leaves its
    // existing nodal inertia behind and no longer restricts the time step.
    FHY_HD double scaled(double raw, double& scale) const {
        if (raw == DBL_MAX) return raw;
        if (!(raw > 0 && raw < DBL_MAX)) return 0;
        const double r = floor_dt/raw;
        if (r > 1 && r*r > scale) scale = r*r;
        const double dt = raw*sqrt(scale);
        if (!(dt > 0 && dt < DBL_MAX)) return 0;
        return dt < floor_dt ? floor_dt : dt;
    }

    FHY_HD SolidForm form(int e) const {
        return forms ? forms[e] : SolidForm::Hex8_1Pt;
    }

    template<bool Extended,bool Coupled=false>
    FHY_HD void evaluate_solid(int e,CoupledSolid* fields=nullptr,double* work=nullptr) const {
        const int id=material_id ? material_id[e] : 0;
        const auto& mat=materials[id];
        const double beta=viscosity?viscosity[e]:0;
        SolidHistory<T> ext{};
        if constexpr (Extended) if (extensions) {
            const int width=extensions[id].slots(mat.model);
            if (width) ext={extensions+id,history.point(e,width),0.};
        }
        const auto kind=form(e);
        const int count=solid_corners(kind);
        Vec<T> x[8]{}, v[8]{}, f[8]{};
        const int r = corners[e];
        for (int a=0; a<8; ++a) if (a<count) {
            const int i = corners[a*es+e];
            x[a] = (solid.x[i]-solid.x[r]) + (solid.u[i]-solid.u[r]);
            v[a] = solid.v[i];
        }
        double dt = DBL_MAX;
        auto& h = hex[e];
        if (alive[e]) {
            const auto g = solid_geometry(kind,x);
            Vec<T> ref[8]{};
            const bool check=mat.check_failure();
            if (mat.enable_erosion || check || finite_solid(mat.model) || (Coupled && fields[e].pore!=0.))
                for (int a=0; a<8; ++a) if (a<count) ref[a] = solid.x[corners[a*es+e]]-solid.x[r];
            if (mat.enable_erosion) {
                if (solid_erodes(kind,x,ref,g.volume,h.kc.V0,mat.voleps,mat.mxeps)) {
                    alive[e] = 0;
                    for (int k=0; k<6; ++k) h.stress[k] = 0;
                    h.kc.visc_p = 0;
                }
            }
            if (alive[e]) {
                dt = 0;
                if (g.length > 0) {
                    const Vec<double> projected = kind==SolidForm::Tet4_NodalPressure ?
                        pressure.average(e,es) : Vec<double>{};
                    auto* points=ip ? ip+ip_offset[e] : nullptr;
                    auto* original=(check || finite_solid(mat.model)) ? ref : nullptr;
                    double speed;
                    if constexpr (Coupled) {
                        auto& c=fields[e];
                        auto local=mat;
                        prepare_coupled(c,local,ext,h,points,solid_extra_ips(kind),clock->step.dt);
                        speed=advance_solid(kind,x,v,g,local,clock->step.dt,h,f,points,projected.x,
                                            projected.y,original,clock->step.time,ext,beta);
                        // Return mapping, erosion and history all see effective
                        // stress. Only the weak form takes the isotropic load.
                        if (c.pore!=0.) add_pore_force(kind,ref,c.pore,f);
                        // Fast undrained longitudinal wave is the CFL limit,
                        // including at the initial zero-duration assembly.
                        if (speed>0 && c.undrained>0)
                            speed=sqrt(speed*speed+c.undrained/local.rho);
                    } else {
                        speed=advance_solid<T,Extended>(kind,x,v,g,mat,clock->step.dt,h,f,points,
                            projected.x,projected.y,original,clock->step.time,ext,beta);
                    }
                    if (check && (h.failed || (!solid_extra_ips(kind) &&
                        erosion_detail::fails(mat,h,clock->step.time,x,solid_geometry(kind,ref),count)))) {
                        erosion_detail::remove(h);
                        alive[e]=0;
                        for (int a=0; a<count; ++a) f[a]={};
                        dt=DBL_MAX;
                    } else if (speed>0) dt=double(g.length)/speed;
                }
            }
            if (interfaces.nl && !alive[e]) contact3d::exchange(interfaces.dirty,1);
        }
        if constexpr (Coupled) if (work) work[e]=fields[e].work;
        stable[e] = rayleigh_dt(scaled(dt,solid_scale[e]),beta);
        for (int a=0; a<count; ++a) {
            const int slot = a*es+e;
            if (corner_force) corner_force[slot] = f[a];
            if (atomic) structural_add(solid.force+corners[slot],f[a]);
        }
    }

    template<bool Extended>
    FHY_HD void evaluate_beam(int e) const {
        const auto& b = elements[e];
        const auto chord = (beam.x[b.b]-beam.x[b.a]) + (beam.u[b.b]-beam.u[b.a]);
        BeamForces<T> f{};
        jc_detail::Section<T> jc{};
        if constexpr (Extended) jc=section(e);
        const double beta=viscosity?viscosity[es+e]:0;
        const double dt = advance_beam(b,chord,omega[b.a],omega[b.b],clock->step.dt,
                                       bar[e],bar_alive[e],f,curves,clock->step.time,jc,beta,beam.v[b.b]-beam.v[b.a]);
        stable[es+e] = rayleigh_dt(scaled(dt,beam_scale[e]),beta);
        if (dynamics.lines) {
            const auto& old=end_force[e];
            const auto dv=beam.v[b.b]-beam.v[b.a];
            dynamics.lines[e]+=.5*clock->step.dt*(
                dot(f.force[1]+old.force[1],dv)+dot(f.moment[0]+old.moment[0],omega[b.a])+
                dot(f.moment[1]+old.moment[1],omega[b.b]));
        }
        if (end_force) end_force[e] = f;
        if (atomic) {
            for (int a=0; a<2; ++a) {
                const int i = a ? b.b : b.a;
                structural_add(beam.force+i,f.force[a]);
                structural_add(moment+i,f.moment[a]);
            }
        }
    }

    FHY_HD void evaluate_discrete(int e) const {
        const auto& d=discrete[e];
        BeamForces<T> out{};
        advance_discrete(d,beam.x[d.b]-beam.x[d.a],beam.u[d.b]-beam.u[d.a],
                         beam.v[d.b]-beam.v[d.a],clock->step.dt,discrete_state[e],out,curves,clock->step.time,
                         nullptr,viscosity?viscosity[es+eb+nh+e]:0);
        if (dynamics.lines) dynamics.lines[eb+e]+=.5*clock->step.dt*
            dot(out.force[1]+end_force[eb+e].force[1],beam.v[d.b]-beam.v[d.a]);
        if (end_force) end_force[eb+e]=out;
        if (atomic) {
            structural_add(beam.force+d.a,out.force[0]);
            structural_add(beam.force+d.b,out.force[1]);
        }
    }

    template<bool Extended>
    FHY_HD void evaluate_shell(int e) const {
        const auto& h=shells[e];
        const int first=h.node[0];
        Vec<T> x[4]{}, v[4]{}, w[4]{};
        for (int a=0; a<4; ++a) {
            const int i=a<h.count ? h.node[a] : first;
            x[a]=(beam.x[i]-beam.x[first])+(beam.u[i]-beam.u[first]);
            v[a]=beam.v[i]; w[a]=omega[i];
        }
        ShellForces<T> f{};
        jc_detail::Section<T> jc{};
        ShellLaw<T> law{};
        if constexpr (Extended) {
            const int id=section_ids[eb+e];
            if (id>=0) jc=section(eb+e);
            else if (id<-1) {
                const int index=(-id)/2-1;
                if (id%2==0) law.laminate=laminates+index;
                else law.rubber=shell_rubber+index;
                law.history=history.point(es+eb+e,law.laminate ? Laminate::slots : 9);
            }
        }
        const bool live=shell_alive[e]!=0;
        const double beta=viscosity?viscosity[es+eb+e]:0;
        const double dt=advance_shell(h,x,v,w,clock->step.dt,shell_state[e],shell_alive[e],f,curves,
                                      dynamics.hg ? dynamics.hg+e : nullptr,jc,law,beta);
        if (dynamics.shells) for (int a=0; a<h.count; ++a) {
            const auto& old=shell_force[e];
            dynamics.shells[e]+=.5*clock->step.dt*(dot(f.force[a]+old.force[a],v[a]-v[0])+
                                                     dot(f.moment[a]+old.moment[a],w[a]));
        }
        if (interfaces.nl && live && !shell_alive[e]) contact3d::exchange(interfaces.dirty,1);
        stable[es+eb+e]=rayleigh_dt(scaled(dt,shell_scale[e]),beta);
        if (shell_force) shell_force[e]=f;
        if (atomic) for (int a=0; a<4; ++a) if (a<h.count) {
            structural_add(beam.force+h.node[a],f.force[a]);
            structural_add(moment+h.node[a],f.moment[a]);
        }
    }

    FHY_HD void assemble(int i, bool is_bar, bool restore) const {
        const auto& n = is_bar ? beam : solid;
        Vec<T> f{}, m{};
        T mass = 0, rot = 0;
        for (int j=n.ptr[i]; j<n.ptr[i+1]; ++j) {
            const int slot = n.idx[j];
            if (is_bar) {
                const int e = slot/2;
                if (!atomic && !restore) {
                    f = f + end_force[e].force[slot%2];
                    m = m + end_force[e].moment[slot%2];
                }
                if (e>=eb) continue; // discrete connectors carry no distributed mass
                const T part = T(.5*beam_part[e]*beam_scale[e]);
                mass += part;
                rot += part*beam_gyration2(elements[e].mat);
            } else {
                if (!atomic && !restore) f = f+corner_force[slot];
                const int e=slot%es;
                mass += T((double(solid_part[e])/solid_corners(form(e)))*solid_scale[e]);
            }
        }
        if (is_bar) {
            if (point_mass) mass+=point_mass[i];
            if (nh) for (int j=shell_ptr[i]; j<shell_ptr[i+1]; ++j) {
                const int slot=shell_idx[j], e=slot/4;
                if (!atomic && !restore) {
                    f=f+shell_force[e].force[slot%4];
                    m=m+shell_force[e].moment[slot%4];
                }
                const T part=T(double(shell_part[e])*shell_scale[e]/shells[e].count);
                mass+=part;
                rot+=part*shell_gyration2(shells[e],shell_state[e]);
            }
        }
        if (!atomic && !restore) {
            n.force[i] = f;
            if (is_bar) moment[i] = m;
        }
        n.mass[i] = mass;
        if (is_bar) inertia[i] = rot;
        if (external && !is_bar && !restore) external[i] = {};
    }

    FHY_HD void record(int i) const {
        const int slot = clock->slot;
        if (slot < 0) return;
        if (i==0) {
            auto& out = output[slot];
            out.step = clock->step;
            out.applied_force={};
            for (int j=0; j<applied.count; ++j)
                out.applied_force=out.applied_force+applied.loads[applied.active[j]].force;
            for (int j=0; j<rigid.count; ++j) {
                const auto& b=rigid.properties[j];
                out.applied_force=out.applied_force+applied.on_body(j,rigid.state[j].q,b.center,
                                                                    curves,clock->step.time).force;
                for (int k=b.first_law; k<b.last_law; ++k) {
                    const auto& law=rigid.laws[k];
                    if (law.vad<0 && law.axis<3)
                        rigid_detail::component(out.applied_force,law.axis)+=law.curve.value(curves,clock->step.time);
                }
            }
            if (nb) {
                out.u = beam.u[probe];
                out.force = beam.force[probe];
                out.moment = moment[probe];
            }
            if (contact.plate) out.plate = *contact.plate;
        }
        if (i<rigid.count) rigid.record(i,slot);
        if (i >= nplanes) return;
        const auto normal=normals[i];
        SectionForce sum{};
        // Moment of the same signed nodal forces about the mass centre
        // of the positive-side cut, including direct rotational couples.
        double mass=0;
        for (int j=cut_ptr[i]; j<cut_ptr[i+1]; ++j) {
            const auto cut = cuts[j];
            if (cut.e < es) {
                for (int a=0; a<solid_corners(form(cut.e)); ++a) {
                    if (!(cut.upper & (1<<a))) continue;
                    const auto f=corner_force[a*es+cut.e];
                    const int n=corners[a*es+cut.e];
                    const auto x=rigid_detail::fp64(solid.x[n])+rigid_detail::fp64(solid.u[n]);
                    const double w=solid_part[cut.e]/double(solid_corners(form(cut.e)));
                    mass+=w;
                    sum.centroid=sum.centroid+x*w;
                    sum.moment=sum.moment-cross(x,rigid_detail::fp64(f));
                    sum.force=sum.force-rigid_detail::fp64(f);
                    sum.concrete_axial_force -= f.x*normal.x+f.y*normal.y+f.z*normal.z;
                }
            } else if (cut.e>=es+eb+nd) {
                const int e=cut.e-es-eb-nd;
                for (int a=0; a<shells[e].count; ++a) {
                    if (!(cut.upper & (1<<a))) continue;
                    const auto f=shell_force[e].force[a];
                    const int n=shells[e].node[a];
                    const auto x=rigid_detail::fp64(beam.x[n])+rigid_detail::fp64(beam.u[n]);
                    const double w=shell_part[e]/double(shells[e].count);
                    mass+=w;
                    sum.centroid=sum.centroid+x*w;
                    sum.moment=sum.moment-cross(x,rigid_detail::fp64(f))-rigid_detail::fp64(shell_force[e].moment[a]);
                    sum.force=sum.force-rigid_detail::fp64(f);
                    sum.rebar_axial_force-=f.x*normal.x+f.y*normal.y+f.z*normal.z;
                }
            } else {
                const int e=cut.e-es, side=cut.upper==2;
                const auto f=end_force[e].force[side];
                const int n=e<eb ? (side ? elements[e].b : elements[e].a)
                                 : (side ? discrete[e-eb].b : discrete[e-eb].a);
                const auto x=rigid_detail::fp64(beam.x[n])+rigid_detail::fp64(beam.u[n]);
                const double w=e<eb ? .5*beam_part[e] : 0.;
                mass+=w;
                sum.centroid=sum.centroid+x*w;
                sum.moment=sum.moment-cross(x,rigid_detail::fp64(f))-rigid_detail::fp64(end_force[e].moment[side]);
                sum.force=sum.force-rigid_detail::fp64(f);
                sum.rebar_axial_force -= f.x*normal.x+f.y*normal.y+f.z*normal.z;
            }
        }
        if (mass>0) sum.centroid=sum.centroid*(1./mass);
        sum.moment=sum.moment-cross(sum.centroid,sum.force);
        sections[std::size_t(slot)*nplanes+i] = sum;
    }

    template<Phase P,bool Extended=false>
    FHY_HD void run(int i, bool reset=false) const {
        if constexpr (P==Phase::Plan) {
            plan(reset);
        } else {
            if (!clock->active) return;
            if constexpr (P==Phase::LoadsFirst || P==Phase::LoadsSecond) {
                applied.evaluate(i,solid.x,solid.u,solid.v,alive,beam.x,beam.u,shell_alive,curves,
                                 P==Phase::LoadsFirst ? clock->start : clock->step.time);
            } else if constexpr (P==Phase::KickFirst || P==Phase::KickSecond || P==Phase::Reactions) {
                const bool is_bar = i>=ns;
                const int n = is_bar ? i-ns : i;
                if (!is_bar && to_beam && to_beam[n]>=0) return;
                auto k=P==Phase::KickFirst ? clock->first : clock->second;
                if constexpr (P==Phase::Reactions) {
                    const double t=clock->step.time;
                    k.gravity={gravity_x.value(curves,t),gravity_y.value(curves,t),gravity_z.value(curves,t)};
                }
                if (!rigid.member(i)) kick(n,is_bar,k,P==Phase::KickFirst,P==Phase::Reactions);
            } else if constexpr (P==Phase::RigidFirst || P==Phase::RigidSecond) {
                if constexpr (P==Phase::RigidFirst) {
                    if (dynamics.previous) {
                        auto& p=dynamics.previous[i];
                        const auto& body=rigid.state[i];
                        p.velocity=body.v_cm;
                        p.omega=body.omega;
                        for (int a=0; a<4; ++a) p.q[a]=body.q[a];
                        p.dt=clock->step.dt;
                    }
                }
                rigid.kick(*this,i,P==Phase::RigidFirst);
            } else if constexpr (P==Phase::RigidDrift) {
                rigid.drift(*this,i);
            } else if constexpr (P==Phase::ClearPressure) {
                pressure.nodal[i]={};
            } else if constexpr (P==Phase::ProjectPressure) {
                pressure.project(i,corners,es,solid.x,solid.u,solid.v,alive,atomic);
            } else if constexpr (P==Phase::FinishPressure) {
                pressure.finish(i,atomic);
            } else if constexpr (P==Phase::ClearProjection) {
                const bool is_bar = i>=ns;
                const int n = is_bar ? i-ns : i;
                if (is_bar) coupling.begin_beam(n);
                else coupling.begin_solid(n);
            } else if constexpr (P==Phase::Predict) {
                coupling.predict(i,alive,bar_alive,beam.v,solid.v,atomic);
            } else if constexpr (P==Phase::ProjectSolid) {
                if (rigid.member(to_beam && to_beam[i]>=0 ? ns+to_beam[i] : i)) return;
                coupling.project_solid(i,solid.mass,solid.v,atomic);
                solid.constrain(i,solid.v[i],0,curves,*clock);
            } else if constexpr (P==Phase::Impulse) {
                coupling.impulse(i,solid.v,beam.v,atomic);
            } else if constexpr (P==Phase::ProjectBeam) {
                if (rigid.member(ns+i)) return;
                if (to_solid && to_solid[i]>=0) beam.v[i]=solid.v[to_solid[i]];
                coupling.project_beam(i,beam.mass,beam.v,atomic);
                beam.constrain(i,beam.v[i],0,curves,*clock);
            } else if constexpr (P==Phase::Drift) {
                const bool is_bar = i>=ns;
                const int n = is_bar ? i-ns : i;
                if (!is_bar && to_beam && to_beam[n]>=0) return;
                if (!rigid.member(i)) {
                    (is_bar ? beam : solid).drift(n,curves,*clock);
                    if (is_bar && rotation) rotation[n]=rotation[n]+omega[n]*T(clock->step.dt);
                }
            } else if constexpr (P==Phase::ClearAssembly) {
                const bool is_bar = i>=ns;
                const int n = is_bar ? i-ns : i;
                (is_bar ? beam : solid).force[n] = {};
                if (is_bar) moment[n] = {};
            } else if constexpr (P==Phase::Solids) {
                evaluate_solid<Extended>(i);
            } else if constexpr (P==Phase::Beams) {
                evaluate_beam<Extended>(i);
            } else if constexpr (P==Phase::Shells) {
                evaluate_shell<Extended>(i);
            } else if constexpr (P==Phase::Discrete) {
                evaluate_discrete(i);
            } else if constexpr (P==Phase::Join || P==Phase::JoinMass) {
                join(i,P==Phase::JoinMass);
            } else if constexpr (P==Phase::Sync) {
                const auto pair=shared[i];
                solid.v[pair.solid]=beam.v[pair.beam];
                solid.u[pair.solid]=beam.u[pair.beam];
                if (dynamics.nodes)
                    dynamics.nodes[pair.solid].acceleration=dynamics.nodes[ns+pair.beam].acceleration;
            } else if constexpr (P==Phase::Assemble || P==Phase::RestoreMass) {
                const bool is_bar = i>=ns;
                const int n = is_bar ? i-ns : i;
                assemble(n,is_bar,P==Phase::RestoreMass);
            } else if constexpr (P==Phase::BinClear) {
                contact.clear_bucket(i);
            } else if constexpr (P==Phase::BinBuild) {
                contact.bin(i,solid.x,solid.u,alive);
            } else if constexpr (P==Phase::Contact) {
                // A clipped final increment must not stiffen the contact spring.
                const double dt = cfg.dt > 0 ? cfg.dt : cfg.tssfac*clock->step.stable_dt;
                contact.evaluate(i,solid.x,solid.u,solid.v,solid.mass,alive,dt,clock->step.dt);
            } else if constexpr (P==Phase::ContactApply) {
                if (atomic) contact.scatter(i,external);
                else external[contact.gather_node(i)] = contact.gather(i);
            } else if constexpr (P==Phase::PartialPlate) {
                contact.sum_hits(i);
            } else if constexpr (P==Phase::PlateResult) {
                const auto old=*contact.plate;
                const auto old_moment=contact.body ? contact.body->contact_moment : Vec<double>{};
                contact.finish_resultant();
                if (dynamics.plate) {
                    const auto& p=*contact.plate;
                    if (contact.body) {
                        dynamics.plate[ns]-=.5*clock->step.dt*(
                            dot(rigid_detail::fp64(old.force+p.force),contact.body->v_cm)+
                            dot(old_moment+contact.body->contact_moment,contact.body->omega));
                    } else {
                        const double dy=dynamics.plate[ns+2];
                        const double actuation=-.5*dy*(old.force.y+p.force.y);
                        dynamics.plate[ns]+=actuation-.5*clock->step.dt*p.omega_z*(old.moment_z+p.moment_z);
                        dynamics.plate[ns+1]+=actuation;
                    }
                }
                const double fn = contact.plate->normal_force;
                if (clock->step.step>0 && fn>clock->peak_normal_force) clock->peak_normal_force = fn;
            } else if constexpr (P==Phase::Prepare3D) {
                interfaces.prepare(*this,i);
            } else if constexpr (P==Phase::Clear3D) {
                interfaces.heads[i]=-1;
            } else if constexpr (P==Phase::Build3D) {
                interfaces.insert(i,alive,shell_alive);
            } else if constexpr (P==Phase::Detect3D) {
                if (!i) *interfaces.dirty=0;
                const double dt=cfg.dt>0 ? cfg.dt : cfg.tssfac*fmin(discrete_dt,clock->step.stable_dt);
                interfaces.evaluate(i,clock->step.time,dt,clock->step.dt,
                                    interfaces.active(*this,interfaces.queries[i]));
                interfaces.scatter(i,atomic);
            } else if constexpr (P==Phase::Order3D) {
                interfaces.order(i);
            } else if constexpr (P==Phase::Apply3D) {
                interfaces.apply(*this,i);
            } else if constexpr (P==Phase::Rigid3D) {
                interfaces.wrench(*this,i);
            } else if constexpr (P==Phase::Subtotal3D) {
                interfaces.subtotal(i);
            } else if constexpr (P==Phase::Sum3D) {
                interfaces.reduce(i,clock->slot,dynamics.normal);
            } else if constexpr (P==Phase::Record) {
                record(i);
            }
        }
    }
};

template<class Backend, class T>
void initial_diagnostics(Backend& b, const View<T>& v) {
    if (v.applied.count) b.template launch<Phase::LoadsSecond>(v.applied.count);
    b.template launch<Phase::Reactions>(v.ns+v.nb);
    b.template launch<Phase::Record>(std::max(1,std::max(v.rigid.count,v.nplanes)));
}

// Every phase boundary is a synchronization point, a loop boundary on CPU
// and a same-stream kernel dependency on CUDA. The initial zero-duration
// assembly also prepares the first kick for imported and prestressed models.
template<class Backend, class T, class CoupledStep>
void cycle(Backend& b, const View<T>& v, bool initial, bool reset,CoupledStep&& coupled) {
    const int nn = v.ns+v.nb, nq = v.coupling.nq, nr=v.rigid.count;
    if (!initial) {
        b.template launch<Phase::Plan>(1,reset);
        if (v.applied.count) b.template launch<Phase::LoadsFirst>(v.applied.count);
        b.template launch<Phase::KickFirst>(nn);
        if (nr) b.template launch<Phase::RigidFirst>(nr);
        if (nq) {
            if (v.shared_count) b.template launch<Phase::Sync>(v.shared_count);
            if (v.atomic) b.template launch<Phase::ClearProjection>(nn);
            b.template launch<Phase::Predict>(nq);
            b.template launch<Phase::ProjectSolid>(v.ns);
            b.template launch<Phase::Impulse>(nq);
            b.template launch<Phase::ProjectBeam>(v.nb);
        }
        b.template launch<Phase::Drift>(nn);
        if (nr) b.template launch<Phase::RigidDrift>(nr);
        if (v.shared_count) b.template launch<Phase::Sync>(v.shared_count);
    }
    if (v.pressure.ntet) {
        if (v.atomic) b.template launch<Phase::ClearPressure>(v.pressure.ndof);
        b.template launch<Phase::ProjectPressure>(v.pressure.ntet);
        b.template launch<Phase::FinishPressure>(v.pressure.ndof);
    }
    if (v.atomic) b.template launch<Phase::ClearAssembly>(nn);
    // Select once on the host. Legacy kernels never load the extension
    // pointers, offsets or history columns from the device view.
    if (v.es && !coupled(initial)) {
        if (v.extensions) b.template launch<Phase::Solids,true>(v.es);
        else b.template launch<Phase::Solids>(v.es);
    }
    if (v.eb) {
        if (v.section_ids) b.template launch<Phase::Beams,true>(v.eb);
        else b.template launch<Phase::Beams>(v.eb);
    }
    if (v.nd) b.template launch<Phase::Discrete>(v.nd);
    if (v.nh) {
        if (v.section_ids) b.template launch<Phase::Shells,true>(v.nh);
        else b.template launch<Phase::Shells>(v.nh);
    }
    if (v.wave_count()) b.minimum(v.wave_count());
    b.template launch<Phase::Assemble>(nn);
    if (v.shared_count) b.template launch<Phase::Join>(v.shared_count);
    const auto& c = v.contact;
    if (c.plate) {
        b.template launch<Phase::BinClear>(c.nbucket);
        b.template launch<Phase::BinBuild>(c.nquad);
        b.template launch<Phase::Contact>(c.npoint);
        b.template launch<Phase::ContactApply>(v.atomic ? c.npoint : c.nforward);
        b.template launch<Phase::PartialPlate>(c.npartial);
        b.template launch<Phase::PlateResult>(1);
    }
    const auto& general=v.interfaces;
    if (general.nl) {
        b.template launch<Phase::Prepare3D>(general.nn);
        b.template launch<Phase::Clear3D>(general.buckets+1);
        b.template launch<Phase::Build3D>(general.nf);
        b.template launch<Phase::Detect3D>(general.nq);
        if (!v.atomic) b.template launch<Phase::Order3D>(general.nf);
        b.template launch<Phase::Apply3D>(general.nn);
        if (nr) b.template launch<Phase::Rigid3D>(nr);
        b.template launch<Phase::Subtotal3D>(general.np);
        b.template launch<Phase::Sum3D>(general.nl);
    }
    if (!initial) {
        if (v.applied.count) b.template launch<Phase::LoadsSecond>(v.applied.count);
        b.template launch<Phase::KickSecond>(nn);
        if (nr) b.template launch<Phase::RigidSecond>(nr);
        if (v.shared_count) b.template launch<Phase::Sync>(v.shared_count);
        b.template launch<Phase::Record>(std::max(1,std::max(nr,v.nplanes)));
    }
}

} // namespace structural_detail
} // namespace fhy
