#pragma once
#include "tangent_assembly.hpp"
#include "pcg_solver.hpp"
#include "biot_tangent.hpp"
#include "multiphysics/thermal_solver.hpp"
#include "io/runtime_control.hpp"
#include <numeric>

namespace fhy {
namespace implicit_detail {

inline double product(const Vector& x,const Vector& y) {
    return std::inner_product(x.begin(),x.end(),y.begin(),0.);
}
inline double norm(const Vector& x) { return std::sqrt(product(x,x)); }
inline void axpy(Vector& a,double t,const Vector& x) {
    for (std::size_t i=0;i<a.size();++i) a[i]+=t*x[i];
}
inline void multiply_add(Vector& f,double scale,const Entries& m,const Vector& x) {
    for (const auto& e:m) f[e.row]+=scale*e.value*x[e.col];
}

// Inverse BFGS in two-loop form. Discard secants at every reformation,
// including failed line searches and step cutbacks.
struct Secants {
    struct Pair { Vector s,y; double rho,alpha; };
    std::vector<Pair> history;
    bool update(Vector step,Vector change) {
        const double sy=product(step,change);
        if (!(sy>1.e-12*norm(step)*norm(change))) return false;
        history.push_back({std::move(step),std::move(change),1/sy,0});
        return true;
    }
    template<class Solver>
    Vector direction(Solver& solver,Vector r) {
        for (auto p=history.rbegin();p!=history.rend();++p) {
            p->alpha=p->rho*product(p->s,r);
            axpy(r,-p->alpha,p->y);
        }
        Vector x;
        solver.solve(r,x);
        for (const auto& p:history) axpy(x,p.alpha-p.rho*product(p.y,x),p.s);
        return x;
    }
};

template<class T>
struct Equilibrium {
    structural_detail::Workspace<T>& w;
    const StructuralState<T>& old;
    const ImplicitConfig& cfg;
    const double dt,time;
    DofMap d;
    bool nonlinear,dynamic;
    double alpha=0, a0=0, a1=0, damping=0;
    Entries rayleigh;
    Vector imposed,previous_v,previous_a,predictor,previous_net,previous_load;
    std::unique_ptr<PoreStep> pore;
    std::vector<T> conducted;
    struct Trial {
        StructuralState<T> state;
        System a;
        Vector r,increment,net;
        double relative=0;
        explicit Trial(const StructuralState<T>& start):state(start),a(0) {}
    };

    Equilibrium(structural_detail::Workspace<T>& work,double end,bool buckling)
        : w(work),old(work.result.state),cfg(w.model.implicit),dt(end-old.step.time),time(end),
          d(w,old,time),nonlinear(!buckling && cfg.iform==2 && cfg.nsolvr!=1),
          dynamic(!buckling && !cfg.neig && cfg.imass && old.step.time>=cfg.tdybir &&
                  (!cfg.tdydth || old.step.time<cfg.tdydth)),
          imposed(d.prescribed(w,old,time)),previous_v(d.field(old,true)),
          previous_a(d.size),predictor(d.size),previous_net(d.size) {
        // The arc corrector supplies the previous proportional load.
        if (cfg.arc_length() && old.step.time>=cfg.arctim) return;
        auto start=old;
        auto initial=assemble(d,w,old,start,Vector(d.size),0,0,nonlinear,dynamic && w.model.has_rayleigh(),false,cfg.consistent_mass);
        previous_load=initial.external;
        if (!dynamic) return;
        rayleigh=std::move(initial.damping);
        alpha=cfg.alpha;
        const double gamma=!cfg.gamma_specified && cfg.gamma==.5 ? .5-alpha : cfg.gamma;
        const double beta=!cfg.beta_specified && cfg.beta==.25 ? .25*(1-alpha)*(1-alpha) : cfg.beta;
        a0=1/(beta*dt*dt); a1=gamma/(beta*dt);
        damping=w.damping.value(w.curves.data(),time,w.model.cfg.damping);
        previous_net=previous_load;
        axpy(previous_net,-1,initial.internal);
        multiply_add(previous_net,-w.damping.value(w.curves.data(),old.step.time,w.model.cfg.damping),
                     initial.mass,previous_v);
        multiply_add(previous_net,-1,rayleigh,previous_v);
        if (old.unified.phase==UnifiedState::Phase::Dynamic && old.unified.acceleration.size()==previous_a.size())
            previous_a=old.unified.acceleration;
        else if (d.count) {
            const auto mass=d.matrix(initial.mass);
            const auto rhs=d.reduce(previous_net);
            if (norm(rhs)>0) {
                Vector acc;
                SparseLDLSolver factor;
                factor.factorize(mass);
                factor.solve(rhs,acc);
                previous_a=d.expand(acc);
            }
        }
        for (int i=0;i<d.size;++i)
            predictor[i]=dt*previous_v[i]+dt*dt*(.5-beta)*previous_a[i];
    }

    Trial evaluate(const Vector& u,bool tangent) {
        Trial t(old);
        auto& s=t.state;
        s.step.time=time; s.step.dt=dt; s.step.kick=dt; ++s.step.step;
        t.increment=d.expand(u);
        axpy(t.increment,1,imposed);
        Vector v(d.size);
        auto& acc=s.unified.acceleration;
        acc.clear();
        if (dynamic) {
            acc.resize(d.size);
            for (int i=0;i<d.size;++i) {
                acc[i]=a0*(t.increment[i]-predictor[i]);
                v[i]=previous_v[i]+dt*previous_a[i]+a1/a0*(acc[i]-previous_a[i]);
            }
        }
        d.update(w,s,t.increment,v);
        if (pore) pore->update([&](int i){ return d.get(t.increment,i); },s.node_pore_pressure);
        if (!conducted.empty()) {
            s.node_temp=conducted;
            std::fill(s.thermal_lag.begin(),s.thermal_lag.end(),T(0));
        }
        t.a=assemble(d,w,old,s,t.increment,dt,a1,nonlinear,tangent,false,cfg.consistent_mass);
        t.net=t.a.external;
        axpy(t.net,-1,t.a.internal);
        if (dynamic) {
            multiply_add(t.net,-damping,t.a.mass,v);
            multiply_add(t.net,-1,rayleigh,v);
            for (int i=0;i<d.size;++i) t.net[i]=(1+alpha)*t.net[i]-alpha*previous_net[i];
            multiply_add(t.net,-1,t.a.mass,acc);
        }
        t.r=d.reduce(t.net);
        t.relative=norm(t.r)/std::max({1.,norm(t.a.external),norm(t.a.internal)});
        if (!std::isfinite(t.relative)) throw InvalidGeometry();
        return t;
    }

    void commit(Trial& t) {
        auto& s=t.state;
        auto& u=s.unified;
        u.phase=dynamic?UnifiedState::Phase::Dynamic:UnifiedState::Phase::Static;
        ++u.implicit_steps;
        u.load_factor=w.model.cfg.tend>0?time/w.model.cfg.tend:1;
        for (int i=0;i<d.body(0);++i) {
            const V f=d.get(t.a.internal,i);
            if (i<d.ns) s.solid_force[i]=rigid::cast<T>(f);
            else {
                s.beam_force[i-d.ns]=rigid::cast<T>(f);
                s.beam_moment[i-d.ns]=rigid::cast<T>(d.get(t.a.internal,i,3));
            }
            if (s.dynamics.nodes.empty()) continue;
            auto& db=s.dynamics.nodes[i];
            db.acceleration=dynamic?d.get(u.acceleration,i):V{};
            for (int j=0;j<6;++j) {
                const int k=d(i,j);
                if (k<0) continue;
                const double reaction=d.free[k]<0?-t.net[k]:0;
                auto& a=rigid::component(j<3?db.reaction:db.moment,j%3);
                // Count a shared translation only once in the work integral.
                if (i>=d.ns || w.to_beam.empty() || w.to_beam[i]<0)
                    db.work+=.5*(previous_load[k]+t.a.external[k]+a+reaction)*t.increment[k];
                a=reaction;
            }
        }
        w.clock.peak_normal_force=std::max(w.clock.peak_normal_force,double(s.contact.plate.normal_force));
        for (std::size_t i=0;i<s.contact_resultants.size();++i) {
            auto& peak=w.result.peak_contact_force[i];
            const auto force=s.contact_resultants[i];
            for (int k=0;k<3;++k)
                rigid::component(peak,k)=std::max(axis(peak,k),std::abs(axis(force,k)));
            for (int j=w.interfaces.ranges[i];j<w.interfaces.ranges[i+1];++j)
                if (w.interfaces.partial[j].exposed) w.result.exposed_contacts[i]=1;
        }
        w.clock.step=s.step;
        w.result.state=std::move(s);
    }

    int solve(ThreadPool& pool,const ImplicitGpuOps* gpu) {
        // Heat transport is independent of the displacement trial. Only the
        // accepted trial contributes plastic heat or advances the histories.
        std::unique_ptr<BiotTangent> biot;
        if (w.model.multiphysics.thermal()) {
            auto heated=old;
            advance_thermal(w.model,heated,dt,time,gpu);
            conducted=std::move(heated.node_temp);
        }
        if (w.model.multiphysics.pore) {
            pore=std::make_unique<PoreStep>(w.model,old,dt,time,gpu);
            biot=std::make_unique<BiotTangent>(*pore,d);
        }
        Vector x(d.count);
        Trial current=evaluate(x,true);
        if (!d.count || norm(current.r)<=cfg.abstol) { commit(current); return 1; }
        ImplicitLinearSolver solver;
        CsrMatrix effective;
        Secants secants;
        int reformations=0;
        bool reform=true;
        double first_work=0;
        for (int it=0;it<cfg.ilimit;++it) {
            if (reform) {
                if (++reformations>cfg.maxref) return 0;
                if (it) current=evaluate(x,true);
                effective=d.matrix(current.a.k,current.a.kg,nonlinear && cfg.igs?1:0,
                                   current.a.mass,a0/(1+alpha)+damping*a1,rayleigh,a1);
                if (biot) biot->factorize(effective,cfg.solver,gpu,pool);
                else solver.factorize(effective,cfg.solver,false,d.rotational,gpu,&pool);
                secants.history.clear();
            }
            Vector step=biot?secants.direction(*biot,current.r):secants.direction(solver,current.r);
            w.result.implicit_solver=(biot?biot->uses_pcg():solver.uses_pcg())?"pcg":"ldl";
            for (double& v:step) v/=1+alpha;
            const double slope=product(step,current.r);
            if (!it) first_work=std::abs(slope);
            double length=1;
            Vector next_x;
            Trial next(old);
            for (int search=0;;++search) {
                next_x=x;
                axpy(next_x,length,step);
                try {
                    next=evaluate(next_x,false);
                } catch (const InvalidGeometry&) {
                    if (search>=8) return 0;
                    length*=.5;
                    continue;
                }
                if (!nonlinear || cfg.nsolvr!=12 || !cfg.lstol || search>=8) break;
                const double end_slope=product(step,next.r);
                if (end_slope>=-cfg.lstol*std::abs(slope)) break;
                length*=std::clamp(slope/(slope-end_slope),.2,.8);
            }
            for (double& value:step) value*=length;
            const double du=norm(step)/std::max(1.e-30,norm(d.field(next.state,false)));
            const double energy=std::abs(product(step,next.r))/std::max(1.e-30,first_work);
            const bool converged=(!cfg.rctol || next.relative<=cfg.rctol) &&
                (!cfg.dctol || du<=cfg.dctol) && (!cfg.ectol || energy<=cfg.ectol);
            // A linear correction can reach roundoff before its displacement
            // increment becomes small. Respect stricter user force tolerances.
            const bool equilibrated=next.relative<1.e-11 && (!cfg.rctol || next.relative<=cfg.rctol);
            if (!nonlinear || converged || norm(next.r)<=cfg.abstol || equilibrated) {
                commit(next);
                return it+1;
            }
            reform=cfg.nsolvr!=12 || secants.history.size()>=5 ||
                   next.relative>current.relative*1.25 || length<.5;
            if (!reform) {
                Vector change=current.r;
                axpy(change,-1,next.r);
                for (double& v:change) v/=1+alpha;
                reform=!secants.update(std::move(step),std::move(change));
            }
            x=std::move(next_x);
            current=std::move(next);
        }
        return 0;
    }
};

template<class T>
void record(structural_detail::Workspace<T>& w,StructuralOutput<T>* out,unsigned mask,bool sample) {
    if (!mask && !sample) return;
    HostPointers host;
    w.clock.slot=0;
    const auto view=w.view(host);
    for (int i=0;i<std::max({1,view.nplanes,view.rigid.count});++i) view.record(i);
    if (sample) w.stopped_sample();
    if (mask && out) w.output(*out,mask);
}

template<class T>
bool implicit_segment(structural_detail::Workspace<T>& w,double end,StructuralOutput<T>* out,
                      const ImplicitGpuOps* gpu,bool buckling,bool first) {
    const auto& m=w.model;
    const auto& c=m.implicit;
    auto& s=w.result.state;
    const auto schedule=out?out->schedule:OutputSchedule{};
    const bool by_count=m.cfg.steps>0 && !buckling;
    const bool timed=!by_count || c.imflag==2 || c.imflag<0;
    const double initial_dt=c.dt0>0?c.dt0:m.cfg.dt>0?m.cfg.dt:by_count?m.cfg.tend:end-s.step.time;
    double dt=s.unified.implicit_dt>0?s.unified.implicit_dt:initial_dt;
    if (buckling) dt=end-s.step.time;
    ThreadPool pool(m.cfg.threads);
    unsigned written=first?schedule.enabled:0;
    if (first) {
        DofMap d(w,s,s.step.time);
        loads(d,w,s,s.step.time);
        record(w,out,written,false);
    }
    while ((!timed || s.step.time<end) && !s.step.finished(m.cfg)) {
        if (out && out->control && out->control->poll([&](bool stop) {
            record(w,out,OutputSchedule::sense|(stop?schedule.enabled&~written:0u),stop);
        })) return false;
        const double start=s.step.time;
        if (!buckling) {
            dt=std::max(dt,c.dtmin);
            if (c.dtmax) dt=std::min(dt,c.dtmax);
        }
        double target=timed?std::min(start+dt,end):start+dt;
        if (timed && end-target<=16*DBL_EPSILON*end) target=end;
        double h=target-start;
        if (!buckling && !m.cfg.steps) schedule.clip(start,target,h);
        if (!buckling) for (double event:w.rigid.events) if (start<event && event<target) target=event;
        if (!buckling && c.imass) for (double event:{c.tdybir,c.tdydth})
            if (start<event && event<target) target=event;
        int iterations=0;
        for (int retry=0;;++retry) {
            if (!(target>start)) throw std::runtime_error("Implicit time step cannot advance");
            try {
                Equilibrium<T> step(w,target,buckling);
                iterations=step.solve(pool,gpu);
            } catch (const InvalidGeometry&) { iterations=0; }
            if (iterations) break;
            h=(target-start)*.5;
            if (!c.iauto || retry>=5 || h<c.dtmin)
                throw std::runtime_error("Implicit equilibrium failed at time "+std::to_string(target));
            target=start+h;
            dt=h;
        }
        if (c.iauto) {
            if (iterations<c.iteopt-c.itewin) dt*=1.5;
            if (iterations>c.iteopt+c.itewin) dt*=.5;
            dt=std::max(c.dtmin,dt);
            if (c.dtmax>0) dt=std::min(dt,c.dtmax);
        }
        s.unified.implicit_dt=dt;
        const bool preload_limit=c.arc_length() && c.lsmtp && s.unified.implicit_steps>=std::uint64_t(c.lsmtp);
        if (c.arc_length()) {
            w.result.load_factors.push_back(s.unified.load_factor);
            s.unified.peak_load_factor=s.unified.load_factor;
        }
        const bool final=preload_limit || (timed && s.step.time>=end) || s.step.finished(m.cfg);
        written=schedule.due(start,s.step,final);
        record(w,out,written,final || (m.cfg.sample_every && int(s.step.step)%m.cfg.sample_every==0));
        if (preload_limit) break;
    }
    return true;
}

} // namespace implicit_detail
} // namespace fhy
