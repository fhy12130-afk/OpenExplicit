#pragma once
#include "nonlinear_implicit.hpp"
#include "io/database_writer.hpp"

namespace fhy::implicit_detail {

// The metric uses the reduced reference load. Elimination of the locked
// rows must precede both the norm and the two tangent solves.
struct ArcMetric {
    double weight;
    double inner(const Vector& x,double l,const Vector& y,double m) const {
        return product(x,y)+weight*l*m;
    }

    bool correct(Vector& x,double& dl,const Vector& r,const Vector& q,double radius) const {
        Vector y=x;
        axpy(y,1,r);
        const double a=inner(q,1,q,1);
        const double half_b=inner(y,dl,q,1);
        const double c=inner(y,dl,y,dl)-radius*radius;
        const double disc=half_b*half_b-a*c;
        if (!(disc>=0 && a>0)) return false;
        // The companion root follows from the product, avoiding cancellation
        // for a nearly converged iterate. Both candidates have the same
        // augmented norm, so the larger projection has the larger cosine.
        const double big=-half_b-std::copysign(std::sqrt(disc),half_b);
        const double t1=big/a, t2=big==0?0:c/big;
        const double slope=inner(x,dl,q,1);
        const double t=(t1-t2)*slope>=0?t1:t2;
        if (!(inner(x,dl,y,dl)+t*slope>0)) return false;
        axpy(y,t,q);
        dl+=t;
        x=std::move(y);
        return std::isfinite(dl);
    }
};

template<class T>
bool arc_segment(structural_detail::Workspace<T>& w,StructuralOutput<T>* out,const ImplicitGpuOps* gpu) {
    const auto& m=w.model;
    const auto& c=m.implicit;
    auto& result=w.result;
    auto& s=result.state;
    auto& u=s.unified;
    if (m.multiphysics.thermal() || m.multiphysics.pore || !m.applied.blasts.empty())
        throw std::invalid_argument("Arc length requires static mechanical loads");
    for (const auto* motions:{&m.solid_motion,&m.beam_motion})
        for (const auto& motion:*motions) for (const auto& p:motion.displacement)
            if (p.value!=0) throw std::invalid_argument("Arc length requires homogeneous displacement constraints");
    for (const auto& body:m.rigid_bodies) if (!body.motions.empty())
        throw std::invalid_argument("Use fixed rigid locks for arc length");
    const auto schedule=out?out->schedule:OutputSchedule{};
    const bool timed=!m.cfg.steps;
    const double end=m.cfg.tend;
    DofMap d(w,s,s.step.time);
    // A two-step deck defines a dead load and a final target. Only their
    // difference is proportional to the arc-length parameter.
    if (u.arc_reference.empty()) {
        u.arc_reference=loads(d,w,s,end);
        if (m.preload) {
            structural_detail::Workspace<T> prior(*m.preload,nullptr,1);
            u.arc_dead=loads(d,prior,s,m.preload->cfg.tend);
            axpy(u.arc_reference,-1,u.arc_dead);
            u.preload_steps=u.implicit_steps;
            u.load_factor=0;
            u.implicit_dt=0;
        }
        const auto initial=database_detail::Samples<T>(m).energy(s);
        u.arc_initial_energy=initial.total-initial.work;
    }
    if ((m.preload && u.arc_dead.size()!=std::size_t(d.size)) ||
        u.arc_reference.size()!=std::size_t(d.size) ||
        (!u.arc_increment.empty() && u.arc_increment.size()!=std::size_t(d.count)))
        throw std::invalid_argument("Arc restart DOFs changed");
    Vector f=d.reduce(u.arc_reference);
    double magnitude=norm(f);
    if (!(magnitude>0)) throw std::invalid_argument("Arc length requires nonzero reference load on free DOFs");
    const double psi=c.arcmth==3?0:c.arcpsi;
    result.implicit_solver="ldl";
    // A delayed start uses the usual load-controlled Newton ramp first.
    // Only proportional loads can be transferred to a single parameter.
    unsigned written=schedule.enabled;
    if (s.step.time<c.arctim) {
        if (!(end>c.arctim) || !timed)
            throw std::invalid_argument("ARCTIM requires a time-controlled run with ARCTIM < end time");
        auto check=loads(d,w,s,c.arctim);
        axpy(check,-c.arctim/end,u.arc_reference);
        if (norm(check)>1.e-9*norm(u.arc_reference))
            throw std::invalid_argument("ARCTIM requires a proportional preload ramp");
        const double stop=c.arcalf?std::min(c.arctim,c.arcalf*end):c.arctim;
        if (!implicit_segment(w,stop,out,gpu,false,true)) return false;
        if (s.step.time<c.arctim) return true;
        if (d.nr) {
            d=DofMap(w,s,s.step.time);
            f=d.reduce(u.arc_reference);
        }
        u.peak_load_factor=u.load_factor;
        u.implicit_dt=0;
    } else if (!m.preload) {
        record(w,out,written,false);
    }
    const auto finished=[&] {
        return s.step.finished(m.cfg) || (c.lsmtp && u.implicit_steps-u.preload_steps>=std::uint64_t(c.lsmtp)) ||
               (c.arcalf && u.load_factor>=c.arcalf*(1-1.e-10));
    };
    if (finished()) {
        record(w,out,0,true);
        return true;
    }
    // The legacy sample stream also reports the instantaneous resultant.
    // Count a shared translation only once, including loads on locked DOFs.
    V resultant{},constant{};
    for (int i=0;i<d.body(d.nr);++i) {
        if (i<d.ns && !w.to_beam.empty() && w.to_beam[i]>=0) continue;
        resultant=resultant+d.get(u.arc_reference,i);
        if (m.preload) constant=constant+d.get(u.arc_dead,i);
    }
    double upper=c.dtmax?c.dtmax:DBL_MAX;
    if (c.arcdmp) upper=std::min(upper,c.arcdmp);
    const auto limit=[&](double v) { return std::clamp(v,c.dtmin,upper); };
    if (!u.implicit_dt) {
        double radius=c.arclen;
        if (!radius) {
            auto trial=s;
            const auto first=assemble(d,w,s,trial,Vector(d.size),0,0,true,true);
            SparseLDLSolver solver;
            solver.factorize(d.matrix(first.k,first.kg,c.igs?1:0));
            Vector q;
            solver.solve(f,q);
            radius=norm(q)*(c.dt0>0 && end>0?c.dt0/end:1);
        }
        u.implicit_dt=limit(radius);
    }
    const int retries=c.kfail>0?c.kfail:c.maxref;
    while (!finished()) {
        if (out && out->control && out->control->poll([&](bool stop) {
            record(w,out,OutputSchedule::sense|(stop?schedule.enabled&~written:0u),stop);
        })) return false;
        const double start=s.step.time;
        double radius=limit(u.implicit_dt);
        if (timed) radius=std::min(radius,end-start);
        const double base=u.load_factor;
        int iterations=0, cap_trials=0;
        for (int retry=0;;) {
            double target=start+radius;
            if (timed && end-target<=16*DBL_EPSILON*end) target=end;
            if (!(target>start && std::isfinite(target)))
                throw std::runtime_error("Arc length cannot advance");
            radius=target-start;
            bool cap_retry=false;
            try {
                Equilibrium<T> eq(w,target,false);
                if (norm(eq.imposed)>0) throw std::invalid_argument("Arc length requires fixed SPCs");
                // A rotating rigid attachment changes P between increments.
                // Project both RHS with the same P as the current tangent.
                if (d.nr) {
                    f=eq.d.reduce(u.arc_reference);
                    magnitude=norm(f);
                    if (!(magnitude>0)) throw std::invalid_argument("Vanishing projected arc load");
                }
                const double scale=psi*magnitude;
                const ArcMetric metric{scale*scale};
                eq.previous_load=u.arc_reference;
                for (double& v:eq.previous_load) v*=base;
                if (m.preload) axpy(eq.previous_load,1,u.arc_dead);
                Vector x(d.count),q,r;
                SparseLDLSolver solver;
                const auto factor=[&](const System& a) {
                    solver.factorize(eq.d.matrix(a.k,a.kg,c.igs?1:0));
                    solver.solve(f,q);
                };
                factor(eq.evaluate(x,true).a);
                double dl=radius/std::sqrt(metric.inner(q,1,q,1));
                if (!u.arc_increment.empty() && metric.inner(u.arc_increment,u.arc_delta_lambda,q,1)<0)
                    dl=-dl;
                axpy(x,dl,q);
                for (int it=1;it<=c.ilimit;++it) {
                    auto t=eq.evaluate(x,c.nsolvr==9);
                    const double lambda=base+dl;
                    t.a.external=u.arc_reference;
                    for (double& v:t.a.external) v*=lambda;
                    if (m.preload) axpy(t.a.external,1,u.arc_dead);
                    t.net=t.a.external;
                    axpy(t.net,-1,t.a.internal);
                    t.r=eq.d.reduce(t.net);
                    const double residual=norm(t.r);
                    const double relative=residual/(magnitude*std::max(1.,std::abs(lambda)));
                    const double tol=std::is_same_v<T,float>?1.e-5:1.e-9;
                    if (!std::isfinite(relative)) break;
                    if (relative<=std::min(tol,c.rctol?c.rctol:tol) || residual<=c.abstol) {
                        // Re-solve a shorter, constrained arc to land on a
                        // requested LPF. Never clip lambda independently of u.
                        if (c.arcalf && lambda>c.arcalf*(1+1.e-10)) {
                            radius*=std::max(0.01,(c.arcalf-base)/dl);
                            cap_retry=++cap_trials<=20;
                            break;
                        }
                        eq.commit(t);
                        u.load_factor=lambda;
                        u.arc_increment=std::move(x);
                        u.arc_delta_lambda=dl;
                        u.peak_load_factor=std::max(u.peak_load_factor,lambda);
                        if (lambda<u.peak_load_factor) ++u.post_peak_steps;
                        result.load_factors.push_back(lambda);
                        result.max_arc_residual=std::max(result.max_arc_residual,relative);
                        iterations=it;
                        break;
                    }
                    if (c.nsolvr==9) factor(t.a);
                    solver.solve(t.r,r);
                    if (!metric.correct(x,dl,r,q,radius)) break;
                }
            } catch (const InvalidGeometry&) {
                // Every candidate was built from the committed state.
            }
            if (iterations) break;
            if (cap_retry) continue;
            radius*=.5;
            if (++retry>retries || radius<c.dtmin)
                throw std::runtime_error("Arc-length equilibrium failed at arc "+std::to_string(start));
        }
        u.implicit_dt=limit(radius*std::sqrt(double(c.iteopt)/iterations));
        const bool final=finished();
        written=schedule.due(start,s.step,final);
        const bool sample=final || (m.cfg.sample_every && int(s.step.step)%m.cfg.sample_every==0);
        record(w,out,written,sample);
        if (sample) result.samples.back().applied_force=constant+resultant*u.load_factor;
    }
    return true;
}
} // namespace fhy::implicit_detail
