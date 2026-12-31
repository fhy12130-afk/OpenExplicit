#pragma once

#include "common/structural_setup.hpp"
#include "sparse_matrix.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace fhy {
namespace mixed_detail {

struct HostView {
    template<class A> auto operator()(A& a) const { return a.empty() ? nullptr : a.data(); }
    template<class A> A* scalar(A& a) const { return &a; }
};

// Gradient of one normal (or tied tangential) gap for a point against
// a triangle/quad. Each of the five points may belong to a rigid body.
struct GapGradient {
    int n=0, id[30]{};
    double b[30]{};

    template<class Dof>
    void point(const Dof& dof,int node,Vec<double> d,bool body=false,Vec<double> arm={}) {
        const auto t=cross(arm,d);
        const double x[]={d.x,d.y,d.z,t.x,t.y,t.z};
        for (int j=0;j<(body ? 6 : 3);++j) {
            const int row=dof(node,j);
            if (row>=0 && x[j]!=0) { id[n]=row; b[n++]=x[j]; }
        }
    }

    void scatter(std::vector<Triplet>& K,double k) const {
        if (!(k>0)) return;
        for (int i=0;i<n;++i) for (int j=0;j<n;++j)
            K.push_back({id[i],id[j],k*b[i]*b[j]});
    }

    void apply(std::vector<double>& force) const {
        for (int i=0;i<n;++i) force[id[i]]-=b[i];
    }
};

template<class T,class Dof>
void interface_penalty(structural_detail::Workspace<T>& w,const StructuralState<T>& old,
                       StructuralState<T>& s,const Dof& dof,double dt,double stable,double dv_du,
                       std::vector<double>& internal,std::vector<Triplet>& K) {
    using namespace contact3d;
    HostView host;
    auto engine=w.interfaces.view(host,w.result);
    if (!engine.nl) return;
    s.contact_springs=old.contact_springs;
    engine.history=s.contact_springs.data();
    engine.resultants=s.contact_resultants.data();
    engine.rigid=s.rigid_contact.data();
    structural_detail::View<T> v{};
    v.solid.x=w.x.data(); v.solid.u=s.solid_u.data(); v.solid.v=s.solid_v.data();
    v.beam.x=w.model.beam_x.data(); v.beam.u=s.beam_u.data(); v.beam.v=s.beam_v.data();
    v.solid.mass=w.solid_phys.data(); v.beam.mass=w.beam_phys.data();
    v.rigid.state=s.rigid_bodies.data();
    v.rigid.properties=w.rigid.properties.data();
    v.alive=s.solid_alive.data(); v.shell_alive=s.shell_alive.data(); v.bar_alive=s.beam_alive.data();
    const int ns=int(w.x.size()), nr=ns+int(w.model.beam_x.size());
    for (int i=0;i<engine.nn;++i) engine.prepare(v,i);
    std::fill_n(engine.heads,engine.buckets+1,-1);
    *engine.dirty=1;
    for (int i=0;i<engine.nf;++i) {
        engine.boxes[i].sense=0;
        engine.insert(i,v.alive,v.shell_alive);
    }
    *engine.dirty=0;
    auto project_point=[&](GapGradient& b,int i,Vec<double> value) {
        const auto& node=engine.nodes[i];
        const auto p=node.point;
        if (p.body<0) b.point(dof,p.node+(p.body==-1 ? 0 : ns),value);
        else {
            const auto r=rotate(s.rigid_bodies[p.body].q,node.ref-w.rigid.properties[p.body].center);
            b.point(dof,nr+p.body,value,true,r);
        }
    };
    for (int i=0;i<engine.nq;++i) {
        const auto& q=engine.queries[i];
        const auto& law=engine.laws[q.law];
        const auto prior=engine.history[i];
        engine.evaluate(i,s.step.time,stable,dt,engine.active(v,q));
        const auto hit=engine.hits[i];
        if (hit.face<0) continue;
        const auto& face=engine.faces[hit.face];
        Vec<T> x[4]{};
        for (int j=0;j<4;++j) x[j]=engine.points[face.node[j]].x;
        auto& slave=engine.points[q.node];
        const auto pr=project(x,face.count,slave.x);
        // Differentiate the existing penalty law on the active branch
        // with a small closing perturbation. Trial probes never commit
        // friction history. Freeze interpolation and normal in K to retain
        // a symmetric tangent even under sliding and rotating interfaces.
        const auto accepted=engine.history[i];
        const auto saved=slave;
        const T h=T(std::sqrt(double(std::numeric_limits<T>::epsilon()))*face.length);
        for (int d=0;d<(law.tied ? 3 : 1);++d) {
            const Vec<T> n=law.tied ? Vec<T>{T(d==0),T(d==1),T(d==2)} : pr.normal*T(accepted.side);
            slave.x=saved.x-n*h;
            slave.v=saved.v-n*(h*T(dv_du));
            engine.history[i]=prior;
            engine.evaluate(i,s.step.time,stable,dt,true);
            const auto shifted=engine.hits[i];
            if (shifted.face!=hit.face || !(h>0)) continue;
            const double k=dot(shifted.force-hit.force,n)/h;
            GapGradient b;
            project_point(b,q.node,fp64(n));
            for (int j=0;j<face.count;++j) {
                const double weight=law.tied ? engine.ties[i].w[j] : pr.w[j];
                project_point(b,face.node[j],fp64(n)*(-weight));
            }
            b.scatter(K,k);
        }
        slave=saved;
        engine.history[i]=accepted;
        engine.hits[i]=hit;
        engine.scatter(i,true);
    }
    for (int i=0;i<engine.nn;++i) {
        GapGradient load;
        project_point(load,i,fp64(engine.forces[i]));
        load.apply(internal);
    }
    for (int i=0;i<int(s.rigid_bodies.size());++i) engine.wrench(v,i);
    for (int i=0;i<engine.np;++i) engine.subtotal(i);
    // Do not record speculative Newton iterates as peak contact loads.
    std::vector<Vec<double>> peak(engine.nl);
    std::vector<int> exposed(engine.nl);
    engine.peak=peak.data(); engine.exposed=exposed.data();
    for (int i=0;i<engine.nl;++i)
        engine.reduce(i,-1,s.dynamics.normal.empty() ? nullptr : s.dynamics.normal.data());
}

template<class T,class Dof>
void plate_penalty(structural_detail::Workspace<T>& w,const StructuralState<T>& old,
                   StructuralState<T>& s,const Dof& dof,double dt,double stable,double dv_du,
                   std::vector<double>& internal,std::vector<Triplet>& K) {
    using namespace structural_detail::rigid_detail;
    HostView host;
    const auto& m=w.model;
    s.contact=old.contact;
    auto p=w.contact.view(s.contact,host);
    const int body=m.contact_body;
    const int rigid_node=int(w.x.size()+m.beam_x.size())+body;
    if (body>=0) {
        p.body_index=body;
        p.body=&s.rigid_bodies[body];
        p.properties=&w.rigid.properties[body];
        p.sync_plate();
    } else {
        const auto* data=w.curves.data();
        p.plate->uy=T(w.uy.value(data,s.step.time));
        p.plate->vy=T(w.vy.value(data,s.step.time,dv_du>0 && dt>0 ?
                                    (p.plate->uy-old.contact.plate.uy)/dt : 0.));
    }
    const auto* X=w.x.data();
    const auto* u=s.solid_u.data();
    const auto* v=s.solid_v.data();
    const auto* alive=s.solid_alive.data();
    const auto orientation=p.orientation();
    const auto normal=fp64(orientation.global({0,1,0}));
    for (int i=0;i<p.nbucket;++i) p.clear_bucket(i);
    for (int i=0;i<p.nquad;++i) p.bin(i,X,u,alive);
    for (int i=0;i<p.npoint;++i) {
        p.evaluate(i,X,u,v,w.solid_phys.data(),alive,stable,dt);
        const auto& hit=p.hits[i];
        const double fn=dot(normal,fp64(hit.force));
        if (!(fn>0)) continue;
        GapGradient b;
        Vec<double> x{},vel{};
        double gap=body>=0 ? 0 : double(p.config.half.y);
        const bool direct=i<p.nforward;
        for (int j=0;j<(direct ? 1 : p.quad[hit.quad].count());++j) {
            const int n=direct ? p.node[i] : p.quad[hit.quad].n[j];
            const double weight=direct ? 1. : hit.w[j];
            gap+=weight*p.template local<double>(n,X,u,orientation).y;
            x=x+(fp64(X[n])+fp64(u[n]))*weight;
            vel=vel+fp64(v[n])*weight;
            b.point(dof,n,normal*weight);
        }
        if (body>=0) {
            const auto arm=x-p.properties->center-p.body->u_cm;
            b.point(dof,rigid_node,normal*(-1.),true,arm);
            vel=vel-p.body->v_cm-cross(p.body->omega,arm);
        } else {
            vel.y-=p.plate->vy;
            if (p.config.free_rz) {
                auto arm=x-fp64(p.config.center);
                arm.y-=p.plate->uy;
                vel=vel-cross(Vec<double>{0,0,p.plate->omega_z},arm);
            }
        }
        // The plate kernel uses k=SOFSCL*m/dt_cfl^2. Recover its exact
        // active coefficient, including the reverse pass's area weighting.
        const double ratio=.02*p.config.vdc*stable/std::sqrt(double(p.config.sofscl));
        const double deflection=gap+ratio*dot(normal,vel);
        if (deflection>0) b.scatter(K,fn*(1.+ratio*dv_du)/deflection);
    }
    p.resultant();
    for (int i=0;i<p.nforward;++i) {
        const int n=p.node[i];
        s.contact_force[n]=p.gather(i);
        GapGradient load;
        load.point(dof,n,fp64(s.contact_force[n]));
        load.apply(internal);
    }
    if (body>=0) {
        GapGradient load;
        load.point(dof,rigid_node,fp64(p.plate->force));
        load.apply(internal);
        const auto moment=p.body->contact_moment;
        const double values[]={moment.x,moment.y,moment.z};
        for (int j=0;j<3;++j) if (dof(rigid_node,j+3)>=0) internal[dof(rigid_node,j+3)]-=values[j];
    }
}

} // namespace mixed_detail
} // namespace fhy
