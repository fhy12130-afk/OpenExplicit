#pragma once

#include "common/structural_setup.hpp"
#include "sparse_matrix.hpp"
#include "geometry_error.hpp"
#include "mixed_contact.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace fhy {
namespace mixed_detail {

// Apply a part override to the newly appended element block, before
// common nodes are summed or constrained. The global term is added once
// after rigid-body inertia replacement.
inline void proportional(std::vector<Triplet>& dst,const std::vector<Triplet>& block,
                         std::size_t first,double coefficient) {
    if (!coefficient) return;
    for (std::size_t i=first;i<block.size();++i) {
        const auto& e=block[i];
        dst.push_back({e.row,e.col,coefficient*e.value});
    }
}

template<class T>
inline T component_of(Vec<T> v,int j) {
    return j==0 ? v.x : j==1 ? v.y : v.z;
}

template<class T>
inline Vec<T> basis(int j) {
    return {T(j==0),T(j==1),T(j==2)};
}

using spring_detail::slope;

inline void entry(std::vector<Triplet>& target,int i,int j,double value) {
    if (i>=0 && j>=0 && value!=0) target.push_back({i,j,value});
}

template<class T>
inline T twist_factor(const BeamMaterial<T>& mat) {
    if (mat.axial() || !(mat.elform==2 || (mat.nfiber && mat.J>0) || (!mat.nfiber && mat.cst==0)))
        return T(1);
    T polar{};
    for (int k=0;k<mat.fiber_count();++k) {
        const auto arm=beam_fiber_offset(mat,k);
        polar+=dot(arm,arm)*(mat.nfiber ? mat.fibers[k].x : mat.area()*T(.25));
    }
    return root(mat.torsion()/polar);
}

// The beam strain-displacement operator is also the transpose of the end
// force scatter in advance_beam. Shear and torsion corrections enter once
// on each side of the material modulus. The same operator serves trusses.
template<class T>
struct LineOperator {
    BeamFrame<T> frame;
    T inv_length, shear, twist;
    bool axial;

    Vec<T> apply(Vec<T> relative,Vec<T> a,Vec<T> b,Vec<T> r) const {
        if (axial) return {dot(frame.x,relative)*inv_length,0,0};
        auto d=frame.local(relative)*inv_length;
        const auto mean=frame.local(a+b)*T(.5);
        auto curvature=frame.local(b-a)*inv_length;
        curvature.x*=twist;
        d.y=(d.y-mean.z)*shear;
        d.z=(d.z+mean.y)*shear;
        return d+cross(curvature,r);
    }
};

// Elastic unloading is exact. On a plastic branch take directional
// derivatives of the existing return (including its tabulated hardening
// and rate law), always from the committed history.
template<class T>
void fiber_modulus(const BeamMaterial<T>& mat,const BeamFiber<T>& old,const BeamFiber<T>& next,
                   Vec<T> strain,double dt,const TimePoint* table,double (&C)[3][3]) {
    if (mat.failed(next.epsp)) return;
    if (!(next.epsp>old.epsp) || !(dt>0)) {
        C[0][0]=mat.E;
        if (!mat.axial()) C[1][1]=C[2][2]=mat.shear();
        return;
    }
    const T h=T(std::cbrt(double(std::numeric_limits<T>::epsilon()))*
                std::max(double(root(dot(strain,strain))),1.e-6));
    for (int j=0;j<(mat.axial() ? 1 : 3);++j) {
        const auto d=basis<T>(j)*h;
        auto a=old,b=old;
        beam_return(a,strain+d,mat,dt,table);
        beam_return(b,strain-d,mat,dt,table);
        const auto response=(a.stress-b.stress)*(T(.5)/h);
        for (int i=0;i<3;++i) C[i][j]=component_of(response,i);
    }
}

template<class T,class Dof>
struct Assembly {
    const StructuralModel<T>& m;
    const StructuralState<T>& old;
    StructuralState<T>& next;
    const std::vector<double>& increment;
    double dt, dv_du;
    Dof dof;
    std::vector<double>& internal;
    std::vector<Triplet> &stiffness, &geometric, &mass;
    structural_detail::Workspace<T>* setup;
    bool consistent, nonlinear, tangent;
    int ns;
    double stable;

    int index(int node,int c) const { return dof(ns+node,c); }

    Vec<T> angular_increment(int n) const {
        auto get=[&](int j) {
            const int i=index(n,j);
            return i>=0 && dt>0 ? T(increment[i]) : T(0);
        };
        return {get(3),get(4),get(5)};
    }

    void resistance(int n,Vec<T> f,Vec<T> moment={}) const {
        for (int j=0;j<6;++j) {
            const int i=index(n,j);
            if (i>=0) internal[i]+=component_of(j<3 ? f : moment,j%3);
        }
    }

    // Linear line/triangle and tensor-product bilinear quad shape
    // integrals. Row sums recover the explicit nodal inertia exactly.
    void inertia(const int* nodes,int count,double total,double radius2) const {
        for (int a=0;a<count;++a) for (int b=0;b<count;++b) {
            if (!consistent && a!=b) continue;
            double w=1./count;
            if (consistent) {
                if (count==4) w=(a==b ? 4. : (a+2)%4==b ? 1. : 2.)/36.;
                else w=(a==b ? 2. : 1.)/(count*(count+1));
            }
            for (int j=0;j<(radius2>0 ? 6 : 3);++j)
                entry(mass,index(nodes[a],j),index(nodes[b],j),total*w*(j<3 ? 1 : radius2));
        }
    }

    void transverse(const int* nodes,Vec<T> axis,double value) const {
        for (int i=0;i<6;++i) for (int j=0;j<6;++j) {
            const double p=double(i%3==j%3)-double(component_of(axis,i%3))*component_of(axis,j%3);
            entry(geometric,index(nodes[i/3],i%3),index(nodes[j/3],j%3),p*(i/3==j/3 ? value : -value));
        }
    }

    void beam(std::size_t e) const {
        const auto& b=m.beams[e];
        const auto& mat=b.mat;
        const int nodes[]={b.a,b.b};
        inertia(nodes,2,reference_beam_mass(m,e),beam_gyration2(mat));
        if (!old.beam_alive[e]) return;
        jc_detail::Section<T> jc{};
        const auto law=m.beam_jc.find(int(e));
        if (law!=m.beam_jc.end())
            jc={&law->second,next.history_view().point(m.solid.element_count()+int(e),5),next.step.time};
        const auto& history=old.beam_state[e];
        auto& state=next.beam_state[e];
        auto& alive=next.beam_alive[e];
        state=history;
        alive=old.beam_alive[e];
        const auto ref=m.beam_x[b.b]-m.beam_x[b.a];
        const auto before=ref+(old.beam_u[b.b]-old.beam_u[b.a]);
        const auto after=ref+(next.beam_u[b.b]-next.beam_u[b.a]);
        const auto du=(next.beam_u[b.b]-old.beam_u[b.b])-(next.beam_u[b.a]-old.beam_u[b.a]);
        const auto da=angular_increment(b.a),db=angular_increment(b.b);
        const auto* table=m.beam_tables.data();
        const bool axial=mat.axial();
        const auto chord=nonlinear || mat.elform==6 ? after : ref;
        const T length=root(dot(chord,chord));
        if (!(length>0) && mat.elform!=6) throw implicit_detail::InvalidGeometry();
        if (!(length>0)) return;
        const auto axis=chord*(T(1)/length);
        LineOperator<T> op{history.frame,T(1)/(axial ? history.reference : length),
                           axial ? T(0) : root(mat.shrf),twist_factor(mat),axial};
        if (axial) op.frame.x=axis;
        else if (!nonlinear) op.frame=make_beam_state(b,ref).frame;
        BeamForces<T> f{};
        Vec<T> de[32]{};
        if (nonlinear || mat.elform==6) {
            const T idt=dt>0 ? T(1/dt) : T(0);
            advance_beam(b,chord,da*idt,db*idt,dt,state,alive,f,table,next.step.time,jc);
            if (!axial) op.frame=state.frame;
            // Only a yielding fiber needs its converged local strain to
            // differentiate the return mapping.
            for (int k=0;k<mat.fiber_count();++k) {
                if (!(state.point(k).epsp>history.point(k).epsp)) continue;
                if (axial) de[k].x=(length-history.length)/history.reference;
                else {
                    const auto a=beam_detail::Spin<T>(da).relative(history.frame,state.frame);
                    const auto c=beam_detail::Spin<T>(db).relative(history.frame,state.frame);
                    const T inv=T(2)/(length+history.length);
                    const auto mean=(a+c)*T(.5);
                    auto curvature=(c-a)*inv;
                    curvature.x*=op.twist;
                    const Vec<T> strain{(length-history.length)*inv,-mean.z*op.shear,mean.y*op.shear};
                    de[k]=strain+cross(curvature,beam_fiber_offset(mat,k));
                }
            }
        } else {
            for (int k=0;k<mat.fiber_count();++k) {
                de[k]=op.apply(du,da,db,beam_fiber_offset(mat,k));
                if (jc.law) jc.fiber(k,state.point(k),mat,de[k],dt);
                else beam_return(state.point(k),de[k],mat,dt,table);
            }
            if (!axial) state.frame=op.frame;
            advance_beam(b,chord,{},{},0,state,alive,f,table,next.step.time,jc);
            // Keep the linear virtual-work frame fixed, but commit the
            // actual directors and length. Otherwise the next explicit
            // drift would count the entire linear preload a second time.
            state.length=root(dot(after,after));
            if (!axial && state.length>0) {
                state.end[0]=beam_detail::Spin<T>(da).update(history.end[0]);
                state.end[1]=beam_detail::Spin<T>(db).update(history.end[1]);
                state.frame=beam_detail::section(after*(T(1)/state.length),state.end[0],state.end[1]);
            }
        }
        for (int a=0;a<2;++a) resistance(nodes[a],f.force[a],f.moment[a]);
        if (setup && e<setup->end_force.size()) setup->end_force[e]=f;
        if (dt>0 && e<next.dynamics.lines.size()) {
            auto prior=history;
            if (!axial && !nonlinear) prior.frame=op.frame;
            unsigned char live=1;
            BeamForces<T> start{};
            advance_beam(b,nonlinear ? before : ref,{},{},0,prior,live,start,table,old.step.time);
            next.dynamics.lines[e]=old.dynamics.lines[e]+.5*(dot(start.force[1]+f.force[1],du)+
                dot(start.moment[0]+f.moment[0],da)+dot(start.moment[1]+f.moment[1],db));
        }
        if (!alive || !tangent) return;
        transverse(nodes,axis,double(dot(f.force[1],axis))/length);
        for (int k=0;k<mat.fiber_count();++k) {
            const auto arm=beam_fiber_offset(mat,k);
            const double area=mat.nfiber ? mat.fibers[k].x : mat.area()/T(mat.fiber_count());
            double C[3][3]{};
            if (mat.elform==6) {
                const double strain=(length-history.reference)/history.reference;
                if (state.fiber[0].stress.x>0 || strain>=0)
                    C[0][0]=mat.cable.begin==mat.cable.end ? mat.E : slope(mat.cable,table,strain);
            } else if (jc.law) {
                if (jc.failed(k)) continue;
                C[0][0]=mat.E; C[1][1]=C[2][2]=mat.shear();
            } else fiber_modulus(mat,history.point(k),state.point(k),de[k],dt,table,C);
            Vec<T> B[12]{};
            for (int i=0;i<12;++i) {
                const auto v=basis<T>(i%3);
                B[i]=op.apply(i%6<3 ? v*(i<6 ? T(-1) : T(1)) : Vec<T>{},
                              i>=3 && i<6 ? v : Vec<T>{},i>=9 ? v : Vec<T>{},arm);
            }
            for (int i=0;i<12;++i) for (int j=i;j<12;++j) {
                double v=0;
                for (int r=0;r<3;++r) for (int c=0;c<3;++c)
                    v+=component_of(B[i],r)*(.5*(C[r][c]+C[c][r]))*component_of(B[j],c);
                const int row=index(nodes[i/6],i%6), col=index(nodes[j/6],j%6);
                const double a=v*area/op.inv_length;
                entry(stiffness,row,col,a);
                if (i!=j) entry(stiffness,col,row,a);
            }
        }
    }

    void discrete(std::size_t e,std::vector<Triplet>* harmonic_rates) const {
        const auto& d=m.discrete[e];
        const int nodes[]={d.a,d.b};
        const auto ref=m.beam_x[d.b]-m.beam_x[d.a];
        const auto u=next.beam_u[d.b]-next.beam_u[d.a];
        const auto v=next.beam_v[d.b]-next.beam_v[d.a];
        const auto* table=m.beam_tables.data();
        auto& s=next.discrete_state[e];
        s=old.discrete_state[e];
        BeamForces<T> f{};
        double k=0;
        advance_discrete(d,ref,u,v,dt,s,f,table,next.step.time,&k);
        for (int a=0;a<2;++a) resistance(nodes[a],f.force[a]);
        const auto line=e+m.beams.size();
        if (setup && line<setup->end_force.size()) setup->end_force[line]=f;
        if (dt>0 && line<next.dynamics.lines.size()) {
            const auto& prior=old.discrete_state[e];
            next.dynamics.lines[line]=old.dynamics.lines[line]+.5*(s.force+prior.force)*
                (s.extension-prior.extension);
        }
        if (!tangent) return;
        const auto chord=ref+u;
        const auto length=root(dot(chord,chord));
        const auto axis=d.dro ? basis<T>(d.dro-1) : length>0 ? chord*(T(1)/length) :
            s.length>0 ? ref*(T(1)/s.length) : dot(v,v)>0 ? beam_detail::unit(v) : basis<T>(0);
        if (d.kind==1) k=d.k;
        else if (d.kind==2) k=dv_du*d.k;
        else if (d.kind==4) k=slope(d.curve,table,s.extension)*d.rate_scale.value(table,s.rate,1.)+
            d.curve.value(table,s.extension)*dv_du*slope(d.rate_scale,table,s.rate);
        else if (d.kind==5) k=dv_du*slope(d.curve,table,s.rate);
        else if (d.kind==8) {
            const double x=d.ctf<0 ? s.extension : -s.extension;
            const double ku=std::max(double(d.k),peak_slope(d.curve,table));
            const double trial=ku*(x-old.discrete_state[e].plastic);
            if (trial>=0) k=trial>=d.curve.value(table,x) ? slope(d.curve,table,x) : ku;
        }
        if (d.scale!=0) k*=d.scale;
        // Newmark includes these derivatives in k via dv_du. In a harmonic
        // solve the real rate tangent multiplies i*omega independently.
        if (harmonic_rates) {
            double rate=0;
            if (d.kind==2) rate=d.k;
            else if (d.kind==4) rate=d.curve.value(table,s.extension)*slope(d.rate_scale,table,s.rate);
            else if (d.kind==5) rate=slope(d.curve,table,s.rate);
            else if (d.kind==7) throw std::invalid_argument("FRF does not support S07 relaxation");
            if (d.scale!=0) rate*=d.scale;
            if (rate) for (int i=0;i<6;++i) for (int j=0;j<6;++j)
                entry(*harmonic_rates,index(nodes[i/3],i%3),index(nodes[j/3],j%3),
                      (i/3==j/3 ? rate : -rate)*component_of(axis,i%3)*component_of(axis,j%3));
        }
        for (int i=0;i<6;++i) for (int j=0;j<6;++j)
            entry(stiffness,index(nodes[i/3],i%3),index(nodes[j/3],j%3),
                  (i/3==j/3 ? k : -k)*component_of(axis,i%3)*component_of(axis,j%3));
        if (!d.dro && length>0) transverse(nodes,axis,double(s.force)/length);
    }

    void shell(std::size_t e) {
        auto h=m.shells[e];
        const auto& committed=old.shell_state[e];
        inertia(h.node,h.count,reference_shell_mass(m,old,e),shell_gyration2(h,committed));
        if (!old.shell_alive[e]) return;
        // A static solve needs a restoring stiffness on the four projected
        // hourglass modes, including when a deck selected viscous control.
        if (h.ihq<4) h.ihq=4;
        auto& state=next.shell_state[e];
        auto& alive=next.shell_alive[e];
        state=committed;
        alive=1;
        const auto* table=m.beam_tables.data();
        const T idt=dt>0 ? T(1/dt) : T(0);
        Vec<T> x[4]{},mid[4]{},v[4]{},omega[4]{};
        const int origin=h.node[0];
        for (int a=0;a<h.count;++a) {
            const int n=h.node[a];
            const auto ref=m.beam_x[n]-m.beam_x[origin];
            x[a]=mid[a]=ref;
            if (nonlinear) {
                x[a]=x[a]+(next.beam_u[n]-next.beam_u[origin]);
                mid[a]=(x[a]+(ref+(old.beam_u[n]-old.beam_u[origin])))*T(.5);
            }
            v[a]=(next.beam_u[n]-old.beam_u[n])*idt;
            omega[a]=angular_increment(n)*idt;
        }
        ShellForces<T> f{};
        double hg=0;
        jc_detail::Section<T> jc{};
        const auto law=m.shell_jc.find(int(e));
        if (law!=m.shell_jc.end())
            jc={&law->second,next.history_view().point(m.solid.element_count()+int(m.beams.size()+e),5),next.step.time};
        const int offset=m.solid.element_count()+int(m.beams.size()+e);
        ShellLaw<T> section{};
        const auto laminate=m.laminates.find(int(e));
        const auto rubber=m.shell_rubber.find(int(e));
        if (laminate!=m.laminates.end()) section.laminate=&laminate->second;
        if (rubber!=m.shell_rubber.end()) section.rubber=&rubber->second;
        const int width=section.laminate ? Laminate::slots : section.rubber ? 9 : 0;
        section.history=next.history_view().point(offset,width);
        section.fraction=nonlinear ? .5 : 0.;
        const double shell_dt=advance_shell(h,mid,v,omega,dt,state,alive,f,table,&hg,jc,section);
        stable=std::min(stable,shell_dt);
        if (!(shell_dt>0))
            throw implicit_detail::InvalidGeometry();
        // The midpoint strain increment is objective under a rigid spin.
        // Evaluate virtual work with gradients at the trial configuration.
        if (nonlinear && dt>0 && !(advance_shell(h,x,v,omega,0,state,alive,f,table,nullptr,jc,section)>0))
            throw implicit_detail::InvalidGeometry();
        for (int a=0;a<h.count;++a) resistance(h.node[a],f.force[a],f.moment[a]);
        if (setup && e<setup->shell_force.size()) setup->shell_force[e]=f;
        if (dt>0 && e<next.dynamics.shells.size()) {
            auto prior=committed;
            unsigned char live=1;
            ShellForces<T> start{};
            Vec<T> xold[4]{};
            for (int a=0;a<h.count;++a) xold[a]=mid[a]*T(2)-x[a];
            auto initial=section;
            T copy[Laminate::capacity*Laminate::slots]{};
            if (width) {
                initial.history={copy,h.nip};
                const auto before=old.point(offset,width);
                for (int k=0;k<h.nip;++k) for (int j=0;j<width;++j)
                    initial.history.ip(k)[j]=before.ip(k)[j];
            }
            advance_shell(h,xold,v,omega,0,prior,live,start,table,nullptr,{},initial);
            double work=0;
            for (int a=0;a<h.count;++a)
                work+=.5*dt*(dot(f.force[a]+start.force[a],v[a]-v[0])+
                              dot(f.moment[a]+start.moment[a],omega[a]));
            next.dynamics.shells[e]=old.dynamics.shells[e]+work;
            next.dynamics.hg[e]=old.dynamics.hg[e]+hg;
        }
        if (!alive || !tangent) return;

        // Integrate membrane resultants for the initial-stress operator.
        const shell_detail::Geometry<T> g(x,h.count);
        double sx=0,sy=0,txy=0;
        bool yielding=false;
        for (int k=0;k<h.nip;++k) {
            const auto p=shell_point(m,next,int(e),k);
            if (h.mat.failed(p.epsp)) continue;
            yielding|=!width && !jc.law && p.epsp>committed.ip[k].epsp;
            const double thickness=section.rubber ? h.h*double(section.history.ip(k)[8]) : h.h;
            const double w=.5*thickness*g.area*shell_rule(h,k,section.laminate).w;
            sx+=w*p.stress[0]; sy+=w*p.stress[1]; txy+=w*p.stress[3];
        }
        for (int a=0;a<h.count;++a) for (int b=0;b<h.count;++b) {
            const auto r=g.grad[a],s=g.grad[b];
            const double value=r.x*(sx*s.x+txy*s.y)+r.y*(txy*s.x+sy*s.y);
            for (int j=0;j<3;++j) entry(geometric,index(h.node[a],j),index(h.node[b],j),value);
        }

        // Elastic columns are exact unit responses of the shared shell
        // operator. This includes the same shear gaps, drilling control,
        // stabilization and warp corrections used by the explicit code.
        auto elastic=h;
        elastic.mat.sigy=std::numeric_limits<T>::max();
        elastic.mat.dynamic={};
        elastic.mat.etan=0;
        ShellState<T> virgin{};
        virgin.area=state.area;
        // Freeze the current degradation for laminate tangent columns.
        // Rubber uses the spatial tangent with sigma_zz condensed out.
        double c[9][6][6]{};
        auto linear=section;
        linear.tangent=true;
        if (section.rubber) {
            for (int k=0;k<h.nip;++k) {
                double F[9]{};
                for (int i=0;i<9;++i) F[i]=section.history.ip(k)[i];
                if (!rubber_tangent(*section.rubber,F,c[k]) || !(c[k][2][2]>0.))
                    throw implicit_detail::InvalidGeometry();
            }
            linear.modulus=c;
        }
        if (!width) for (int k=0;k<h.nip;++k) {
            if (h.mat.failed(state.ip[k].epsp)) virgin.ip[k].epsp=state.ip[k].epsp;
            // The unit-response test must omit failed layers without
            // evolving the committed JC state or yielding an intact layer.
            if (jc.failed(k)) {
                elastic.mat.fs_fail=std::numeric_limits<T>::max();
                virgin.ip[k].epsp=elastic.mat.fs_fail;
            }
        }
        double local[24][24]{};
        for (int j=0;j<6*h.count;++j) {
            const int a=j/6;
            const T delta=yielding ? T(std::sqrt(double(std::numeric_limits<T>::epsilon()))*
                                        (j%6<3 ? g.length : 1.)) : T(1);
            for (int side=0;side<(yielding ? 2 : 1);++side) {
                const T sign=side ? T(-1) : T(1);
                auto test=yielding ? committed : virgin;
                unsigned char live=1;
                Vec<T> dv[4]{},dw[4]{};
                if (yielding) for (int i=0;i<h.count;++i) { dv[i]=v[i]; dw[i]=omega[i]; }
                auto& arg=j%6<3 ? dv[a] : dw[a];
                arg=arg+basis<T>(j%3)*(sign*delta*(yielding ? idt : T(1)));
                ShellForces<T> response{};
                T layers[Laminate::capacity*Laminate::slots]{};
                if (section.laminate) {
                    linear.history={layers,h.nip};
                    for (int k=0;k<h.nip;++k) {
                        const auto current=section.history.ip(k);
                        auto column=linear.history.ip(k);
                        column[ply_detail::dead]=current[ply_detail::dead];
                        column[ply_detail::em_t]=T(ply_detail::degraded(current));
                    }
                }
                advance_shell(yielding ? h : elastic,yielding ? mid : x,dv,dw,
                              yielding ? dt : 1.,test,live,response,table,nullptr,{},linear);
                if (yielding && nonlinear) advance_shell(h,x,dv,dw,0,test,live,response,table);
                for (int i=0;i<6*h.count;++i) {
                    const auto force=i%6<3 ? response.force[i/6] : response.moment[i/6];
                    local[i][j]+=sign*double(component_of(force,i%3))*(yielding ? .5/delta : 1.);
                }
            }
        }
        for (int i=0;i<6*h.count;++i) for (int j=0;j<6*h.count;++j)
            entry(stiffness,index(h.node[i/6],i%6),index(h.node[j/6],j%6),
                  .5*(local[i][j]+local[j][i]));
    }

    void embed() const {
        // Bond stiffness is distributed by the exact same live tributary
        // masses and shape weights as explicit CBIS. The penalty references
        // each reinforcement's element stiffness, independent of implicit dt.
        const auto& c=setup->cbis;
        for (std::size_t q=0;q<c.points.size();++q) {
            const auto& p=c.points[q];
            if (p.host_eid<0 || !next.solid_alive[p.host_eid]) continue;
            double k=0;
            for (int j=c.share_ptr[q];j<c.share_ptr[q+1];++j) {
                const auto s=c.shares[j];
                if (!next.beam_alive[s.beam]) continue;
                const auto& b=m.beams[s.beam];
                const auto chord=m.beam_x[b.b]-m.beam_x[b.a];
                const double length=std::sqrt(double(dot(chord,chord)));
                const double modulus=b.mat.cable.begin==b.mat.cable.end ?
                    b.mat.E : peak_slope(b.mat.cable,m.beam_tables.data());
                k+=modulus*b.mat.area()/length*(s.mass/setup->beam_part[s.beam]);
            }
            if (!(k>0)) continue;
            // Allow 1e-3 relative slip under an axial element force.
            k*=1.e3;
            double w[10]={1.-p.s,p.s};
            int node[10]={ns+p.a,ns+p.b};
            auto gap=next.beam_u[p.a]*(T(1)-p.s)+next.beam_u[p.b]*p.s;
            for (int j=0;j<p.corners;++j) {
                node[j+2]=p.nodes[j]; w[j+2]=-p.N[j];
                gap=gap-next.solid_u[p.nodes[j]]*p.N[j];
            }
            for (int d=0;d<3;++d) for (int a=0;a<2+p.corners;++a) {
                const int i=dof(node[a],d);
                if (i<0 || w[a]==0) continue;
                internal[i]+=k*w[a]*component_of(gap,d);
                if (tangent) for (int j=0;j<2+p.corners;++j)
                    entry(stiffness,i,dof(node[j],d),k*w[a]*w[j]);
            }
        }
    }
};

} // namespace mixed_detail

template<class T,class Dof>
void assemble_mixed(const StructuralModel<T>& m,const StructuralState<T>& old,StructuralState<T>& trial,
                    const std::vector<double>& increment,double dt,double dv_du,const Dof& dof,
                    std::vector<double>& internal,std::vector<Triplet>& stiffness,
                    std::vector<Triplet>& geometric,std::vector<Triplet>& mass,
                    structural_detail::Workspace<T>* setup=nullptr,bool consistent_mass=false,
                    bool tangent=true,int use_geometry=-1,std::vector<Triplet>* damping=nullptr,
                    std::vector<Triplet>* harmonic_rates=nullptr) {
    const bool nonlinear=use_geometry<0 ? m.implicit.iform==2 && m.implicit.nsolvr!=1 : use_geometry!=0;
    mixed_detail::Assembly<T,const Dof&> a{m,old,trial,increment,dt,dv_du,dof,internal,
        stiffness,geometric,mass,setup,consistent_mass,nonlinear,tangent,m.solid.node_count(),old.step.stable_dt};
    const auto elements=[&](std::size_t n,const std::vector<int>& ids,int fallback,auto apply) {
        for (std::size_t e=0;e<n;++e) {
            const auto begin_k=stiffness.size(),begin_m=mass.size();
            apply(e);
            if (!damping) continue;
            const int pid=ids.empty()?fallback:ids.at(e);
            mixed_detail::proportional(*damping,stiffness,begin_k,m.beta_for(pid)-m.cfg.rayleigh_beta);
            mixed_detail::proportional(*damping,mass,begin_m,m.alpha_for(pid)-m.cfg.rayleigh_alpha);
        }
    };
    elements(m.beams.size(),m.beam_part_id,2,[&](std::size_t e){ a.beam(e); });
    elements(m.discrete.size(),m.discrete_part_id,4,[&](std::size_t e){ a.discrete(e,harmonic_rates); });
    elements(m.shells.size(),m.shell_part_id,3,[&](std::size_t e){ a.shell(e); });
    if (!setup && (m.cbis || m.contact || !m.contacts.empty()))
        throw std::invalid_argument("Implicit coupling requires structural workspace");
    if (m.cbis) a.embed();
    if (m.contact || !m.contacts.empty()) {
        const double cfl=m.cfg.dt>0 ? m.cfg.dt : m.cfg.tssfac*std::min(setup->discrete_dt,a.stable);
        if (!(cfl>0 && cfl<std::sqrt(std::numeric_limits<double>::max())))
            throw std::runtime_error("Invalid implicit contact penalty time scale");
        if (m.contact) mixed_detail::plate_penalty(*setup,old,trial,dof,dt,cfl,dv_du,internal,stiffness);
        if (!m.contacts.empty()) mixed_detail::interface_penalty(*setup,old,trial,dof,dt,cfl,dv_du,internal,stiffness);
    }
}

} // namespace fhy
