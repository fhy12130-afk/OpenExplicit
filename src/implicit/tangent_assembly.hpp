#pragma once
#include "dof_map.hpp"
#include "geometry_error.hpp"
#include "mixed_assembly.hpp"
#include "multiphysics/thermal_solver.hpp"
#include <cmath>
#include <cstdint>
#include <map>

namespace fhy {
namespace implicit_detail {

struct System {
    Entries k,kg,mass,damping;
    Vector internal,external;
    explicit System(int n):internal(n),external(n) {}
};

template<class T>
double retention(const Material<T>& mat,const State<T>& h) {
    double r=1;
    if (mat.cscm) r=1-std::max(h.cscm.dt,h.cscm.dc);
    if (mat.kc && h.kc.lam>mat.kc->lam_base[4]) {
        const double stretch=mat.kc->post_stretch/std::max(1.,std::cbrt(double(h.kc.V0))/mat.kc->wc);
        r=kc_detail::damage(*mat.kc,h.kc.lam,stretch).eta;
    }
    return std::max(1.e-9,r);
}

// Engineering shear strains in columns 3..5. The derivative of the radial
// projection is a scaled deviatoric projector plus a rank-one correction
// along the trial relative stress. The returned relative stress is collinear.
template<class T>
void material_tangent(double (&c)[6][6],const Material<T>& mat,const State<T>& h,
                      double dp,double rate,bool modal,double strength=1.) {
    const double g=mat.shear, bulk=mat.lambda+2*g/3;
    double scale=1, normal=0, eta[6]{};
    if (mat.model==MaterialModel::J2Plastic && (dp>0 || (modal && h.epsp>0))) {
        const double factor=strength*mat.dynamic.factor(mat.points,rate);
        double hardening=mat.H;
        if (mat.dynamic.tabulated()) {
            const auto* p=mat.flow_points();
            const int i=mat.dynamic.segment(p,h.epsp);
            hardening=(p[i+1].value-p[i].value)/(p[i+1].time-p[i].time);
        }
        const double mean=(h.stress[0]+h.stress[1]+h.stress[2])/3.;
        for (int d=0;d<6;++d) eta[d]=h.stress[d]-(d<3?mean:0)-factor*h.back[d];
        const double q=std::sqrt(1.5*kc_detail::norm2(eta));
        const double yield=factor*(mat.dynamic.tabulated()?mat.dynamic.flow(mat.flow_points(),h.epsp):
                                      mat.sigy+mat.beta*mat.H*h.epsp);
        if (q>0 && (dp>0 || q>=yield*(1-1.e-6))) {
            const double trial=q+(3*g+factor*(1-mat.beta)*mat.H)*dp;
            scale=1-3*g*dp/trial;
            const double denom=3*g+factor*hardening;
            if (denom>0) normal=9*g*g*(dp/trial-1/denom)/(q*q);
        }
    }
    const double r=retention(mat,h);
    for (int i=0;i<6;++i) for (int j=0;j<6;++j) {
        const double dev=i==j ? (i<3?2*g:g) : 0;
        c[i][j]=r*((i<3 && j<3?bulk-2*g*scale/3:0)+scale*dev+normal*eta[i]*eta[j]);
    }
}

template<class T>
void solid_mass(Entries& mass,const DofMap& dof,const structural_detail::Workspace<T>& w,
                int e,bool consistent) {
    const auto& mesh=w.model.solid;
    const int ne=mesh.element_count(), n=mesh.corners(e);
    const double m=w.solid_part[e];
    double local[8][8]{};
    if (!consistent) {
        for (int i=0;i<n;++i) local[i][i]=m/n;
    } else if (n==4) {
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) local[i][j]=m*(1+(i==j))/20.;
    } else {
        V ref[8]{};
        for (int a=0;a<n;++a) ref[a]=rigid::fp64(w.x[mesh.nodes[a*ne+e]]);
        double volume=0;
        const double gauss=1/std::sqrt(3.);
        for (int p=0;p<n;++p) {
            double shape[8]{};
            Geometry<double> point{};
            if (n==8) {
                point=solid_detail::hex_point(ref,p);
                for (int a=0;a<8;++a) {
                    shape[a]=.125;
                    const int signs[]={0x66,0xcc,0xf0};
                    for (int k=0;k<3;++k)
                        shape[a]*=1+(((signs[k]>>a)&1)==((p>>k)&1)?gauss:-gauss);
                }
            } else {
                for (int a=0;a<n;++a) {
                    const double z=p<3?-gauss:gauss, sign=a<3?-1.:1.;
                    const double l=(a%3==p%3?4.:1.)/6;
                    shape[a]=.5*l*(1+sign*z);
                    const double d=.5*(1+sign*z);
                    point.grad[a]={a%3==0?-d:a%3==1?d:0,a%3==0?-d:a%3==2?d:0,.5*l*sign};
                }
                solid_detail::transform<6>(ref,point,1./6);
            }
            volume+=point.volume;
            for (int i=0;i<n;++i) for (int j=0;j<n;++j)
                local[i][j]+=point.volume*shape[i]*shape[j];
        }
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) local[i][j]*=m/volume;
    }
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (local[i][j]!=0)
        for (int k=0;k<3;++k) mass.push_back({dof(mesh.nodes[i*ne+e],k),dof(mesh.nodes[j*ne+e],k),local[i][j]});
}

// For ELFORM 13 the trace is projected to material-specific nodal patches.
// Assemble the corresponding outer products rather than coupling pressure
// across interfaces or using a local Tet4 volumetric stiffness.
template<class T>
void smooth_pressure(System& a,const DofMap& d,structural_detail::Workspace<T>& w,
                     const StructuralState<T>& s,const Vector& dx,double dt,bool nonlinear,bool tangent) {
    const auto& mesh=w.model.solid;
    const int ne=mesh.element_count();
    struct Patch { double weight=0,ref=0,bulk=0,current=0,viscosity=0; std::map<int,double> b; };
    std::vector<Patch> patches(w.pressure.nodal.size());
    for (std::size_t u=0;u<w.pressure.tet.size();++u) {
        const int e=w.pressure.tet[u];
        if (!s.solid_alive[e] || finite_solid(w.model.material(e).material)) continue;
        V x[4]{},current[4]{};
        for (int i=0;i<4;++i) {
            const int id=mesh.nodes[i*ne+e];
            x[i]=rigid::fp64(w.x[id]);
            current[i]=x[i]+rigid::fp64(s.solid_u[id]);
            if (nonlinear) x[i]=x[i]+rigid::fp64(s.solid_u[id])-d.get(dx,id)*.5;
        }
        const auto g=solid_detail::tet(x);
        const auto& law=w.model.material(e);
        Material<double> mat(law);
        if (w.model.multiphysics.soln==2) {
            const auto c=coupled_solid(w.model,s,s.node_temp,{},w.reference_temp,e);
            mat.lambda*=c.modulus;
            mat.shear*=c.modulus;
        }
        const double volume=law.history_size() ? solid_detail::tet(current).volume : g.volume;
        if (!(volume>0)) throw InvalidGeometry();
        double k=mat.lambda+2*mat.shear/3;
        if (law.eos_model()!=EosModel::None) {
            const auto h=s.point(e,law.history_size());
            const int base=strength_slots(law.material);
            k=law.extended().eos.branch(mat.rho,h[base+2],h[base+1]).bulk(h[base]);
        }
        for (int i=0;i<4;++i) {
            auto& p=patches[w.pressure.dof[i*ne+e]];
            p.weight+=g.volume/4;
            p.ref+=w.pressure.reference[u]/4;
            p.current+=volume/4;
            p.bulk+=k*g.volume/4;
            if (tangent && dt==0 && !w.model.part_rayleigh_beta.empty()) {
                const int pid=w.model.solid_part_id.empty()?1:w.model.solid_part_id[e];
                p.viscosity+=(w.model.beta_for(pid)-w.model.cfg.rayleigh_beta)*k*g.volume/4;
            }
            for (int j=0;j<4;++j) for (int ax=0;ax<3;++ax)
                p.b[d(mesh.nodes[j*ne+e],ax)]+=g.volume*.25*axis(g.grad[j],ax);
        }
    }
    for (std::size_t i=0;i<patches.size();++i) {
        const auto& p=patches[i];
        if (p.weight<=0) continue;
        double tr=0;
        for (auto x:p.b) {
            tr+=x.second*dx[x.first];
            if (tangent) for (auto y:p.b) {
                a.k.push_back({x.first,y.first,(p.bulk/p.weight)*x.second*y.second/p.weight});
                if (p.viscosity) a.damping.push_back({x.first,y.first,(p.viscosity/p.weight)*x.second*y.second/p.weight});
            }
        }
        w.pressure.nodal[i]={dt>0?tr/(p.weight*dt):0,std::log(p.current/p.ref),0};
    }
}

// Tabular returns, crack opening, closure and rotating principal axes make
// the local derivative piecewise smooth. Difference the actual return in
// double precision from the same committed state, then take the symmetric
// part required by the M12 symmetric matrix solvers.
template<class T>
void finite_tangent(double (&c)[6][6],const SolverConfig& law,HistoryPoint<T> current,
                    HistoryPoint<const T> committed,const State<T>& point,double dt) {
    double f[9]{};
    for (int i=0;i<9;++i) f[i]=current[i];
    if (rubber_model(law.material)) {
        if (!rubber_tangent(law.extended().rubber,f,c)) throw InvalidGeometry();
        return;
    }
    const Material<double> mat(law);
    const auto* s=point.stress;
    const double sig[3][3]={{s[0],s[3],s[5]},{s[3],s[1],s[4]},{s[5],s[4],s[2]}};
    const double delta=std::cbrt(DBL_EPSILON);
    for (int a=0;a<6;++a) {
        const int i=rubber_detail::row(a),k=rubber_detail::col(a);
        double d[3][3]{};
        d[i][k]=d[k][i]=i==k ? 1. : .5;
        double sigma[2][6]{};
        for (int sign=0;sign<2;++sign) {
            double h[HistoryLayout::max_slots]{},next[9]{},damage=0.;
            for (int r=0;r<law.history_size();++r) h[r]=committed[r];
            for (int r=0;r<3;++r) for (int t=0;t<3;++t) {
                next[3*r+t]=f[3*r+t];
                for (int l=0;l<3;++l) next[3*r+t]+=(sign ? delta : -delta)*d[r][l]*f[3*l+t];
            }
            if (!dispatch_detail::inelastic(mat,law.extended(),h,next,dt,std::cbrt(double(point.kc.V0)),
                                             {h,1},sigma[sign],damage)) throw InvalidGeometry();
        }
        for (int b=0;b<6;++b) {
            const int r=rubber_detail::row(b),t=rubber_detail::col(b);
            c[b][a]=(sigma[1][b]-sigma[0][b])/(2.*delta)+(i==k ? sig[r][t] : 0.);
            for (int l=0;l<3;++l) c[b][a]-=d[r][l]*sig[l][t]+sig[r][l]*d[l][t];
        }
    }
    for (int i=0;i<6;++i) for (int k=0;k<i;++k) c[i][k]=c[k][i]=.5*(c[i][k]+c[k][i]);
}

template<class T>
void solids(System& a,const DofMap& d,structural_detail::Workspace<T>& w,
            const StructuralState<T>& old,StructuralState<T>& s,const Vector& dx,
            double dt,bool nonlinear,bool tangent,bool modal,bool consistent) {
    const auto& m=w.model;
    const auto& mesh=m.solid;
    const int ne=mesh.element_count();
    HostPointers host;
    if (!w.pressure.tet.empty()) smooth_pressure(a,d,w,s,dx,dt,nonlinear,tangent);
    const auto pressure=w.pressure.view(host);
    // Defer the heat source until all elements have sampled the same
    // nodal temperatures. Rejected Newton trials discard their copy of s.
    std::vector<double> work;
    if (m.multiphysics.soln==2 && dt>0) work.resize(ne);
    if (tangent) a.k.reserve(std::size_t(ne)*576);
    for (int e=0;e<ne;++e) {
        const auto kind=mesh.form(e);
        const int n=mesh.corners(e), nip=solid_extra_ips(kind);
        const auto begin_m=a.mass.size(),begin_k=a.k.size();
        const int pid=m.solid_part_id.empty()?1:m.solid_part_id[e];
        solid_mass(a.mass,d,w,e,consistent);
        if (tangent && dt==0 && !m.part_rayleigh_alpha.empty())
            mixed_detail::proportional(a.damping,a.mass,begin_m,m.alpha_for(pid)-m.cfg.rayleigh_alpha);
        if (!s.solid_alive[e]) {
            if (!w.corner_force.empty()) for (int j=0;j<n;++j) w.corner_force[j*ne+e]={};
            continue;
        }
        int id[24]{};
        Vec<T> x[8]{},mid[8]{},vel[8]{},ref[8]{},scratch[8]{};
        const auto& law=m.material(e);
        Material<T> mat(law);
        const bool finite=finite_solid(mat.model);
        SolidHistory<T> ext{};
        if (law.history_size()) ext={&w.extensions[m.solid_material_id.empty()?0:m.solid_material_id[e]],s.history_view().point(e,law.history_size()),0.};
        mat.q1=mat.q2=0;
        const int first=mesh.nodes[e];
        for (int i=0;i<n;++i) {
            const int node=mesh.nodes[i*ne+e];
            for (int j=0;j<3;++j) id[i*3+j]=d(node,j);
            ref[i]=w.x[node]-w.x[first];
            x[i]=(nonlinear || finite)?ref[i]+(s.solid_u[node]-s.solid_u[first]):ref[i];
            const auto du=rigid::cast<T>(d.get(dx,node));
            mid[i]=nonlinear && !finite ? x[i]-du*T(.5) : x[i];
            if (dt>0) vel[i]=du*T(1/dt);
        }
        const auto geom=solid_geometry(kind,x);
        if (!(geom.volume>0)) throw InvalidGeometry();
        auto& cell=s.solid_state[e];
        auto* ip=nip?s.solid_ip_state.data()+w.ip_offset[e]:&cell;
        const auto* previous=nip?old.solid_ip_state.data()+w.ip_offset[e]:&old.solid_state[e];
        CoupledSolid coupling{};
        if (m.multiphysics.soln==2 || m.multiphysics.pore) {
            coupling=coupled_solid(m,s,old.node_temp,old.thermal_lag,w.reference_temp,e);
            prepare_coupled(coupling,mat,ext,cell,ip,nip,dt);
        }
        const bool smooth=kind==SolidForm::Tet4_NodalPressure && !finite;
        if (dt>0) {
            const auto g=solid_geometry(kind,mid);
            const auto pr=smooth?pressure.average(e,ne):V{};
            if (!(g.volume>0)) throw InvalidGeometry();
            // The midpoint spatial gradient gives the Hughes-Winget
            // incremental strain. Trial histories always start at n.
            if (ext.law || (mat.kc && coupling.thermal)) {
                // The stress rate uses midpoint gradients, but a total
                // volume law must see the end of the candidate increment.
                Vec<T> current[8]{};
                for (int i=1;i<n;++i)
                    current[i]=ref[i]+(s.solid_u[mesh.nodes[i*ne+e]]-s.solid_u[first]);
                const double current_volume=solid_geometry(kind,current).volume;
                ext.volume_ratio=smooth ? std::exp(pr.y) : current_volume/cell.kc.V0;
                if (!(ext.volume_ratio>0)) throw InvalidGeometry();
                if (mat.kc && coupling.thermal && !smooth)
                    coupling.volume_factor*=current_volume/g.volume;
            }
            const double cp=advance_solid(kind,mid,vel,g,mat,dt,cell,scratch,nip?ip:nullptr,
                                         pr.x,pr.y,ref,s.step.time,ext);
            if (!work.empty()) work[e]=coupling.work;
            if (mat.check_failure() && (cell.failed || (!nip &&
                erosion_detail::fails(mat,cell,s.step.time,x,solid_geometry(kind,ref),n)))) {
                erosion_detail::remove(cell); s.solid_alive[e]=0; continue;
            }
            if (!(cp>0)) throw InvalidGeometry();
        }
        const auto bulk=nip==8?solid_detail::hex_point(x,-1):geom;
        double ke[24][24]{},kg[8][8]{},f[24]{};
        for (int p=0;p<std::max(1,nip);++p) {
            if (ip[p].failed) continue;
            const auto point=nip==8?solid_detail::hex_point(x,p):nip==2?solid_detail::wedge_point(x,p):geom;
            const double dv=point.volume;
            if (!(dv>0)) throw InvalidGeometry();
            const auto* sig=ip[p].stress;
            double b[24][6]{};
            Vec<T> l[3]{};
            for (int i=0;i<n;++i) {
                const auto grad=rigid::fp64(point.grad[i]);
                for (int k=0;k<3;++k) {
                    auto& col=b[3*i+k];
                    const double q=finite ? 0. : axis(rigid::fp64(bulk.grad[i])-grad,k)/3;
                    col[0]=col[1]=col[2]=q;
                    col[k]+=axis(grad,k);
                    col[3+k]=axis(grad,(k+1)%3);
                    col[3+(k+2)%3]=axis(grad,(k+2)%3);
                    for (int j=0;j<6;++j) f[3*i+k]+=col[j]*sig[j]*dv;
                    if (mat.dynamic.rate_sensitive()) l[k]=l[k]+point.grad[i]*T(axis(rigid::fp64(vel[i]),k));
                }
                if (!tangent) continue;
                // The reference-domain Biot load has no geometry derivative.
                // Its pressure derivative is included in BiotTangent.
                const V traction{sig[0]*grad.x+sig[3]*grad.y+sig[5]*grad.z,
                                 sig[3]*grad.x+sig[1]*grad.y+sig[4]*grad.z,
                                 sig[5]*grad.x+sig[4]*grad.y+sig[2]*grad.z};
                for (int j=0;j<=i;++j) kg[i][j]+=dv*dot(traction,rigid::fp64(point.grad[j]));
            }
            if (!tangent) continue;
            double c[6][6]{};
            // Positive elastic predictor for pressure-dependent,
            // non-associated and thermally softening laws. Never assemble
            // the unsymmetric plastic flow operator into the SPD solver.
            if (law.eos_model()!=EosModel::None) {
                const auto h=ext.h.ip(p);
                const int i=strength_slots(mat.model);
                const auto branch=law.extended().eos.branch(mat.rho,h[i+2],h[i+1]);
                const double k=branch.bulk(h[i]);
                mat.lambda=T(std::max(k,1.e-12*double(mat.shear))-2.*mat.shear/3.);
            }
            if (coupling.thermal && dt>0 && mat.dynamic.rate_sensitive()) {
                l[0].x-=T(coupling.strain[0]/dt);
                l[1].y-=T(coupling.strain[1]/dt);
                l[2].z-=T(coupling.strain[2]/dt);
            }
            if (finite)
                finite_tangent(c,law,ext.h.ip(p),old.point(e,law.history_size()).ip(p),ip[p],dt);
            else material_tangent(c,mat,ip[p],double(ip[p].epsp-previous[p].epsp),
                             mat.dynamic.rate_sensitive()?effective_rate(l[0],l[1],l[2]):0,modal,coupling.yield);
            if (smooth) for (int i=0;i<3;++i) for (int j=0;j<3;++j)
                c[i][j]-=mat.lambda+2*mat.shear/3.;
            for (int i=0;i<3*n;++i) {
                double cb[6]{};
                for (int j=0;j<6;++j) for (int k=0;k<6;++k) cb[j]+=c[j][k]*b[i][k];
                for (int j=0;j<=i;++j) {
                    double v=0;
                    for (int k=0;k<6;++k) v+=b[j][k]*cb[k];
                    ke[i][j]+=dv*v;
                }
            }
        }
        if (kind==SolidForm::Hex8_1Pt) {
            double grad2=0;
            for (const auto& g:geom.grad) grad2+=dot(g,g);
            const double k=4*mat.qm*(mat.lambda+2*mat.shear)*geom.volume*grad2*retention(mat,cell);
            for (int mode=0;mode<4;++mode) {
                Vec<T> proj{};
                for (int i=0;i<8;++i) proj=proj+x[i]*mode_sign<T>(mode,i);
                double gamma[8]{};
                for (int i=0;i<8;++i) {
                    gamma[i]=(mode_sign<double>(mode,i)-dot(proj,geom.grad[i]))/8;
                    for (int j=0;j<3;++j) {
                        f[3*i+j]+=gamma[i]*axis(rigid::fp64(cell.Q[mode]),j);
                        if (tangent) for (int h=0;h<=i;++h) ke[3*i+j][3*h+j]+=k*gamma[i]*gamma[h];
                    }
                }
            }
        }
        if (coupling.pore!=0.) {
            Vec<T> pf[8]{};
            add_pore_force(kind,ref,coupling.pore,pf);
            for (int i=0;i<n;++i) for (int j=0;j<3;++j)
                f[3*i+j]+=axis(rigid::fp64(pf[i]),j);
        }
        for (int i=0;i<n;++i) {
            if (!w.corner_force.empty()) w.corner_force[i*ne+e]={T(f[3*i]),T(f[3*i+1]),T(f[3*i+2])};
            for (int j=0;j<3;++j) a.internal[id[3*i+j]]+=f[3*i+j];
        }
        if (!tangent) continue;
        for (int i=0;i<3*n;++i) for (int j=0;j<3*n;++j) {
            const double v=i>=j?ke[i][j]:ke[j][i];
            if (v!=0) a.k.push_back({id[i],id[j],v});
            if (i%3==j%3) {
                const double g=i>=j?kg[i/3][j/3]:kg[j/3][i/3];
                if (g!=0) a.kg.push_back({id[i],id[j],g});
            }
        }
        if (dt==0 && !m.part_rayleigh_beta.empty())
            mixed_detail::proportional(a.damping,a.k,begin_k,m.beta_for(pid)-m.cfg.rayleigh_beta);
    }
    if (!work.empty()) deposit_plastic_heat(m,s,work);
}

template<class T>
Vector loads(const DofMap& d,structural_detail::Workspace<T>& w,const StructuralState<T>& s,double time) {
    const auto& m=w.model;
    Vector f(d.size);
    HostPointers host;
    const auto view=w.applied.view(host,s.blast_pulses);
    const auto* curves=w.curves.data();
    for (int k=0;k<view.count;++k) {
        view.evaluate(k,w.x.data(),s.solid_u.data(),s.solid_v.data(),s.solid_alive.data(),
                      m.beam_x.data(),s.beam_u.data(),s.shell_alive.data(),curves,time);
        const int i=view.active[k];
        d.add(f,i,view.loads[i].force);
        d.add(f,i,view.loads[i].torque,3);
    }
    const V gravity{w.gravity_x.value(curves,time),w.gravity_y.value(curves,time),w.gravity_z.value(curves,time)};
    for (int i=0;i<d.ns;++i) {
        if (!w.load.empty()) d.add(f,i,rigid::fp64(w.load[i]));
        if (w.to_beam.empty() || w.to_beam[i]<0)
            d.add(f,i,gravity*double(m.load_body_psid?w.solid_gravity[i]:w.solid_phys[i]));
    }
    for (int i=0;i<d.nb;++i) {
        if (!m.beam_load.empty()) d.add(f,d.ns+i,rigid::fp64(m.beam_load[i]));
        if (!m.beam_torque.empty()) d.add(f,d.ns+i,rigid::fp64(m.beam_torque[i]),3);
        d.add(f,d.ns+i,gravity*double(m.load_body_psid?w.beam_gravity[i]:w.beam_phys[i]));
    }
    for (int i=0;i<d.nr;++i) {
        const auto& prop=w.rigid.properties[i];
        const auto& b=s.rigid_bodies[i];
        auto result=view.on_body(i,b.q,prop.center,curves,time);
        for (int j=prop.first_law;j<prop.last_law;++j) {
            const auto& law=w.rigid.laws[j];
            if (law.vad>=0) continue;
            const V load=unit(law.axis%3)*law.curve.value(curves,time);
            if (law.axis<3) {
                result.force=result.force+load;
                result.torque=result.torque+cross(rigid::rotate(b.q,law.arm),load);
            } else result.torque=result.torque+load;
        }
        for (const auto& point:m.rigid_bodies[i].points)
            result.force=result.force+gravity*(m.load_body_psid?point.grav_mass:point.mass);
        d.add(f,d.body(i),result.force);
        d.add(f,d.body(i),result.torque,3);
    }
    return f;
}

template<class T>
System assemble(const DofMap& d,structural_detail::Workspace<T>& w,
                const StructuralState<T>& old,StructuralState<T>& s,const Vector& dx,
                double dt,double dv_du,bool nonlinear,bool tangent,bool modal=false,bool consistent=false) {
    System a(d.size);
    solids(a,d,w,old,s,dx,dt,nonlinear,tangent,modal,consistent);
    // Rayleigh K is frozen at the committed configuration for each
    // increment. This zero-rate assembly excludes intrinsic dashpot tangents.
    const bool damp=tangent && dt==0 && w.model.has_rayleigh() &&
        (!modal || !w.model.part_rayleigh_alpha.empty() || !w.model.part_rayleigh_beta.empty());
    const auto& spectral=w.model.implicit.spectral;
    const bool rates=modal && spectral.frf() && spectral.frf_damping<0;
    assemble_mixed(w.model,old,s,dx,dt,dv_du,d,a.internal,a.k,a.kg,a.mass,&w,consistent,tangent,nonlinear,
                   damp?&a.damping:nullptr,rates?&a.damping:nullptr);
    for (const auto& p:w.model.point_masses) for (int j=0;j<3;++j) {
        const int k=d(d.ns+p.node,j);
        a.mass.push_back({k,k,double(p.mass)});
        if (damp) mixed_detail::proportional(a.damping,a.mass,a.mass.size()-1,
                                            w.model.alpha_for(p.pid)-w.model.cfg.rayleigh_alpha);
    }
    if (d.nr) {
        // RigidWorkspace already integrated attached deformable tributaries.
        std::vector<bool> attached(d.size);
        for (const auto& p:w.rigid.members) for (int j:d.ids[p.index]) if (j>=0) attached[j]=true;
        a.mass.erase(std::remove_if(a.mass.begin(),a.mass.end(),[&](const Triplet& t) {
            return attached[t.row] || attached[t.col];
        }),a.mass.end());
        for (int i=0;i<d.nr;++i) {
            const auto& b=w.rigid.properties[i];
            const auto* q=s.rigid_bodies[i].q;
            const int node=d.body(i);
            for (int j=0;j<3;++j) {
                const V col=rigid::rotate(q,b.J.apply(rigid::rotate(q,unit(j),true)));
                a.mass.push_back({d(node,j),d(node,j),b.mass});
                for (int k=0;k<3;++k) a.mass.push_back({d(node,k+3),d(node,j+3),axis(col,k)});
            }
        }
    }
    if (damp) {
        mixed_detail::proportional(a.damping,a.mass,0,w.model.cfg.rayleigh_alpha);
        mixed_detail::proportional(a.damping,a.k,0,w.model.cfg.rayleigh_beta);
    }
    a.external=loads(d,w,s,s.step.time);
    return a;
}
} // namespace implicit_detail

template<class T>
CsrMatrix assemble_mass_consistent(const StructuralModel<T>& m) {
    structural_detail::Workspace<T> w(m,nullptr,1);
    auto s=w.result.state;
    const implicit_detail::DofMap d(w,s,0);
    auto a=implicit_detail::assemble(d,w,w.result.state,s,std::vector<double>(d.size),0,0,false,false,false,true);
    return CsrMatrix::from_triplets(d.size,std::move(a.mass));
}

template<class T>
std::vector<double> assemble_mass_diag(const StructuralModel<T>& m) {
    structural_detail::Workspace<T> w(m,nullptr,1);
    auto s=w.result.state;
    const implicit_detail::DofMap d(w,s,0);
    auto a=implicit_detail::assemble(d,w,w.result.state,s,std::vector<double>(d.size),0,0,false,false);
    std::vector<double> diag(d.size);
    for (auto t:a.mass) if (t.row==t.col) diag[t.row]+=t.value;
    return diag;
}
} // namespace fhy
