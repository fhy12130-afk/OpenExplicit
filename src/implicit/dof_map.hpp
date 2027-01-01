#pragma once
#include "common/structural_setup.hpp"
#include "sparse_matrix.hpp"
#include <array>
#include <utility>

namespace fhy {
namespace implicit_detail {
namespace rigid = structural_detail::rigid_detail;
using Vector=std::vector<double>;
using V=Vec<double>;
using Entries=std::vector<Triplet>;

inline double axis(V v,int k) { return k==0 ? v.x : k==1 ? v.y : v.z; }
inline V unit(int k) { return {double(k==0),double(k==1),double(k==2)}; }

struct HostPointers {
    template<class A> auto operator()(A& a) const { return a.empty()?nullptr:a.data(); }
    template<class A> A* scalar(A& a) const { return &a; }
};

// Shared corners have one translation. Slave rows retain full force slots
// for element assembly. The sparse columns of P map free increments to those
// slots, so P^T K P, P^T M P and P^T r use exactly the same constraints.
struct DofMap {
    struct Row {
        int n=0, col[4]{};
        double value[4]{};
        void add(int j,double a) {
            if (j>=0 && a!=0) { col[n]=j; value[n++]=a; }
        }
    };
    int ns,nb,nr,size=0,count=0;
    bool rotational=false;
    std::vector<std::array<int,6>> ids;
    std::vector<int> free;
    std::vector<Row> projection;
    int operator()(int i,int d) const { return ids[i][d]; }
    int body(int b) const { return ns+nb+b; }
    V get(const Vector& x,int i,int offset=0) const {
        V v{};
        for (int k=0;k<3;++k) if (ids[i][offset+k]>=0)
            rigid::component(v,k)=x[ids[i][offset+k]];
        return v;
    }
    void add(Vector& x,int i,V v,int offset=0) const {
        for (int k=0;k<3;++k) if (ids[i][offset+k]>=0)
            x[ids[i][offset+k]]+=axis(v,k);
    }
    template<class T>
    DofMap(const structural_detail::Workspace<T>& w,const StructuralState<T>& s,double time)
        : ns(int(w.x.size())),nb(int(w.model.beam_x.size())),nr(int(w.rigid.properties.size())),
          ids(ns+nb+nr) {
        const auto& m=w.model;
        std::vector<bool> spin(nb);
        for (const auto& e:m.beams) if (!e.mat.axial()) spin[e.a]=spin[e.b]=true;
        for (const auto& h:m.shells) for (int a=0;a<h.count;++a) spin[h.node[a]]=true;
        for (int i=0;i<body(nr);++i) {
            const bool six=i>=body(0) || (i>=ns && spin[i-ns]);
            rotational|=six;
            int mask=0;
            if (i<body(0)) mask=i<ns ? w.sbc[i].mask : w.bbc[i-ns].mask;
            else {
                const auto& b=m.rigid_bodies[i-body(0)];
                mask=b.locks;
                for (const auto& p:b.motions) if (p.birth<=time && time<=p.death) mask|=1<<p.axis;
            }
            const bool member=i<body(0) && !w.rigid.membership.empty() && w.rigid.membership[i];
            const int mirror=i>=ns && i<body(0) && !w.to_solid.empty()?w.to_solid[i-ns]:-1;
            ids[i].fill(-1);
            for (int k=0;k<(six?6:3);++k) {
                if (mirror>=0 && k<3) { ids[i][k]=ids[mirror][k]; continue; }
                ids[i][k]=size++;
                free.push_back(member || (mask&(1<<k)) ? -1 : count++);
            }
        }
        projection.resize(size);
        for (int i=0;i<size;++i) projection[i].add(free[i],1);
        for (int b=0;b<nr;++b) {
            const auto& prop=w.rigid.properties[b];
            for (int a=prop.begin;a<prop.end;++a) {
                const auto& p=w.rigid.members[a];
                const V r=rigid::rotate(s.rigid_bodies[b].q,p.r);
                for (int k=0;k<6;++k) if (ids[p.index][k]>=0) {
                    const int j=ids[p.index][k];
                    free[j]=-1;
                    auto& row=projection[j];
                    row.n=0;
                    row.add(free[ids[body(b)][k]],1);
                    if (k<3) for (int d=0;d<3;++d)
                        row.add(free[ids[body(b)][3+d]],axis(cross(unit(d),r),k));
                }
            }
        }
        // A solid corner shared with a rigid beam may have been numbered
        // before the rigid membership of the beam was encountered.
        std::vector<int> compact(count,-1);
        count=0;
        for (auto& j:free) if (j>=0) { compact[j]=count; j=count++; }
        for (auto& row:projection) for (int a=0;a<row.n;++a) row.col[a]=compact[row.col[a]];
    }

    Vector reduce(const Vector& full) const {
        Vector x(count);
        for (int i=0;i<size;++i) {
            const auto& r=projection[i];
            for (int j=0;j<r.n;++j) x[r.col[j]]+=r.value[j]*full[i];
        }
        return x;
    }
    Vector expand(const Vector& x) const {
        Vector full(size);
        for (int i=0;i<size;++i) {
            const auto& r=projection[i];
            for (int j=0;j<r.n;++j) full[i]+=r.value[j]*x[r.col[j]];
        }
        return full;
    }
    void project(Entries& out,const Entries& entries,double factor=1) const {
        if (factor==0) return;
        for (const auto& e:entries) {
            const auto& r=projection[e.row];
            const auto& c=projection[e.col];
            for (int a=0;a<r.n;++a) for (int b=0;b<c.n;++b)
                out.push_back({r.col[a],c.col[b],e.value*factor*r.value[a]*c.value[b]});
        }
    }
    CsrMatrix matrix(const Entries& stiffness,const Entries& geo={},double geo_factor=0,
                     const Entries& inertia={},double inertial_factor=0,
                     const Entries& damping={},double velocity_factor=0) const {
        Entries out;
        out.reserve(stiffness.size()+geo.size()+inertia.size()+damping.size());
        project(out,stiffness);
        project(out,geo,geo_factor);
        project(out,inertia,inertial_factor);
        project(out,damping,velocity_factor);
        return CsrMatrix::from_triplets(count,std::move(out));
    }
    template<class T>
    Vector prescribed(const structural_detail::Workspace<T>& w,const StructuralState<T>& old,double time) const {
        Vector x(size);
        const auto* p=w.curves.data();
        for (int i=0;i<body(0);++i) {
            const auto& bc=i<ns?w.sbc[i]:w.bbc[i-ns];
            for (int k=0;k<6;++k) {
                const auto& f=bc.curve[k];
                if (ids[i][k]<0 || f.begin==f.end) continue;
                const V u=rigid::fp64(i<ns?old.solid_u[i]:k<3?old.beam_u[i-ns]:old.beam_rotation[i-ns]);
                x[ids[i][k]]=bc.velocity&(1<<k) ? f.integral(p,old.step.time,time)
                    : f.value(p,time)-axis(u,k%3);
            }
        }
        for (int b=0;b<nr;++b) {
            const auto& prop=w.rigid.properties[b];
            const auto& state=old.rigid_bodies[b];
            for (int a=prop.first_law;a<prop.last_law;++a) {
                const auto& l=w.rigid.laws[a];
                if (l.vad<0 || time<l.birth || time>l.death) continue;
                const int k=l.axis;
                const double start=std::max(old.step.time,l.birth);
                const double v=axis(k<3?state.v_cm:state.omega,k%3);
                const double u=axis(k<3?state.u_cm:state.angle,k%3);
                x[ids[body(b)][k]]=l.vad==2?l.curve.value(p,time)-u:l.vad==0?
                    l.curve.integral(p,start,time):(time-start)*(v+.5*l.curve.integral(p,start,time));
            }
        }
        return x;
    }
    template<class T>
    Vector field(const StructuralState<T>& s,bool velocity) const {
        Vector x(size);
        for (int i=0;i<ns;++i) add(x,i,rigid::fp64(velocity?s.solid_v[i]:s.solid_u[i]));
        for (int i=0;i<nb;++i) {
            const V v=rigid::fp64(velocity?s.beam_v[i]:s.beam_u[i]);
            for (int d=0;d<3;++d) x[ids[ns+i][d]]=axis(v,d);
            add(x,ns+i,rigid::fp64(velocity?s.beam_omega[i]:s.beam_rotation[i]),3);
        }
        for (int i=0;i<nr;++i) {
            const auto& b=s.rigid_bodies[i];
            add(x,body(i),velocity?b.v_cm:b.u_cm);
            add(x,body(i),velocity?b.omega:b.angle,3);
        }
        return x;
    }

    template<class T>
    void update(const structural_detail::Workspace<T>& w,StructuralState<T>& s,Vector& step,Vector& v) const {
        for (int i=0;i<nr;++i) {
            auto& b=s.rigid_bodies[i];
            const V theta=get(step,body(i),3);
            b.u_cm=b.u_cm+get(step,body(i)); b.angle=b.angle+theta;
            b.v_cm=get(v,body(i)); b.omega=get(v,body(i),3);
            rigid::advance(b.q,theta,1);
            const auto& prop=w.rigid.properties[i];
            for (int j=prop.begin;j<prop.end;++j) {
                const auto& p=w.rigid.members[j];
                const V r=rigid::rotate(b.q,p.r);
                const V du=b.u_cm+(r-p.r)-rigid::fp64(p.index<ns?s.solid_u[p.index]:s.beam_u[p.index-ns]);
                const V speed=b.v_cm+cross(b.omega,r);
                for (int k=0;k<6;++k) {
                    const int d=ids[p.index][k];
                    if (d<0) continue;
                    step[d]=axis(k<3?du:theta,k%3);
                    v[d]=axis(k<3?speed:b.omega,k%3);
                }
            }
        }
        for (int i=0;i<ns;++i) {
            s.solid_u[i]=s.solid_u[i]+rigid::cast<T>(get(step,i));
            s.solid_v[i]=rigid::cast<T>(get(v,i));
        }
        for (int i=0;i<nb;++i) {
            s.beam_u[i]=s.beam_u[i]+rigid::cast<T>(get(step,ns+i));
            s.beam_rotation[i]=s.beam_rotation[i]+rigid::cast<T>(get(step,ns+i,3));
            s.beam_v[i]=rigid::cast<T>(get(v,ns+i));
            s.beam_omega[i]=rigid::cast<T>(get(v,ns+i,3));
        }
    }
};
} // namespace implicit_detail
} // namespace fhy
