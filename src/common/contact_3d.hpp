#pragma once

#include "contact_geometry.hpp"
#include "contact_types.hpp"
#include "rigid_body.hpp"
#include "structural_atomic.hpp"
#include <cfloat>
#include <cmath>
#include <cstdint>

namespace fhy {
namespace contact3d {

using structural_detail::rigid_detail::cast;
using structural_detail::rigid_detail::fp64;
using structural_detail::rigid_detail::rotate;

// Cells contain linked lists of references to expanded segment AABBs. Each
// segment owns eight links, plus a fallback to the spill list for unusually
// large or distorted faces. There is no bucket capacity or domain clipping.
FHY_HD inline int exchange(int* p, int value) {
#if defined(__CUDA_ARCH__)
    return atomicExch(p,value);
#elif defined(_MSC_VER)
    return int(_InterlockedExchange(reinterpret_cast<volatile long*>(p),value));
#else
    return __atomic_exchange_n(p,value,__ATOMIC_RELAXED);
#endif
}

struct Law {
    double fs, fd, dc, vc, vdc, bt, dt, sofscl;
    int soft, begin, end;
    bool tied, single, retain;
};

struct Partial {
    int begin, end;
    Vec<double> sum{};
    bool exposed=false;
    Vec<double> normal{};
};

struct Node {
    ContactPoint point;
    Vec<double> ref;
    int body;
    double tributary;
};

struct Face {
    int node[4]{}, count=0, group=0;
    // Orientation is outward for left. Either owner may die first.
    int left=-1, right=-1, shell=-1;
    bool sheet=false;
    double length=0, radius=0, skin=0, stiffness=0, bulk=0;
    double reverse_stiffness=0, reverse_bulk=0;

    FHY_HD int orientation(const unsigned char* alive, const unsigned char* shells) const {
        const int a=shell>=0 ? int(shells[shell]) : left<0 ? 1 : int(alive[left]);
        return a-(right<0 ? 0 : int(alive[right]));
    }
};

struct Query {
    int node, law, group, sign;
    int first, end, exclude, stop;
    double skin, scale, bulk;
};

struct Tie {
    int face=-1;
    double xi=0, eta=0, w[4]{};
    Vec<double> offset{};
};

struct Owner {
    enum Kind { Segment, Solid, Beam, Shell } kind;
    int index;
};

template<class T>
struct Particle {
    Vec<T> x, v;
    double inv_mass;
};

template<class T>
struct Hit {
    int face=-1;
    Vec<T> force{}, reaction[4]{};
    Vec<T> normal{};
};

template<class T>
struct Box {
    Vec<T> lo, hi;
    int next[8];
    int sense;
    bool fresh;
};

struct Incidence { int index, corner; }; // -1 for a slave entry

// Two independent edges define a reciprocal basis. The spin and
// torque maps below are transposes, so their powers cancel for a common
// rigid motion even with finite shell thickness or penetration.
template<class T>
struct FacetFrame {
    int j=1, k=2;
    Vec<T> dual_a{}, dual_b{}, normal{};
    T det{};

    FHY_HD FacetFrame(const Vec<T>* x, int count) {
        k=count-1;
        auto a=x[j]-x[0], b=x[k]-x[0], c=cross(a,b);
        if (count==4) {
            const auto mid=x[2]-x[0], u=cross(a,mid), v=cross(mid,b);
            if (dot(u,u)>dot(c,c)) { k=2; b=mid; c=u; }
            if (dot(v,v)>dot(c,c)) { j=2; k=3; a=mid; b=x[3]-x[0]; c=v; }
        }
        det=dot(c,c);
        if (det>0) {
            normal=c;
            dual_a=cross(b,c)*(T(1)/det);
            dual_b=cross(c,a)*(T(1)/det);
        }
    }

    FHY_HD Vec<T> adjust(Vec<T> v) const {
        return det>0 ? v-normal*(T(.5)*dot(v,normal)/det) : Vec<T>{};
    }

    FHY_HD Vec<T> spin(const Vec<T>* v) const {
        return adjust(cross(dual_a,v[j]-v[0])+cross(dual_b,v[k]-v[0]));
    }

    // Add a zero-resultant couple. Just -N*f leaves (xs-xp) cross f.
    FHY_HD void balance(Vec<T> arm, Hit<T>& hit) const {
        const auto t=adjust(cross(hit.force,arm));
        const auto fa=cross(t,dual_a), fb=cross(t,dual_b);
        hit.reaction[j]=hit.reaction[j]+fa;
        hit.reaction[k]=hit.reaction[k]+fb;
        hit.reaction[0]=hit.reaction[0]-(fa+fb);
    }
};

// Transport a tie's reference gap in an orthonormal segment frame.
template<class T>
FHY_HD Vec<T> transport(Vec<T> offset, const Vec<T>* from, const Vec<T>* to, int j, int k) {
    const auto a=from[j]-from[0], b=to[j]-to[0];
    const auto c=cross(a,from[k]-from[0]), d=cross(b,to[k]-to[0]);
    if (!(dot(a,a)>0 && dot(b,b)>0 && dot(c,c)>0 && dot(d,d)>0)) return offset;
    const auto u=a*(T(1)/root(dot(a,a))), v=b*(T(1)/root(dot(b,b)));
    const auto n=c*(T(1)/root(dot(c,c))), m=d*(T(1)/root(dot(d,d)));
    return v*dot(offset,u)+m*dot(offset,n)+cross(m,v)*dot(offset,cross(n,u));
}

template<class T>
struct Engine {
    int nn, nf, nq, nl, buckets;
    double inverse_cell;
    const Law* laws;
    const Node* nodes;
    const Face* faces;
    const Query* queries;
    const Tie* ties;
    const Owner* owners;
    const int *excluded, *ptr, *body_ptr, *body_nodes;
    const Incidence* entries;
    Particle<T>* points;
    Vec<T>* forces;
    Box<T>* boxes;
    Hit<T>* hits;
    int *heads, *first, *next, *dirty;
    ContactSpring<T>* history;
    ContactWrench* rigid;
    Vec<double> *resultants, *peak, *samples;
    int* exposed;
    int np;
    const int* ranges;
    Partial* partial;

    template<class View>
    FHY_HD void prepare(const View& v, int i) const {
        const auto& node=nodes[i];
        auto& p=points[i];
        const int n=node.point.node, b=node.point.body;
        if (b>=0) {
            const auto& s=v.rigid.state[b];
            const auto& prop=v.rigid.properties[b];
            const auto arm=rotate(s.q,node.ref-prop.center);
            p.x=cast<T>(prop.center+s.u_cm+arm);
            p.v=cast<T>(s.v_cm+cross(s.omega,arm));
            // Each corner carries its tributary share of rigid inertia.
            // Using the full body mass at every point makes the maximum
            // stable stiffness grow with the number of contacting facets.
            p.inv_mass=1./(node.tributary>0 ? node.tributary : prop.mass);
        } else {
            const auto& domain=b==-1 ? v.solid : v.beam;
            p.x=domain.x[n]+domain.u[n];
            p.v=domain.v[n];
            p.inv_mass=domain.mass[n]>0 ? 1./domain.mass[n] : 0.;
        }
        // Trapezoidal interface work uses both sides, including the
        // balancing couples, at the common drift velocity.
        if (v.dynamics.contact)
            v.dynamics.contact[i]-=.5*v.clock->step.dt*dot(fp64(forces[i]),fp64(p.v));
        forces[i]={};
    }

    FHY_HD int cell(T x) const {
        return int(fmax(-1.e9,fmin(1.e9,floor(double(x)*inverse_cell))));
    }

    FHY_HD int hash(int x, int y, int z, int group) const {
        const auto key=std::uint32_t(x)*73856093u ^ std::uint32_t(y)*19349663u ^
                       std::uint32_t(z)*83492791u ^ std::uint32_t(group)*2654435761u;
        return int(key%std::uint32_t(buckets));
    }

    FHY_HD void insert(int i, const unsigned char* alive, const unsigned char* shells) const {
        const auto& f=faces[i];
        auto& box=boxes[i];
        first[i]=-1;
        box.fresh=false;
        if (*dirty) {
            const int sense=f.orientation(alive,shells);
            box.fresh=sense!=0 && !box.sense;
            box.sense=sense;
        }
        if (!box.sense || f.group<0 || (laws && laws[f.group/2].tied)) return;
        Vec<T> lo=points[f.node[0]].x, hi=lo;
        for (int a=1; a<4; ++a) {
            const auto p=points[f.node[a]].x;
            lo={T(fmin(lo.x,p.x)),T(fmin(lo.y,p.y)),T(fmin(lo.z,p.z))};
            hi={T(fmax(hi.x,p.x)),T(fmax(hi.y,p.y)),T(fmax(hi.z,p.z))};
        }
        const T r=T(f.radius);
        const Vec<T> pad{r,r,r};
        box.lo=lo-pad; box.hi=hi+pad;
        const int x=cell(box.lo.x), y=cell(box.lo.y), z=cell(box.lo.z);
        const int dx=cell(box.hi.x)-x, dy=cell(box.hi.y)-y, dz=cell(box.hi.z)-z;
        if (dx>1 || dy>1 || dz>1) {
            box.next[0]=exchange(heads+buckets,8*i);
            return;
        }
        for (int a=0; a<8; ++a) {
            if ((a&1)>dx || ((a>>1)&1)>dy || (a>>2)>dz) continue;
            const int h=hash(x+(a&1),y+((a>>1)&1),z+(a>>2),f.group);
            box.next[a]=exchange(heads+h,8*i+a);
        }
    }

    template<class View>
    FHY_HD bool active(const View& v, const Query& q) const {
        if (q.first==q.end) return true;
        bool free_node=laws[q.law].retain;
        for (int j=q.first; j<q.end; ++j) {
            const auto o=owners[j];
            if (o.kind==Owner::Segment) {
                if (boxes[o.index].sense) return true;
                // Intact interior nodes are not free erosion debris.
                const auto& f=faces[o.index];
                if (f.left>=0 && v.alive[f.left]) free_node=false;
            } else if (o.kind==Owner::Solid ? v.alive[o.index]!=0 :
                       o.kind==Owner::Shell ? v.shell_alive[o.index]!=0 : v.bar_alive[o.index]!=0) return true;
        }
        return free_node;
    }

    FHY_HD bool skip(const Query& q, int face) const {
        const auto& f=faces[face];
        if (q.group!=f.group) return true;
        const int body=nodes[q.node].body;
        for (int a=0; a<4; ++a)
            if (f.node[a]==q.node || (body>=0 && nodes[f.node[a]].body==body)) return true;
        int lo=q.exclude, hi=q.stop;
        while (lo<hi) {
            const int mid=lo+(hi-lo)/2;
            if (excluded[mid]<face) lo=mid+1;
            else hi=mid;
        }
        return lo<q.stop && excluded[lo]==face;
    }

    struct Match {
        Projection<T> proj{};
        T depth{}, score{};
        int face=-1, side=0;
    };

    FHY_HD void consider(int id, const Query& q, const ContactSpring<T>& old,
                         bool tying, double dt, Match& best) const {
        const auto p=points[q.node].x;
        const auto& b=boxes[id];
        if (p.x<b.lo.x || p.x>b.hi.x || p.y<b.lo.y || p.y>b.hi.y ||
            p.z<b.lo.z || p.z>b.hi.z || skip(q,id)) return;
        const auto& f=faces[id];
        Vec<T> x[4]{};
        for (int a=0; a<4; ++a) x[a]=points[f.node[a]].x;
        auto pr=project(x,f.count,p);
        if (!pr.valid) return;
        const T skin=T(q.skin+f.skin);
        const T h=T(f.length);
        T gap=pr.gap;
        int side=b.sense;
        if (tying) {
            const T tol=T(fmax(.05*f.length,double(skin)));
            if (pr.tangent2>tol*tol || fabs(gap)>tol) return;
        } else {
            if (f.sheet) side=old.face==id ? old.side : (gap<0 ? -1 : 1);
            gap*=T(side);
            // Admit modest tangential overhang at an edge. Ignore back faces
            // reached only by extrapolating a plane through an entire solid.
            const T tol=T(.05)*h+skin;
            if (gap>=skin || gap<T(-.4)*h || pr.tangent2>tol*tol) return;
            if (!f.sheet && old.face!=id && q.first!=q.end) {
                // Reject grazing projections onto the same-facing wall at
                // a corner. A volume node can press only against a surface
                // facing at least one of its own incident exterior faces.
                bool opposing=false, incident=false;
                for (int j=q.first; j<q.end; ++j) {
                    const auto o=owners[j];
                    if (o.kind!=Owner::Segment) { opposing=true; break; }
                    if (!boxes[o.index].sense) continue;
                    incident=true;
                    const auto& own=faces[o.index];
                    if (own.sheet) { opposing=true; break; }
                    const auto a=points[own.node[2]].x-points[own.node[0]].x;
                    const auto d=points[own.node[3]].x-points[own.node[1]].x;
                    const auto n=cross(a,d)*T(boxes[o.index].sense);
                    if (dot(n,pr.normal)*T(side)<T(-.1)*T(sqrt(dot(n,n)))) { opposing=true; break; }
                }
                if (incident && !opposing) return;
            }
            if (old.face>=0 && old.face!=id) {
                // A side plane at a sharp edge must not steal a normal
                // spring from an already engaged, transverse patch.
                const auto& prev=faces[old.face];
                const auto a=points[prev.node[2]].x-points[prev.node[0]].x;
                const auto d=points[prev.node[3]].x-points[prev.node[1]].x;
                const auto n=cross(a,d)*T(old.side);
                if (dot(n,pr.normal)*T(side)<T(.5)*T(sqrt(dot(n,n)))) return;
            }
            if (!f.sheet && old.face<0 && !b.fresh && gap<0) {
                Vec<T> dv=points[q.node].v;
                for (int a=0; a<4; ++a) dv=dv-points[f.node[a]].v*pr.w[a];
                const T before=gap-T(dt)*dot(dv,pr.normal)*T(side);
                if (before < T(-1.e-5)*h && dt>0) return;
            }
        }
        T score=pr.d2;
        if (!tying && old.face==id) score*=T(.5);
        if (best.face>=0 && (score>best.score || (score==best.score && id>=best.face))) return;
        pr.normal=pr.normal*T(side);
        best={pr,skin-gap,score,id,side};
    }

    FHY_HD Match search(const Query& q, const ContactSpring<T>& old, bool tying, double dt) const {
        const auto p=points[q.node].x;
        const int bucket=hash(cell(p.x),cell(p.y),cell(p.z),q.group);
        Match best{};
        for (int k=0; k<2; ++k) {
            int link=heads[k ? buckets : bucket];
            while (link>=0) {
                const int face=link/8;
                consider(face,q,old,tying,dt,best);
                link=boxes[face].next[link%8];
            }
        }
        return best;
    }

    FHY_HD void evaluate(int i, double t, double dt, double step, bool enabled) const {
        const auto& q=queries[i];
        const auto& law=laws[q.law];
        auto& hit=hits[i];
        auto& spring=history[i];
        auto old=spring;
        if (old.face>=0 && !boxes[old.face].sense) old={};
        hit={}; spring={};
        if (!enabled || t<law.bt || t>=law.dt) return;
        Match m{};
        if (law.tied) {
            const auto& tie=ties[i];
            if (tie.face<0 || !boxes[tie.face].sense) return;
            m.face=tie.face;
            for (int a=0; a<4; ++a) m.proj.w[a]=T(tie.w[a]);
        } else {
            m=search(q,old,false,t-step<law.bt ? 0. : step);
            if (m.face<0) return;
        }
        const auto& f=faces[m.face];
        const auto& p=points[q.node];
        Vec<T> x[4]{}, velocity[4]{}, xp{}, dv=p.v;
        double inv=p.inv_mass;
        for (int a=0; a<4; ++a) {
            const auto& other=points[f.node[a]];
            const T w=m.proj.w[a];
            x[a]=other.x;
            velocity[a]=other.v;
            xp=xp+x[a]*w;
            dv=dv-other.v*w;
            inv+=double(w)*w*other.inv_mass;
        }
        if (!(inv>0)) return;
        const double mass=1./inv, stable=mass/(dt*dt);
        const FacetFrame<T> frame(x,f.count);
        const auto spin=frame.spin(velocity);
        const auto arm=p.x-xp;
        dv=dv-cross(spin,arm);
        if (law.tied) {
            Vec<T> ref[4]{};
            for (int a=0; a<4; ++a) ref[a]=cast<T>(nodes[f.node[a]].ref);
            const auto error=arm-transport(cast<T>(ties[i].offset),ref,x,frame.j,frame.k);
            hit.force=error*T(-.65*stable)-dv*T(.25*mass/dt);
            if (frame.det>0) hit.normal=frame.normal*(dot(frame.normal,hit.force)/frame.det);
        } else {
            const auto n=m.proj.normal;
            const T vn=dot(dv,n);
            const auto vt=dv-n*vn;
            // Distribute the facet penalty over its corners. With no
            // explicit SOFT, use mass scaling for folding surfaces and
            // soften dissimilar materials by the ratio of geometric to
            // arithmetic mean modulus. The cap also applies to SOFT=0.
            const bool by_mass=law.soft==1 || (law.soft<0 && law.single);
            const bool reverse=boxes[m.face].sense<0;
            const double bulk=reverse ? f.reverse_bulk : f.bulk;
            const double stiffness=reverse ? f.reverse_stiffness : f.stiffness;
            double raw=by_mass ? law.sofscl*stable : .1*stiffness/f.count;
            if (!by_mass && law.soft<0 && q.bulk>0 && q.bulk!=bulk)
                raw*=2*sqrt(q.bulk*bulk)/(q.bulk+bulk);
            const double k=fmin(q.scale*raw,.45*stable);
            const double damping=fmin(.02*law.vdc*sqrt(k*mass),.5*mass/dt);
            const T fn=T(fmax(0.,k*m.depth-damping*vn));
            spring.face=m.face; spring.side=m.side;
            hit.force=n*fn;
            hit.normal=hit.force;
            if (law.fs>0 || law.fd>0) {
                auto slip=old.slip+cross(spin,old.slip)*T(step);
                slip=slip-n*dot(slip,n)+vt*T(step);
                const double speed=sqrt(double(dot(vt,vt)));
                const double mu=law.fd+(law.fs-law.fd)*exp(-law.dc*speed);
                const double cap=law.vc>0 ? fmin(mu*fn,law.vc*f.length*f.length/f.count) : mu*fn;
                const double trial=k*sqrt(double(dot(slip,slip)));
                if (trial>cap) slip=slip*T(cap/trial);
                spring.slip=slip;
                hit.force=hit.force-slip*T(k);
            }
        }
        hit.face=m.face;
        for (int a=0; a<4; ++a) hit.reaction[a]=hit.force*(-m.proj.w[a]);
        frame.balance(arm,hit);
    }

    FHY_HD void scatter(int i, bool atomic) const {
        const auto& hit=hits[i];
        if (hit.face<0) return;
        if (!atomic) {
            next[i]=exchange(first+hit.face,i);
            return;
        }
        structural_add(forces+queries[i].node,hit.force);
        const auto& f=faces[hit.face];
        for (int a=0; a<4; ++a) if (a<f.count) structural_add(forces+f.node[a],hit.reaction[a]);
    }

    // Each face owns its list after the query kernel. Sort once by slave
    // index to make the dynamic portion of the CSR reduction deterministic.
    FHY_HD void order(int i) const {
        // Bottom-up merge sort, O(n log n) even when a coarse segment
        // spans a large number of nodes on the other side.
        int head=first[i];
        if (head<0 || next[head]<0) return;
        for (int width=1; ; width*=2) {
            int runs=0, p=head;
            int* tail=&head;
            while (p>=0) {
                ++runs;
                int q=p, left=0, right=width;
                while (left<width && q>=0) { ++left; q=next[q]; }
                while (left || (right && q>=0)) {
                    int id;
                    if (left && (!right || q<0 || p<q)) {
                        id=p; p=next[p]; --left;
                    } else {
                        id=q; q=next[q]; --right;
                    }
                    *tail=id;
                    tail=next+id;
                }
                p=q;
            }
            *tail=-1;
            if (runs==1) break;
        }
        first[i]=head;
    }

    template<class View>
    FHY_HD void apply(const View& v, int i) const {
        auto& force=forces[i];
        if (!v.atomic) {
            for (int j=ptr[i]; j<ptr[i+1]; ++j) {
                const auto e=entries[j];
                if (e.corner<0) force=force+hits[e.index].force;
                else for (int k=first[e.index]; k>=0; k=next[k])
                    force=force+hits[k].reaction[e.corner];
            }
        }
        if (v.dynamics.contact)
            v.dynamics.contact[i]-=.5*v.clock->step.dt*dot(fp64(force),fp64(points[i].v));
        const auto p=nodes[i].point;
        // Resisting forces are checkpointed and used by both half kicks.
        if (p.body==-1) v.solid.force[p.node]=v.solid.force[p.node]-force;
        else if (p.body==-2) {
            auto& net=v.beam.force[p.node];
            net=net-force;
            if (v.to_solid && v.to_solid[p.node]>=0) v.solid.force[v.to_solid[p.node]]=net;
        }
    }

    template<class View>
    FHY_HD void wrench(const View& v, int b) const {
        ContactWrench sum{};
        for (int j=body_ptr[b]; j<body_ptr[b+1]; ++j) {
            const int i=body_nodes[j];
            const auto arm=rotate(v.rigid.state[b].q,nodes[i].ref-v.rigid.properties[b].center);
            const auto f=fp64(forces[i]);
            sum.force=sum.force+f;
            sum.torque=sum.torque+cross(arm,f);
        }
        rigid[b]=sum;
    }

    FHY_HD void subtotal(int i) const {
        auto& part=partial[i];
        Vec<double> sum{};
        part.exposed=false;
        part.normal={};
        for (int j=part.begin; j<part.end; ++j) {
            const auto& hit=hits[j];
            if (hit.face<0) continue;
            sum=sum+fp64(hit.force)*double(queries[j].sign);
            part.normal=part.normal+fp64(hit.normal)*double(queries[j].sign);
            if (faces[hit.face].right>=0 && dot(hit.force,hit.force)>0) part.exposed=true;
        }
        part.sum=sum;
    }

    FHY_HD void reduce(int i, int slot, Vec<double>* normal) const {
        Vec<double> sum{};
        if (normal) normal[i]={};
        for (int j=ranges[i]; j<ranges[i+1]; ++j) {
            sum=sum+partial[j].sum;
            if (normal) normal[i]=normal[i]+partial[j].normal;
            if (partial[j].exposed) exposed[i]=1;
        }
        resultants[i]=sum;
        auto& p=peak[i];
        p={fmax(p.x,fabs(sum.x)),fmax(p.y,fabs(sum.y)),fmax(p.z,fabs(sum.z))};
        if (slot>=0) samples[std::size_t(slot)*nl+i]=sum;
    }
};

} // namespace contact3d
} // namespace fhy
