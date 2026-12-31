#pragma once

#include "structural_steps.hpp"
#include <array>

namespace fhy {
namespace structural_detail {

// Velocity Verlet on nested, dyadic grids. Every return is a simultaneous
// position/velocity/force state of ALL levels, suitable for output or restart.
// The finest clock still counts ordinary explicit steps.
template<class T>
class Subcycling {
    static constexpr int levels=5; // 1, 2, 4, 8, 16
    struct Interface {
        int node;
        Vec<T> first{}, correction{};
    };
    struct Tier {
        std::vector<int> nodes, elements;
        std::vector<Interface> finer; // nodes shared with the next faster grid
        Control clock{};
    };
    std::array<Tier,levels> tiers;
    std::array<Control,17> ticks;
    std::vector<int> raw, level, node_level;
    std::vector<unsigned char> pinned;
    int limit=0, highest=0, projection=0;
    std::uint64_t single_rate=0;

    // Do not march past a sampling, rigid motion, output or termination
    // event with a coarse state. A clipped final tick runs on its own.
    int plan(const View<T>& v) {
        ticks[0]=*v.clock;
        auto trial=v;
        int count=0;
        while (count<(1<<limit)) {
            ticks[count+1]=ticks[count];
            trial.clock=&ticks[count+1];
            trial.plan(true);
            const auto& c=*trial.clock;
            if (c.failed) throw std::runtime_error("Subcycle time step cannot advance");
            if (count && c.step.dt!=ticks[1].step.dt) break;
            ++count;
            if (c.pending || c.slot>=0 || c.step.finished(v.cfg)) break;
        }
        int cap=0;
        while ((2<<cap)<=count) ++cap;
        return cap;
    }

    // Recheck the actual per-element CFL (including material wave speed
    // changes and erosion) at every synchronization. Rebuild the ordered
    // lists only when the assignment changes.
    void classify(const View<T>& v,int cap) {
        const double h=std::max(v.clock->step.stable_dt,ticks[1].step.dt);
        bool changed=level.empty();
        for (int e=0;e<v.es;++e) {
            int k=v.alive[e] ? 0 : -1;
            if (k>=0 && !pinned[e]) {
                while (k<cap && (2<<k)*h<=.9*v.stable[e]) ++k;
            }
            if (raw[e]!=k) { raw[e]=k; changed=true; }
        }
        if (!changed) return;
        level=raw;
        node_level.assign(v.ns,cap);
        for (auto& t:tiers) {
            t.elements.clear();
            t.nodes.clear();
            t.finer.clear();
        }
        // Nodal pressure is a simultaneous projection. All its live
        // contributors must use the same geometry and velocity interval.
        projection=cap;
        // Propagate only decreases. Crossing a shared node costs one
        // level, while projection links keep a common level.
        do {
            changed=false;
            for (int e=0;e<v.es;++e) if (level[e]>=0) {
                const int corners=solid_corners(v.form(e));
                int k=level[e];
                for (int a=0;a<corners;++a)
                    k=std::min(k,node_level[v.corners[a*v.es+e]]+1);
                if (v.form(e)==SolidForm::Tet4_NodalPressure) {
                    if (k<projection) { projection=k; changed=true; }
                    k=projection;
                }
                if (k<level[e]) { level[e]=k; changed=true; }
                for (int a=0;a<corners;++a) {
                    int& n=node_level[v.corners[a*v.es+e]];
                    if (k<n) { n=k; changed=true; }
                }
            }
        } while (changed);

        highest=0;
        for (int e=0;e<v.es;++e) if (level[e]>=0) {
            tiers[level[e]].elements.push_back(e);
            highest=std::max(highest,level[e]);
        }
        // An orphan of deleted elements retains its mass and free drift.
        for (int i=0;i<v.ns;++i) {
            const int k=std::min(node_level[i],highest);
            tiers[k].nodes.push_back(i);
            for (int j=v.solid.ptr[i];j<v.solid.ptr[i+1];++j) {
                const int l=level[v.solid.idx[j]%v.es];
                if (l>k) {
                    tiers[l].finer.push_back({i});
                    break;
                }
            }
        }
    }

    template<class Cpu,class Action>
    static void each(Cpu& cpu,const std::vector<int>& list,const Action& fn,int threshold=256) {
        if (int(list.size())<threshold) {
            for (int i:list) fn(i);
        } else {
            cpu.pool.parallel_for(int(list.size()),[&](int j,int){fn(list[j]);});
        }
    }

    Vec<T> resistance(const View<T>& v,int i,int k) const {
        Vec<T> sum{};
        for (int j=v.solid.ptr[i];j<v.solid.ptr[i+1];++j) {
            const int a=v.solid.idx[j];
            if (level[a%v.es]==k) sum=sum+v.corner_force[a];
        }
        return sum;
    }

    // For ratio two the average of successive fine drift rates is the
    // velocity at the coarse midpoint under linear interpolation. Its
    // time integral equals the actual interface displacement increment.
    template<bool Extended,class Cpu>
    void forces(Cpu& cpu,const View<T>& v,int k,SubcycleStats& stats) {
        auto& t=tiers[k];
        for (auto& a:t.finer) {
            auto& velocity=v.solid.v[a.node];
            const auto second=velocity;
            velocity=(a.first+second)*T(.5);
            a.first=second;
            a.correction=resistance(v,a.node,k);
        }
        if (v.pressure.ntet && k==projection) {
            cpu.template launch<Phase::ProjectPressure>(v.pressure.ntet);
            cpu.template launch<Phase::FinishPressure>(v.pressure.ndof);
        }
        each(cpu,t.elements,[&](int e) {
            v.template evaluate_solid<Extended>(e);
            if (!(v.stable[e]>0)) throw std::runtime_error("Invalid subcycle element geometry or time step");
        },32);
        stats.evaluations+=t.elements.size();
        for (auto& a:t.finer) {
            v.solid.v[a.node]=a.first;
            a.correction=resistance(v,a.node,k)-a.correction;
        }
    }

    // A fine node sees three half-kicks with the held coarse resistance
    // F0 and one with F1. Add F1-F0 on the last one, so the integrated
    // coarse impulse is exactly H*(F0+F1)/2 on every corner. Keep the
    // physical force and SPC reaction (not the quadrature) for output.
    static void correct(const View<T>& v,Tier& t,bool apply) {
        for (auto& a:t.finer) {
            const int i=a.node;
            if (apply) {
                a.first=v.solid.force[i];
                v.solid.force[i]=a.first+a.correction;
            } else {
                v.solid.force[i]=a.first;
                if (v.dynamics.nodes) {
                    auto& r=v.dynamics.nodes[i].reaction;
                    const int mask=v.solid.bc[i].mask;
                    if (mask&1) r.x-=a.correction.x;
                    if (mask&2) r.y-=a.correction.y;
                    if (mask&4) r.z-=a.correction.z;
                }
            }
        }
    }

public:
    Subcycling(const StructuralModel<T>& m,const View<T>& v) {
        while ((1<<limit)<m.cfg.subcycle_max_ratio) ++limit;
        raw.assign(v.es,-2);
        pinned.resize(v.es);
        // Follower surface normals and rigid resultants must see a common
        // configuration. Keep their incident elements on the finest grid.
        const auto pin=[&](int i) {
            for (int j=v.solid.ptr[i];j<v.solid.ptr[i+1];++j)
                pinned[v.solid.idx[j]%v.es]=1;
        };
        for (const auto& face:m.applied.faces) if (face.body<0)
            for (int i:face.node) pin(i);
        if (v.rigid.count)
            for (int i=0;i<v.ns;++i) if (v.rigid.member(i)) pin(i);
    }

    template<class Cpu>
    void advance(Cpu& cpu,const View<T>& v,SubcycleStats& stats) {
        classify(v,plan(v));
        const int count=1<<highest;
        single_rate+=std::uint64_t(count)*v.es;
        if (count>=stats.max_ratio) {
            stats.max_ratio=count;
            for (int k=0;k<levels;++k) stats.tier_counts[k]=tiers[k].elements.size();
        }
        if (count==1) {
            cycle(cpu,v,false,true,[](bool){return false;});
            stats.evaluations+=v.es;
            return;
        }
        stats.enabled=true;
        auto local=v;
        for (int s=0;s<count;++s) {
            auto& fine=tiers[0].clock;
            fine=ticks[s+1];
            *v.clock=fine;
            local.clock=&fine;
            if (v.applied.count) cpu.template launch<Phase::LoadsFirst>(v.applied.count);
            for (int k=0;k<=highest && s%(1<<k)==0;++k) {
                auto& t=tiers[k];
                auto& c=t.clock;
                if (k) {
                    c=ticks[s+(1<<k)];
                    c.start=fine.start;
                    c.step.dt=(1<<k)*fine.step.dt;
                    const double mid=c.start+.5*c.step.dt;
                    c.first=v.half(c.start,mid);
                    c.second=v.half(mid,c.step.time);
                }
                local.clock=&c;
                each(cpu,t.nodes,[&](int i) {
                    local.template run<Phase::KickFirst>(i);
                    local.template run<Phase::Drift>(i);
                });
            }
            local.clock=&fine;
            for (int i=0;i<v.rigid.count;++i) {
                local.template run<Phase::RigidFirst>(i);
                local.template run<Phase::RigidDrift>(i);
            }

            const int end=s+1;
            for (int k=0;k<=highest && end%(1<<k)==0;++k) {
                local.clock=&tiers[k].clock;
                if (v.extensions) forces<true>(cpu,local,k,stats);
                else forces<false>(cpu,local,k,stats);
                if (k<highest && end%(2<<k))
                    for (auto& a:tiers[k+1].finer) a.first=v.solid.v[a.node];
            }
            // At intermediate ticks the Gather CSR still contains the
            // preceding coarse corner forces in original element order.
            if (v.applied.count) cpu.template launch<Phase::LoadsSecond>(v.applied.count);
            for (int k=0;k<=highest && end%(1<<k)==0;++k) {
                auto& t=tiers[k];
                local.clock=&t.clock;
                each(cpu,t.nodes,[&](int i){local.assemble(i,false,false);});
                const bool reconcile=k<highest && end%(2<<k)==0;
                if (reconcile) correct(local,tiers[k+1],true);
                each(cpu,t.nodes,[&](int i){local.template run<Phase::KickSecond>(i);});
                if (reconcile) correct(local,tiers[k+1],false);
            }
            if (v.rigid.count) cpu.template launch<Phase::RigidSecond>(v.rigid.count);
        }
        cpu.minimum(v.es);
        if (v.clock->slot>=0)
            cpu.template launch<Phase::Record>(std::max(1,std::max(v.rigid.count,v.nplanes)));
    }

    void finish(SubcycleStats& stats) const {
        if (!stats.enabled) stats.diagnostic="no synchronized interval with a usable coarser tier";
        if (single_rate) stats.eval_savings_pct=100.*(1.-double(stats.evaluations)/double(single_rate));
    }
};

} // namespace structural_detail
} // namespace fhy
