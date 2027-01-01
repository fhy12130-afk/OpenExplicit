#pragma once

#include "metal_kernels.hpp"
#include "common/structural_setup.hpp"
#include "io/runtime_control.hpp"
#include <chrono>

namespace fhy::metal_detail {

using Clock=std::chrono::steady_clock;
inline double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

template<class T>
inline Triple triple(Vec<T> a) { return {float(a.x),float(a.y),float(a.z)}; }
inline Vec<float> vec(Triple a) { return {a.x,a.y,a.z}; }
inline Vec<double> wide(Triple a) { return {a.x,a.y,a.z}; }

inline Modes pack_modes(const State<float>& s) {
    Modes h{{},float(s.hg),float(s.hg-double(float(s.hg)))};
    for (int k=0;k<4;++k) h.q[k]=triple(s.Q[k]);
    return h;
}
inline void unpack_modes(const Modes& h,State<float>& s) {
    s.hg=double(h.hg)+h.low;
    for (int k=0;k<4;++k) s.Q[k]=vec(h.q[k]);
}

inline bool uses_cscm(const SolverConfig& cfg,const std::vector<SolverConfig>& table) {
    auto cap=[](const auto& law) { return law.material==MaterialModel::CSCM; };
    return table.empty() ? cap(cfg) : std::any_of(table.begin(),table.end(),cap);
}

inline float load_scalar(double value) {
    if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<float>::max() ||
        (value!=0 && float(value)==0))
        throw std::invalid_argument("Metal load parameter outside FP32 range");
    return float(value);
}

inline MetalTime split_time(double time) {
    const float hi=load_scalar(time);
    return {hi,float(time-double(hi))};
}

// Commands on one serial compute encoder share the same field bindings.
// No host access to evolving data between dispatches. The driver also runs
// against the test-only host compiler for device-less macOS CI.
template<class Backend>
struct Fields {
    const bool has_cscm;
    Backend gpu;
    Params p{};
    int nn;
    Node* nodes;
    Triple *u,*v,*force,*corner;
    Cell* cells;
    MetalPoint* points;
    MetalCSCMState* cap=nullptr;
    Triple* applied_force=nullptr;
    int ntet=0, ndof=0;
    Modes* modes;
    Motion* motions;
    Diagnostic* db;
    int batch_size=64;

    template<class T>
    T* buffer(int slot,std::size_t count) {
        return static_cast<T*>(gpu.allocate(slot,sizeof(T)*std::max<std::size_t>(1,count)));
    }
    template<class T>
    void upload(int slot,const std::vector<T>& values) {
        auto* dst=buffer<T>(slot,values.size());
        if (!values.empty()) std::copy(values.begin(),values.end(),dst);
    }

    Fields(const Mesh<float>& mesh,const SolverConfig& cfg,bool corners,bool database,
           const std::vector<SolverConfig>& table={},std::size_t extra=0,std::size_t active=0)
        :has_cscm(uses_cscm(cfg,table)),
         gpu(has_cscm,std::any_of(mesh.forms.begin(),mesh.forms.end(),
                                  [](SolidForm form){ return solid_corners(form)!=8; })),
         nn(mesh.node_count()) {
        p.nn=nn;
        p.ne=mesh.element_count();
        p.scatter=cfg.assembly==AssemblyMode::Atomic;
        p.corners=corners;
        p.database=database;
        if (extra>std::size_t(INT_MAX-p.ne)) throw std::length_error("Metal integration point limit");
        nodes=buffer<Node>(1,nn);
        u=buffer<Triple>(2,nn);
        v=buffer<Triple>(3,nn);
        force=buffer<Triple>(4,nn);
        corner=buffer<Triple>(5,corners ? mesh.nodes.size() : 0);
        upload(6,mesh.nodes);
        upload(7,mesh.node_corner_ptr);
        upload(8,mesh.node_corner_idx);
        cells=buffer<Cell>(9,p.ne);
        points=buffer<MetalPoint>(10,p.ne+extra);
        modes=buffer<Modes>(11,p.ne);
        std::vector<std::array<float,2>> curves;
        std::vector<MetalMat> materials;
        if (table.empty()) materials.push_back(pack_material(cfg,curves));
        else for (const auto& c:table) materials.push_back(pack_material(c,curves));
        upload(12,materials);
        upload(13,curves);
        if (has_cscm) {
            cap=buffer<MetalCSCMState>(16,p.ne+extra);
            auto* laws=buffer<MetalCSCM>(17,materials.size());
            for (std::size_t i=0;i<materials.size();++i) {
                const auto& law=table.empty() ? cfg : table[i];
                if (law.material==MaterialModel::CSCM) laws[i]=pack_cscm_material(law);
            }
        } else gpu.allocate(16,16);
        // Bound scratch for densely prescribed models independently of mesh size.
        if (active) batch_size=std::min(batch_size,std::max(1,int((64u<<20)/(active*sizeof(Motion)))));
        motions=buffer<Motion>(14,active*batch_size);
        db=buffer<Diagnostic>(15,database ? nn : 0);
        if (database) std::fill_n(db,nn,Diagnostic{});
        for (int i=0;i<nn;++i) {
            nodes[i]={{mesh.X0[i],mesh.Y0[i],mesh.Z0[i]},
                      {mesh.load_x.empty()?0.f:mesh.load_x[i],mesh.load_y.empty()?0.f:mesh.load_y[i],
                       mesh.load_z.empty()?0.f:mesh.load_z[i]},0,0,mesh.bc[i],-1};
        }
    }

    void import_point(std::size_t i,const State<float>& h) {
        points[i]=pack_point(h);
        if (cap) cap[i]=pack_cscm(h);
    }
    void export_point(std::size_t i,State<float>& h) const {
        unpack_point(points[i],h);
        if (cap) unpack_cscm(cap[i],h);
    }

    void setup_pressure(const structural_detail::PressureWorkspace& w) {
        if (w.tet.empty()) return;
        ntet=int(w.tet.size());
        ndof=int(w.nodal.size());
        upload(18,w.tet);
        upload(19,w.dof);
        upload(20,w.ptr);
        upload(21,w.idx);
        std::copy(w.reference.begin(),w.reference.end(),buffer<float>(22,ntet));
        auto* scratch=buffer<Triple>(23,p.scatter ? ndof : ntet);
        if (p.scatter) std::fill_n(scratch,ndof,Triple{});
        buffer<Triple>(24,ndof);
    }

    void setup_loads(const structural_detail::LoadWorkspace& w,const std::vector<BlastPulse>& pulses,
                     const std::vector<TimePoint>& curves) {
        if (w.active.empty()) return;
        p.applied=int(w.active.size());
        // Workspace::curves also contains prescribed motions and material
        // tables. Send just the interval referenced by the applied loads.
        int first=int(curves.size()),end=0;
        auto include=[&](structural_detail::Curve c) {
            if (c.begin==c.end) return;
            first=std::min(first,c.begin);
            end=std::max(end,c.end);
        };
        for (const auto& f:w.faces) include(f.pressure.curve);
        for (const auto& e:w.entries) include(e.curve);
        if (!end) first=0;
        auto* faces=buffer<MetalSurface>(25,w.faces.size());
        for (const auto& f:w.faces) {
            const auto& law=f.pressure;
            *faces++={{f.node[0],f.node[1],f.node[2],f.node[3]},f.count,f.first,f.end,
                      law.curve.begin-first,law.curve.end-first,law.pulse,split_time(law.start),
                      load_scalar(law.scale),load_scalar(f.zp),load_scalar(f.zs)};
        }
        auto* waves=buffer<MetalBlastPulse>(26,pulses.size());
        for (const auto& b:pulses)
            *waves++={split_time(b.arrival),split_time(b.death),load_scalar(b.duration),
                      load_scalar(b.pr),load_scalar(b.ps),load_scalar(b.br),load_scalar(b.bs),load_scalar(b.cosine)};
        // One CSR binding holds active nodes, nn+1 offsets and owner indices.
        auto* next=buffer<int>(27,w.active.size()+w.ptr.size()+w.owners.size());
        for (const auto* list:{&w.active,&w.ptr,&w.owners})
            next=std::copy(list->begin(),list->end(),next);
        auto* data=buffer<MetalTimePoint>(28,end-first);
        for (int i=first;i<end;++i)
            *data++={split_time(curves[i].time),load_scalar(curves[i].value)};
        auto* entries=buffer<MetalLoadEntry>(29,w.entries.size());
        for (const auto& e:w.entries)
            *entries++={e.face,e.axis,e.curve.begin-first,e.curve.end-first,load_scalar(e.scale)};
        applied_force=buffer<Triple>(30,nn);
        std::fill_n(applied_force,nn,Triple{});
    }

    // Read only cell lengths and wave speeds on CFL boundaries. Preserve
    // the CPU double division and minimum, including the all-eroded rule.
    void complete(Step& step,bool refresh) {
        gpu.finish();
        double shortest=DBL_MAX;
        for (int e=0;e<p.ne;++e) {
            const auto& c=cells[e];
            if (c.invalid || !std::isfinite(c.scale))
                throw std::runtime_error("Invalid Metal element geometry or state at element "+std::to_string(e));
            if (refresh && c.live) {
                const double dt=double(c.length)/c.speed*std::sqrt(double(c.scale));
                if (!(dt>0 && std::isfinite(dt))) throw std::runtime_error("Invalid Metal CFL time step");
                shortest=std::min(shortest,std::max(dt,double(p.floor_dt)));
            }
        }
        if (shortest<DBL_MAX) step.stable_dt=shortest;
    }

    void set_step(const Step& step) {
        p.dt=float(step.dt);
        p.dt_low=float(step.dt-double(p.dt));
        p.time_hi=float(step.time);
        p.time_low=float(step.time-double(p.time_hi));
        if (!(p.dt>0 && std::isfinite(p.dt)))
            throw std::runtime_error("Metal time increment outside FP32 range");
    }
    void elements() {
        if (ntet) {
            gpu.dispatch(Kernel::Project,p,ntet);
            gpu.dispatch(Kernel::Finish,p,ndof);
        }
        gpu.dispatch(Kernel::Solid,p,p.ne);
    }
    void loads(double time) {
        if (!p.applied) return;
        const auto t=split_time(time);
        p.load_hi=t.hi;
        p.load_low=t.low;
        gpu.dispatch(Kernel::Loads,p,p.applied);
    }
    void advance(int second) {
        p.second=second;
        gpu.dispatch(Kernel::Nodes,p,nn);
    }
};

// Map the public, planar checkpoint into the same cell records used for
// structural solves. No changes to checkpoint version, payload or hashes.
template<bool Import,class Backend>
void transfer_bar(Fields<Backend>& a,Checkpoint<float>& s,const fhy::Fields<float>& host) {
    const int ne=a.p.ne;
    auto axes=[](Axes<float> field,Triple* device,int count) {
        for (int i=0;i<count;++i) {
            if constexpr (Import) device[i]=triple(field.get(i));
            else field.set(i,vec(device[i]));
        }
    };
    axes(host.u,a.u,a.nn);
    axes(host.v,a.v,a.nn);
    if (a.p.scatter) axes(host.f,a.force,a.nn);
    else axes(host.corner,a.corner,8*ne);
    for (int e=0;e<ne;++e) {
        State<float> h{};
        if constexpr (!Import) {
            a.export_point(e,h);
            unpack_modes(a.modes[e],h);
        }
        auto value=[](auto& field,auto& local) {
            if constexpr (Import) local=field;
            else field=local;
        };
        for (int j=0;j<6;++j) {
            value(s.stress[j*ne+e],h.stress[j]);
            if (!s.back.empty()) value(s.back[j*ne+e],h.back[j]);
        }
        for (int j=0;j<4;++j) {
            const std::size_t i=3ULL*j*ne+e;
            value(s.Q[i],h.Q[j].x);
            value(s.Q[i+ne],h.Q[j].y);
            value(s.Q[i+2*ne],h.Q[j].z);
        }
        value(s.ie[e],h.ie);
        value(s.hg[e],h.hg);
        if (!s.epsp.empty()) value(s.epsp[e],h.epsp);
        if (!s.cscm.empty()) value(s.cscm[e],h.cscm);
        if (!s.kc_V0.empty()) {
            value(s.kc_lam[e],h.kc.lam);
            value(s.kc_ev_min[e],h.kc.ev_min);
            value(s.kc_ev_p[e],h.kc.ev_p);
            value(s.kc_V0[e],h.kc.V0);
            value(s.kc_visc_p[e],h.kc.visc_p);
            value(s.kc_V_prev[e],h.kc.V_prev);
            value(s.kc_eta_slope[e],h.kc.eta_slope);
        }
        if constexpr (Import) {
            a.cells[e]={0,-1,s.alive.empty() || s.alive[e],0,1,0,0,0,1};
            a.import_point(e,h);
            a.modes[e]=pack_modes(h);
        } else if (!s.alive.empty()) s.alive[e]=static_cast<unsigned char>(a.cells[e].live);
    }
}

template<class Backend>
Result bar(const Mesh<float>& m,const SolverConfig& cfg,const Checkpoint<float>* initial,
           Checkpoint<float>* final_state,BarOutput<float>* output) {
    const auto start=Clock::now();
    cfg.validate();
    m.require_one_point_hex();
    m.validate();
    if (m.nodes.size()>INT_MAX || m.X0.size()>=INT_MAX)
        throw std::length_error("Metal bar exceeds 32-bit CSR capacity");
    const int nn=m.node_count(),ne=m.element_count();
    for (int i:{m.probes.top,m.probes.middle,m.probes.bottom,m.probes.left,m.probes.right})
        if (i<0 || i>=nn) throw std::invalid_argument("Invalid Metal bar probe");
    if (m.node_corner_ptr.front()!=0 || m.node_corner_ptr.back()!=8*ne)
        throw std::invalid_argument("Invalid Metal bar adjacency");
    for (int n=0;n<nn;++n) {
        const int end=m.node_corner_ptr[n+1];
        if (end<=m.node_corner_ptr[n] || end>8*ne)
            throw std::invalid_argument("Invalid Metal bar node degree");
        for (int j=m.node_corner_ptr[n];j<end;++j) {
            const int slot=m.node_corner_idx[j];
            if (slot<0 || slot>=8*ne || m.nodes[slot]!=n)
                throw std::invalid_argument("Invalid Metal bar connectivity");
        }
    }
    for (int n:m.nodes) if (n<0 || n>=nn) throw std::invalid_argument("Invalid Metal bar corner");
    const bool gather=cfg.assembly==AssemblyMode::Gather;
    Checkpoint<float> state;
    Step& step=state.step;
    if (initial) {
        initial->check_inputs(m,cfg);
        if (initial->step.finished(cfg)) throw std::invalid_argument("Restart target already reached");
        state=*initial;
        if (state.assembly!=cfg.assembly) {
            (gather ? state.corner : state.f)=state.convert_resistance(m);
            (gather ? state.f : state.corner).clear();
            state.assembly=cfg.assembly;
        }
    } else {
        state.material=cfg.material;
        state.assembly=cfg.assembly;
        state.until_cfl=cfg.cfl_every;
        state.resize(nn,ne,cfg.deletable());
    }
    double stable;
    std::vector<float> reference(initial ? 0 : state.cscm.size());
    auto* volumes=!reference.empty() ? reference.data() : state.kc_V0.empty() ? nullptr : state.kc_V0.data();
    const auto mass=lump_mass(m,Material<float>(cfg),stable,initial ? nullptr : volumes);
    if (!initial) step.stable_dt=stable;
    const double start_step=step.step;
    const auto schedule=output ? output->schedule : OutputSchedule{};
    const auto top=checkpoint_detail::actuator_nodes(m,schedule);
    auto* control=output ? output->control : nullptr;
    const bool free_work=checkpoint_detail::free_work_needed(m,cfg,schedule);
    Fields<Backend> a(m,cfg,gather,free_work);
    for (int n=0;n<nn;++n) a.nodes[n].mass=mass[n];
    const auto host=state.host_fields(m,mass.data());
    if (!reference.empty())
        for (int e=0;e<ne;++e) host.initialize_cap(e,cfg.cscm,reference[e]);
    transfer_bar<true>(a,state,host);
    if (final_state || output) state.stamp(m,cfg);
    Result result;
    result.device_bytes=a.gpu.bytes;
    checkpoint_detail::BarWork work;
    double actuator=0;
    auto record=[&](bool first) {
        double sum=0,ke=0;
        for (int n:top) {
            if (gather) {
                float f=0;
                for (int j=m.node_corner_ptr[n];j<m.node_corner_ptr[n+1];++j)
                    f+=a.corner[m.node_corner_idx[j]].y;
                sum+=f;
            } else sum+=a.force[n].y;
            const double vy=a.v[n].y;
            ke+=.5*mass[n]*vy*vy;
        }
        work.record(sum,a.u[top.front()].y,ke,first);
        actuator=work.total(ke);
    };
    if (!top.empty()) record(true);
    bool dirty=false;
    auto sync=[&] {
        if (dirty) transfer_bar<false>(a,state,host);
        dirty=false;
    };
    auto emit=[&](unsigned mask) {
        sync();
        double total=actuator;
        if (free_work) for (int n=0;n<nn;++n) total+=double(a.db[n].work)+a.db[n].low;
        output->append(state,mask,total);
    };
    auto sample=[&] {
        sync();
        PlasticTotals sum{};
        for (int n=0;n<nn;++n) sum.node(host,n,gather);
        if (cfg.material==MaterialModel::J2Plastic) {
            for (int e=0;e<ne;++e) sum.element(host,e);
        } else {
            for (int e=0;e<ne;++e) sum.Totals::element(host,e);
        }
        result.samples.push_back(sum.sample(step,host,m.probes));
    };
    unsigned written=schedule.enabled & (initial ? OutputSchedule::plot|OutputSchedule::progress : ~0u);
    if (written) emit(written);
    int until_sample=cfg.sample_every;
    while (!step.finished(cfg)) {
        if (control && control->poll([&](bool stop) {
            emit(OutputSchedule::sense|(stop ? schedule.enabled&~written : 0u));
        })) {
            if (result.samples.empty() || result.samples.back().step!=step.step) sample();
            break;
        }
        const auto interval=Clock::now();
        a.gpu.begin();
        bool refresh=false, due=false;
        for (int j=0;j<a.batch_size;++j) {
            const double previous=step.time;
            if (!checkpoint_detail::advance_bar(step,cfg,schedule))
                throw std::runtime_error("Time step cannot advance");
            a.set_step(step);
            a.p.impulse=float(step.kick);
            a.p.damping=float(cfg.damping);
            a.p.prescribed_u=float(step.prescribed_u);
            a.p.prescribed_v=float(step.prescribed_v);
            a.advance(0);
            a.elements();
            refresh=!cfg.dt && --state.until_cfl==0;
            written=schedule.due(previous,step,step.finished(cfg));
            due=(cfg.sample_every && --until_sample==0) || step.finished(cfg);
            if (refresh || written || due || !top.empty()) break;
        }
        a.complete(step,refresh);
        if (refresh) state.until_cfl=cfg.cfl_every;
        dirty=true;
        if (!top.empty()) record(false);
        result.loop_seconds+=elapsed(interval);
        if (written) emit(written);
        if (due) { sample(); until_sample=cfg.sample_every; }
    }
    result.executed_steps=step.step-start_step;
    if (final_state) { sync(); *final_state=std::move(state); }
    result.wall_seconds=elapsed(start);
    return result;
}

struct HostMap {
    template<class T> auto operator()(T& field) const { return field.empty() ? nullptr : field.data(); }
    template<class T> T* scalar(T& value) const { return &value; }
};

// Only time-dependent node histories need a slot. Evaluating the same
// FP64 curves as CPU before encoding avoids differencing rounded FP32
// displacements for a prescribed velocity at large absolute times.
inline void prepare_motion(const structural_detail::View<float>& view,
                           const std::vector<int>& active,Motion* out) {
    const auto& c=*view.clock;
    for (std::size_t k=0;k<active.size();++k) {
        const int n=active[k];
        auto& m=out[k];
        Vec<float> vel{};
        view.solid.constrain(n,vel,0,view.curves,c);
        m.v=triple(vel);
        const auto& bc=view.solid.bc[n];
        float pos[3]{};
        for (int axis=0;axis<3;++axis) {
            const auto f=bc.curve[axis];
            pos[axis]=float((bc.velocity&(1<<axis)) ? f.integral(view.curves,0,c.step.time)
                                                    : f.value(view.curves,c.step.time));
        }
        m.u={pos[0],pos[1],pos[2]};
    }
}

template<class Backend>
StructuralResult<float> structural(const StructuralModel<float>& m,
                                   const StructuralState<float>* initial,StructuralOutput<float>* output) {
    using namespace structural_detail;
    if (initial && initial->unified.phase!=UnifiedState::Phase::Explicit)
        throw std::invalid_argument("Metal v2 requires an explicit structural checkpoint");
    Workspace<float> w(m,initial,1);
    HostMap map;
    const auto view=w.view(map);
    auto& s=w.result.state;
    auto& c=w.clock;
    auto& step=c.step;
    if (output) c.schedule=output->schedule;
    const auto first=c.schedule.enabled & (initial ? OutputSchedule::plot|OutputSchedule::progress : ~0u);
    if (first&OutputSchedule::databases) c.slot=0;
    std::vector<int> active;
    for (int n=0;n<view.ns;++n) {
        const auto& bc=w.sbc[n];
        bool use=false;
        for (int j=0;j<3;++j) use|=bc.curve[j].begin!=bc.curve[j].end;
        if (use) active.push_back(n);
    }
    Fields<Backend> a(m.solid,m.cfg,!w.corner_force.empty(),m.database.enabled,
                      m.solid_materials,s.solid_ip_state.size(),active.size());
    auto& p=a.p;
    p.structural=1;
    p.floor_dt=float(view.floor_dt);
    a.setup_pressure(w.pressure);
    a.setup_loads(w.applied,s.blast_pulses,w.curves);
    w.result.device_bytes=a.gpu.bytes;
    for (int n=0;n<view.ns;++n) {
        view.assemble(n,false,true);
        a.nodes[n].mass=w.result.solid_mass[n];
        a.nodes[n].physical=view.solid.physical[n];
        a.nodes[n].mask=w.sbc[n].mask;
        a.u[n]=triple(s.solid_u[n]);
        a.v[n]=triple(s.solid_v[n]);
        a.force[n]=triple(s.solid_force[n]);
    }
    for (std::size_t j=0;j<active.size();++j) a.nodes[active[j]].motion=int(j);
    for (int e=0;e<view.es;++e) {
        const int ip=solid_extra_ips(view.form(e)) ? view.es+view.ip_offset[e] : -1;
        a.cells[e]={view.material_id ? view.material_id[e] : 0,ip,s.solid_alive[e],0,
                    static_cast<unsigned char>(view.form(e)),0,0,w.solid_part[e],float(s.solid_scale[e])};
        a.import_point(e,s.solid_state[e]);
        a.modes[e]=pack_modes(s.solid_state[e]);
    }
    for (std::size_t i=0;i<s.solid_ip_state.size();++i)
        a.import_point(view.es+i,s.solid_ip_state[i]);

    bool dirty=false;
    auto sync=[&] {
        if (!dirty) return;
        for (int n=0;n<view.ns;++n) {
            s.solid_u[n]=vec(a.u[n]);
            s.solid_v[n]=vec(a.v[n]);
            s.solid_force[n]=vec(a.force[n]);
            w.result.solid_mass[n]=a.nodes[n].mass;
            if (p.database && step.step) {
                const auto& d=a.db[n];
                auto& dest=s.dynamics.nodes[n];
                dest.work=double(d.work)+d.low;
                dest.acceleration=wide(d.acceleration);
                dest.reaction=wide(d.reaction);
            }
        }
        for (int e=0;e<view.es;++e) {
            a.export_point(e,s.solid_state[e]);
            unpack_modes(a.modes[e],s.solid_state[e]);
            s.solid_alive[e]=static_cast<unsigned char>(a.cells[e].live);
            if (p.floor_dt>0) s.solid_scale[e]=a.cells[e].scale;
        }
        for (std::size_t i=0;i<s.solid_ip_state.size();++i)
            a.export_point(view.es+i,s.solid_ip_state[i]);
        if (view.nplanes) for (std::size_t j=0;j<w.corner_force.size();++j)
            w.corner_force[j]=vec(a.corner[j]);
        dirty=false;
    };
    auto record=[&] {
        for (int n:w.applied.active) w.applied.loads[n].force=wide(a.applied_force[n]);
        for (int i=0;i<std::max(1,view.nplanes);++i) view.record(i);
    };
    const bool diagnostics=(first&OutputSchedule::databases) || (!initial && output && output->plot_energy);
    if (!initial) {
        // Zero-duration force reconstruction also establishes the first
        // wave speed, lumped mass scaling and admissible viscous stresses.
        a.gpu.begin();
        a.elements();
        a.advance(2);
        if (diagnostics) a.loads(step.time);
        a.complete(step,true);
        dirty=true;
    }
    if (diagnostics) {
        sync();
        record();
        for (int n=0;n<view.ns;++n) view.run<Phase::Reactions>(n);
    }
    if (first) { sync(); w.output(*output,first); }
    const auto start=Clock::now();
    auto* control=output ? output->control : nullptr;
    unsigned written=first;
    while (!step.finished(m.cfg)) {
        if (control && control->poll([&](bool stop) {
            sync();
            if (stop) {
                c.slot=0;
                record();
                w.stopped_sample();
            }
            w.output(*output,OutputSchedule::sense|(stop ? c.schedule.enabled&~written : 0u));
        })) break;

        a.gpu.begin();
        auto kick=[&](const Kick& k,int second) {
            p.impulse=float(k.impulse);
            p.decay=float(k.decay);
            p.decay_change=float(k.decay-1.);
            p.impulse_change=float(.5*step.dt-k.impulse);
            p.gravity=triple(k.gravity);
            a.loads(second ? step.time : c.start);
            a.advance(second);
        };
        for (int j=0;j<a.batch_size;++j) {
            view.plan(true);
            if (c.failed || !c.active) throw std::runtime_error("Structural time step cannot advance");
            p.motion_base=j*int(active.size());
            if (!active.empty()) prepare_motion(view,active,a.motions+p.motion_base);
            a.set_step(step);
            kick(c.first,0);
            a.elements();
            kick(c.second,1);
            if (!m.cfg.dt || c.pending || c.count || step.finished(m.cfg)) break;
        }
        a.complete(step,true);
        dirty=true;
        if (c.count || c.pending) sync();
        if (c.count) { record(); w.collect(); }
        written=c.pending;
        if (written) w.output(*output,written);
    }
    sync();
    w.result.loop_seconds=elapsed(start);
    return w.finish();
}

} // namespace fhy::metal_detail
