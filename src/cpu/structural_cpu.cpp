#include "structural_cpu.hpp"
#include "common/structural_setup.hpp"

namespace fhy {
namespace structural_detail {

struct Host {
    template<class V> auto operator()(V& v) const { return v.empty() ? nullptr : v.data(); }
    template<class U> U* scalar(U& x) const { return &x; }
};

template<class T>
struct Cpu {
    const View<T>& v;

    template<Phase P>
    void launch(int count, bool reset=false) {
        for (int i=0; i<count; ++i) v.template run<P>(i,reset);
    }

    void minimum(int count) {
        const double dt = *std::min_element(v.stable,v.stable+count);
        if (!(dt>0)) throw std::runtime_error("Invalid structural element geometry or time step");
        if (dt<DBL_MAX) v.clock->step.stable_dt = dt;
    }
};

} // namespace structural_detail

template<class T>
StructuralResult<T> solve_structural_cpu(const StructuralModel<T>& m,
                                        const StructuralState<T>* initial) {
    using namespace structural_detail;
    Workspace<T> w(m,initial,1);
    Host host;
    const auto v = w.view(host);
    Cpu<T> cpu{v};
    if (initial) cpu.template launch<Phase::RestoreMass>(v.ns+v.nb);
    else cycle(cpu,v,true,false);
    while (!w.clock.step.finished(m.cfg)) {
        cycle(cpu,v,false,true);
        if (w.clock.failed) throw std::runtime_error("Structural time step cannot advance");
        if (w.clock.count) w.collect();
    }
    return w.finish();
}

template StructuralResult<float> solve_structural_cpu(const StructuralModel<float>&,
                                                      const StructuralState<float>*);
template StructuralResult<double> solve_structural_cpu(const StructuralModel<double>&,
                                                       const StructuralState<double>*);
} // namespace fhy
