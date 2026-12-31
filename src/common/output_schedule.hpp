#pragma once

#include "solver_config.hpp"
#include <cfloat>
#include <cstdint>

namespace fhy {

class RuntimeControl;

// One clock for both backends. Bits 0..7 select the split databases and
// bit 8 a plot frame. Absolute multiples keep separate output streams in
// phase across a checkpoint, without accumulating interval addition error.
struct OutputSchedule {
    static constexpr unsigned glstat=1, matsum=2, spcforc=4, rcforc=8,
                              rbdout=16, nodout=32, secforc=64, elout=128,
                              databases=255, plot=256, progress=512, sense=1024;
    // Progress adds a cycle trigger only. It never clips the physical step.
    int progress_every=0;
    unsigned enabled=0;
    int every[9]{};
    double interval[9]{};

    FHY_HD static double tick(double time, double dt) {
        const double n=time/dt;
        return floor(n+8*DBL_EPSILON*n);
    }

    FHY_HD static double next_time(double time, double dt) {
        return (tick(time,dt)+1)*dt;
    }

    // Shorten a time-controlled step at an output event. Preserve an
    // explicit cycle-count run's step grid, sampling the first crossing.
    FHY_HD void clip(double start, double& end, double& dt) const {
        if (!enabled) return;
        double target=DBL_MAX;
        for (int i=0; i<9; ++i) if (interval[i]>0)
            target=fmin(target,next_time(start,interval[i]));
        if (target<end && end-target>8*DBL_EPSILON*end) {
            dt=target-start;
            end=target;
        }
    }

    FHY_HD unsigned due(double start, const Step& s, bool final) const {
        if (!enabled || final) return enabled;
        unsigned mask=progress_every && int(s.step)%progress_every==0 ? progress : 0;
        for (int i=0; i<9; ++i) {
            // Use the same rounding as next_time at both ends. Comparing
            // in seconds here can skip a tick after a long CFL sequence.
            if ((every[i] && int(s.step)%every[i]==0) ||
                (interval[i]>0 && tick(s.time,interval[i])>tick(start,interval[i])))
                mask|=1u<<i;
        }
        return mask & enabled;
    }

    // Bound CUDA launch batches without polling the device after every
    // drift. The device clock still stops exactly on an earlier CFL event.
    int batch(const Step& s, double estimate, int count) const {
        if (!enabled) return count;
        if (progress_every) {
            const int left=progress_every-int(s.step)%progress_every;
            if (left<count) count=left;
        }
        for (int i=0; i<9; ++i) {
            if (every[i]) {
                const int left=every[i]-int(s.step)%every[i];
                if (left<count) count=left;
            }
            if (interval[i]>0 && estimate>0) {
                const double left=ceil((next_time(s.time,interval[i])-s.time)/estimate);
                if (left<count) count=left>1 ? int(left) : 1;
            }
        }
        return count;
    }
};

} // namespace fhy
