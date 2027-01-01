#pragma once

namespace fhy::metal_detail {

// LoadWorkspace owns the incidence order, face owners and pulse coefficients.
// Only the time evaluation and current-configuration mechanics run per kick.
#define OE_METAL_LOAD_LAYOUT(...) __VA_ARGS__ inline constexpr char load_source[] = #__VA_ARGS__
OE_METAL_LOAD_LAYOUT(
struct MetalTime { float hi, low; };
struct MetalTimePoint { MetalTime time; float value; };
struct MetalSurface {
    int node[4], count, first, end;
    int begin, stop, pulse;
    MetalTime start;
    float scale, zp, zs;
};
struct MetalBlastPulse {
    MetalTime arrival, death;
    float duration, pr, ps, br, bs, cosine;
};
struct MetalLoadEntry {
    int face, axis, begin, end;
    float scale;
};
)
R"MSL(
inline float load_elapsed(MetalTime a,MetalTime b) {
    return (a.hi-b.hi)+(a.low-b.low);
}

inline MetalTime load_offset(MetalTime time,MetalTime start) {
    float h=time.hi-start.hi, z=h-time.hi;
    float l=((time.hi-(h-z))-(start.hi+z))+(time.low-start.low);
    float sum=h+l;
    return {sum,(h-sum)+l};
}

inline float load_curve(device const MetalTimePoint* points,int begin,int end,MetalTime t) {
    if (begin==end) return 0.f;
    int a=begin, b=end-1;
    if (load_elapsed(t,points[a].time)<=0) return points[a].value;
    if (load_elapsed(t,points[b].time)>=0) return points[b].value;
    while (a+1<b) {
        int k=a+(b-a)/2;
        if (load_elapsed(t,points[k].time)<0) b=k;
        else a=k;
    }
    float r=load_elapsed(t,points[a].time)/load_elapsed(points[b].time,points[a].time);
    return points[a].value+r*(points[b].value-points[a].value);
}

// make_blast_pulse in common/conwep_blast.hpp has already evaluated the
// Kingery-Bulmash tables / surface polynomials in FP64 on the reference face.
inline float blast_pressure(device const MetalBlastPulse& wave,MetalTime time) {
    float elapsed=load_elapsed(time,wave.arrival);
    if (elapsed<0 || elapsed>=wave.duration ||
        (wave.death.hi>0 && load_elapsed(time,wave.death)>0)) return 0.f;
    float tau=elapsed/wave.duration;
    float inc=wave.ps*(1.f-tau)*exp(-wave.bs*tau);
    if (wave.cosine<=0) return inc;
    float ref=wave.pr*(1.f-tau)*exp(-wave.br*tau);
    float c2=wave.cosine*wave.cosine;
    return ref*c2+inc*(1.f+wave.cosine-2.f*c2);
}

inline float3 surface_edge(device const Node* nodes,device const Triple* u,int a,int b) {
    return (load3(nodes[a].x)-load3(nodes[b].x))+(load3(u[a])-load3(u[b]));
}

kernel void applied_loads(constant Params& p [[buffer(0)]],
                          device const Node* nodes [[buffer(1)]],
                          device const Triple* u [[buffer(2)]],
                          device const Triple* v [[buffer(3)]],
                          device const Cell* cells [[buffer(9)]],
                          device const MetalSurface* faces [[buffer(25)]],
                          device const MetalBlastPulse* pulses [[buffer(26)]],
                          device const int* topology [[buffer(27)]],
                          device const MetalTimePoint* curves [[buffer(28)]],
                          device const MetalLoadEntry* entries [[buffer(29)]],
                          device Triple* applied_force [[buffer(30)]],
                          uint k [[thread_position_in_grid]]) {
    int i=topology[k];
    device const int* ptr=topology+p.applied;
    device const int* owners=ptr+p.nn+1;
    MetalTime t{p.load_hi,p.load_low};
    float3 force{};
    for (int j=ptr[i];j<ptr[i+1];++j) {
        device const MetalLoadEntry& entry=entries[j];
        if (entry.face<0) {
            force[entry.axis]+=entry.scale*load_curve(curves,entry.begin,entry.end,t);
            continue;
        }
        device const MetalSurface& f=faces[entry.face];
        bool live=f.first==f.end;
        for (int a=f.first;a<f.end && !live;++a) live=cells[owners[a]].live!=0;
        if (!live) continue;
        float3 area=mat_cross(surface_edge(nodes,u,f.node[2],f.node[0]),
                              surface_edge(nodes,u,f.node[3],f.node[1]))*.5f;
        if (f.zp!=0 || f.zs!=0) {
            float A=sqrt(mat_dot(area,area));
            if (!(A>0)) continue;
            float3 n=area*(1.f/A), vel=load3(v[i]);
            float3 normal=n*mat_dot(vel,n);
            force-=(normal*f.zp+(vel-normal)*f.zs)*(A/float(f.count));
        } else {
            float pressure=0;
            if (f.pulse>=0) pressure=blast_pressure(pulses[f.pulse],t);
            else if (load_elapsed(t,f.start)>=0)
                pressure=load_curve(curves,f.begin,f.stop,load_offset(t,f.start));
            force-=area*((f.scale*pressure)/float(f.count));
        }
    }
    applied_force[i]=store3(force);
}
)MSL";
#undef OE_METAL_LOAD_LAYOUT

static_assert(sizeof(MetalSurface)==60 && sizeof(MetalBlastPulse)==40 &&
              sizeof(MetalLoadEntry)==20 && sizeof(MetalTimePoint)==12);

} // namespace fhy::metal_detail
