#pragma once

#include "structural_model.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string_view>
#include <vector>

namespace fhy {

struct ElementQuality {
    int eid, part_id;
    std::string_view kind;
    Vec<double> centroid{};
    double min_jacobian=1, aspect_ratio=1, char_length_m=0, wave_speed_m_s=0, dt_cfl_s=0;
    double mass_kg=0;
};

struct MassScalingRecommendation {
    double mass_budget_pct, recommended_dt2ms_s, dt_target_s, predicted_speedup;
    std::size_t scaled_element_count;
    double actual_added_mass_pct;
};

struct MeshQuality {
    // Storage order matches structural VTU output, skipping non-wave cells.
    std::vector<ElementQuality> elements;
    std::vector<ElementQuality> top_cfl_bottlenecks, inverted_elements;
    std::vector<MassScalingRecommendation> dt2ms_recommendations;
    std::size_t total_elements=0, inverted_count=0, poor_jacobian_count=0, high_aspect_count=0;
    std::string_view wave_speed_source="deck_materials";
    double min_dt_s=0, p05_dt_s=0, median_dt_s=0, p95_dt_s=0, max_dt_s=0, cfl_ratio_median_to_min=0;
};

namespace quality_detail {
using V=Vec<double>;
inline double norm(V a) { return std::sqrt(dot(a,a)); }

struct Edges {
    double shortest=std::numeric_limits<double>::max(), longest=0;
    void add(V a) {
        const double l=norm(a);
        shortest=std::min(shortest,l);
        longest=std::max(longest,l);
    }
    double aspect() const { return shortest>0 ? std::min(1.e30,longest/shortest) : 1.e30; }
};

inline ElementQuality element(const std::vector<int>& ids,const std::vector<int>& parts,
                              std::size_t i,int fallback,std::string_view kind) {
    return {ids.empty() ? int(i+1) : ids.at(i),parts.empty() ? fallback : parts.at(i),kind};
}

// Use a local origin even with double precision. The solid kernel integrates
// the volume from oriented face moments, which otherwise suffer cancellation.
inline void localize(ElementQuality& e,V* x,int n,double origin_y) {
    const V origin=x[0];
    V center{};
    for (int i=0;i<n;++i) {
        x[i]=x[i]-origin;
        center=center+x[i];
    }
    e.centroid=origin+center*(1./n);
    e.centroid.y+=origin_y;
}

inline double solid(ElementQuality& e,const V* x,SolidForm form) {
    const auto g=solid_geometry(form,x);
    e.char_length_m=g.length;
    const int n=solid_corners(form);
    Edges edges;
    if (n==4) {
        // det is invariant under the four positive corner permutations.
        double largest=0;
        for (int i=0;i<4;++i) {
            double product=1;
            for (int j=0;j<4;++j) if (j!=i) {
                const V a=x[j]-x[i];
                product*=norm(a);
                if (j>i) edges.add(a);
            }
            largest=std::max(largest,product);
        }
        e.min_jacobian=largest>0 ? std::sqrt(2.)*6*g.volume/largest : 0;
    } else {
        const int ring=n/2;
        for (int i=0;i<n;++i) {
            const int base=i<ring ? 0 : ring;
            const V a=x[base+(i+1)%ring]-x[i], b=x[base+(i+ring-1)%ring]-x[i];
            // Always orient the transverse edge from the lower to upper ring.
            const V c=x[ring+i%ring]-x[i%ring];
            edges.add(a);
            if (!base) edges.add(c);
            const double scale=norm(a)*norm(b)*norm(c);
            e.min_jacobian=std::min(e.min_jacobian,scale>0 ? dot(cross(a,b),c)/scale : 0.);
        }
        if (n==6 && g.volume>0) {
            // Wedge diagnostic uses 3V / total surface area. Side face
            // areas are projected bilinear areas, as for the Hex8 faces.
            double area=0;
            for (int i : {0,3}) area+=.5*norm(cross(x[i+1]-x[i],x[i+2]-x[i]));
            for (int i=0;i<3;++i) {
                const int j=(i+1)%3;
                area+=.5*norm(cross(x[j+3]-x[i],x[i+3]-x[j]));
            }
            e.char_length_m=area>0 ? 3*g.volume/area : 0;
        }
    }
    e.aspect_ratio=edges.aspect();
    return std::max(0.,g.volume);
}

// A standalone shell has no global positive side. Project corner areas
// onto its own oriented mid-surface normal so a reversed winding is valid.
inline double shell(ElementQuality& e,const V* x,int n) {
    const V normal=n==3 ? cross(x[1],x[2]) : cross(x[2],x[3]-x[1]);
    const double twice_area=norm(normal);
    const V unit=twice_area>0 ? normal*(1/twice_area) : V{};
    Edges edges;
    double sum=0;
    for (int i=0;i<n;++i) {
        const V a=x[(i+1)%n]-x[i], b=x[(i+n-1)%n]-x[i];
        edges.add(a);
        sum+=dot(a,a);
        if (n==4) {
            const double scale=norm(a)*norm(b);
            e.min_jacobian=std::min(e.min_jacobian,scale>0 ? dot(cross(a,b),unit)/scale : 0.);
        }
    }
    if (n==3) e.min_jacobian=sum>0 ? 2*std::sqrt(3.)*dot(normal,unit)/sum : 0;
    e.aspect_ratio=edges.aspect();
    e.char_length_m=edges.longest>0 ? .5*twice_area/edges.longest : 0;
    return .5*twice_area;
}

inline void summarize(MeshQuality& q) {
    q.total_elements=q.elements.size();
    std::vector<const ElementQuality*> ranked;
    ranked.reserve(q.total_elements);
    double mass=0;
    for (auto& e:q.elements) {
        if (!(e.char_length_m>0)) e.min_jacobian=std::min(0.,e.min_jacobian);
        e.min_jacobian=std::clamp(e.min_jacobian,-1.,1.);
        if (e.min_jacobian<.2) ++q.poor_jacobian_count;
        if (e.aspect_ratio>10.) ++q.high_aspect_count;
        if (e.wave_speed_m_s>0) e.dt_cfl_s=e.char_length_m/e.wave_speed_m_s;
        if (!std::isfinite(e.dt_cfl_s) || !std::isfinite(e.mass_kg) ||
            !std::isfinite(e.wave_speed_m_s) || !std::isfinite(e.min_jacobian) ||
            !std::isfinite(e.centroid.x) || !std::isfinite(e.centroid.y) || !std::isfinite(e.centroid.z))
            throw std::invalid_argument("Non-finite mesh metric for EID "+std::to_string(e.eid));
        if (e.min_jacobian<=0) {
            ++q.inverted_count;
            if (q.inverted_elements.size()<20) q.inverted_elements.push_back(e);
        }
        if (e.dt_cfl_s>0) {
            ranked.push_back(&e);
            mass+=e.mass_kg;
        }
    }
    if (ranked.empty()) return;
    std::stable_sort(ranked.begin(),ranked.end(),[](const auto* a,const auto* b) {
        if (a->dt_cfl_s!=b->dt_cfl_s) return a->dt_cfl_s<b->dt_cfl_s;
        return a->eid<b->eid;
    });
    for (std::size_t i=0;i<ranked.size() && i<10;++i) q.top_cfl_bottlenecks.push_back(*ranked[i]);
    const auto quantile=[&](double p) {
        const double index=p*double(ranked.size()-1);
        const auto lo=std::size_t(index);
        const double a=ranked[lo]->dt_cfl_s, b=ranked[std::size_t(std::ceil(index))]->dt_cfl_s;
        return a+(b-a)*(index-double(lo));
    };
    q.min_dt_s=ranked.front()->dt_cfl_s;
    q.max_dt_s=ranked.back()->dt_cfl_s;
    q.p05_dt_s=quantile(.05);
    q.median_dt_s=quantile(.5);
    q.p95_dt_s=quantile(.95);
    q.cfl_ratio_median_to_min=q.median_dt_s/q.min_dt_s;
    if (!(mass>0)) return;
    // Only the sorted prefix below the target changes mass. Stop on the
    // first budget violation, then evaluate the feasible endpoint exactly.
    for (const double budget : {1.,5.}) {
        double lo=q.min_dt_s, hi=q.median_dt_s;
        // Roundoff from translated coordinates on a uniform mesh should
        // not be reported as dozens of cells needing mass scaling.
        if (hi-lo<=8*std::numeric_limits<double>::epsilon()*lo) hi=lo;
        std::size_t count=0;
        const auto added=[&](double target) {
            double extra=0;
            count=0;
            for (const auto* e:ranked) {
                if (e->dt_cfl_s>=target) break;
                const double ratio=target/e->dt_cfl_s;
                extra+=e->mass_kg*(ratio*ratio-1);
                ++count;
                if (extra>budget*.01*mass) return std::numeric_limits<double>::infinity();
            }
            return 100*(extra/mass);
        };
        if (added(hi)<=budget) lo=hi;
        for (int i=0;i<80 && lo<hi;++i) {
            const double mid=lo+(hi-lo)*.5;
            if (mid==lo || mid==hi) break;
            if (added(mid)<=budget) lo=mid;
            else hi=mid;
        }
        const double pct=added(lo);
        q.dt2ms_recommendations.push_back({budget,-lo,lo,lo/q.min_dt_s,count,pct});
    }
}
} // namespace quality_detail

inline MeshQuality inspect_mesh_quality(const StructuralModel<double>& m) {
    using namespace quality_detail;
    MeshQuality q;
    if (m.reference_steel) q.wave_speed_source="reference_steel";
    const auto& mesh=m.solid;
    const int ne=mesh.element_count();
    q.elements.reserve(ne+m.beams.size()+m.shells.size());
    for (int i=0;i<ne;++i) {
        const int n=mesh.corners(i);
        auto e=element(m.solid_ids,m.solid_part_id,i,1,n==8 ? "hex8" : n==6 ? "wedge6" : "tet4");
        V x[8]{};
        for (int j=0;j<n;++j) {
            const int k=mesh.nodes.at(j*ne+i);
            x[j]={mesh.X0.at(k),mesh.Y0.at(k),mesh.Z0.at(k)};
        }
        localize(e,x,n,mesh.origin_y);
        const double volume=solid(e,x,mesh.form(i));
        const Material<double> mat(m.material(i));
        e.wave_speed_m_s=mat.cp;
        e.mass_kg=m.restart_solid_mass.empty() ? mat.rho*volume : m.restart_solid_mass.at(i);
        q.elements.push_back(e);
    }
    for (std::size_t i=0;i<m.beams.size();++i) {
        const auto& b=m.beams[i];
        const auto& mat=b.mat;
        auto e=element(m.beam_ids,m.beam_part_id,i,2,mat.elform==6 ? "cable" : mat.elform==3 ? "truss" : "beam");
        V x[]={m.beam_x.at(b.a),m.beam_x.at(b.b)};
        localize(e,x,2,mesh.origin_y);
        e.char_length_m=norm(x[1]);
        e.min_jacobian=e.char_length_m>0 ? 1 : -1;
        const double E=mat.cable.end>mat.cable.begin ? peak_slope(mat.cable,m.beam_tables.data()) : mat.E;
        e.wave_speed_m_s=std::sqrt(E/mat.rho);
        e.mass_kg=m.restart_beam_mass.empty() ? beam_mass(b,e.char_length_m) : m.restart_beam_mass.at(i);
        q.elements.push_back(e);
    }
    for (std::size_t i=0;i<m.shells.size();++i) {
        const auto& h=m.shells[i];
        auto e=element(m.shell_ids,m.shell_part_id,i,3,h.count==3 ? "tri3" : "quad4");
        V x[4]{};
        for (int j=0;j<h.count;++j) x[j]=m.beam_x.at(h.node[j]);
        localize(e,x,h.count,mesh.origin_y);
        const double area=shell(e,x,h.count);
        e.wave_speed_m_s=std::sqrt(h.mat.E/(h.mat.rho*(1.-h.mat.nu*h.mat.nu)));
        e.mass_kg=m.restart_shell_mass.empty() ? area*h.mat.rho*h.h : m.restart_shell_mass.at(i);
        q.elements.push_back(e);
    }
    summarize(q);
    return q;
}
} // namespace fhy
