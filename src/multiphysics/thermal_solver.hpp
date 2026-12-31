#pragma once

#include "pore_fluid.hpp"
#include <cfloat>

namespace fhy {
namespace scalar_fem {

template<class T,class Visit>
void thermal_cells(const StructuralModel<T>& m,const StructuralState<T>& s,Visit visit) {
    const auto& materials=m.multiphysics.thermal_material;
    for (int e=0;e<m.solid.element_count();++e) {
        if (!s.solid_alive[e]) continue;
        const auto it=materials.find(m.solid_part_id.empty()?1:m.solid_part_id[e]);
        if (it==materials.end()) continue;
        const auto& mat=it->second;
        if (!(mat.rho>0 && mat.cp>0 && mat.k>=0))
            throw std::invalid_argument("Invalid density, specific heat or conductivity");
        visit(e,mat,Cell(m.solid,e,{mat.k,mat.k,mat.k}));
    }
}

// Integrate N_i q and its consistent Robin tangent N_i dq/dT N_j.
// Both ambient and surface temperatures are absolute Kelvin.
template<class T>
void surface_flux(const Mesh<T>& mesh,const ThermalFace& f,const Field& old,
                  const Field& step,double start,double end,double theta,Entries& a,Field& b) {
    constexpr double sb=5.670374419e-8;
    constexpr double gauss=.57735026918962576451;
    const int n=f.count;
    if (n!=3 && n!=4) throw std::invalid_argument("Invalid thermal segment");
    Vec<double> x[4]{};
    for (int i=0;i<n;++i) x[i]=position(mesh,f.node[i]);
    const double h0=scalar_value(f.coefficient,start),h1=scalar_value(f.coefficient,end);
    const double ta0=scalar_value(f.ambient,start),ta1=scalar_value(f.ambient,end);
    if (!(h0>=0 && h1>=0 && ta0>=0 && ta1>=0))
        throw std::invalid_argument("Negative surface coefficient or absolute temperature");
    for (int p=0;p<n;++p) {
        double shape[4]{},area=0;
        if (n==3) {
            for (int i=0;i<n;++i) shape[i]=i==p?2./3:1./6;
            const auto normal=cross(x[1]-x[0],x[2]-x[0]);
            area=std::sqrt(dot(normal,normal))/6;
        } else {
            Vec<double> dx{},dy{};
            const double u=(p&1)?gauss:-gauss,v=(p&2)?gauss:-gauss;
            for (int i=0;i<n;++i) {
                const int r=(i==0 || i==3)?-1:1,t=i<2?-1:1;
                shape[i]=.25*(1+r*u)*(1+t*v);
                dx=dx+x[i]*(.25*r*(1+t*v));
                dy=dy+x[i]*(.25*t*(1+r*u));
            }
            const auto normal=cross(dx,dy);
            area=std::sqrt(dot(normal,normal));
        }
        if (!(area>0)) throw std::invalid_argument("Degenerate heat transfer segment");
        double t0=0,delta=0;
        for (int i=0;i<n;++i) {
            t0+=shape[i]*old[f.node[i]];
            delta+=shape[i]*step[f.node[i]];
        }
        const double t=std::max(0.,t0+delta);
        auto flux=[&](double h,double surface,double air) {
            return h*(surface-air)*(f.radiation?sb*(surface+air)*(surface*surface+air*air):1.);
        };
        const double slope=theta*h1*(f.radiation?4*sb*t*t*t:1.);
        const double input=slope*delta-theta*flux(h1,t,ta1)-(1-theta)*flux(h0,t0,ta0);
        for (int i=0;i<n;++i) {
            b[f.node[i]]+=area*shape[i]*input;
            for (int j=0;j<n;++j)
                a.push_back({f.node[i],f.node[j],area*shape[i]*shape[j]*slope});
        }
    }
}

// Solve for the temperature increment. A spatially uniform initial field
// then has exactly zero conductive residual regardless of the CFL number.
template<class T>
Field thermal_increment(const StructuralModel<T>& m,const StructuralState<T>& s,
                        double start,double end,const ImplicitGpuOps* gpu) {
    const auto& c=m.multiphysics;
    const int n=m.solid.node_count();
    const Field old(s.node_temp.begin(),s.node_temp.end());
    Field capacity(n),b(n),step(n);
    Entries a;
    const double theta=c.tip,dt=end-start;
    auto source=[&](const TimeCurve& law) {
        return (1-theta)*scalar_value(law,start)+theta*scalar_value(law,end);
    };
    thermal_cells(m,s,[&](int,const ThermalMaterial& mat,const Cell& cell) {
        const double q=source(mat.generation);
        for (int i=0;i<cell.n;++i) {
            const int r=cell.id[i];
            capacity[r]+=mat.rho*mat.cp*cell.weight[i];
            b[r]+=q*cell.weight[i];
            for (int j=0;j<cell.n;++j) {
                const int k=cell.id[j];
                a.push_back({r,k,theta*cell.k[i][j]});
                b[r]+=cell.k[i][j]*(old[r]-old[k]);
            }
        }
    });
    for (const auto& heat:c.heat) b.at(heat.node)+=source(heat.value);
    Boundary bc(capacity,c.temp_bc,end);
    for (int i=0;i<n;++i) {
        a.push_back({i,i,capacity[i]/dt});
        if (!capacity[i]) bc.value[i]=old[i];
        bc.value[i]-=old[i];
    }
    const bool nonlinear=std::any_of(c.surfaces.begin(),c.surfaces.end(),
                                      [](const ThermalFace& f){ return f.radiation; });
    for (int iteration=0;iteration<40;++iteration) {
        auto entries=nonlinear ? a : std::move(a);
        auto rhs=b;
        for (const auto& f:c.surfaces)
            surface_flux(m.solid,f,old,step,start,end,theta,entries,rhs);
        auto matrix=CsrMatrix::from_triplets(n,std::move(entries));
        matrix.eliminate_dirichlet(bc.fixed,bc.value,rhs);
        Factor factor;
        factor.factorize(matrix,c.solver,gpu,c.cgtol);
        auto next=factor.solve(rhs);
        double error=0;
        for (int i=0;i<n;++i) {
            if (bc.fixed[i]) next[i]=bc.value[i];
            error=std::max(error,std::abs(step[i]-next[i])/(1+std::abs(old[i]+next[i])));
        }
        if (!nonlinear || error<std::max(1.e-11,2*c.cgtol)) return next;
        step.swap(next);
    }
    throw std::runtime_error("Radiation temperature iteration failed to converge");
}

inline double thermal_dt(const MultiphysicsConfig& c,double time,double fallback) {
    double h=scalar_value(c.lcts,time,c.its>0?c.its:fallback);
    if (c.tscp>0) h*=c.tscp;
    h=std::max(h,c.tmin);
    if (c.tmax>0) h=std::min(h,c.tmax);
    if (!(h>0 && std::isfinite(h))) throw std::invalid_argument("Invalid thermal time step");
    return h;
}
} // namespace scalar_fem

template<class T>
std::vector<double> thermal_capacity(const StructuralModel<T>& m,const StructuralState<T>& s) {
    std::vector<double> capacity(m.solid.node_count());
    scalar_fem::thermal_cells(m,s,[&](int,const ThermalMaterial& mat,const scalar_fem::Cell& cell) {
        for (int i=0;i<cell.n;++i) capacity[cell.id[i]]+=mat.rho*mat.cp*cell.weight[i];
    });
    return capacity;
}

template<class T>
void advance_thermal(const StructuralModel<T>& m,StructuralState<T>& s,double dt,double end,
                     const ImplicitGpuOps* gpu=nullptr) {
    const auto& c=m.multiphysics;
    double t=end-dt;
    if (!(dt>0 && t<end)) throw std::invalid_argument("Invalid thermal interval");
    std::fill(s.thermal_lag.begin(),s.thermal_lag.end(),T(0));
    // The thermal-only clock has already applied LCTS, TSCP and the bounds.
    double limit=dt;
    while (t<end) {
        const double proposed=c.soln==1 ? dt : scalar_fem::thermal_dt(c,t,dt);
        double h=std::min({end-t,proposed,limit});
        for (;;) {
            double next=t+h;
            if (end-next<=16*DBL_EPSILON*std::abs(end)) next=end;
            if (!(next>t)) throw std::runtime_error("Thermal time step cannot advance");
            const auto delta=scalar_fem::thermal_increment(m,s,t,next,gpu);
            if (c.ts && c.dtemp>0 && h>c.tmin) {
                // Prescribed jumps cannot be reduced by cutting dt.
                auto free_delta=delta;
                for (const auto& bc:c.temp_bc) free_delta[bc.node]=0;
                double change=0;
                for (double v:free_delta) change=std::max(change,std::abs(v));
                if (change>c.dtemp) {
                    h=std::max(c.tmin,h*std::max(.1,.9*c.dtemp/change));
                    limit=h;
                    continue;
                }
                if (change<c.dtemp*.5) limit=std::min(dt,2*limit);
            }
            for (std::size_t i=0;i<delta.size();++i) s.node_temp[i]=T(s.node_temp[i]+delta[i]);
            t=next;
            break;
        }
    }
}

// A work-conserving end-of-step source split. Dirichlet nodes exchange
// their share with the thermostat. Retain the temperature jump for the
// next stress increment, including across an explicit/implicit handoff.
template<class T>
void deposit_plastic_heat(const StructuralModel<T>& m,StructuralState<T>& s,
                          const std::vector<double>& element_work_j) {
    const auto& c=m.multiphysics;
    if (c.soln!=2 || c.fwork==0 ||
        std::none_of(element_work_j.begin(),element_work_j.end(),[](double x){ return x>0; })) return;
    std::vector<double> heat(s.node_temp.size()),capacity(heat.size());
    scalar_fem::thermal_cells(m,s,[&](int e,const ThermalMaterial& mat,const scalar_fem::Cell& cell) {
        const double q=c.fwork*std::max(0.,element_work_j.at(e))/(c.eqheat*cell.volume);
        for (int i=0;i<cell.n;++i) {
            heat[cell.id[i]]+=cell.weight[i]*q;
            capacity[cell.id[i]]+=cell.weight[i]*mat.rho*mat.cp;
        }
    });
    for (const auto& bc:c.temp_bc) capacity.at(bc.node)=0;
    for (std::size_t i=0;i<heat.size();++i) {
        s.plastic_heat[i]+=heat[i];
        if (capacity[i]>0) {
            const T before=s.node_temp[i];
            s.node_temp[i]=T(before+heat[i]/capacity[i]);
            s.thermal_lag[i]=s.node_temp[i]-before;
        }
    }
}

template<class T>
void advance_scalars(const StructuralModel<T>& m,StructuralState<T>& s,double dt,double end,
                     const std::vector<Vec<T>>& velocity,const ImplicitGpuOps* gpu=nullptr) {
    if (m.multiphysics.thermal()) advance_thermal(m,s,dt,end,gpu);
    if (m.multiphysics.pore) advance_pore(m,s,dt,end,velocity,gpu);
}
} // namespace fhy
