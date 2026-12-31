#pragma once

#include "common/structural_steps.hpp"
#include "multiphysics/thermal_solver.hpp"

namespace fhy {
namespace structural_detail {
namespace coupled_gpu {

// Tables are packed once per PID, with the same interpolation and reference-
// domain quadrature as the CPU. Keep this view separate from mechanical View.
struct Law {
    Curve alpha[3]{},modulus{},yield{},generation{};
    double rho=0,cp=0,biot=0,storage=0;
};

struct Cell {
    int law=0;
    double volume=0,weight[8]{},reference=0;
};

struct Boundary {
    Curve value{};
    bool fixed=false;
};

template<class T>
struct Fields {
    const Law* laws=nullptr;
    const Cell* cells=nullptr;
    const Vec<double>* gradient=nullptr;
    const TimePoint* points=nullptr;
    const Boundary *temp_bc=nullptr,*pore_bc=nullptr;
    const int* power_ptr=nullptr;
    const Curve* power=nullptr;
    T *d_node_temp=nullptr,*d_node_pore=nullptr,*d_thermal_lag=nullptr;
    double *heat=nullptr,*d_plastic_work=nullptr,*pore_delta=nullptr,*pore_rhs=nullptr;
    CoupledSolid* d_coupled_fields=nullptr;
    double fwork=0,eqheat=1;
    bool conduction=false,local_source=false;
    double theta=1;

    FHY_HD double input(Curve curve,const Step& step) const {
        return (1-theta)*curve.value(points,step.time-step.dt)+theta*curve.value(points,step.time);
    }

    // During this step lag holds the temperature seen by the previous stress
    // update. Heat deposition restores the checkpoint convention (a jump).
    FHY_HD void temperature(const View<T>& v,int i) const {
        d_thermal_lag[i]=d_node_temp[i]-d_thermal_lag[i];
        const bool fixed=temp_bc && temp_bc[i].fixed;
        if (conduction || (!fixed && !local_source)) return;
        const auto& step=v.clock->step;
        double capacity=0,b=0;
        for (int j=v.solid.ptr[i];j<v.solid.ptr[i+1];++j) {
            const int k=v.solid.idx[j],e=k%v.es;
            const auto& law=laws[cells[e].law];
            if (!v.alive[e] || law.cp==0) continue;
            if (fixed) {
                d_node_temp[i]=T(temp_bc[i].value.value(points,step.time));
                return;
            }
            const double weight=cells[e].weight[k/v.es];
            capacity+=law.rho*law.cp*weight;
            b+=input(law.generation,step)*weight;
        }
        if (power_ptr) for (int j=power_ptr[i];j<power_ptr[i+1];++j) b+=input(power[j],step);
        if (capacity>0) d_node_temp[i]=T(d_node_temp[i]+b/(capacity/step.dt));
    }

    FHY_HD Vec<double> drift(const View<T>& v,int i) const {
        const Vec<T> u=v.solid.v[i];
        const double dt=v.clock->step.dt;
        return {u.x*dt,u.y*dt,u.z*dt};
    }

    // G du per corner. Subtract the origin first, so rigid translations
    // produce exactly zero fluid source even far from the coordinate origin.
    FHY_HD void divergence(const View<T>& v,int e) const {
        double increment=0;
        if (v.alive[e] && laws[cells[e].law].storage>0) {
            const auto origin=drift(v,v.corners[e]);
            for (int j=1;j<solid_corners(v.form(e));++j) {
                const int k=j*v.es+e;
                increment+=dot(gradient[k],drift(v,v.corners[k])-origin);
            }
        }
        pore_delta[e]=increment;
    }

    // Lumped storage S, including unequal reference weights on distorted
    // cells. With H=0, solve S p_new = S p_old - G du here. Otherwise pass
    // just that scalar RHS to the existing (S + dt H) sparse solve.
    FHY_HD void pressure(const View<T>& v,int i) const {
        double storage=0;
        const int begin=v.solid.ptr[i],end=v.solid.ptr[i+1];
        for (int j=begin;j<end;++j) {
            const int k=v.solid.idx[j],e=k%v.es;
            const auto& a=cells[e];
            if (v.alive[e]) storage+=laws[a.law].storage*a.weight[k/v.es];
        }
        double b=storage*d_node_pore[i];
        for (int j=begin;j<end;++j) b-=pore_delta[v.solid.idx[j]%v.es];
        if (pore_rhs) pore_rhs[i]=b;
        else if (pore_bc && pore_bc[i].fixed)
            d_node_pore[i]=T(pore_bc[i].value.value(points,v.clock->step.time));
        else d_node_pore[i]=storage>0 ? T(b/storage) : T(0);
    }

    FHY_HD double expansion(Curve curve,double from,double to) const {
        return from<=to ? curve.integral(points,from,to) : -curve.integral(points,to,from);
    }

    FHY_HD double factor(Curve curve,double t) const {
        return fmax(1.e-12,curve.value(points,t,1.));
    }

    FHY_HD void prepare(const View<T>& v,int e,bool initial) const {
        CoupledSolid c{};
        if (!v.alive[e]) {
            d_coupled_fields[e]=c;
            return;
        }
        const auto& cell=cells[e];
        const auto& law=laws[cell.law];
        const int n=solid_corners(v.form(e));
        double before=0;
        for (int j=0;j<n;++j) {
            const int i=v.corners[j*v.es+e];
            if (law.storage>0) c.pore+=d_node_pore[i];
            if (law.cp>0) {
                c.temperature+=d_node_temp[i];
                before+=initial ? d_node_temp[i]-d_thermal_lag[i] : d_thermal_lag[i];
            }
        }
        if (law.storage>0) {
            c.pore*=law.biot/n;
            c.undrained=law.biot*law.biot/law.storage;
        }
        if (law.cp>0) {
            c.thermal=true;
            c.temperature/=n;
            before/=n;
            double volume=0;
            for (int k=0;k<3;++k) {
                c.strain[k]=expansion(law.alpha[k],before,c.temperature);
                volume+=expansion(law.alpha[k],cell.reference,c.temperature);
            }
            c.volume_factor=exp(-volume);
            c.modulus=factor(law.modulus,c.temperature);
            c.yield=factor(law.yield,c.temperature);
            c.modulus_change=c.modulus/factor(law.modulus,before);
            c.yield_change=c.yield/factor(law.yield,before);
        }
        d_coupled_fields[e]=c;
    }

    // One writer per node. Gather the element contributions in CSR order
    // instead of scattering atomic doubles into shared interface nodes.
    FHY_HD void deposit(const View<T>& v,int i) const {
        double q=0,capacity=0;
        if (fwork>0) for (int j=v.solid.ptr[i];j<v.solid.ptr[i+1];++j) {
            const int k=v.solid.idx[j],e=k%v.es;
            if (!v.alive[e]) continue;
            const auto& a=cells[e];
            const auto& law=laws[a.law];
            if (law.cp==0) continue;
            const double weight=a.weight[k/v.es];
            q+=weight*(fwork*fmax(0.,d_plastic_work[e])/(eqheat*a.volume));
            capacity+=weight*law.rho*law.cp;
        }
        heat[i]+=q;
        const T before=d_node_temp[i];
        if (capacity>0 && (!temp_bc || !temp_bc[i].fixed)) d_node_temp[i]=T(before+q/capacity);
        d_thermal_lag[i]=d_node_temp[i]-before;
    }
};

// Host-only setup. Empty coupling leaves all arrays empty, including on a
// model that has material metadata but no active scalar physics.
struct Tables {
    std::vector<Law> laws;
    std::vector<Cell> cells;
    std::vector<Vec<double>> gradient;
    std::vector<Boundary> temp_bc,pore_bc;
    std::vector<int> power_ptr;
    std::vector<Curve> power;
    std::vector<TimePoint> points;
    bool conduction=false,darcy=false,local_source=false;

    template<class T>
    Tables(const StructuralModel<T>& m,const std::vector<T>& reference,
           const std::vector<unsigned char>& alive) {
        const auto& c=m.multiphysics;
        if (!c.thermal() && !c.pore) return;
        const auto& mesh=m.solid;
        const int n=mesh.node_count(),ne=mesh.element_count();
        auto pack=[&](const std::vector<ScalarNode>& src,std::vector<Boundary>& dest) {
            if (src.empty()) return;
            dest.resize(n);
            for (const auto& entry:src)
                dest.at(entry.node)={append(points,entry.value),true};
        };
        if (c.thermal()) pack(c.temp_bc,temp_bc);
        if (c.pore) {
            pack(c.pore_bc,pore_bc);
            gradient.resize(mesh.nodes.size());
        }
        cells.resize(ne);
        std::map<int,int> ids;
        bool source=false;
        std::vector<unsigned char> heat_dof;
        if (c.thermal() && (!c.surfaces.empty() || !c.heat.empty())) heat_dof.resize(n);
        for (int e=0;e<ne;++e) {
            const int pid=m.solid_part_id.empty()?1:m.solid_part_id[e];
            auto& a=cells[e];
            const auto id=ids.emplace(pid,int(laws.size()));
            a.law=id.first->second;
            if (id.second) {
                Law law;
                const auto t=c.thermal_material.find(pid);
                if (c.thermal() && t!=c.thermal_material.end()) {
                    const auto& mat=t->second;
                    if (!(mat.rho>0 && mat.cp>0 && mat.k>=0))
                        throw std::invalid_argument("Invalid density, specific heat or conductivity");
                    law.rho=mat.rho;
                    law.cp=mat.cp;
                    for (int j=0;j<3;++j)
                        law.alpha[j]=j && mat.alpha[j].empty() ? law.alpha[0] : append(points,mat.alpha[j]);
                    law.modulus=append(points,mat.modulus);
                    law.yield=append(points,mat.yield);
                    law.generation=append(points,mat.generation);
                }
                const auto p=c.permeability.find(pid);
                if (c.pore && p!=c.permeability.end()) {
                    const auto& water=p->second;
                    law.storage=validated_pore_storage(c,water);
                    law.biot=water.biot;
                }
                laws.push_back(law);
            }
            const auto& law=laws[a.law];
            // An updated-geometry restart may retain inverted, deleted
            // solids solely to carry their original lumped inertia.
            if (!alive.at(e) || (law.storage==0 && law.cp==0)) continue;
            const scalar_fem::Cell cell(mesh,e,{});
            a.volume=cell.volume;
            if (law.storage>0) {
                const auto g=mesh.form(e)==SolidForm::Hex8_8Pt ? solid_detail::hex_point(cell.x,-1)
                                                              : solid_geometry(mesh.form(e),cell.x);
                for (int j=0;j<cell.n;++j)
                    gradient[j*ne+e]=g.grad[j]*(law.biot*cell.volume/cell.n);
            }
            bool free_temp=false,free_pore=false;
            for (int j=0;j<cell.n;++j) {
                const int i=cell.id[j];
                a.weight[j]=cell.weight[j];
                if (law.cp>0) {
                    a.reference+=reference.at(i);
                    if (temp_bc.empty() || !temp_bc[i].fixed) {
                        free_temp=true;
                        if (!heat_dof.empty()) heat_dof[i]=1;
                    }
                }
                if (law.storage>0 && (pore_bc.empty() || !pore_bc[i].fixed)) free_pore=true;
            }
            a.reference/=cell.n;
            // Only live cells touching a free equation can need a solve.
            // Combining global material and constraint flags would force a
            // host sync even if only insulated or sealed cells were free.
            if (free_temp) {
                const auto& mat=c.thermal_material.at(pid);
                conduction=conduction || mat.k>0;
                source=source || !mat.generation.empty();
            }
            if (free_pore)
                for (double k:c.permeability.at(pid).perm) darcy=darcy || k>0;
        }
        if (!heat_dof.empty()) {
            for (const auto& face:c.surfaces) {
                if (face.count!=3 && face.count!=4) throw std::invalid_argument("Invalid thermal segment");
                for (int i=0;i<face.count;++i) if (heat_dof.at(face.node[i])) conduction=true;
            }
            for (const auto& h:c.heat) if (heat_dof.at(h.node)) source=true;
        }
        // With no conductive links, a single theta step of volumetric or
        // nodal heating is diagonal. Keep adaptive and substepped heat
        // sources on the M15 time integrator to preserve its time grid.
        if (source && !conduction) {
            local_source=!c.ts && c.its==0 && c.lcts.empty() && c.tscp==0 && c.tmax==0;
            conduction=!local_source;
            if (local_source && !c.heat.empty()) {
                power_ptr.resize(n+1);
                for (const auto& h:c.heat) ++power_ptr[h.node+1];
                for (int i=0;i<n;++i) power_ptr[i+1]+=power_ptr[i];
                auto cursor=power_ptr;
                power.resize(c.heat.size());
                for (const auto& h:c.heat) power[cursor.at(h.node)++]=append(points,h.value);
            }
        }
    }

    template<class T,class Map>
    Fields<T> view(Map& map,StructuralState<T>& s,const MultiphysicsConfig& c) const {
        Fields<T> d;
        if (cells.empty()) return d;
        d.laws=map(laws);
        d.cells=map(cells);
        d.gradient=map(gradient);
        d.points=map(points);
        d.temp_bc=map(temp_bc);
        d.pore_bc=map(pore_bc);
        d.power_ptr=map(power_ptr);
        d.power=map(power);
        d.d_node_temp=map(s.node_temp);
        d.d_thermal_lag=map(s.thermal_lag);
        d.heat=map(s.plastic_heat);
        d.d_node_pore=map(s.node_pore_pressure);
        d.d_coupled_fields=map.template copy<CoupledSolid>(nullptr,cells.size());
        if (c.thermal()) d.d_plastic_work=map.template copy<double>(nullptr,cells.size());
        if (c.pore) d.pore_delta=map.template copy<double>(nullptr,cells.size());
        if (darcy) d.pore_rhs=map.template copy<double>(nullptr,s.node_pore_pressure.size());
        d.fwork=c.fwork;
        d.eqheat=c.eqheat;
        d.conduction=conduction;
        d.local_source=local_source;
        d.theta=c.tip;
        return d;
    }
};

} // namespace coupled_gpu
} // namespace structural_detail
} // namespace fhy
