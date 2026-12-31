#pragma once

#include "scalar_fem.hpp"

namespace fhy {

inline double validated_pore_storage(const MultiphysicsConfig& c,const Permeability& p) {
    const double ss=pore_storage(c,p),denom=c.wtype?p.visc:c.rho_w*c.grav;
    if (!(c.k_w>0 && c.rho_w>0 && c.grav>0 && (c.wtype==0 || c.wtype==1) &&
          ss>0 && std::isfinite(ss) && denom>0 && p.porosity>0 && p.porosity<=1 &&
          p.biot>=0 && p.biot<=1 && p.perm[0]>=0 && p.perm[1]>=0 && p.perm[2]>=0))
        throw std::invalid_argument("Invalid Biot storage, coupling or permeability");
    return ss;
}

// One backward-Euler step: A p = S p_old - G du, A = S + dt H.
// G and -G^T use the same cell-average pressure and volumetric B operator.
// The pressure solve is also valid for zero prescribed displacement.
class PoreStep {
    struct Row {
        int n,id[8];
        Vec<double> g[8];
    };
    std::vector<Row> rows;
    scalar_fem::Factor factor;
    scalar_fem::Field rhs,prescribed;
    std::vector<char> fixed;

    template<class T>
    void solve_load(const scalar_fem::Field& b,std::vector<T>& p) const {
        if (p.size()!=b.size()) throw std::invalid_argument("Pore pressure field size mismatch");
        const auto x=factor.solve(b);
        for (std::size_t i=0;i<x.size();++i) p[i]=T(fixed[i]?prescribed[i]:x[i]);
    }
public:
    CsrMatrix matrix;

    template<class T>
    PoreStep(const StructuralModel<T>& m,const StructuralState<T>& s,double dt,double end,
             const ImplicitGpuOps* gpu=nullptr,const scalar_fem::Field* projected_rhs=nullptr) {
        const auto& a=m.solid;
        const auto& c=m.multiphysics;
        const int n=a.node_count();
        scalar_fem::Field storage(n);
        scalar_fem::Entries entries;
        if (!(dt>0 && c.k_w>0 && c.rho_w>0 && c.grav>0 && (c.wtype==0 || c.wtype==1)))
            throw std::invalid_argument("Invalid pore fluid properties or time step");
        for (int e=0;e<a.element_count();++e) {
            if (!s.solid_alive[e]) continue;
            const auto it=c.permeability.find(m.solid_part_id.empty()?1:m.solid_part_id[e]);
            if (it==c.permeability.end()) continue;
            const auto& p=it->second;
            const double ss=validated_pore_storage(c,p),denom=c.wtype?p.visc:c.rho_w*c.grav;
            const scalar_fem::Cell cell(a,e,{p.perm[0]/denom,p.perm[1]/denom,p.perm[2]/denom});
            for (int i=0;i<cell.n;++i) {
                storage[cell.id[i]]+=ss*cell.weight[i];
                for (int j=0;j<cell.n;++j)
                    entries.push_back({cell.id[i],cell.id[j],dt*cell.k[i][j]});
            }
            if (!projected_rhs) {
                const auto bulk=a.form(e)==SolidForm::Hex8_8Pt ? solid_detail::hex_point(cell.x,-1)
                                                                : solid_geometry(a.form(e),cell.x);
                Row row{};
                row.n=cell.n;
                for (int i=0;i<cell.n;++i) {
                    row.id[i]=cell.id[i];
                    row.g[i]=bulk.grad[i]*(p.biot*cell.volume/cell.n);
                }
                rows.push_back(row);
            }
        }
        scalar_fem::Boundary bc(storage,c.pore_bc,end);
        rhs.resize(n);
        for (int i=0;i<n;++i) {
            rhs[i]=projected_rhs ? projected_rhs->at(i) : storage[i]*s.node_pore_pressure.at(i);
            entries.push_back({i,i,storage[i]});
        }
        matrix=CsrMatrix::from_triplets(n,std::move(entries));
        matrix.eliminate_dirichlet(bc.fixed,bc.value,rhs);
        fixed=std::move(bc.fixed);
        prescribed=std::move(bc.value);
        const int method=m.implicit.solver=="pcg"?2:m.implicit.solver=="ldl"?1:0;
        factor.factorize(matrix,method,gpu);
    }

    template<class Displacement,class T>
    void update(Displacement displacement,std::vector<T>& p) const {
        auto b=rhs;
        for (const auto& r:rows) {
            double increment=0;
            const auto origin=displacement(r.id[0]);
            for (int j=1;j<r.n;++j) increment+=dot(r.g[j],displacement(r.id[j])-origin);
            for (int i=0;i<r.n;++i) if (!fixed[r.id[i]]) b[r.id[i]]-=increment;
        }
        solve_load(b,p);
    }

    // Explicit CUDA gathers S p_old - G du before the Dirichlet elimination.
    // This variant takes a single nodal scalar field, never the velocity data.
    template<class T>
    void solve_projected(std::vector<T>& p) const { solve_load(rhs,p); }

    template<class Visit>
    void coupling(Visit visit) const {
        for (const auto& r:rows) for (int i=0;i<r.n;++i) if (!fixed[r.id[i]])
            for (int j=0;j<r.n;++j) visit(r.id[i],r.id[j],r.g[j]);
    }

    scalar_fem::Field apply_inverse(const scalar_fem::Field& b) const { return factor.solve(b); }
};

template<class T>
void advance_pore(const StructuralModel<T>& m,StructuralState<T>& s,double dt,double end,
                  const std::vector<Vec<T>>& velocity,const ImplicitGpuOps* gpu=nullptr) {
    const PoreStep step(m,s,dt,end,gpu);
    step.update([&](int i) {
        const auto v=velocity.at(i);
        return Vec<double>{v.x*dt,v.y*dt,v.z*dt};
    },s.node_pore_pressure);
}
} // namespace fhy
