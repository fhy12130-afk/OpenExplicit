#pragma once
#include "mixed_solid.hpp"
#include "structural_atomic.hpp"
#include "mesh.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace fhy {
namespace structural_detail {

// A pressure degree of freedom belongs to a (node, material) pair. Using
// only the node would spuriously transmit pressure across bonded interfaces.
struct PressureView {
    int ntet, ndof;
    const int *tet, *dof, *ptr, *idx;
    const double* reference;
    Vec<double> *element, *nodal; // V/4, V0/4, V * div(v)/4

    template<class T>
    FHY_HD void project(int i, const int* corners, int es, const Vec<T>* X,
                        const Vec<T>* u, const Vec<T>* v, const unsigned char* alive,
                        bool atomic) const {
        const int e=tet[i], r=corners[e];
        Vec<double> a{};
        if (alive[e]) {
            Vec<T> x[8]{};
            for (int j=0; j<4; ++j) {
                const int n=corners[j*es+e];
                x[j]=(X[n]-X[r])+(u[n]-u[r]);
            }
            const auto g=solid_geometry(SolidForm::Tet4_NodalPressure,x);
            double rate=0;
            for (int j=1; j<4; ++j)
                rate+=dot(g.grad[j],v[corners[j*es+e]]-v[r]);
            a={.25*g.volume,.25*reference[i],.25*g.volume*rate};
        }
        if (atomic) {
            for (int j=0; j<4; ++j) structural_add(nodal+dof[j*es+e],a);
        } else element[i]=a;
    }

    FHY_HD void finish(int i, bool atomic) const {
        Vec<double> sum{};
        if (atomic) sum=nodal[i];
        else for (int k=ptr[i]; k<ptr[i+1]; ++k) sum=sum+element[idx[k]];
        nodal[i]=sum.x>0 && sum.y>0 ?
            Vec<double>{sum.z/sum.x,log(sum.x/sum.y),0} : Vec<double>{};
    }

    FHY_HD Vec<double> average(int e, int es) const {
        Vec<double> a{};
        for (int j=0; j<4; ++j) a=a+nodal[dof[j*es+e]];
        return a*.25;
    }
};

struct PressureWorkspace {
    std::vector<int> tet,dof,ptr,idx;
    std::vector<double> reference;
    std::vector<Vec<double>> element,nodal;

    template<class T>
    void setup(const Mesh<T>& m, const std::vector<int>& materials, const std::vector<State<T>>& s,
               bool atomic) {
        if (std::find(m.forms.begin(),m.forms.end(),SolidForm::Tet4_NodalPressure)==m.forms.end()) return;
        const int es=m.element_count();
        std::vector<int> local(es,-1);
        for (int e=0; e<es; ++e) {
            if (m.form(e)!=SolidForm::Tet4_NodalPressure) continue;
            local[e]=int(tet.size());
            tet.push_back(e);
            reference.push_back(s[e].kc.V0);
        }
        dof.resize(4*es);
        std::vector<int> slots;
        for (int n=0; n<m.node_count(); ++n) {
            slots.clear();
            for (int k=m.node_corner_ptr[n]; k<m.node_corner_ptr[n+1]; ++k) {
                const int slot=m.node_corner_idx[k];
                if (local[slot%es]>=0) slots.push_back(slot);
            }
            // Stable ordering preserves the main connectivity's CSR reduction order.
            auto mat=[&](int slot) { return materials.empty() ? 0 : materials[slot%es]; };
            if (!materials.empty())
                std::stable_sort(slots.begin(),slots.end(),[&](int a, int b){ return mat(a)<mat(b); });
            int previous=-1;
            for (int slot : slots) {
                if (mat(slot)!=previous) {
                    previous=mat(slot);
                    ptr.push_back(int(idx.size()));
                }
                dof[slot]=int(ptr.size())-1;
                if (!atomic) idx.push_back(local[slot%es]);
            }
        }
        nodal.resize(ptr.size());
        if (atomic) ptr.clear();
        else {
            ptr.push_back(int(idx.size()));
            element.resize(tet.size());
        }
    }

    template<class Map>
    PressureView view(Map& map) {
        return {int(tet.size()),int(nodal.size()),map(tet),map(dof),map(ptr),map(idx),
                map(reference),map(element),map(nodal)};
    }
};

} // namespace structural_detail
} // namespace fhy
