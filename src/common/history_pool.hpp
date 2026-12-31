#pragma once
#include "types.hpp"
#include <cstdint>
#include <climits>
#include <stdexcept>

namespace fhy {

FHY_HD inline int strength_slots(MaterialModel m) {
    if (finite_solid(m)) return rubber_model(m) ? 9 : foam_model(m) ? 15 : 27;
    return m==MaterialModel::JohnsonCook ? 5 : m==MaterialModel::GeologicCap ? 3 :
           m==MaterialModel::SoilFoam || m==MaterialModel::MohrCoulomb ||
           m==MaterialModel::DruckerPrager ? 2 : 0;
}

// Each width has one dense block of columns. Consecutive points in a
// homogeneous region read consecutive words, including across cells.
struct HistoryLayout {
    // Index by the widths actually used, preserving both the 9-word M13
    // device view and the original ascending order of checkpoint columns.
    static constexpr int groups=9;
    static constexpr int max_slots=27;
    int stride[groups]{};
    FHY_HD static constexpr int index(int width) {
        return width==2 ? 0 : width==3 ? 1 : width==5 ? 2 : width==6 ? 3 :
               width==8 ? 4 : width==9 ? 5 : width==15 ? 6 : width==17 ? 7 : width==27 ? 8 : -1;
    }
    static constexpr int width(int group) {
        return group==0 ? 2 : group==1 ? 3 : group==2 ? 5 : group==3 ? 6 :
               group==4 ? 8 : group==5 ? 9 : group==6 ? 15 : group==7 ? 17 : 27;
    }
};

template<class T>
struct HistoryPoint {
    T* base=nullptr;
    int stride=0;
    FHY_HD T& operator[](int field) const { return base[field*stride]; }
    FHY_HD HistoryPoint ip(int index) const { return {base ? base+index : nullptr,stride}; }
};

template<class T>
struct HistoryView {
    T* data{};
    const int* offsets{};
    HistoryLayout layout{};
    FHY_HD HistoryPoint<T> point(int e,int width) const {
        const int group=HistoryLayout::index(width);
        if (group<0 || !offsets || offsets[e]<0) return {};
        return {data+offsets[e],layout.stride[group]};
    }
};

template<class T>
struct HistoryPool {
    std::vector<T> ext_history;
    std::vector<int> ext_history_offset;
    HistoryLayout layout{};

    HistoryView<T> history_view() {
        return {ext_history.data(),ext_history_offset.empty()?nullptr:ext_history_offset.data(),layout};
    }
    HistoryPoint<const T> point(int e,int width) const {
        if (!width) return {};
        const int offset=ext_history_offset.at(e);
        const int group=HistoryLayout::index(width);
        if (offset<0 || group<0 || layout.stride[group]==0)
            throw std::invalid_argument("Missing extended history");
        return {&ext_history.at(offset),layout.stride[group]};
    }
    T ext_value(int e,int ip,int field) const {
        // For inspection use the precomputed width ranges. The hot
        // update knows the width from the material and uses point().
        const int off=ext_history_offset.at(e);
        int start=0;
        for (int i=0;i<HistoryLayout::groups;++i) {
            const int w=HistoryLayout::width(i), n=layout.stride[i];
            if (off>=start && off<start+n && field>=0 && field<w && ip>=0 && off+ip<start+n)
                return ext_history.at(off+ip+n*field);
            start+=n*w;
        }
        throw std::out_of_range("Invalid extended history index");
    }

    // shape(e) supplies {number of fields, number of integration points}.
    template<class Shape>
    int allocate(int count,Shape shape,bool layout_only=false) {
        int total=0;
        layout={};
        for (int e=0;e<count;++e) {
            const auto s=shape(e);
            const int slots=s.first, nips=s.second;
            if (!slots) continue;
            const int group=HistoryLayout::index(slots);
            if (group<0 || nips<1 ||
                nips>(INT_MAX-total)/slots) throw std::length_error("Extended history exceeds capacity");
            layout.stride[group]+=nips;
            total+=slots*nips;
        }
        ext_history.assign(layout_only ? 0 : total,T(0));
        ext_history_offset.assign(total ? count : 0,-1);
        if (!total) return 0;
        int next[HistoryLayout::groups]{};
        for (int i=1;i<HistoryLayout::groups;++i)
            next[i]=next[i-1]+HistoryLayout::width(i-1)*layout.stride[i-1];
        for (int e=0;e<count;++e) {
            const auto s=shape(e);
            if (s.first) {
                const int group=HistoryLayout::index(s.first);
                ext_history_offset[e]=next[group];
                next[group]+=s.second;
            }
        }
        return total;
    }
};

} // namespace fhy
