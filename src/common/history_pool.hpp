#pragma once
#include "types.hpp"
#include <cstdint>
#include <climits>
#include <stdexcept>

namespace fhy {

FHY_HD inline int strength_slots(MaterialModel m) {
    return m==MaterialModel::JohnsonCook ? 5 : m==MaterialModel::GeologicCap ? 3 :
           m==MaterialModel::SoilFoam || m==MaterialModel::MohrCoulomb ||
           m==MaterialModel::DruckerPrager ? 2 : 0;
}

// Each width has one dense block of columns. Consecutive points in a
// homogeneous region read consecutive words, including across cells.
struct HistoryLayout {
    static constexpr int max_slots=8;
    int stride[max_slots+1]{};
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
        if (!width || !offsets || offsets[e]<0) return {};
        return {data+offsets[e],layout.stride[width]};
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
        if (offset<0 || width<1 || width>HistoryLayout::max_slots || layout.stride[width]==0)
            throw std::invalid_argument("Missing extended history");
        return {&ext_history.at(offset),layout.stride[width]};
    }
    T ext_value(int e,int ip,int field) const {
        // For inspection use the precomputed width ranges. The hot
        // update knows the width from the material and uses point().
        const int off=ext_history_offset.at(e);
        int start=0;
        for (int w=1;w<=HistoryLayout::max_slots;++w) {
            const int n=layout.stride[w];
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
            if (slots<0 || slots>HistoryLayout::max_slots || nips<1 ||
                nips>(INT_MAX-total)/slots) throw std::length_error("Extended history exceeds capacity");
            layout.stride[slots]+=nips;
            total+=slots*nips;
        }
        ext_history.assign(layout_only ? 0 : total,T(0));
        ext_history_offset.assign(total ? count : 0,-1);
        if (!total) return 0;
        int next[HistoryLayout::max_slots+1]{};
        for (int i=1;i<=HistoryLayout::max_slots;++i) next[i]=next[i-1]+(i-1)*layout.stride[i-1];
        for (int e=0;e<count;++e) {
            const auto s=shape(e);
            if (s.first) {
                ext_history_offset[e]=next[s.first];
                next[s.first]+=s.second;
            }
        }
        return total;
    }
};

} // namespace fhy
