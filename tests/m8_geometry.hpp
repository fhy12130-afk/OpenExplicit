#pragma once

#include "common/contact_geometry.hpp"
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace m8_geometry {

template<class T>
void projection() {
    using namespace fhy;
    using contact3d::project;
    using V=Vec<T>;
    const T tol=64*std::numeric_limits<T>::epsilon();
    auto check=[&](const contact3d::Projection<T>& r,const V* x) {
        T sum=0;
        V y{};
        for (int i=0; i<4; ++i) {
            if (!(r.w[i]>=0 && r.w[i]<=1)) throw std::runtime_error("contact shape function");
            sum+=r.w[i];
            y=y+x[i]*r.w[i];
        }
        if (!(r.valid && std::abs(1-sum)<tol && std::abs(dot(r.normal,r.normal)-1)<tol &&
                dot(y-r.x,y-r.x)<tol*tol))
            throw std::runtime_error("contact projection reconstruction");
    };
    const V tri[4]={{0,0,0},{2,0,0},{0,2,0},{}};
    const auto a=project(tri,3,V{T(1.75),T(.75),T(-.25)});
    check(a,tri);
    if (!(a.w[3]==0 && a.xi==T(.75) && a.eta==T(.25) && a.d2==T(.1875) &&
          a.normal.z==1 && a.gap==T(-.25) && a.tangent2==T(.125)))
        throw std::runtime_error("Tri3 closest edge");

    const V skew[4]={{0,0,0},{2,0,0},{3,1,0},{1,1,0}};
    const auto b=project(skew,4,V{3,0,1});
    check(b,skew);
    if (!(b.xi==1 && b.eta==0 && b.d2==T(1.5) && b.tangent2==T(.5)))
        throw std::runtime_error("skew Quad4 closest edge");

    // Prescribe a foot on a nonplanar bilinear patch and offset along its
    // exact normal. Either planar diagonal would change the answer.
    const V warped[4]={{3,2,1},{5,2,1},{5,4,2},{3,4,1}};
    const V foot{T(3.5),T(3.5),T(1.1875)}, axis{T(-1.5),T(-.5),4};
    const auto c=project(warped,4,foot+axis*T(.03125));
    check(c,warped);
    if (!(std::abs(c.xi+T(.5))<tol && std::abs(c.eta-T(.5))<tol &&
          dot(foot-c.x,foot-c.x)<tol*tol && c.tangent2<tol*tol &&
          c.gap>0 && dot(axis,c.normal)>0 && std::abs(c.d2-dot(axis,axis)/1024)<tol))
        throw std::runtime_error("warped Quad4 Newton projection");

    // z=2xy has two equidistant minima at x=y=+/-0.5. A single
    // center start would find the stationary saddle instead.
    const V saddle[4]={{-1,-1,2},{1,-1,-2},{1,1,2},{-1,1,-2}};
    const auto d=project(saddle,4,V{0,0,1});
    check(d,saddle);
    if (!(std::abs(d.d2-T(.75))<tol && d.tangent2<tol*tol))
        throw std::runtime_error("Quad4 saddle branch");

    const V collapsed[4]={{0,0,0},{0,0,0},{0,1,0},{0,0,1}};
    const auto e=project(collapsed,4,V{1,T(.25),T(.5)});
    check(e,collapsed);
    if (!(e.w[1]==0 && e.w[2]==T(.25) && e.w[3]==T(.5) && e.normal.x==1 &&
          !project(collapsed,3,V{}).valid))
        throw std::runtime_error("collapsed contact corner");
    const V zero[4]{};
    if (project(zero,4,V{}).valid) throw std::runtime_error("zero-area contact face");
}

} // namespace m8_geometry

inline void test_m8_geometry() {
    m8_geometry::projection<double>();
    m8_geometry::projection<float>();
}
