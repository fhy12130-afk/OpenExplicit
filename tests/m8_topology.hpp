#pragma once

#include "common/contact_setup.hpp"
#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include "m8_decks.hpp"
#include <cmath>
#include <cstdint>

namespace m8_topology {

inline void mixed(int diagonal) {
    using namespace fhy;
    using test_detail::require;
    // A brick and a pyramidal cap made of two tets. The cap may use
    // either base diagonal. Its two halves can erode independently.
    StructuralModel<double> model;
    auto& mesh=model.solid;
    mesh.X0={0,1,1,0,0,1,1,0,.5};
    mesh.Y0={0,0,1,1,0,0,1,1,.5};
    mesh.Z0={0,0,0,0,1,1,1,1,2};
    mesh.bc.resize(9);
    mesh.forms={SolidForm::Hex8_1Pt,SolidForm::Tet4_1Pt,SolidForm::Tet4_1Pt};
    mesh.nodes.resize(24,-1);
    for (int a=0; a<8; ++a) mesh.nodes[3*a]=a;
    const auto base=[&](int a) { return 4+(diagonal+a)%4; };
    const int cap[2][4]={{base(0),base(1),base(2),8},{base(0),base(2),base(3),8}};
    for (int e=0; e<2; ++e)
        for (int a=0; a<4; ++a) mesh.nodes[3*a+1+e]=cap[e][a];
    mesh.build_adjacency();
    auto& c=model.contacts.emplace_back();
    c.kind=ContactKind::Single;
    c.eroding=true;
    c.sstyp=5;
    contact3d::Workspace<double> topology;
    topology.build(model);
    int external=0, halves[3]{};
    for (const auto& f : topology.faces) {
        if (f.right<0) { ++external; continue; }
        if (f.left!=0 && f.right!=0) continue;
        const int tet=f.left==0 ? f.right : f.left;
        require(f.count==3 && (tet==1 || tet==2),"mixed interface owner");
        ++halves[tet];
        unsigned char alive[3]={1,1,1};
        require(!f.orientation(alive,nullptr),"intact interior face exposed");
        const auto x=topology.nodes.at(f.node[0]).ref;
        const auto a=topology.nodes.at(f.node[1]).ref-x, b=topology.nodes.at(f.node[2]).ref-x;
        const double nz=cross(a,b).z;
        alive[tet]=0;
        require(f.orientation(alive,nullptr)*nz==1,"wrong brick half after tet erosion");
        alive[0]=0;
        require(!f.orientation(alive,nullptr),"two dead owners left a contact face");
        alive[tet]=1;
        require(f.orientation(alive,nullptr)*nz==-1,"wrong tet normal after brick erosion");
    }
    require(topology.faces.size()==12 && external==9 && halves[1]==1 && halves[2]==1,
            "Quad4 to two Tri3 face adjacency");
}

inline void debris() {
    using namespace fhy;
    using test_detail::require;
    // A small embedded slave is already 10 um past the internal plane
    // when the upper layer dies. Drop its own last element one step later.
    const m8::Files files;
    m8::Deck d(1.e-7,2.e-7);
    d.cards << "*PART\n2,1,1\n";
    d.block(1,1,1,2,{0,0,0},{.04,.04,.04});
    d.block(2,1,1,1,{.018,.018,.01999},{.004,.004,.004});
    d.cards << "*SET_NODE_LIST\n10\n13,14,15,16\n"
               "*CONTACT_ERODING_NODES_TO_SURFACE\n10,1,4,3\n0,0\n1,1\n0,0,0\n";
    auto m=files.load<double>(d);
    m.cfg.sample_every=1;
    m.solid_materials.assign(3,m.cfg);
    m.solid_material_id={0,1,2};
    m.solid_materials[1].erosion.failtm=.5e-7;
    m.solid_materials[2].erosion.failtm=1.5e-7;
    for (int retain=0; retain<2; ++retain) {
        m.contacts[0].erosop=retain;
        auto verify=[&](const StructuralResult<double>& r) {
            require(r.samples.size()==2 && r.samples[0].contact_resultants.at(0).z>0 &&
                    r.exposed_contacts.at(0)>0,"contact on first cycle of new exposure");
            require(!r.state.solid_alive[1] && !r.state.solid_alive[2],"timed erosion");
            const double f=r.samples[1].contact_resultants.at(0).z;
            require(retain ? f>0 : f==0,"EROSOP free node retention");
        };
        verify(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
        verify(solve_structural_gpu(m));
#endif
    }
}

inline void tie_selection() {
    using namespace fhy;
    using test_detail::require;
    // A 2x2 shell patch starts parallel to a brick, 0.4 mm off its top.
    // Compare binding all eight free edge nodes with only the center NID.
    const m8::Files files;
    m8::Deck d(1.e-7,1.e-7);
    d.block(1,1,1,1,{0,0,0},{.04,.04,.02});
    d.cards << "*SECTION_SHELL\n2,2\n.002\n*PART\n2,2,1\n*NODE\n";
    for (int i=0; i<9; ++i) d.cards << 9+i << ',' << .01*(1+i%3) << ',' << .01*(1+i/3) << ",.0204\n";
    d.cards << "*ELEMENT_SHELL\n2,2,9,10,13,12\n3,2,10,11,14,13\n"
               "4,2,12,13,16,15\n5,2,13,14,17,16\n"
               "*SET_NODE_LIST\n20\n13\n"
               "*INITIAL_VELOCITY_GENERATION\n2,2,0,1,0,0\n0,0,0,0,0,0,0\n";
    for (int edge=0; edge<2; ++edge) {
        const auto path=(files.dir/"tie.k").string();
        std::ofstream(path) << d.cards.str() << (edge ?
            "*CONTACT_TIED_SHELL_EDGE_TO_SURFACE\n2,1,3,3\n" :
            "*CONTACT_TIED_NODES_TO_SURFACE\n20,1,4,3\n") << "0\n1,1\n*END\n";
        auto m=load_k_deck<double>(path);
        auto verify=[&](const StructuralResult<double>& r) {
            require(r.state.contact_springs.size()==std::size_t(edge ? 8 : 1),"edge vs node selection");
            const auto force=r.state.contact_resultants.at(0);
            require(force.x<0 && std::abs(force.z)<.01*std::abs(force.x),
                    "tie shear transfer or initial gap preload");
            Vec<double> dp{};
            for (int i=0; i<8; ++i) dp=dp+r.state.solid_v[i]*r.solid_mass[i];
            for (int i=0; i<9; ++i) dp=dp+(r.state.beam_v[i]-m.beam_v[i])*r.beam_mass[i];
            require(dot(dp,dp)<1.e-20,"tied shell to solid momentum");
        };
        for (int scatter=0; scatter<2; ++scatter) {
            m.cfg.assembly=scatter ? AssemblyMode::Atomic : AssemblyMode::Gather;
            verify(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
            verify(solve_structural_gpu(m));
#endif
        }
    }
}

inline void two_rigids() {
    using namespace fhy;
    using test_detail::require;
    const m8::Files files;
    m8::Deck d(1.e-7,5.e-6);
    d.cards << "*MAT_RIGID\n2,7850,2.e11,.3\n0,0,0\n*PART\n2,1,2\n*PART\n3,1,2\n";
    d.block(2,1,6,6,{0,0,0},{.02,.06,.06});
    d.block(3,1,6,6,{.020001,0,0},{.02,.06,.06});
    d.cards << "*INITIAL_VELOCITY_GENERATION\n2,2,0,2,0,0\n0,0,0,0,0,0,0\n"
               "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE\n2,3,3,3\n0\n1,1\n1,.1\n";
    const auto path=(files.dir/"rigids.k").string();
    std::ofstream(path) << d.cards.str() << "*END\n";
    auto m=load_k_deck<double>(path);
    auto verify=[&](const StructuralResult<double>& r) {
        const auto& a=r.state.rigid_bodies.at(0);
        const auto& b=r.state.rigid_bodies.at(1);
        require(b.v_cm.x>1.8 && b.v_cm.x<2.05 && std::abs(a.v_cm.x+b.v_cm.x-2)<1.e-10,
                "multiple rigid bodies or X impact momentum");
        require(dot(a.omega,a.omega)+dot(b.omega,b.omega)<1.e-16,"spurious centered rigid torque");
    };
    verify(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    verify(solve_structural_gpu(m));
#endif
}

inline void parallel() {
    using namespace fhy;
    using test_detail::require;
    // More than 512 nodes, faces and queries. All 289 impacting nodes
    // share one oversized master face in the spatial hash spill list.
    const m8::Files files;
    m8::Deck d(1.e-8,5.e-8);
    d.cards << "*PART\n2,1,1\n";
    d.block(1,16,16,1,{-.08,-.08,0},{.16,.16,.01});
    d.block(2,1,1,1,{-.20,-.20,.01000001},{.40,.40,.20});
    d.cards << "*INITIAL_VELOCITY_GENERATION\n1,2,0,.4,0,2\n0,0,0,0,0,0,0\n"
               "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE\n1,2,3,3\n.2,.2\n1,1\n";
    auto m=files.load<double>(d);
    m.cfg.threads=1;
    const auto serial=solve_structural_cpu(m);
    const auto target=serial.state.contact_resultants.at(0);
    require(target.z<0 && target.x<0,"large-face normal or friction force");
    const auto verify=[&](const StructuralResult<double>& r) {
        int host=-1, count=0;
        for (const auto& h : r.state.contact_springs) if (h.face>=0) {
            if (host<0) host=h.face;
            require(host==h.face,"unexpected contact on a side wall");
            ++count;
        }
        require(count==289,"lost query in large-face bucket");
        const auto error=r.state.contact_resultants.at(0)-target;
        require(dot(error,error)<1.e-18*dot(target,target),"parallel force reduction");
        Vec<double> dp{};
        for (std::size_t i=0; i<r.solid_mass.size(); ++i)
            dp=dp+(r.state.solid_v[i]-m.solid_v[i])*r.solid_mass[i];
        require(dot(dp,dp)<1.e-20,"lost master nodal reaction");
    };
    m.cfg.threads=4;
    const auto gather=solve_structural_cpu(m);
    test_detail::exact_state(serial.state,gather.state);
    test_detail::exact(serial.state.contact_springs,gather.state.contact_springs,"parallel contact history");
    test_detail::exact(serial.state.contact_resultants,gather.state.contact_resultants,"parallel resultant");
    verify(gather);
#ifdef FHY_HAS_CUDA
    verify(solve_structural_gpu(m));
#endif
    m.cfg.assembly=AssemblyMode::Atomic;
    verify(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    verify(solve_structural_gpu(m));
#endif
}

} // namespace m8_topology

inline void test_m8_topology() {
    m8_topology::mixed(0);
    m8_topology::mixed(1);
    m8_topology::debris();
    m8_topology::tie_selection();
    m8_topology::two_rigids();
    m8_topology::parallel();
}
