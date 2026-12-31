#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include "m8_decks.hpp"
#include <cstdint>

inline void test_m8_mixed_contact(const std::string& path) {
    using namespace fhy;
    using test_detail::require;
    m8::Deck deck(1.e-7,2.4e-6);
    deck.block(1,1,1,1,{0,0,0},{.04,.04,.02});
    // Two disjoint impacts at 1 m/s, each with 1 um initial clearance.
    // Shell midplanes remain > 1.99 mm apart throughout. Their contact
    // depends on both default half thicknesses.
    deck.cards << "*SECTION_BEAM\n2,3\n.0001\n*PART\n2,2,1\n"
                  "*SECTION_SHELL\n3,2\n.002\n*PART\n3,3,1\n*PART\n4,3,1\n"
                  "*NODE\n9,.01,.02,.020001\n10,.03,.02,.020001\n"
                  "11,.10,0,0\n12,.14,0,0\n13,.14,.04,0\n14,.10,.04,0\n"
                  "15,.11,.01,.002001\n16,.13,.01,.002001\n"
                  "17,.13,.03,.002001\n18,.11,.03,.002001\n"
                  "*ELEMENT_BEAM\n2,2,9,10\n*ELEMENT_SHELL\n3,3,11,12,13,14\n4,4,15,16,17,18\n"
                  "*SET_NODE_LIST\n40\n9,10,15,16,17,18\n*INITIAL_VELOCITY\n40\n0,0,-1\n"
                  "*SET_SEGMENT\n10\n5,6,8,7\n*SET_SHELL\n20\n3\n*SET_PART_LIST\n30\n2\n"
                  "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE\n4,20,3,1\n0,0,0,0,0,0,1.45e-6,1.95e-6\n1,1\n"
                  "*CONTACT_NODES_TO_SURFACE\n30,10,2,0\n0,0,0,0,0,0,1.45e-6,1.95e-6\n1,1\n1,.1\n";
    std::ofstream(path) << deck.cards.str() << "*END\n";
    auto model=load_k_deck<double>(path);
    model.cfg.sample_every=1;
    const auto verify=[&](const StructuralResult<double>& r) {
        bool engaged=false;
        for (const auto& s : r.samples) {
            const auto fs=s.contact_resultants.at(0).z, ft=s.contact_resultants.at(1).z;
            if (s.time<1.45e-6 || s.time>=1.95e-6)
                require(fs==0 && ft==0,"M8 birth/death gating");
            else if (fs>0 && ft>0) engaged=true;
        }
        require(engaged && r.state.beam_v[2].z<0 && r.state.solid_v[4].z<0,
                "M8 concurrent shell and truss contact reactions");
        double p=0;
        for (std::size_t i=0; i<r.beam_mass.size(); ++i)
            p+=(r.state.beam_v[i].z-model.beam_v[i].z)*r.beam_mass[i];
        for (std::size_t i=0; i<r.solid_mass.size(); ++i)
            p+=r.state.solid_v[i].z*r.solid_mass[i];
        require(std::abs(p)<1.e-10,"M8 mixed contact momentum");
    };
    verify(solve_structural_cpu(model));
#ifdef FHY_HAS_CUDA
    verify(solve_structural_gpu(model));
#endif
    model.cfg.assembly=AssemblyMode::Atomic;
    verify(solve_structural_cpu(model));
#ifdef FHY_HAS_CUDA
    verify(solve_structural_gpu(model));
#endif
}

inline void test_m8_frontend() {
    using namespace fhy;
    using test_detail::require;
    const m8::Files files;
    const std::string path=(files.dir/"contact.k").string();
    test_m8_mixed_contact(path);
    m8::Deck deck(1.e-7,2.e-5);
    deck.block(1,1,1,1,{0,0,0},{.04,.04,.02});
    deck.cards << "*PART\n2,1,2\n*MAT_RIGID\n2,7850,2e11,.30\n0,0,0\n";
    deck.block(2,2,1,1,{.026,.010,.02004},{.020,.020,.020});
    deck.cards << "*INITIAL_VELOCITY_GENERATION\n2,2,0,1,0,-10\n0,0,0,0,0,0,0\n"
                  "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE_ID\n        19Oblique drop\n"
                  "2,1,3,3\n.2,.1,3,0,5\n1,1\n"
                  "*INTERFACE_SPRINGBACK_LSDYNA\n1,0,0,0\n";
    std::ofstream(path) << deck.cards.str() << "*END\n";
    const auto report=check_k_deck(path);
    require(report.unsupported_blockers.empty() && report.supported.at(
            "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE")==1 &&
            report.compat_ignored.at("*INTERFACE_SPRINGBACK_LSDYNA")==1,"M8 keyword compatibility");
    const auto drop=load_k_deck<double>(path);
    require(!drop.contact && drop.contact_body<0 && drop.contacts.size()==1 &&
            drop.contacts[0].id==19 && drop.contacts[0].automatic && drop.rigid_bodies.size()==1 &&
            drop.rigid_contact_faces.size()==10 && drop.rigid_contact_nodes.size()==12 &&
            drop.rigid_bodies[0].points[0].velocity.z==-10,"M8 rigid surface extraction or routing");
    // Only part of the hammer footprint covers the brick. Recover spin
    // momentum independently by summing moving corner point masses.
    auto impact=[&](const StructuralResult<double>& result) {
        const auto& b=result.state.rigid_bodies.at(0);
        require(result.peak_contact_force.at(0).z>0 && b.v_cm.z>-9.99 && std::abs(b.omega.y)>1.e-3,
                "M8 rigid contact impulse or off-center moment");
        const Vec<double> center{.036,.020,.03004};
        Vec<double> dp{}, dl{};
        for (const auto& point : drop.rigid_bodies[0].points) {
            const auto arm=structural_detail::rigid_detail::rotate(b.q,point.x-center);
            const auto p0=point.velocity*point.mass;
            const auto p=(b.v_cm+cross(b.omega,arm))*point.mass;
            dp=dp+(p-p0);
            dl=dl+cross(center+b.u_cm+arm,p)-cross(point.x,p0);
        }
        for (int i=0; i<drop.solid.node_count(); ++i) {
            const Vec<double> x{drop.solid.X0[i],drop.solid.Y0[i],drop.solid.Z0[i]};
            const auto p=result.state.solid_v[i]*result.solid_mass[i];
            dp=dp+p;
            dl=dl+cross(x+result.state.solid_u[i],p);
        }
        require(std::sqrt(dot(dp,dp))<1.e-10 && std::sqrt(dot(dl,dl))<1.e-10,
                "M8 rigid/deformable linear or angular momentum");
    };
    impact(solve_structural_cpu(drop));
#ifdef FHY_HAS_CUDA
    impact(solve_structural_gpu(drop));
#endif

    // All set references precede their definitions. Include both forms
    // of heading card, and a reversed winding on a triangular shell.
    deck.cards << "*CONTACT_SURFACE_TO_SURFACE_TITLE\nSegment to part set\n"
                  "10,20,0,2,90,91,1,1\n.3,.15,4,5,6,1,.01,.05\n.7,.8,.001,.002,.9,1.1,.5,.6\n1,.12\n"
                  "*CONTACT_AUTOMATIC_NODES_TO_SURFACE\n30,40,4,1\n0\n1,1\n"
                  "*CONTACT_NODES_TO_SURFACE\n20,2,2,3\n0\n1,1\n"
                  "*CONTACT_AUTOMATIC_SINGLE_SURFACE\n0,0,0,0\n0\n1,1\n"
                  "*CONTACT_ERODING_SURFACE_TO_SURFACE\n2,1,3,3\n0\n1,1\n1,1,2\n0,.15\n"
                  "*CONTACT_ERODING_NODES_TO_SURFACE\n30,1,4,3\n0\n1,1\n0,1,1\n"
                  "*CONTACT_ERODING_SINGLE_SURFACE\n20,0,2,0\n0\n1,1\n1,0,0\n"
                  "*CONTACT_TIED_SURFACE_TO_SURFACE\n40,10,1,0\n0\n1,1\n"
                  "*CONTACT_TIED_NODES_TO_SURFACE_ID\n43,Bond\n30,1,4,3\n0\n1,1\n"
                  "*CONTACT_TIED_SHELL_EDGE_TO_SURFACE\n50,0,0,5\n0\n1,1\n"
                  "*SET_NODE_LIST\n30\n1,9,21\n*SET_PART_LIST\n20\n1,3\n"
                  "*SET_SEGMENT\n10\n21,23,22,22\n9,12,13,10\n*SET_SHELL_LIST\n40\n101,102\n"
                  "*SET_SEGMENT\n50\n21,22\n*PART\n3,3,1\n*PART\n4,3,2\n"
                  "*SECTION_SHELL\n3,2\n.002\n"
                  "*NODE\n21,0,0,.02\n22,.04,0,.02\n23,0,.04,.02\n"
                  "24,0,0,.03\n25,.04,0,.03\n26,0,.04,.03\n"
                  "*ELEMENT_SHELL\n101,3,21,22,23,23\n102,4,24,25,26,26\n";
    std::ofstream(path) << deck.cards.str() << "*END\n";
    require(check_k_deck(path).unsupported_blockers.empty(),"M8 multi-interface preflight");
    const auto multi=load_k_deck<float>(path);
    const auto& c=multi.contacts;
    require(!multi.contact && c.size()==11 && multi.rigid_bodies.size()==2,"M8 multi-body routing");
    const auto& s=c[1];
    require(!s.automatic && s.sboxid==90 && s.mboxid==91 && s.spr==1 && s.mpr==1 &&
            s.fs==.3 && s.fd==.15 && s.dc==4 && s.vc==5 && s.vdc==6 && s.penchk==1 &&
            s.bt==.01 && s.dt==.05 && s.sfs==.7 && s.sfm==.8 && s.sst==.001 && s.mst==.002 &&
            s.sfst==.9 && s.sfmt==1.1 && s.fsf==.5 && s.vsf==.6 && s.soft==1 && s.sofscl==.12,
            "M8 contact fields");
    const auto& tri=s.slave_faces.at(0);
    require(s.explicit_slave && tri.shell==0 && tri.count==3 && tri.p[1].node==2 &&
            tri.thickness==.002 && s.mstyp==2 && multi.part_sets.at(s.msid).size()==2,
            "M8 segment winding, shell association or part set");
    const auto& rigid=s.slave_faces.at(1);
    require(rigid.p[0].body==0 && std::abs(rigid.volume-4.e-6)<1.e-17 && rigid.bulk>1.e11,
            "M8 explicit rigid segment geometry");
    const auto& n=c[2];
    require(n.kind==ContactKind::Nodes && n.automatic && n.slave_nodes.at(0).body==-1 &&
            n.slave_nodes.at(1).body==0 && n.slave_nodes.at(2).body==-2 &&
            n.master_faces.at(0).shell==0 && n.master_faces.at(1).p[0].body==1 &&
            n.master_faces.at(1).thickness==.002 && !c[3].automatic && c[3].sstyp==2,
            "M8 node or shell set compaction");
    require(c[4].kind==ContactKind::Single && c[4].sstyp==5 &&
            c[5].eroding && c[5].isym==1 && c[5].erosop==1 && c[5].iadj==2 &&
            c[5].soft==0 && c[5].sofscl==.15 && c[6].eroding && c[6].kind==ContactKind::Nodes &&
            c[7].eroding && c[7].kind==ContactKind::Single,"M8 eroding cards");
    require(c[8].kind==ContactKind::TiedSurface && c[9].kind==ContactKind::TiedNodes &&
            c[9].id==43 && c[10].kind==ContactKind::TiedEdge && c[10].slave_nodes.size()==2 &&
            c[10].mstyp==5,"M8 tied selections");
}
