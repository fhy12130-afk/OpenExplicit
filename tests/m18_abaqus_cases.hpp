// Included inside the M18 test namespace, after its file and assertion helpers.
void abaqus_additional_cases() {
    write("profiles.inp",R"INP(*Parameter
tag=12, radius=.01
*Part, name=Profiles
*Node
1,0,0
2,1,0
3,2,0
4,3,0
5,4,0
*Element,type=B31,elset=Round
1,1,2
2,2,3
*Element,type=B31,elset=Tube
3,3,4
*Element,type=B31,elset=Wide
4,4,5
*Beam Section,elset=Round,section=CIRC,material=M
<radius>
*Beam Section,elset=Tube,section=BOX,material=M
.06,.04,.005,.005,.005,.005
0,1,0
*Beam Section,elset=Wide,section=I,material=M
.035,.07,.04,.04,
.005,.005,.004
*End Part
*Part, name=Mass
*Node
1,0,0
*Element,type=MASS,elset=Point
1,1
*Mass,elset=Point
5.
*End Part
*Assembly
*Instance,name=A,part=Profiles
*End Instance
*Instance,name=B,part=Mass
*End Instance
*Nset,nset=Tip-<tag>
A.5
*End Assembly
*System
*Material,name=M
*Density
7850
*Elastic
2e11,
.3
*Boundary
A.1,XSYMM
A.2,YSYMM
A.3,ZSYMM
B.1,Pinned
*Step
*Dynamic,alpha=-.1
.01,1,.0001,.02
*Boundary
Tip-12,4,4,.5
*Dload
A.1,GRAV,9.81,0,0,-1
*Restart,write
*End Step
)INP");
    const auto m=load_abaqus_deck<double>("profiles.inp");
    check(m.beams.size()==4 && m.beam_node_ids.size()==6 && m.point_mass_ids.at(0)==5,
          "multiple Abaqus parts reuse local IDs");
    check(std::abs(m.beams[0].mat.area()-3.141592653589793e-4)<1.e-15 &&
          std::abs(m.beams[2].mat.area()-(.06*.04-.05*.03))<1.e-15 &&
          std::abs(m.beams[3].mat.area()-(2*.04*.005+.06*.004))<1.e-15,"Abaqus profile areas");
    check(m.beam_bc[0]==49 && m.beam_bc[1]==42 && m.beam_bc[2]==28 && m.beam_bc[5]==7 &&
          m.beam_motion.at(0).axis==3 && m.beam_motion[0].displacement.back().value==.5,"symmetry and rotation");
    check(m.load_body_z.back().value==-9.81 && m.beam_part_id[0]!=m.beam_part_id[1] &&
          m.part_sets.at(m.load_body_psid)==std::vector<int>{m.beam_part_id[0]},"partial gravity region");
    check(m.implicit.imass && m.implicit.alpha==-.1 && m.implicit.gamma==.6 &&
          m.implicit.dt0==.01 && m.implicit.dtmax==.02,"implicit HHT input");
    const auto p=check_abaqus_deck("profiles.inp");
    check(p.compat_ignored.count("*SYSTEM") && p.compat_ignored.count("*RESTART"),"benign controls");
    write("blocked-options.inp","*RESTART, READ\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n"
                                "*INITIAL CONDITIONS,TYPE=TEMPERATURE\n*ELEMENT,TYPE=CPE4\n");
    check(check_abaqus_deck("blocked-options.inp").unsupported_blockers.size()==4,"Abaqus option blockers");
    auto malformed=[](const std::string& text,const std::string& line) {
        write("malformed.inp",text);
        try { (void)check_abaqus_deck("malformed.inp"); }
        catch (const std::runtime_error& e) {
            check(std::string(e.what()).find("malformed.inp:"+line+":")!=std::string::npos,"syntax location");
            return;
        }
        throw std::runtime_error("Malformed Abaqus deck accepted");
    };
    malformed("*Heading\nEmpty nodes\n*Node\n","3");
    malformed("*Node\n1,0,0\n*Element,type=C3D4\n","3");
    malformed("*Material,name=X\n*Elastic\ninvalid,.3\n","3");
}
