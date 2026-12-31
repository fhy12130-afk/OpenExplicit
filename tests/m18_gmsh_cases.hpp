// Sparse tags, multiple element blocks on one volume and a mesh-only
// boundary quad. The overlapping solids exercise import and DOF mapping.
void gmsh_sidecar_cases() {
    write("mixed4.msh",R"MSH($MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
6
0 5 "Drive"
1 3 "Line"
1 4 "Tie"
2 6 "Clamp"
2 7 "Skin"
3 9 "Core"
$EndPhysicalNames
$Entities
1 2 2 1
1 0 1 1 1 5
1 0 0 0 0 0 1 1 3 0
2 1 0 0 1 0 1 1 4 0
1 0 0 0 1 1 0 1 6 0
2 0 0 1 1 1 1 1 7 0
1 0 0 0 1 1 1 1 9 0
$EndEntities
$Nodes
3 8 11 88
0 1 0 1
88
0 1 1
2 1 1 4
11 22 33 44
0 0 0 0 0
1 0 0 1 0
1 1 0 1 1
0 1 0 0 1
2 2 0 3
55 66 77
0 0 1
1 0 1
1 1 1
$EndNodes
$Elements
8 8 101 108
0 1 15 1
101 88
1 1 1 1
102 11 55
1 2 1 1
103 22 66
2 1 3 1
104 11 22 33 44
2 2 2 1
105 55 66 77
3 1 5 1
106 11 22 33 44 55 66 77 88
3 1 4 1
107 11 22 33 55
3 1 6 1
108 11 22 33 55 66 77
$EndElements
)MSH");
    const auto raw=check_deck("mixed4.msh");
    check(raw.raw_node_count==8 && raw.raw_element_count==8 && raw.raw_solid_count==3 &&
          raw.raw_beam_count==2 && raw.raw_shell_count==2 && raw.part_count==5,"v4.1 mixed counts");
    const std::string config=R"JSON({
      "materials": {"s":{"type":"j2","E":200e9,"nu":0.3,"rho":7850,"sigy":250e6,"etan":1e9}},
      "parts": {
        "Core":{"material":"s"},
        "Line":{"material":"s","kind":"beam","width":0.01,"height":0.02,"orientation":[1,0,0]},
        "Tie":{"material":"s","kind":"truss","area":1e-4},
        "Clamp":{"kind":"boundary"},
        "Skin":{"material":"s","kind":"shell","thickness":0.001}
      },
      "fixed":[{"group":"Clamp","dofs":[1,2,3]}],
      "prescribed":[{"group":"Drive","dof":1,"value":1e-5,"curve":[[0,0],[1e-5,1]]}],
      "loads":[{"group":"Skin","dof":2,"value":-4}],
      "analysis":{"type":"explicit","dt":1e-6,"tend":1e-5}
    })JSON";
    write("mix.json",config);
    const auto p=check_deck("mixed4.msh","mix.json");
    check(p.part_count==4 && p.raw_shell_count==1,"boundary facets excluded from solve");
    const auto m=load_deck<double>("mixed4.msh",nullptr,"mix.json");
    check(m.named_element_sets.at("Clamp")==std::vector<int>{104} &&
          m.named_node_sets.at("Clamp")==std::vector<int>({11,22,33,44}) &&
          m.solid_bc.at(node(m,44))==7 && m.solid_motion.size()==1 && m.applied.nodes.size()==3,
          "boundary and anchor selection");
    check(m.material(0).material==MaterialModel::J2Plastic && m.material(2).sigy==250.e6 &&
          m.shells.at(0).h==.001 && m.shells[0].mat.etan==1.e9 &&
          m.beams.at(0).mat.area()==.0002 && m.beams[0].orient.x==1 &&
          m.beams.at(1).mat.elform==3 && m.beams[1].mat.area()==1.e-4,
          "J2 and section bindings");
    const auto result=solve_structural_cpu(m);
    relative(result.state.solid_u.at(node(m,88)).x,1.e-5,"Gmsh prescribed displacement",1.e-12);
    auto bad=config;
    bad.replace(bad.find("Drive"),5,"Nowhere");
    write("bad-group.json",bad);
    cli("--check-deck mixed4.msh --gmsh-config bad-group.json",1);
    check(read("err.txt").find("Nowhere")!=std::string::npos,"unknown sidecar group");
}
