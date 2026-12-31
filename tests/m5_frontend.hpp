#pragma once

#include "io/k_reader.hpp"
#include <cstdint>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace m5_frontend {

struct DeckFiles {
    std::filesystem::path dir;
    DeckFiles() : dir(std::filesystem::temp_directory_path() /
                      ("openexplicit-m5-decks-"+std::to_string(
                           std::chrono::steady_clock::now().time_since_epoch().count()))) {
        if (!std::filesystem::create_directory(dir)) throw std::runtime_error("Test directory collision");
        std::filesystem::create_directories(dir/"includes"/"nested dir");
    }
    ~DeckFiles() {
        std::error_code error;
        std::filesystem::remove_all(dir,error);
    }
};

inline void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

template<class Action>
void reject(Action action, const std::string& expected) {
    try {
        action();
    } catch (const std::runtime_error& e) {
        if (std::string(e.what()).find(expected)==std::string::npos) throw;
        return;
    }
    throw std::runtime_error("Expected rejection containing "+expected);
}

inline void test() {
    using namespace fhy;
    const DeckFiles tree;
    const auto root = (tree.dir/"main.k").string();
    const auto child = (tree.dir/"includes"/"child.k").string();
    const auto mesh = (tree.dir/"includes"/"nested dir"/"mesh17.k").string();
    std::ofstream(root) <<
        "*KEYWORD\n*PARAMETER\n"
        "R FC2     -5.500E+07I JOB             17R stroke      1.2D-3I id               1\n"
        "R theta,0, I EID,101\n"
        "*PARAMETER_EXPRESSION\n"
        "R width, sqrt(4)**2 + sin(theta) - 2*cos(&THETA)\n"
        "R one     max(0,min(2,(-2^2 + 2**3**2)/508))\n"
        "R z, tan(0)+atan(0)+atan2(0,1)+asin(0)+acos(1)+log(exp(0))+abs(-1)-1\n"
        "*INCLUDE_PATH\n \"includes\"\n*INCLUDE\n 'child.k' $ comment\n"
        "*ELEMENT_SOLID\n"
        "    &eid     &ID       1       2       3       4       5       6       7       8\n"
        "102,1,1,2,3,4,5,6,7,8\n103,2,1,2,3,4,5,6,7,8\n"
        "*ELEMENT_BEAM\n104,3,1,9\n"
        "*DELETE_PART\n2\n*DELETE_ELEMENT_SOLID\n102\n*DELETE_ELEMENT_BEAM\n104\n"
        "*DEFINE_CURVE_TITLE\nMotion\n9\n0,0\n&one,&-STROKE\n"
        "*BOUNDARY_PRESCRIBED_MOTION_NODE\n1,2,2,9,1\n"
        "*DATABASE_GLSTAT\n.001\n*CONTROL_MPP_DECOMPOSITION_METHOD\n4\n*END\n";
    std::ofstream(child) <<
        "*PARAMETER_LOCAL\nI ID,2\n*PARAMETER_EXPRESSION_LOCAL\nR x, &width / ID\n"
        "*INCLUDE_PATH_RELATIVE\n'nested dir'\n*INCLUDE\nmesh&job.k\n"
        "*MAT_072R3_TITLE\nConcrete\n1,2400,.2\n       0.0      &FC2       0.0\n"
        "*PART\nRetained\n1,1,1\n*PART\n&id,1,1\n"
        "*SECTION_SOLID\n1,1\n*END\n";
    std::ofstream(mesh) << "*NODE\n1,0,0,0\n" << std::setw(8) << "&id" << std::setw(16) << "&x"
                        << std::setw(16) << "&z" << std::setw(16) << "&z"
                        << "\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n8,0,1,1\n9,0,2,1\n";
    const auto report = check_k_deck(root);
    check(report.unsupported_blockers.empty() && report.files.size()==3 &&
          report.raw_node_count==9 && report.raw_solid_count==3 && report.raw_beam_count==1 &&
          report.raw_element_count==4 && report.part_count==2 && report.curve_count==1,
          "Raw deck statistics or includes");
    check(report.supported.at("*INCLUDE")==2 && report.supported.at("*PART")==2 &&
          report.compat_ignored.at("*DATABASE_GLSTAT")==1 &&
          report.compat_ignored.at("*CONTROL_MPP_DECOMPOSITION_METHOD")==1,
          "Compatibility keyword classification");
    const auto m = load_k_deck<double>(root);
    check(m.solid.element_count()==1 && m.solid.node_count()==8 && m.beams.empty() &&
          m.beam_x.empty() && m.solid_part_id.at(0)==1 && m.solid.X0.at(1)==1 &&
          m.solid.Y0.at(1)==0 && m.solid.Z0.at(1)==0,"Deletion, LOCAL scope or 8/16-wide fields");
    check(m.material(0).kc.fc==55.e6 && m.solid_motion.at(0).displacement.at(1).time==1 &&
          m.solid_motion.at(0).displacement.at(1).value==-.0012,"10-wide FC2 or negated stroke");

    std::ofstream(mesh,std::ios::app) << "*LOAD_BODY_X\n42,1\n";
    reject([&]{ load_k_deck<double>(root); },mesh+":12: Unknown curve ID 42");

    std::ofstream(root) << "*KEYWORD\n*INCLUDE\nincludes/child.k\n*END\n";
    std::ofstream(child) << "$ Comment\n*DATABASE_BINARY_D3PLOT\n.001\n*ALE_MULTI-MATERIAL_GROUP\n"
                         << "1\n*EOS_JWL\n2\n*MAT_999\n3\n*ELEMENT_TSHELL\n*CONTROL_IMPLICIT_GENERAL\n";
    const auto blocked = check_k_deck(root);
    check(blocked.unsupported_blockers.size()==5 && blocked.unsupported_blockers[0].line==4 &&
          blocked.unsupported_blockers[1].keyword=="*EOS_JWL" &&
          blocked.unsupported_blockers[2].keyword=="*MAT_999","Unknown physics fail-closed");
    reject([&]{ load_k_deck<double>(root); },
           child+":4: Unsupported physics keyword *ALE_MULTI-MATERIAL_GROUP (run --check-deck for compatibility report)");
    std::ofstream(child) << "*SECTION_SOLID_TITLE\nBad\n1,97\n*SECTION_BEAM\n2,97\n";
    const auto forms = check_k_deck(root);
    check(forms.unsupported_blockers.size()==2 && forms.unsupported_blockers[0].reason=="ELFORM=97",
          "Unsupported ELFORM accepted");
    reject([&]{ load_k_deck<double>(root); },child+":1: Unsupported physics keyword *SECTION_SOLID ELFORM=97");
    std::ofstream(child) << "*INCLUDE\n../main.k\n";
    reject([&]{ check_k_deck(root); },child+":2: Include cycle");
    std::ofstream(child) << "*PARAMETER_EXPRESSION\nR A, sqrt(-1)\n";
    reject([&]{ check_k_deck(root); },child+":2:");
    std::ofstream(child) << "*NODE\n1,0,&missing,1\n";
    reject([&]{ check_k_deck(root); },child+":2: Undefined parameter &MISSING");
    std::cout << "M5 nested includes, expressions, fixed-width fields, deletion and blockers verified\n";
}

} // namespace m5_frontend

inline void test_m5_frontend() { m5_frontend::test(); }
