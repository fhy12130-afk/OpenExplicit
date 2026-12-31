#pragma once

#include "io/k_reader.hpp"
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace m13_deck {

inline void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct Fixture {
    std::filesystem::path path=std::filesystem::temp_directory_path()/
        ("openexplicit-m13-cards-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".k");
    ~Fixture() {
        std::error_code ec;
        std::filesystem::remove(path,ec);
    }
    void write(const std::string& cards) const {
        std::ofstream out(path);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<"*KEYWORD\n*SECTION_SOLID\n1,1\n"
             "*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n"
             "5,0,0,1\n6,1,0,1\n7,1,1,1\n8,0,1,1\n"
             "*ELEMENT_SOLID\n21,1,1,2,3,4,5,6,7,8\n"<<cards<<"*END\n";
        out.close();
    }
    fhy::StructuralModel<double> load(const std::string& cards) const {
        write(cards);
        const auto report=fhy::check_k_deck(path.string());
        require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),"M13 keyword classification");
        return fhy::load_k_deck<double>(path.string());
    }
    void reject(const std::string& cards,const std::string& reason) const {
        write(cards);
        for (bool preflight : {true,false}) {
            try {
                if (preflight) fhy::check_k_deck(path.string());
                else fhy::load_k_deck<double>(path.string());
            } catch (const std::runtime_error& e) {
                if (std::string(e.what()).find(reason)==std::string::npos) throw;
                continue;
            }
            throw std::runtime_error("Expected M13 deck rejection: "+reason);
        }
    }
};

inline void test() {
    using fhy::EosModel;
    using fhy::MaterialModel;
    const Fixture f;
    const std::string jc="*MAT_015\n1,8960,47.7e9\n90e6,292e6,.31,.025,1.09,1356,293,1\n"
                         "383,-1e8,1,0,.05,3.44,-2.12,.002\n.61,0,0,1e-5\n";
    const std::string gr="*EOS_GRUNEISEN\n2,3940,1.489,0,0,2.02,.47,0\n1\n";
    const std::string part="*PART\n1,1,1\n";
    // Three parts share a strength MID and have forward-referenced EOSIDs.
    // Include a full 10F8 table: truncation to an ordinary card loses K9/K10.
    std::ostringstream cards;
    cards<<"*ELEMENT_SOLID\n22,2,1,2,3,4,5,6,7,8\n23,3,1,2,3,4,5,6,7,8\n"
           "*PART\n1,1,1,2\n*PART\n2,1,1,3\n*PART\n3,1,1,4\n"<<jc<<gr<<
           "*EOS_LINEAR_POLYNOMIAL\n3,0,1e11,2,3,4,5,6\n100,1\n"
           "*EOS_TABULATED_COMPACTION\n4,1,0,1\n";
    for (int row=0; row<4; ++row) {
        for (int i=0; i<10; ++i)
            cards<<std::setw(8)<<(row==0 ? -.1*i : row==1 ? 100.*i : row==2 ? 1. : 100000.+i);
        cards<<'\n';
    }
    const auto m=f.load(cards.str());
    require(m.solid_materials.size()==3,"EOSID missing from material key");
    const auto& a=m.material(0);
    const auto& b=m.material(1).extended().eos;
    const auto& c=m.material(2).extended().eos;
    require(a.material==MaterialModel::JohnsonCook && a.extended().eos.model==EosModel::Gruneisen &&
            a.extended().jc.d5==.61 && a.extended().jc.efmin==1.e-5 && a.extended().jc.pc==-1.e8 && a.extended().jc.spall==1 &&
            std::abs(a.young/(2*(1+a.poisson))-47.7e9)<1.e-3,"MAT_015 G and fracture cards");
    require(b.model==EosModel::LinearPolynomial && b.c[6]==6 && b.e0==100 &&
            c.model==EosModel::TabulatedCompaction && c.count==10 && c.p[9]==900 && c.k[9]==100009,
            "EOS coefficients or table length");
    const auto partial=f.load(cards.str()+"*INITIAL_STRESS_SOLID\n21,1,0,1,0\n1,2,3,4,5,6,0\n");
    require(partial.initial_solid_data.at(0).stress[2]==3 &&
            partial.initial_solid_data.at(1).stress[2]==-400,
            "Partial preload must preserve supplied stresses and initialize other EOS cells");
    const auto no_eos=f.load(part+"*MAT_JOHNSON_COOK_TITLE\nSteel\n1,7850,0,2e11,.3\n4e8,1e8,.2\n0\n");
    require(no_eos.cfg.extended().jc.tm==1800 && no_eos.cfg.extended().jc.tr==293 && no_eos.cfg.extended().jc.epso==1 &&
            no_eos.cfg.extended().jc.efmin==1.e-6 && no_eos.cfg.young==2.e11,"MAT_015 defaults");
    const std::string foam="1,1800,1e6,2e6,1e12,0,0,0\n";
    const auto table=f.load(part+"*MAT_005\n"+foam+"0,0,0\n0,-.1,-.2\n0,100,200\n");
    const auto curve=f.load(part+"*MAT_SOIL_AND_FOAM\n"+foam+
        "0,0,1\n*DEFINE_CURVE\n1\n0,0\n.1,100\n.2,200\n");
    require(table.cfg.material==MaterialModel::SoilFoam && table.cfg.extended().geo.eps[2]==-.2 &&
            curve.cfg.extended().geo.count==3 && curve.cfg.extended().geo.eps[2]==.2 && curve.cfg.extended().geo.p[2]==200,"MAT_005 tables");
    for (const char* key : {"*MAT_173","*MAT_MOHR_COULOMB","*MAT_193","*MAT_DRUCKER_PRAGER"}) {
        const auto law=f.load(part+key+"\n1,1800,1e6,.3,,.524,5000,.1\n1e4,500\n");
        const bool mc=std::string(key)=="*MAT_173" || std::string(key)=="*MAT_MOHR_COULOMB";
        const auto& g=law.cfg.extended().geo;
        require(law.cfg.material==(mc ? MaterialModel::MohrCoulomb : MaterialModel::DruckerPrager) &&
                g.phi==.524 && g.cval==5000 && g.psi==.1 && g.tval==1.e4 && g.et==500,"Friction cards");
    }
    const auto compact_dp=f.load(part+"*MAT_193\n1,1800,1e6,.3,0,5000,0\n,1000\n");
    require(compact_dp.cfg.extended().geo.phi==0 && compact_dp.cfg.extended().geo.cval==5000 &&
            compact_dp.cfg.extended().geo.tval<0 && compact_dp.cfg.extended().geo.et==1000,"Compact friction fields");
    for (const char* key : {"*MAT_025","*MAT_GEOLOGIC_CAP_MODEL"}) {
        const auto cap=f.load(part+key+"\n1,1800,1e6,2e6,1e3,.1,1e2,.01\n2,.01,.1,2e3,1,2\n100\n");
        require(cap.cfg.material==MaterialModel::GeologicCap && cap.cfg.extended().geo.toff==100 &&
                cap.cfg.extended().geo.x0==2000 && cap.cfg.extended().geo.nplot==2,"Geologic cap cards");
    }
    // A five-word record can be J2 backstress, JC, or MAT_005 plus
    // EOS. Read it before *PART, when no material information is known.
    const std::string stress="*INITIAL_STRESS_SOLID\n21,1,5,1,0\n1,2,3,4,5,6,.03,";
    const auto jc_state=f.load(stress+".03,.4,350,2,.2\n"+part+
        "*MAT_015\n1,7850,0,2e11,.3\n4e8,1e8,.2\n0\n");
    require(jc_state.initial_solid_ext.at(0).at(2)==350 && jc_state.initial_solid_data.at(0).back[0]==0,
            "MAT_015 history mistaken for J2 backstress");
    const auto soil_state=f.load(stress+".1,.03,500,-.1,.9\n*PART\n1,1,1,2\n"+gr+
        "*MAT_005\n"+foam+"0,0,0\n0,-.1,-.2\n0,100,200\n");
    require(soil_state.initial_solid_ext.at(0).at(1)==.03 && soil_state.initial_solid_ext.at(0).at(4)==.9,
            "MAT_005 and EOS history split");
    for (const std::string modes : {""," 1 2 3 4 5 6 7 8 9 10 11 12"}) {
        const auto compact=f.load("$ OpenExplicit dynain v2\n*INITIAL_STRESS_SOLID\n21,1,2,1,0\n"
            "$ OpenExplicit solid 1 2 0 0"+modes+" 1.25\n1,2,3,4,5,6,.03,.1,.03\n"+part+
            "*MAT_005\n"+foam+"0,0,0\n0,-.1,-.2\n0,100,200\n");
        const auto& state=compact.initial_solid_data.at(0);
        require(state.kc.V0==1.25 && state.Q[3].z==(modes.empty() ? 0 : 12),"MAT_005 reference volume");
    }
    const auto j2_state=f.load("*INITIAL_STRESS_SOLID\n21,1,8,1,0\n1,2,3,4,5,6,.03,7,8,9,10,11,500,-.1,.9\n"
        "*PART\n1,1,1,2\n*MAT_003\n1,7850,2e11,.3,4e8,1e8,.5\n"+gr);
    require(j2_state.initial_solid_data.at(0).back[2]==-15 && j2_state.initial_solid_data.at(0).back[5]==11 &&
            j2_state.initial_solid_ext.at(0).at(0)==500 && j2_state.initial_solid_ext.at(0).size()==3,
            "J2 and EOS history split");
    f.reject(part+jc,"without an EOS");
    f.reject("*PART\n1,1,1,5\n"+jc+gr,"Unknown EOS ID 5");
    f.reject(jc+gr+gr,"duplicate EOSID");
    f.reject("*EOS_GRUNEISEN\n1,-1,1.5\n","Gruneisen");
    f.reject("*EOS_TABULATED_COMPACTION\n1,0\n0,-.1\n0,10\n1,1\n5,-1\n","compaction");
    f.reject(part+"*MAT_193\n1,1800,1e6,.3,,30,5000,0\n","angle");
    f.reject(part+"*MAT_005\n"+foam+"0,0,0\n0,.1,.05\n0,100,200\n","monotone");
    f.reject(part+"*MAT_015\n1,7850,0,2e11,.3\n4e8,1e8,.2,0,1,293,293\n0\n","MAT_015");
}

} // namespace m13_deck

inline void test_m13_deck() { m13_deck::test(); }
