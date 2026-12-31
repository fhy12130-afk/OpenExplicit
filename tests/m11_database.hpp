#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/binout_writer.hpp"
#include "io/k_reader.hpp"
#include "io/lsdyna_ascii_writer.hpp"
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef M11_IMPACT_DECK
#define M11_IMPACT_DECK "examples/m9_impact.k"
#endif

inline void m11_database(const std::filesystem::path& dir,const std::filesystem::path& ref_dir) {
    using namespace fhy;
    const auto check=[&](bool ok,const char* label) {
        if (!ok) throw std::runtime_error(std::string("M11 databases: ")+label);
    };
    const auto near=[&](double a,double b) { return std::abs(a-b)<=1.e-6*std::max(1.e-12,std::abs(b)); };
    const auto authentic=ref_dir/"binout0000";
    if (!ref_dir.empty() && std::filesystem::exists(authentic)) {
        BinoutReader r(authentic);
        // Walk every symbol, not just the initial GLSTAT table: SPCFORC
        // starts in the next table and includes a relative CD to misc.
        for (const auto& entry : r.symbols()) r.read(entry.first);
        check(r.text("/glstat/metadata/title").find("M11 Reference")==0,"R12 title");
        check(r.scalar("/glstat/d000001/kinetic_energy")==157 && r.scalar("glstat/d000003/cycle")==7,
              "R12 energy or symbol chain");
        check(r.read<int>("matsum/metadata/ids")==std::vector<int>{1,2,3,4},"R12 materials");
        check(r.read<std::int64_t>("nodout/metadata/ids")==std::vector<std::int64_t>{5},"R12 I8 node IDs");
        check(near(r.read("spcforc/d000001/misc/x_moment0").at(1),.04),"R12 relative CD");
        check(r.read<int>("rcforc/metadata/side")==std::vector<int>{0,1},"R12 sides");
        check(r.scalar("rbdout/d000001/global_vz")==-25,"R12 rigid velocity");
        check(r.scalar("secforc/metadata/ids")==31,"R12 section ID");
        check(r.scalar("elout/solid/d000001/ids")==1 &&
              r.read("elout/beam/d000001/sigma_11").size()==4 &&
              r.read("elout/shell/d000001/sig_xx").size()==3,"R12 ELOUT branches");
    }

    struct Observer final : StructuralOutput<double> {
        BinoutWriter<double> binary;
        LsdynaAsciiWriter<double> ascii;
        Observer(const StructuralModel<double>& model,const std::filesystem::path& path)
          : binary(path/"binout0000",model),ascii(path/"ascii",model) {
            schedule.enabled=OutputSchedule::databases;
            for (int i=0;i<8;++i) schedule.every[i]=i==0 ? 20 : 40;
        }
        void append(const StructuralState<double>& state,const std::vector<SectionForce>& sections,
                    unsigned mask) override {
            binary.append(state,sections,mask);
            ascii.append(state,sections,mask);
        }
    };

    const auto path=dir/"histories";
    auto model=load_k_deck<double>(M11_IMPACT_DECK);
    model.database.enabled=true;
    model.cfg.threads=2;
    model.cfg.sample_every=20;
    Observer observer(model,path);
    const auto result=solve_structural_cpu_stream<double>(model,nullptr,&observer);
    observer.binary.close();
    observer.ascii.close();
    const auto file=path/"binout0000";
    BinoutReader r(file);
    for (const auto& entry : r.symbols()) r.read(entry.first);
    const auto& s=result.state;
    check(near(r.scalar("glstat/d000001/kinetic_energy"),.5*7850*.02*.02*.02*101),"impact KE");
    check(near(r.scalar("glstat/d000011/time"),s.step.time) &&
          !r.contains("glstat/d000012/time") && !r.contains("nodout/d000007/time"),"cadence");
    check(r.read<int>("matsum/metadata/ids")==std::vector<int>{1,2,4,5,6,7,8},"MATSUM IDs");
    check(r.read<int>("nodout/metadata/ids")==std::vector<int>{1,5,9} &&
          r.scalar("nodout/d000006/time")==s.step.time,"NODOUT IDs and R8 time");
    check(near(r.read("nodout/d000006/z_displacement").at(1),s.solid_u.at(4).z),"NODOUT displacement");
    check(near(r.scalar("rbdout/d000006/global_vz"),s.rigid_bodies.at(0).v_cm.z),"RBDOUT velocity");
    const auto force=r.read("rcforc/d000006/z_force");
    check(force.size()==2 && force[0]==-force[1] && near(force[0],s.contact_resultants.at(0).z),"RCFORC pair");
    check(r.read("spcforc/d000006/z_force").size()==4 &&
          r.read<int>("spcforc/metadata/force_ids")==std::vector<int>{1,2,3,4},"SPCFORC shared nodes");
    const auto cut=result.samples.back().sections.at(0);
    check(near(r.scalar("secforc/d000006/z_force"),cut.force.z) &&
          near(r.scalar("secforc/d000006/x_moment"),cut.moment.x),"SECFORC resultant");
    check(r.read<int>("elout/beam/d000006/nip")==std::vector<int>{4,1} &&
          near(r.read("elout/shell/d000006/sig_yy").at(1),s.shell_state.at(0).ip[1].stress[1]) &&
          near(r.read("elout/solid/d000006/sig_xx").at(1),s.solid_state.at(1).stress[0]),"ELOUT data");
    const char* names[]={"glstat","matsum","spcforc","rcforc","rbdout","nodout","secforc","elout","d3hsp"};
    const char* labels[]={" kinetic energy................."," mat.#="," local x,y,z forces ="," master",
                          " r i g i d   b o d y"," nodal point  x-disp","line#1  section#","ipt-shl",
                          "N o r m a l    t e r m i n a t i o n"};
    for (int i=0;i<9;++i) {
        std::ifstream stream(path/"ascii"/names[i]);
        const std::string data(std::istreambuf_iterator<char>(stream),{});
        check(data.find(labels[i])!=std::string::npos,names[i]);
    }
    const auto truncated=path/"bad-index";
    std::filesystem::copy_file(file,truncated);
    std::filesystem::resize_file(truncated,std::filesystem::file_size(file)-1);
    bool rejected=false;
    try { BinoutReader invalid(truncated); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected,"accepted truncated symbol table");
}
