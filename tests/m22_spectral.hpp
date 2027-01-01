#pragma once
#include "implicit/spectral_solver.hpp"
#include "io/k_reader.hpp"
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iostream>
#ifndef _WIN32
#include <sys/wait.h>
#endif

namespace m22_spectral {
using namespace fhy;
namespace fs=std::filesystem;

inline void require(bool condition,const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
inline void near(double actual,double expected,double tolerance,const std::string& message) {
    require(std::abs(actual-expected)<=tolerance,message+" got "+std::to_string(actual)+
            ", expected "+std::to_string(expected));
}
struct Scratch {
    fs::path cwd=fs::current_path();
    fs::path dir=fs::temp_directory_path()/("oe_spectrum_"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count()));
    Scratch() {
        require(fs::create_directory(dir),"M22 frequency scratch directory");
        fs::current_path(dir);
    }
    ~Scratch() {
        std::error_code ec;
        fs::current_path(cwd,ec);
        fs::remove_all(dir,ec);
    }
};
inline std::string read(const std::string& path) {
    std::ifstream in(path,std::ios::binary);
    require(bool(in),"Cannot read "+path);
    return {std::istreambuf_iterator<char>(in),{}};
}
inline void run(const std::string& arguments,int expected=0) {
    std::string cmd="\"" M22_CLI "\" "+arguments+" > out.txt 2>&1";
#ifdef _WIN32
    const int code=std::system(("\""+cmd+"\"").c_str());
#else
    const int status=std::system(cmd.c_str());
    const int code=status>=0 && WIFEXITED(status)?WEXITSTATUS(status):-1;
#endif
    if (code!=expected) throw std::runtime_error(arguments+" returned "+std::to_string(code)+" "+read("out.txt"));
}
inline double json_value(const std::string& json,const std::string& key) {
    const auto pos=json.find("\""+key+"\"");
    require(pos!=std::string::npos,"Missing JSON field "+key);
    return std::stod(json.substr(json.find(':',pos)+1));
}
inline double vtu_value(const std::string& vtu,const std::string& name,std::size_t index) {
    const auto pos=vtu.find("Name=\""+name+"\"");
    const std::string marker="<AppendedData encoding=\"raw\">_";
    const auto raw=vtu.find(marker);
    require(raw!=std::string::npos && pos<raw,"No raw VTU array "+name);
    const auto offset=std::stoull(vtu.substr(vtu.find("offset=\"",pos)+8));
    const auto begin=raw+marker.size()+offset+sizeof(std::uint64_t)+index*sizeof(double);
    require(begin+sizeof(double)<=vtu.size(),"Truncated VTU data");
    double x=0;
    std::memcpy(&x,vtu.data()+begin,sizeof(x));
    return x;
}

inline void oscillators() {
    const double rho=spectral::cqc_correlation(1,1.02,.05,.05);
    near(rho,.962216984600160612,1.e-12,"CQC closely spaced modes");
    near(spectral::cqc_correlation(2,2,.05,.05),1.,1.e-15,"Repeated modes");
    near(spectral::cqc_correlation(1,1.02,.02,.05),spectral::cqc_correlation(1.02,1,.05,.02),
         1.e-15,"CQC unequal damping symmetry");
    const auto mass=CsrMatrix::from_triplets(2,{{0,0,1},{1,1,1}});
    const auto k=CsrMatrix::from_triplets(2,{{0,0,100},{1,1,104.04}});
    const auto c=CsrMatrix::from_triplets(2,{{0,0,1},{1,1,1.02}});
    const auto modes=solve_modal(k,mass,2);
    SpectralConfig settings;
    settings.spectrum={{0,1},{1,1}};
    const spectral::ResponseSpectrum near_pair(settings,modes,mass,{1,1});
    near(near_pair.base_shear.srss,std::sqrt(2.),1.e-12,"SRSS close modes");
    near(near_pair.base_shear.cqc,std::sqrt(2+2*rho),1.e-12,"CQC close modes");
    require(near_pair.base_shear.cqc>1.39*near_pair.base_shear.srss,"Positive close-mode correlation");

    const auto one=CsrMatrix::from_triplets(1,{{0,0,1}});
    const auto spring=CsrMatrix::from_triplets(1,{{0,0,100}});
    const auto sdof=solve_modal(spring,one,1);
    const double pi2=eigen_detail::two_pi;
    for (bool direct:{false,true}) for (double damping:{.05,-1.}) {
        const spectral::HarmonicSystem h(spring,one,one,sdof,{1},direct,damping);
        const auto tip=h.response(10/pi2).at(0);
        near(std::abs(tip),1/(2*.05*100),1.e-10,"SDOF resonant magnitude");
        near(std::arg(tip)*360/pi2,-90.,1.e-9,"SDOF resonant phase");
        const spectral::HarmonicSystem two(k,mass,c,modes,{1,1},direct,damping);
        const auto u=two.response(10/pi2);
        near(std::abs(u.at(0)),.1,1.e-10,"Two-DOF resonant magnitude");
        near(std::arg(u.at(0))*360/pi2,-90.,1.e-9,"Two-DOF resonant phase");
        require(std::abs(u.at(1)-1./spectral::Complex(4.04,10.2))<1.e-10,"Two-DOF complex FRF");
    }
    const CsrMatrix uniform;
    const auto irrational=CsrMatrix::from_triplets(1,{{0,0,2}});
    const auto undamped=solve_modal(irrational,one,1);
    for (bool direct:{false,true}) {
        const spectral::HarmonicSystem h(irrational,one,uniform,undamped,{1},direct,0);
        bool singular=false;
        try { (void)h.response(std::sqrt(2.)/pi2); }
        catch (const std::runtime_error&) { singular=true; }
        require(singular,"Rounded resonance must not be reported as a finite FRF");
    }
    const std::vector<EigenMode> first={modes.front()};
    // Request only mode 1. Modal excludes the second mode, direct still
    // solves both coordinates, including the prescribed damping on mode 2.
    const spectral::HarmonicSystem truncated(k,mass,uniform,first,{1,1},false,-1.,.5,.005);
    const spectral::HarmonicSystem complete(k,mass,uniform,first,{1,1},true,.05);
    const auto x=truncated.response(10/pi2), y=complete.response(10/pi2);
    near(std::abs(x[0]),.1,1.e-10,"Analytic Rayleigh modal coefficient");
    near(std::abs(x[1]),0.,1.e-10,"Modal truncation");
    require(std::abs(y[1]-1./spectral::Complex(4.04,10.2))<1.e-10,"Full direct damping basis");
    const auto cross=CsrMatrix::from_triplets(2,{{0,0,1},{0,1,.3},{1,0,.3},{1,1,1.02}});
    const spectral::HarmonicSystem modal(k,mass,cross,modes,{1,-1},false,-1.);
    const spectral::HarmonicSystem direct(k,mass,cross,modes,{1,-1},true,-1.);
    for (double omega:{0.,8.,10.,10.2,15.}) {
        const auto u=modal.response(omega/pi2), v=direct.response(omega/pi2);
        for (int i=0;i<2;++i) require(std::abs(u[i]-v[i])<1.e-10,"Part damping harmonic agreement");
    }
}

inline void decks() {
    const std::string deck=M22_EXAMPLES "/m22_seismic_frame_rsa.k";
    const std::string csv=M22_EXAMPLES "/m22_design_spectrum.csv";
    const auto report=check_k_deck(deck);
    require(report.unsupported_blockers.empty() &&
            report.supported.count("*FREQUENCY_DOMAIN_RESPONSE_SPECTRUM"),"Spectrum keyword support");
    const auto m=load_k_deck<double>(deck);
    const double pi2=eigen_detail::two_pi;
    for (double f:{1.,6.}) {
        const double omega=f*pi2;
        near(.5*(m.cfg.rayleigh_alpha/omega+m.cfg.rayleigh_beta*omega),.05,1.e-14,
             "Frequency range Rayleigh fit");
    }
    // Closed-form shear building K/k=[[2,-1],[-1,1]], M/m=I. Eigenvectors
    // proportional to [1,2-lambda], lambda=(3 +/- sqrt(5))/2.
    const double lambda[2]={(3-std::sqrt(5.))/2,(3+std::sqrt(5.))/2};
    double shear[2]{},roof[2]{};
    for (int i=0;i<2;++i) {
        const double b=2-lambda[i], period=pi2/(20*std::sqrt(lambda[i]));
        const double sa=period>.5 ? 5-5*(period-.5) : 5;
        shear[i]=10000*(1+b)*(1+b)/(1+b*b)*sa;
        roof[i]=(1+b)*b/(1+b*b)*sa/(400*lambda[i]);
    }
    const double r=std::sqrt(lambda[1]/lambda[0]);
    const double correlation=.02*std::pow(r,1.5)/((1+r)*((1-r)*(1-r)+.01*r));
    const auto cqc=[&](const double* x) {
        return std::sqrt(x[0]*x[0]+x[1]*x[1]+2*correlation*x[0]*x[1]);
    };
    const std::string base="--deck \""+deck+"\"";
    run(base+" --spectrum-out keyword.json --frf 0:10:11");
    const auto json=read("keyword.json");
    near(json_value(json,"base_shear_srss"),std::hypot(shear[0],shear[1]),1.e-6,"Closed SRSS shear");
    near(json_value(json,"base_shear_cqc"),cqc(shear),1.e-6,"Closed CQC shear");
    near(json_value(json,"max_displacement"),cqc(roof),1.e-10,"Closed CQC roof displacement");
    near(json_value(json,"max_node_id"),30,0,"Roof NID");
    near(json_value(json,"effective_mass_ratio"),1.,1.e-12,"Cumulative effective mass");
    run(base+" --response-spectrum \""+csv+"\" --spectrum-dir 1,0,0 --cqc-damping .05 "
        "--vtu cqc.vtu --frf 0:10:11 --frf-method direct --frf-out direct.csv");
    near(json_value(read("rsa.json"),"base_shear_cqc"),cqc(shear),1.e-6,"CSV CQC shear");
    const auto raw=read("cqc.vtu");
    near(vtu_value(raw,"deformation_scale",0),1,0,"VTU scale");
    near(vtu_value(raw,"displacement",6),cqc(roof),1.e-10,"CQC roof field");
    near(vtu_value(raw,"Points",6),cqc(roof),1.e-10,"CQC 1x physical X");
    near(vtu_value(raw,"Points",7),6.,1.e-10,"CQC 1x physical Y");

    std::ifstream a("frf.csv"), b("direct.csv");
    std::string left,right;
    require(std::getline(a,left) && std::getline(b,right) && left=="freq_hz,re,im,mag,phase_deg" &&
            left==right,"FRF CSV header");
    for (int i=0;i<=10;++i) {
        require(std::getline(a,left) && std::getline(b,right),"FRF sweep size");
        std::replace(left.begin(),left.end(),',',' ');
        std::replace(right.begin(),right.end(),',',' ');
        std::istringstream row1(left),row2(right);
        for (int j=0;j<5;++j) {
            double x=0,y=0;
            require(bool(row1>>x) && bool(row2>>y),"FRF CSV numeric columns");
            if (j==0) near(x,i,1.e-13,"FRF frequency grid");
            if (j==1 && i==0) near(x,-.0075,1.e-12,"Static unit base acceleration");
            near(j==4 ? std::remainder(x-y,360.) : x-y,0.,1.e-8,"Rayleigh modal and direct FRF");
        }
    }
    require(!std::getline(a,left) && !std::getline(b,right),"FRF extra samples");

    std::string model=read(deck);
    model.erase(std::remove(model.begin(),model.end(),'\r'),model.end());
    const auto start=model.find("*DAMPING_FREQUENCY_RANGE");
    const auto setup=model.substr(0,start);
    const auto combo=model.find("1,2,0,0,0,2",start);
    require(combo!=std::string::npos,"Spectrum MCOMB card");
    model.replace(combo,11,"1,2,0,0,0,0");
    std::ofstream("srss.k")<<model;
    run("--deck srss.k --spectrum-out srss.json");
    const auto srss=read("srss.json");
    near(json_value(srss,"max_displacement"),std::hypot(roof[0],roof[1]),1.e-10,"K SRSS selection");
    std::ofstream("parts.k")<<setup<<"*DAMPING_PART_STIFFNESS\n1,-.002\n*END\n";
    near(load_k_deck<double>("parts.k").part_rayleigh_beta.at(1),.002,1.e-15,"Part stiffness coefficient");
    std::ofstream("range.k")<<setup<<"*DAMPING_FREQUENCY_RANGE\n.05,1,6,9\n"
        "*SET_PART_LIST\n9\n1\n*END\n";
    const auto part=load_k_deck<double>("range.k");
    near(part.part_rayleigh_alpha.at(1),m.cfg.rayleigh_alpha,1.e-14,"Part-set alpha");
    near(part.part_rayleigh_beta.at(1),m.cfg.rayleigh_beta,1.e-14,"Part-set beta");
    std::ofstream("bad.k")<<setup<<"*DAMPING_PART_STIFFNESS\n1,.01\n*END\n";
    require(!check_k_deck("bad.k").unsupported_blockers.empty(),"Nonclassical damping blocker");
    run("--check-deck bad.k --json bad.json",2);
    require(read("bad.json").find("nonclassical")!=std::string::npos,"Missing part damping diagnosis");
    std::ofstream("bad_spectrum.k")<<setup<<"*FREQUENCY_DOMAIN_RESPONSE_SPECTRUM\n"
        "1,2,0,0,0,1\n.05\n6,1,101\n*END\n";
    run("--check-deck bad_spectrum.k",2);
    require(read("out.txt").find("UnsupportedBlocker")!=std::string::npos,"Unsupported K combination");
    std::ofstream("force.k")<<setup<<"*LOAD_NODE_POINT\n30,1,4,1\n*DEFINE_CURVE\n"
        "4\n0,0\n1,1\n*END\n";
    std::ofstream("frequency table.csv",std::ios::binary)<<"\xef\xbb\xbf" "freq_hz,sa_mps2\r\n0,2\r\n10,2\r\n";
    run("--deck force.k --response-spectrum \"frequency table.csv\" --spectrum-out force.json "
        "--frf 0:1:2 --frf-method direct --frf-damping .05 --frf-out force.csv");
    near(json_value(read("force.json"),"sa_mps2"),2.,1.e-14,"Frequency spectrum CSV");
    std::ifstream loaded("force.csv");
    std::getline(loaded,left);
    std::getline(loaded,left);
    near(std::stod(left.substr(left.find(',')+1)),2./4000000,1.e-16,"Harmonic nodal force amplitude");
    std::ofstream("dashpot.k")<<"*KEYWORD\n*CONTROL_TERMINATION\n1\n*NODE\n1,0,0,0\n2,1,0,0\n"
        "*BOUNDARY_SPC_NODE\n1,0,1,1,1,1,1,1\n2,0,0,1,1,1,1,1\n*ELEMENT_MASS\n3,2,1\n"
        "*SECTION_DISCRETE\n1,1\n*MAT_SPRING_ELASTIC\n1,100\n*MAT_DAMPER_VISCOUS\n2,.3\n"
        "*PART\nSpring\n1,1,1\n*PART\nDamper\n2,1,2\n*ELEMENT_DISCRETE\n1,1,1,2\n2,2,1,2\n"
        "*LOAD_NODE_POINT\n2,1,4,1\n*DEFINE_CURVE\n4\n0,0\n1,1\n*DAMPING_GLOBAL\n0,.4\n"
        "*DAMPING_PART_STIFFNESS\n1,-.003\n*END\n";
    for (const auto* method:{"modal","direct"}) {
        run(std::string("--deck dashpot.k --frf 1.5915494309189535:1.5915494309189535:1 ")+
            "--frf-out peak.csv --frf-method "+method);
        std::ifstream peak("peak.csv");
        std::getline(peak,left);
        std::getline(peak,left);
        std::replace(left.begin(),left.end(),',',' ');
        std::istringstream row(left);
        double freq=0,re=0,im=0,mag=0,phase=0;
        require(bool(row>>freq>>re>>im>>mag>>phase),"SDOF peak CSV");
        near(mag,.1,1.e-10,"Parallel dashpot, mass and part stiffness damping");
        near(phase,-90.,1.e-9,"Assembled SDOF resonant phase");
        std::cout<<"M22 "<<method<<" SDOF FRF "<<mag<<" m, phase "<<phase<<" deg\n";
    }
    std::cout<<std::setprecision(12)<<"M22 CQC shear "<<cqc(shear)<<" N, roof "<<cqc(roof)
             <<" m, close-mode rho "<<spectral::cqc_correlation(1,1.02,.05,.05)<<'\n';
}

} // namespace m22_spectral

inline void test_m22_spectral() {
    m22_spectral::Scratch scratch;
    m22_spectral::oscillators();
    m22_spectral::decks();
}
