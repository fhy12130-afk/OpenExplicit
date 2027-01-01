#pragma once

#include "common/time_curve.hpp"
#include <array>
#include <fstream>
#include <locale>
#include <sstream>
#include <string>

namespace fhy {

struct SpectralConfig {
    TimeCurve spectrum; // abscissa in s or Hz, ordinate in acceleration units
    bool period=true, cqc=true;
    int interpolation=2; // LS-DYNA INFLAG: log-log, semi-log, linear
    int first_mode=1, last_mode=0;
    double min_hz=0, max_hz=0;
    std::array<double,3> direction{{1,0,0}};
    double cqc_damping=.05;
    std::string spectrum_out="rsa.json", spectrum_vtu;
    double frf_min=0, frf_max=0, frf_damping=-1;
    int frf_points=0;
    std::string frf_method="modal", frf_out="frf.csv";

    bool frf() const { return frf_points>0; }
    bool active() const { return !spectrum.empty() || frf(); }
    void validate() const {
        if (!std::isfinite(cqc_damping) || cqc_damping<0 || interpolation<0 || interpolation>2 ||
            first_mode<1 || (last_mode && last_mode<first_mode) ||
            !std::isfinite(min_hz+max_hz) || min_hz<0 || (max_hz && max_hz<min_hz) ||
            std::abs(std::hypot(direction[0],direction[1],direction[2])-1)>1.e-12 ||
            !std::isfinite(direction[0]+direction[1]+direction[2]))
            throw std::invalid_argument("Invalid response spectrum settings");
        if (frf_points<0 || (frf() && (frf_min<0 || frf_max<frf_min ||
            !std::isfinite(frf_min+frf_max) || !std::isfinite(frf_damping) ||
            (frf_damping<0 && frf_damping!=-1) || (frf_points==1 && frf_min!=frf_max) ||
            (frf_method!="modal" && frf_method!="direct"))))
            throw std::invalid_argument("Invalid FRF range, damping ratio or method");
        double previous=-1;
        for (auto p:spectrum) {
            if (!std::isfinite(p.time) || !std::isfinite(p.value) || p.time<0 ||
                p.time<=previous || p.value<0)
                throw std::invalid_argument("Expected increasing nonnegative spectrum abscissae and nonnegative Sa");
            previous=p.time;
        }
    }
};

inline std::array<double,3> parse_spectrum_direction(const std::string& text) {
    if (text=="X" || text=="x") return {{1,0,0}};
    if (text=="Y" || text=="y") return {{0,1,0}};
    if (text=="Z" || text=="z") return {{0,0,1}};
    std::array<double,3> r{};
    std::istringstream stream(text);
    stream.imbue(std::locale::classic());
    char c=0,d=0;
    if (!(stream>>r[0]>>c>>r[1]>>d>>r[2]) || c!=',' || d!=',' || !(stream>>std::ws).eof())
        throw std::invalid_argument("Expected X, Y, Z or dx,dy,dz");
    const double length=std::hypot(r[0],r[1],r[2]);
    if (!(length>0 && std::isfinite(length))) throw std::invalid_argument("Invalid spectrum direction");
    for (double& value:r) value/=length;
    return r;
}

inline void read_spectrum_csv(const std::string& path,SpectralConfig& config) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open response spectrum: "+path);
    std::string line;
    bool header=false;
    config.spectrum.clear();
    config.interpolation=2;
    while (std::getline(file,line)) {
        if (line.empty() || line.find_first_not_of(" \t\r")==std::string::npos) continue;
        if (!header) {
            if (line.compare(0,3,"\xef\xbb\xbf")==0) line.erase(0,3);
            const auto i=line.find(',');
            const auto trim=[](const std::string& s) {
                const auto a=s.find_first_not_of(" \t\r");
                return a==std::string::npos ? std::string{} : s.substr(a,s.find_last_not_of(" \t\r")-a+1);
            };
            const auto column=trim(line.substr(0,i));
            if (i==std::string::npos || (column!="period_s" && column!="freq_hz") ||
                trim(line.substr(i+1))!="sa_mps2")
                throw std::invalid_argument("Expected period_s,sa_mps2 or freq_hz,sa_mps2");
            config.period=column=="period_s";
            header=true;
            continue;
        }
        TimePoint p{};
        char comma=0;
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        if (!(row>>p.time>>comma>>p.value) || comma!=',' || !(row>>std::ws).eof())
            throw std::invalid_argument("Invalid spectrum CSV row: "+line);
        config.spectrum.push_back(p);
    }
    if (file.bad() || config.spectrum.empty()) throw std::invalid_argument("Empty or unreadable spectrum CSV");
    config.validate();
}

inline void parse_frf_range(const std::string& text,SpectralConfig& config) {
    std::istringstream row(text);
    row.imbue(std::locale::classic());
    char c=0,d=0;
    if (!(row>>config.frf_min>>c>>config.frf_max>>d>>config.frf_points) ||
        c!=':' || d!=':' || !(row>>std::ws).eof() || config.frf_points<=0)
        throw std::invalid_argument("Expected fmin:fmax:npts");
    config.validate();
}

} // namespace fhy
