#pragma once

#include "eigen_mode.hpp"
#include "io/d3plot_writer.hpp"
#include <array>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <string>
#include <vector>

namespace fhy {

// Follow the R12 eigout tables, recording the actual producing solver.
// As in R12, a buckling record omits the inapplicable frequency columns.
inline void write_eigout(const std::string& path,const std::vector<EigenMode>& modes,
                         bool buckling,const std::string& title,double time) {
    const auto parent=std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream out,csv;
    for (auto* stream : {&out,&csv}) {
        stream->exceptions(std::ios::badbit|std::ios::failbit);
        stream->imbue(std::locale::classic());
    }
    out.open(path);
    csv.open(path+".csv");
    out << ' ' << title.substr(0,72) << "\n                         OpenExplicit\n\n"
        << " r e s u l t s   o f   e i g e n v a l u e   a n a l y s i s:\n\n"
        << " problem time = " << std::scientific << std::uppercase << std::setprecision(5)
        << std::setw(12) << time << "\n\n (all frequencies de-shifted)\n\n"
        << "                             |------ frequency -----|\n"
        << "        MODE    EIGENVALUE       RADIANS        CYCLES        PERIOD\n";
    csv << std::setprecision(std::numeric_limits<double>::max_digits10) << "mode,eigenvalue";
    if (!buckling)
        csv << ",radians,frequency_hz,period,participation_x,participation_y,participation_z"
            << ",participation_rx,participation_ry,participation_rz"
            << ",effective_mass_x,effective_mass_y,effective_mass_z"
            << ",effective_mass_rx,effective_mass_ry,effective_mass_rz";
    csv << '\n';
    const auto field=[&](double value) {
        out << std::scientific << std::setprecision(6) << std::setw(15) << value;
    };
    for (std::size_t j=0; j<modes.size(); ++j) {
        const auto& mode=modes[j];
        out << std::setw(12) << j+1;
        field(mode.eigenvalue);
        csv << j+1 << ',' << mode.eigenvalue;
        if (!buckling) {
            field(mode.radians); field(mode.frequency); field(mode.period);
            csv << ',' << mode.radians << ',' << mode.frequency << ',' << mode.period;
            for (double value : mode.participation) csv << ',' << value;
            for (double value : mode.effective_mass) csv << ',' << value;
        }
        out << '\n';
        csv << '\n';
    }
    if (!buckling) {
        out << "\n\n MODAL PARTICIPATION FACTORS\n\n"
            << "         MODE       X-TRAN         Y-TRAN         Z-TRAN"
            << "          X-ROT          Y-ROT          Z-ROT\n\n";
        for (std::size_t j=0; j<modes.size(); ++j) {
            out << std::setw(12) << j+1;
            for (double value : modes[j].participation) field(value);
            out << '\n';
        }
        out << "\n\n MODAL EFFECTIVE MASS\n\n\n"
            << "         MODE            X-TRAN                    Y-TRAN                    Z-TRAN\n"
            << "                  Eff. Mass   Accum. %      Eff. Mass   Accum. %"
            << "      Eff. Mass   Accum. %\n\n";
        std::array<double,3> accumulated{};
        for (std::size_t j=0; j<modes.size(); ++j) {
            const auto& mode=modes[j];
            out << std::setw(12) << j+1;
            for (std::size_t k=0; k<3; ++k) {
                accumulated[k]+=mode.effective_mass[k];
                const double percent=mode.total_mass[k]>0 ? 100*accumulated[k]/mode.total_mass[k] : 0.;
                out << "  ";
                field(mode.effective_mass[k]);
                out << std::fixed << std::setprecision(2) << std::setw(9) << percent << '%';
            }
            out << '\n';
        }
    }
    // The binary coordinates use the normalized vectors directly.
    out << "\n\n EIGENVECTOR SCALING FACTOR\n\n\n";
    for (std::size_t j=0; j<modes.size(); ++j) {
        out << std::setw(12) << j+1;
        field(1.);
        out << '\n';
    }
    csv.close();
    out.close();
}

// Expand maps the free DOFs into this local frame, with prescribed DOFs
// homogeneous. The structural solution (including any preload) is untouched.
template<class T,class Expand>
void write_d3eigv(const std::string& path,const StructuralModel<T>& model,
                  StructuralState<T> frame,const std::vector<EigenMode>& modes,
                  bool buckling,Expand expand) {
    D3plotWriter<T> out(path,model,true);
    for (const auto& mode : modes) {
        frame.contact.plate={};
        expand(mode.shape,frame);
        frame.step.time=buckling ? mode.eigenvalue : mode.frequency;
        out.write(frame,true);
    }
    out.close();
}

} // namespace fhy
