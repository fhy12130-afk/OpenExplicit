#pragma once

#include "lsdyna_database.hpp"
#include <cstdint>
#include <memory>

namespace fhy {

// ASCII database names, labels and column order mirror LS-DYNA. Keep
// OpenExplicit's own identity in the two-line title/version record.
template<class T>
class LsdynaAsciiWriter : private database_detail::Histories<T> {
    using History=database_detail::History;
    std::array<std::ofstream,9> files;
    std::unique_ptr<std::ofstream> thout;
    std::array<bool,8> started{};
    Step last{};

    static void xyz(std::ostream& out,const History& h,std::size_t i,
                    const std::string& prefix,const std::string& suffix,int width=14) {
        for (char axis='x';axis<='z';++axis)
            out << std::setw(width) << h.get(prefix+axis+suffix,i);
    }

    static void global(std::ostream& out,const History& h,const Step& s) {
        out << "\n\n dt of cycle" << std::setw(8) << std::int64_t(s.step)+1
            << " is controlled by OpenExplicit\n\n";
        const auto row=[&](const std::string& label,double value) {
            out << ' ' << std::left << std::setfill('.') << std::setw(31) << label
                << std::right << std::setfill(' ') << std::setw(14) << value << '\n';
        };
        row("time",s.time);
        row("time step",s.dt);
        row("kinetic energy",h.get("kinetic_energy"));
        row("internal energy",h.get("internal_energy"));
        row("spring and damper energy",h.get("spring_and_damper_energy"));
        row("system damping energy",h.get("system_damping_energy"));
        row("sliding interface energy",h.get("sliding_interface_energy"));
        row("external work",h.get("external_work"));
        row("hourglass energy",h.get("hourglass_energy"));
        row("eroded kinetic energy",h.get("eroded_kinetic_energy"));
        row("eroded internal energy",h.get("eroded_internal_energy"));
        row("eroded hourglass energy",h.get("eroded_hourglass_energy"));
        row("total energy",h.get("total_energy"));
        row("total energy / initial energy",h.get("energy_ratio"));
        row("energy ratio w/o eroded energy",h.get("energy_ratio_wo_eroded"));
        row("global x velocity",h.get("global_x_velocity"));
        row("global y velocity",h.get("global_y_velocity"));
        row("global z velocity",h.get("global_z_velocity"));
        out << " time per zone cycle.(nanosec).." << std::setw(14) << 0 << '\n';
    }

    static void materials(std::ostream& out,const History& h,const Step& s) {
        out << std::setprecision(4) << " time =" << std::setw(13) << s.time << '\n';
        for (std::size_t i=0;i<h.ids.size();++i) {
            out << " mat.#=" << std::setw(5) << h.ids[i]
                << "             inten=" << std::setw(13) << h.get("internal_energy",i)
                << "     kinen=" << std::setw(13) << h.get("kinetic_energy",i)
                << "     eroded_ie=" << std::setw(13) << h.get("eroded_internal_energy",i)
                << "     eroded_ke=" << std::setw(13) << h.get("eroded_kinetic_energy",i) << '\n';
            for (int j=0;j<2;++j) {
                for (char axis='x';axis<='z';++axis)
                    out << (axis=='x' ? " " : "     ") << axis << (j ? "-rbv=" : "-mom=")
                        << std::setw(13) << h.get(std::string(1,axis)+(j ? "_rbvelocity" : "_momentum"),i);
                out << '\n';
            }
            out << "                         hgeng=" << std::setw(13) << h.get("hourglass_energy",i)
                << "                             eroded_he=" << std::setw(13) << h.get("eroded_hourglass_energy",i)
                << "\n\n";
        }
    }

    static void supports(std::ostream& out,const History& h,const Step& s) {
        out << " single point constraint forces\n output at time =" << std::setw(14) << s.time << '\n';
        for (int j=0;j<2;++j) {
            for (std::size_t i=0;i<h.ids.size();++i) {
                out << " node=" << std::setw(6) << h.ids[i] << " local x,y,z " << (j ? "moments" : "forces") << " =";
                xyz(out,h,i,"",j ? "_moment" : "_force");
                out << "  setid=       0\n";
            }
            out << (j ? " moment" : " force") << " resultants =";
            xyz(out,h,0,"",j ? "_moment_resultant" : "_resultant");
            out << '\n';
        }
    }

    static void contacts(std::ostream& out,const History& h,const Step& s) {
        for (std::size_t i=0;i<h.ids.size();++i) {
            out << (h.tag("side",i) ? " master" : " slave ") << std::setw(12) << h.ids[i]
                << " time " << s.time << "  x " << std::setw(12) << h.get("x_force",i)
                << "  y " << std::setw(12) << h.get("y_force",i)
                << "  z " << std::setw(12) << h.get("z_force",i) << '\n';
        }
    }

    static void rigid(std::ostream& out,const History& h,const Step& s) {
        out << "\n r i g i d   b o d y   m o t i o n    cycle = " << std::int64_t(s.step)+1
            << "  time = " << s.time << '\n';
        for (std::size_t i=0;i<h.ids.size();++i) {
            out << "\n rigid body " << h.ids[i] << "\n coordinates   :";
            xyz(out,h,i,"global_","");
            const auto group=[&](const std::string& frame) {
                const auto motion=[&](const char* label,const std::string& key) {
                    out << '\n' << label;
                    xyz(out,h,i,frame+key,"");
                    xyz(out,h,i,frame+"r"+key,"");
                };
                motion(" displacements :","d");
                motion(" velocities    :","v");
                motion(" accelerations :","a");
                out << '\n';
            };
            group("global_");
            out << " direction cosines\n";
            for (int row=1;row<=3;++row) {
                out << " row " << row;
                for (int col=1;col<=3;++col)
                    out << std::setw(14) << h.get("dircos_"+std::to_string(row*10+col),i);
                out << '\n';
            }
            out << " output in local coordinate system";
            group("local_");
        }
    }

    static void nodes(std::ostream& out,const History& h,const Step& s) {
        for (int j=0;j<2;++j) {
            out << "\n\n\n n o d a l   p r i n t   o u t   f o r   t i m e  s t e p"
                << std::setw(8) << std::int64_t(s.step)+1 << "                              ( at time "
                << std::setprecision(7) << s.time << " )\n nodal point  " << std::setprecision(5);
            if (j) out << "x-rot      y-rot       z-rot       x-rot vel   y-rot vel   z-rot vel   x-rot acc   y-rot acc   z-rot acc\n";
            else out << "x-disp     y-disp      z-disp      x-vel       y-vel       z-vel      x-accl      y-accl      z-accl      x-coor      y-coor      z-coor\n";
            const std::string prefix=j ? "r" : "";
            for (std::size_t i=0;i<h.ids.size();++i) {
                out << std::setw(9) << h.ids[i] << ' ';
                xyz(out,h,i,prefix,"_displacement",12);
                xyz(out,h,i,prefix,"_velocity",12);
                xyz(out,h,i,prefix,"_acceleration",12);
                if (!j) xyz(out,h,i,"","_coordinate",12);
                out << '\n';
            }
        }
    }

    static void cuts(std::ostream& out,const History& h,const Step& s) {
        for (std::size_t i=0;i<h.ids.size();++i) {
            out << std::setw(12) << h.ids[i] << std::setw(15) << s.time << "    ";
            xyz(out,h,i,"","_force");
            out << std::setw(14) << h.get("total_force",i) << '\n' << std::string(31,' ');
            xyz(out,h,i,"","_moment");
            out << std::setw(14) << h.get("total_moment",i) << '\n' << std::string(31,' ');
            xyz(out,h,i,"","_centroid");
            out << std::setw(14) << h.get("area",i) << "\n\n";
        }
    }

    static void elements(std::ostream& out,const History& h,const Step& s) {
        if (h.ids.empty()) return;
        out << "\n e l e m e n t   s t r e s s   c a l c u l a t i o n s   f o r   t i m e   s t e p"
            << std::setw(8) << std::int64_t(s.step)+1 << "   ( at time " << s.time << " )\n\n";
        const bool beam=h.name=="elout/beam",shell=h.name=="elout/shell";
        if (beam) out << " element  materl    axial       shear-s     shear-t     torsion     moment-s    moment-t\n"
                      << "   ipt              sigma-11    sigma-12    sigma-31    plastic strain\n";
        else out << " element  materl" << (shell ? "(local)" : "(global)") << '\n'
                 << (shell ? " ipt-shl" : "     ipt") << "    stress      sig-xx      sig-yy      sig-zz      sig-xy      sig-yz      sig-zx"
                 << (shell ? "     plastic\n             state                                                                             strain\n"
                           : "       yield       effsg\n             state\n");
        out << std::setprecision(4);
        std::size_t ip=0;
        for (std::size_t i=0;i<h.ids.size();++i) {
            out << std::setw(8) << h.ids[i] << '-' << std::setw(6) << h.tag(shell || beam ? "mat" : "mtype",i);
            if (beam) for (const auto* key : database_detail::resultants) out << std::setw(12) << h.get(key,i);
            out << '\n';
            const int count=shell || beam ? h.tag("nip",i) : 1;
            for (int j=1;j<=count;++j,++ip) {
                if (beam) {
                    out << std::setw(8) << j << "       ";
                    const char* keys[]={"sigma_11","sigma_12","sigma_31","plastic_eps"};
                    for (const auto* key : keys) out << std::setw(12) << h.get(key,ip);
                } else {
                    if (shell) out << std::setw(4) << j << '-' << std::setw(3) << h.tag("iop",i);
                    else out << std::setw(8) << j;
                    const int state=h.tag("state",ip);
                    out << std::setw(10) << (state==1 ? "elastic" : state==2 ? "plastic" : "failure");
                    for (const auto* key : database_detail::components) out << std::setw(12) << h.get(key,ip);
                    out << std::setw(12) << h.get(shell ? "plastic_strain" : "yield",ip);
                    if (!shell) out << std::setw(12) << h.get("effsg",ip);
                }
                out << '\n';
            }
        }
        out << std::setprecision(5);
    }

    void write(int slot,const History& h,const Step& s) {
        auto& out=files[slot];
        if (!started[slot]) {
            started[slot]=true;
            if ((slot==1 || slot==3 || slot==5 || slot==6) && !h.ids.empty()) {
                out << "\n{BEGIN LEGEND}\n Entity #        Title\n";
                for (std::size_t i=0;i<h.ids.size();i+=(slot==3 ? 2 : 1))
                    out << std::setw(9) << h.ids[i] << '\n';
                out << "{END LEGEND}\n";
            }
            if (slot==6)
                out << " line#1  section#     time        x-force     y-force     z-force    magnitude\n"
                    << " line#2  resultant  moments       x-moment    y-moment    z-moment   magnitude\n"
                    << " line#3  centroids                x           y           z            area\n";
        }
        switch (slot) {
            case 0: global(out,h,s); break;
            case 1: materials(out,h,s); break;
            case 2: supports(out,h,s); break;
            case 3: contacts(out,h,s); break;
            case 4: rigid(out,h,s); break;
            case 5: nodes(out,h,s); break;
            case 6: cuts(out,h,s); break;
            case 7: elements(out,h,s); break;
        }
    }
public:
    LsdynaAsciiWriter(const std::filesystem::path& dir,const StructuralModel<T>& model)
        : database_detail::Histories<T>(model) {
        std::filesystem::create_directories(dir);
        std::string title=model.title.empty() ? "OpenExplicit" : model.title;
        title.resize(72,' ');
        const auto open=[&](std::ofstream& out,const char* name) {
            out.exceptions(std::ios::badbit|std::ios::failbit);
            out.imbue(std::locale::classic());
            out.open(dir/name);
            out << ' ' << title << "\n                         OpenExplicit v1.9.0    LS-DYNA ASCII\n"
                << std::scientific << std::uppercase << std::setprecision(5);
        };
        for (std::size_t i=0;i<files.size();++i)
            open(files[i],i==8 ? "d3hsp" : database_detail::branches[i]);
        if (model.multiphysics.thermal()) {
            thout=std::make_unique<std::ofstream>();
            open(*thout,"thout");
            *thout << "\n cycle  time_s  min_temperature_k  max_temperature_k  mean_temperature_k"
                      "  thermal_energy_j  plastic_heat_j\n";
        }
        files[8] << "\n deformable solids  = " << model.solid.element_count()
                 << "\n beams              = " << model.beams.size()
                 << "\n shells             = " << model.shells.size()
                 << "\n rigid bodies       = " << model.rigid_bodies.size()+int(model.contact && model.contact_body<0)
                 << "\n\n";
    }

    void append(const StructuralState<T>& s,const std::vector<SectionForce>& sections,
                unsigned mask=OutputSchedule::databases) {
        this->sample(s,sections,mask,[&](int slot,const History& h) { write(slot,h,s.step); });
        if (thout && (mask&OutputSchedule::glstat)) {
            const database_detail::ThermalHistory h(this->m,s);
            const auto& t=h.temperature;
            *thout << std::setw(8) << std::int64_t(s.step.step) << ' ' << s.step.time << ' '
                   << t.low << ' ' << t.high << ' ' << t.mean() << ' '
                   << h.energy << ' ' << h.plastic_heat << '\n';
        }
        last=s.step;
    }

    void close() {
        if (!files[8].is_open()) return;
        if (thout) thout->close();
        for (int i=0;i<8;++i) files[i].close();
        files[8] << " Problem time       = " << last.time << "\n Problem cycle      = "
                 << std::int64_t(last.step) << "\n\n N o r m a l    t e r m i n a t i o n\n";
        files[8].close();
    }
};
} // namespace fhy
