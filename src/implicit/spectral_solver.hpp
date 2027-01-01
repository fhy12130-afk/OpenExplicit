#pragma once

#include "spectral_config.hpp"
#include "eigen_solver.hpp"
#include "tangent_assembly.hpp"
#include "io/vtu_writer.hpp"
#include <complex>
#include <iomanip>
#include <limits>

namespace fhy {
namespace spectral {

using Vector=std::vector<double>;
using Complex=std::complex<double>;
using ComplexVector=std::vector<Complex>;

// Der Kiureghian correlation, including the repeated-mode limit. Use the
// smaller frequency on top so high-frequency ratios do not overflow.
inline double cqc_correlation(double wi,double wj,double zi,double zj) {
    if (!(wi>0 && wj>0 && zi>=0 && zj>=0 && std::isfinite(wi) && std::isfinite(wj) &&
          std::isfinite(zi) && std::isfinite(zj))) throw std::invalid_argument("Invalid modal data for CQC");
    if (wj>wi) { std::swap(wi,wj); std::swap(zi,zj); }
    if (wi==wj && zi==zj) return 1;
    if (!zi || !zj) return 0;
    const double r=wj/wi, r2=r*r, delta=(1-r)*(1+r);
    const double num=8*std::sqrt(zi*zj)*(zi+r*zj)*r*std::sqrt(r);
    const double den=delta*delta+4*zi*zj*r*(1+r2)+4*(zi*zi+zj*zj)*r2;
    const double rho=num/den;
    if (!std::isfinite(rho)) throw std::runtime_error("CQC coefficient overflow");
    return std::min(1.,rho);
}

inline double acceleration(const SpectralConfig& c,double frequency) {
    const auto& points=c.spectrum;
    if (points.empty() || !(frequency>0)) throw std::invalid_argument("Missing spectrum or zero frequency");
    const double x=c.period?1/frequency:frequency;
    if (x<=points.front().time) return points.front().value;
    if (x>=points.back().time) return points.back().value;
    const auto upper=std::upper_bound(points.begin(),points.end(),x,
        [](double value,TimePoint point) { return value<point.time; });
    const auto a=*(upper-1), b=*upper;
    // A spectrum may start at period zero or touch zero acceleration.
    // Interpolate each nonpositive axis linearly in that interval.
    const double t=c.interpolation!=2 && a.time>0 ?
        (std::log(x)-std::log(a.time))/(std::log(b.time)-std::log(a.time)) :
        (x-a.time)/(b.time-a.time);
    if (c.interpolation==0 && a.value>0 && b.value>0)
        return std::exp((1-t)*std::log(a.value)+t*std::log(b.value));
    return a.value+(b.value-a.value)*t;
}

struct Envelope {
    double srss=0,cqc=0;
};

struct ModalResponse {
    int mode;
    double frequency, period, gamma, mass, mass_ratio, sa, sd, shear;
};

// The modal displacements are signed. Project each mode to the physical DOF
// before combining, including translations of rigid and shared nodes.
struct ResponseSpectrum {
    std::vector<ModalResponse> rows;
    Vector lower;
    double total_mass=0, effective_mass_ratio=0;
    Envelope base_shear;

    Envelope combine(const Vector& v) const {
        if (v.size()!=rows.size()) throw std::invalid_argument("Modal response count mismatch");
        double diagonal=0, off=0;
        std::size_t k=0;
        for (std::size_t i=0;i<v.size();++i) {
            diagonal+=v[i]*v[i];
            for (std::size_t j=0;j<i;++j) off+=2*lower[k++]*v[i]*v[j];
        }
        if (!std::isfinite(diagonal+off)) throw std::runtime_error("Nonfinite modal combination");
        return {std::sqrt(diagonal),std::sqrt(std::max(0.,diagonal+off))};
    }

    ResponseSpectrum(const SpectralConfig& c,const std::vector<EigenMode>& modes,
                     const CsrMatrix& mass,const Vector& direction) {
        c.validate();
        if (c.last_mode>int(modes.size())) throw std::invalid_argument("MDMAX exceeds the available mode count");
        const auto excitation=mass.matvec(direction);
        total_mass=eigen_detail::inner(direction,excitation);
        if (!(total_mass>0 && std::isfinite(total_mass)))
            throw std::invalid_argument("No free mass along the spectrum direction");
        Vector shear;
        for (std::size_t i=0;i<modes.size();++i) {
            const auto& mode=modes[i];
            const int index=int(i)+1;
            if (index<c.first_mode || (c.last_mode && index>c.last_mode) ||
                mode.frequency<c.min_hz || (c.max_hz && mode.frequency>c.max_hz)) continue;
            if (!(mode.radians>0) || mode.shape.size()!=direction.size())
                throw std::invalid_argument("Spectrum requires positive modes with matching DOFs");
            const double gamma=eigen_detail::inner(mode.shape,excitation);
            const double sa=acceleration(c,mode.frequency), sd=sa/(mode.radians*mode.radians);
            effective_mass_ratio+=gamma*gamma/total_mass;
            if (std::abs(effective_mass_ratio-1.)<16*eigen_detail::eps) effective_mass_ratio=1.;
            for (const auto& r:rows)
                lower.push_back(cqc_correlation(mode.frequency,r.frequency,c.cqc_damping,c.cqc_damping));
            if (!std::isfinite(sd+effective_mass_ratio)) throw std::runtime_error("Spectrum overflow");
            shear.push_back(gamma*gamma*sa);
            rows.push_back({index,mode.frequency,mode.period,gamma,gamma*gamma,
                            effective_mass_ratio,sa,sd,shear.back()});
        }
        if (rows.empty()) throw std::runtime_error("No modes in the spectrum interval");
        base_shear=combine(shear);
    }
};

struct Peak {
    double displacement=0;
    int node=0;
    void include(int id,double value) {
        if (!node || value>displacement) { displacement=value; node=id; }
    }
};

inline void write_spectrum(const SpectralConfig& c,const ResponseSpectrum& r,const Peak& srss,const Peak& cqc) {
    const auto parent=std::filesystem::path(c.spectrum_out).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream out(c.spectrum_out);
    if (!out) throw std::runtime_error("Cannot create response spectrum JSON: "+c.spectrum_out);
    out.imbue(std::locale::classic());
    const auto& peak=c.cqc?cqc:srss;
    out<<std::setprecision(17)
       <<"{\n  \"combination\": \""<<(c.cqc?"CQC":"SRSS")<<"\",\n"
       <<"  \"direction\": ["<<c.direction[0]<<", "<<c.direction[1]<<", "<<c.direction[2]<<"],\n"
       <<"  \"cqc_damping\": "<<c.cqc_damping<<",\n"
       <<"  \"total_mass\": "<<r.total_mass<<",\n"
       <<"  \"effective_mass_ratio\": "<<r.effective_mass_ratio<<",\n"
       <<"  \"effective_mass_pct\": "<<100*r.effective_mass_ratio<<",\n"
       <<"  \"base_shear_srss\": "<<r.base_shear.srss<<",\n"
       <<"  \"base_shear_cqc\": "<<r.base_shear.cqc<<",\n"
       <<"  \"max_displacement\": "<<peak.displacement<<",\n"
       <<"  \"max_node_id\": "<<peak.node<<",\n"
       <<"  \"srss\": {\"max_displacement\": "<<srss.displacement<<", \"node_id\": "<<srss.node<<"},\n"
       <<"  \"cqc\": {\"max_displacement\": "<<cqc.displacement<<", \"node_id\": "<<cqc.node<<"},\n"
       <<"  \"modes\": [";
    bool first=true;
    for (const auto& row:r.rows) {
        if (!first) out<<',';
        first=false;
        out<<"\n    {\"mode\": "<<row.mode<<", \"freq_hz\": "<<row.frequency
           <<", \"period_s\": "<<row.period<<", \"participation_factor\": "<<row.gamma
           <<", \"effective_mass\": "<<row.mass<<", \"effective_mass_ratio\": "<<row.mass_ratio
           <<", \"sa_mps2\": "<<row.sa<<", \"sd_m\": "<<row.sd
           <<", \"base_shear\": "<<row.shear<<'}';
    }
    out<<"\n  ]\n}\n";
    out.close();
    if (!out) throw std::runtime_error("Could not write response spectrum JSON: "+c.spectrum_out);
}

// Dense complex LU with partial pivoting for small systems and nonclassical
// modal damping. No complex-symmetry assumption is made during elimination.
inline constexpr double harmonic_precision=16*std::numeric_limits<double>::epsilon();

inline ComplexVector solve_complex(ComplexVector a,ComplexVector b,Vector scale) {
    const std::size_t n=b.size();
    if (!n || a.size()/n!=n || a.size()%n || scale.size()!=n)
        throw std::invalid_argument("Invalid harmonic matrix");
    for (std::size_t k=0;k<n;++k) {
        std::size_t p=k;
        for (std::size_t i=k+1;i<n;++i)
            if (std::abs(a[i*n+k])>std::abs(a[p*n+k])) p=i;
        // Compare against the row before K and omega^2 M cancelled. At
        // exact resonance, the rounded frequency can leave a nonzero pivot.
        if (!(std::abs(a[p*n+k])>harmonic_precision*scale[p]))
            throw std::runtime_error("Singular harmonic dynamic stiffness");
        if (p!=k) {
            for (std::size_t j=k;j<n;++j) std::swap(a[k*n+j],a[p*n+j]);
            std::swap(b[k],b[p]);
            std::swap(scale[k],scale[p]);
        }
        for (std::size_t i=k+1;i<n;++i) {
            const auto factor=a[i*n+k]/a[k*n+k];
            if (factor==Complex{}) continue;
            for (std::size_t j=k+1;j<n;++j) a[i*n+j]-=factor*a[k*n+j];
            b[i]-=factor*b[k];
        }
    }
    for (std::size_t i=n;i--;) {
        for (std::size_t j=i+1;j<n;++j) b[i]-=a[i*n+j]*b[j];
        b[i]/=a[i*n+i];
        if (!std::isfinite(std::abs(b[i]))) throw std::runtime_error("Nonfinite harmonic response");
    }
    return b;
}

// For a prescribed common modal damping ratio, the physical matrix is
// C = sum_i (2 zeta omega_i) (M phi_i)(M phi_i)^T. Direct analysis requires
// a complete basis for this construction, even when NEIG truncates the FRF.
class HarmonicSystem {
    const CsrMatrix& k;
    const CsrMatrix& mass;
    const CsrMatrix& damping;
    const std::vector<EigenMode>& modes;
    Vector force, modal_force, diagonal, coupled, prescribed;
    bool direct;
    double alpha=0, beta=0;

    ComplexVector solve_direct(double omega) const {
        const std::size_t n=force.size();
        ComplexVector matrix(n*n);
        Vector scale(n);
        const auto add=[&](const CsrMatrix& m,Complex coefficient) {
            for (int i=0;i<m.n;++i) for (int j=m.row_ptr[i];j<m.row_ptr[i+1];++j) {
                matrix[i*n+m.col_idx[j]]+=coefficient*m.values[j];
                scale[i]+=std::abs(coefficient.real()*m.values[j]);
            }
        };
        add(k,{1,omega*beta});
        add(mass,{-omega*omega,omega*alpha});
        if (!prescribed.empty()) {
            for (std::size_t i=0;i<n*n;++i) matrix[i]+=Complex(0,omega*prescribed[i]);
        } else if (damping.n) add(damping,{0,omega});
        return solve_complex(std::move(matrix),ComplexVector(force.begin(),force.end()),std::move(scale));
    }

public:
    // zeta >= 0 prescribes a common ratio. Otherwise C is a general
    // projected damping matrix plus any uniform Rayleigh terms.
    HarmonicSystem(const CsrMatrix& stiffness,const CsrMatrix& m,const CsrMatrix& c,
                   const std::vector<EigenMode>& basis,const Vector& f,bool direct_method,double zeta,
                   double uniform_alpha=0,double uniform_beta=0)
        : k(stiffness),mass(m),damping(c),modes(basis),force(f),direct(direct_method) {
        const std::size_t n=f.size();
        if (zeta<0) { alpha=uniform_alpha; beta=uniform_beta; }
        if (!n || std::size_t(k.n)!=n || mass.n!=k.n || (c.n && c.n!=k.n) || modes.empty() ||
            !std::isfinite(zeta) || (zeta<0 && zeta!=-1) || alpha<0 || beta<0 ||
            !std::isfinite(alpha+beta))
            throw std::invalid_argument("Invalid harmonic system");
        for (const auto& mode:modes) if (mode.shape.size()!=n)
            throw std::invalid_argument("Harmonic basis size mismatch");
        if (direct) {
            if (n>ComplexVector{}.max_size()/n) throw std::length_error("Direct FRF dimension overflow");
            if (zeta<0) return;
            prescribed.resize(n*n);
            if (zeta==0) return;
            const auto extra=modes.size()==n ? std::vector<EigenMode>{} : solve_modal(k,mass,k.n);
            for (const auto& mode:extra.empty()?modes:extra) {
                const auto g=mass.matvec(mode.shape);
                for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j)
                    prescribed[i*n+j]+=2*zeta*mode.radians*g[i]*g[j];
            }
            return;
        }
        const auto size=modes.size();
        if (zeta<0 && c.n) coupled.resize(size*size);
        for (std::size_t i=0;i<size;++i) {
            const auto& mode=modes[i];
            modal_force.push_back(eigen_detail::inner(mode.shape,force));
            if (zeta>=0) diagonal.push_back(2*zeta*mode.radians);
            // 2 zeta_i omega_i = alpha + beta omega_i^2, including prestress
            // in the eigenvalue. No dense modal projection for global damping.
            else if (!c.n) diagonal.push_back(alpha+beta*mode.eigenvalue);
            else {
                const auto g=c.matvec(mode.shape);
                for (std::size_t j=0;j<size;++j)
                    coupled[j*size+i]=eigen_detail::inner(modes[j].shape,g);
                coupled[i*size+i]+=alpha+beta*mode.eigenvalue;
                diagonal.push_back(coupled[i*size+i]);
            }
        }
        // Classical Rayleigh damping is diagonal in the mass-normalized basis.
        // Retain the coupling when distinct part coefficients generate it.
        if (!coupled.empty()) {
            bool nonclassical=false;
            for (std::size_t i=0;i<size;++i) for (std::size_t j=0;j<i;++j) {
                const double scale=std::sqrt(std::abs(diagonal[i]*diagonal[j]));
                if (std::abs(coupled[i*size+j])>1.e-12*scale) nonclassical=true;
            }
            if (!nonclassical) coupled.clear();
        }
    }

    ComplexVector response(double freq_hz) const {
        const double omega=eigen_detail::two_pi*freq_hz;
        if (direct) return solve_direct(omega);
        const auto n=modes.size();
        ComplexVector amplitude(modal_force.begin(),modal_force.end());
        if (coupled.empty()) {
            for (std::size_t i=0;i<n;++i) {
                const Complex z(modes[i].eigenvalue-omega*omega,omega*diagonal[i]);
                if (!(std::abs(z)>harmonic_precision*(modes[i].eigenvalue+omega*omega)))
                    throw std::runtime_error("Singular resonance in harmonic response");
                amplitude[i]/=z;
            }
        } else {
            ComplexVector matrix(n*n);
            for (std::size_t i=0;i<n*n;++i) matrix[i]=Complex(0,omega*coupled[i]);
            Vector scale(n);
            for (std::size_t i=0;i<n;++i) {
                matrix[i*n+i]+=modes[i].eigenvalue-omega*omega;
                scale[i]=modes[i].eigenvalue+omega*omega;
            }
            amplitude=solve_complex(std::move(matrix),std::move(amplitude),std::move(scale));
        }
        ComplexVector result(force.size());
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<result.size();++j)
            result[j]+=modes[i].shape[j]*amplitude[i];
        return result;
    }
};

inline void write_frf(const SpectralConfig& c,const HarmonicSystem& system,const implicit_detail::DofMap& d) {
    std::ostringstream data;
    data.imbue(std::locale::classic());
    data<<std::setprecision(17)<<"freq_hz,re,im,mag,phase_deg\n";
    const double step=c.frf_points>1 ? (c.frf_max-c.frf_min)/(c.frf_points-1) : 0.;
    for (int i=0;i<c.frf_points;++i) {
        const double f=i==c.frf_points-1 ? c.frf_max : c.frf_min+i*step;
        const auto u=system.response(f);
        Complex best{};
        // Exclude rotations in radians from a maximum over translations.
        for (int node=0;node<d.body(0);++node) for (int axis=0;axis<3;++axis) {
            const auto& row=d.projection[d(node,axis)];
            Complex x{};
            for (int k=0;k<row.n;++k) x+=row.value[k]*u[row.col[k]];
            if (!std::isfinite(std::abs(x))) throw std::runtime_error("Nonfinite harmonic displacement");
            if (std::abs(x)>std::abs(best)) best=x;
        }
        data<<f<<','<<best.real()<<','<<best.imag()<<','<<std::abs(best)<<','
            <<std::arg(best)*360/eigen_detail::two_pi<<'\n';
    }
    const auto parent=std::filesystem::path(c.frf_out).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream out(c.frf_out);
    out<<data.str();
    out.close();
    if (!out) throw std::runtime_error("Cannot write FRF CSV: "+c.frf_out);
}

} // namespace spectral

namespace implicit_detail {

template<class T>
void run_spectral(structural_detail::Workspace<T>& w,const StructuralState<T>& s,const DofMap& d,
                  const CsrMatrix& k,const CsrMatrix& mass,const std::vector<EigenMode>& modes,
                  const std::array<Vector,6>& directions,const Entries& damping) {
    const auto& m=w.model;
    const auto& c=m.implicit.spectral;
    c.validate();
    Vector direction(d.count);
    for (int i=0;i<3;++i) eigen_detail::add(direction,c.direction[i],directions[i]);
    if (!c.spectrum.empty()) {
        const spectral::ResponseSpectrum rsa(c,modes,mass,direction);
        spectral::Peak peak_srss,peak_cqc;
        StructuralState<T> frame;
        if (!c.spectrum_vtu.empty()) frame=s;
        Vector values(rsa.rows.size());
        for (int i=0;i<d.body(0);++i) {
            V srss{},cqc{};
            for (int j=0;j<3;++j) {
                const auto& p=d.projection[d(i,j)];
                if (!p.n) continue;
                for (std::size_t r=0;r<values.size();++r) {
                    const auto& row=rsa.rows[r];
                    const auto& shape=modes[row.mode-1].shape;
                    double x=0;
                    for (int a=0;a<p.n;++a) x+=p.value[a]*shape[p.col[a]];
                    values[r]=row.gamma*row.sd*x;
                }
                const auto combined=rsa.combine(values);
                rigid::component(srss,j)=combined.srss;
                rigid::component(cqc,j)=combined.cqc;
            }
            const int id=i<d.ns ? vtu_detail::external_id(m.solid_node_ids,i) :
                                  vtu_detail::external_id(m.beam_node_ids,i-d.ns);
            peak_srss.include(id,std::hypot(srss.x,srss.y,srss.z));
            peak_cqc.include(id,std::hypot(cqc.x,cqc.y,cqc.z));
            if (!c.spectrum_vtu.empty()) {
                auto& u=i<d.ns ? frame.solid_u[i] : frame.beam_u[i-d.ns];
                auto& v=i<d.ns ? frame.solid_v[i] : frame.beam_v[i-d.ns];
                u=rigid::cast<T>(cqc);
                v={};
            }
        }
        spectral::write_spectrum(c,rsa,peak_srss,peak_cqc);
        if (!c.spectrum_vtu.empty()) {
            const auto parent=std::filesystem::path(c.spectrum_vtu).parent_path();
            if (!parent.empty()) std::filesystem::create_directories(parent);
            write_vtu(c.spectrum_vtu,m,frame);
        }
    }
    if (c.frf()) {
        // A deck load is a real harmonic amplitude sampled at the end of
        // the load ramp. Do not turn a constrained or cancelled load into
        // an unintended base excitation.
        const bool applied=!m.applied.nodes.empty() || !m.applied.faces.empty() ||
            !m.beam_load.empty() || !m.beam_torque.empty() || !m.solid.load_x.empty() ||
            !m.solid.load_y.empty() || !m.solid.load_z.empty() || !m.load_body_x.empty() ||
            !m.load_body_y.empty() || !m.load_body_z.empty() ||
            std::any_of(m.rigid_bodies.begin(),m.rigid_bodies.end(),[](const auto& b){ return !b.loads.empty(); });
        auto f=applied ? d.reduce(loads(d,w,s,m.cfg.tend)) : mass.matvec(direction);
        if (!applied) for (double& x:f) x=-x;
        if (std::none_of(f.begin(),f.end(),[](double x){return x!=0;}))
            throw std::invalid_argument("FRF excitation vanishes on all free DOFs");
        double global=m.cfg.damping;
        if (c.frf_damping<0 && !m.damping_global.empty()) {
            global=m.damping_global.front().value;
            for (auto p:m.damping_global) if (p.value!=global)
                throw std::invalid_argument("FRF requires time-invariant damping");
        }
        const bool damped=m.has_rayleigh() || global || !damping.empty();
        const double zeta=c.frf_damping>=0 || damped ? c.frf_damping : .05;
        // Part assembly already includes the common Rayleigh coefficients.
        // A uniform pair can instead be applied after modal projection.
        const bool parts=!m.part_rayleigh_alpha.empty() || !m.part_rayleigh_beta.empty();
        const auto matrix=!damping.empty() && zeta<0 ? d.matrix(damping) : CsrMatrix{};
        spectral::HarmonicSystem harmonic(k,mass,matrix,modes,f,c.frf_method=="direct",zeta,
                                          global+(parts?0:m.cfg.rayleigh_alpha),parts?0:m.cfg.rayleigh_beta);
        spectral::write_frf(c,harmonic,d);
    }
}

} // namespace implicit_detail
} // namespace fhy
