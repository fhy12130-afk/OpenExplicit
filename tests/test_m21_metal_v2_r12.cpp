#include "m21_r12.hpp"

#ifdef FHY_ENABLE_METAL
#include "gpu/metal_backend.hpp"
#include "gpu/metal_driver.hpp"
#include "m17_shader_host.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#include "common/structural_checkpoint.hpp"

namespace m21 {
using namespace fhy;
using metal_detail::ShaderHost;

inline void check(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

inline void relative(double ref,double got,double rel,const std::string& label,double abs=0) {
    if (std::abs(got-ref)<=abs+std::abs(ref)*rel) return;
    std::ostringstream error;
    error<<label<<" expected "<<ref<<", got "<<got;
    throw std::runtime_error(error.str());
}

inline StructuralResult<float> solve(bool live,const StructuralModel<float>& m,
                                     const StructuralState<float>* s=nullptr) {
    check(metal_supports_structural(m),"Unsupported M21 structural model");
    return live ? solve_metal_structural_fp32(m,s) : metal_detail::structural<ShaderHost>(m,s,nullptr);
}
} // namespace m21

#include "m21_cscm.hpp"
#include "m21_mixed.hpp"
#include "m21_loads.hpp"
#endif

int main() {
    try {
        run_m21_r12(M21_CLI);
#ifdef FHY_ENABLE_METAL
        const bool available=fhy::metal_gpu_available();
        for (bool live:{false,true}) {
            if (live && !available) {
                const char* require=std::getenv("OPENEXPLICIT_REQUIRE_METAL");
                if (require && std::string(require)=="1")
                    throw std::runtime_error("OPENEXPLICIT_REQUIRE_METAL=1 but no Apple Silicon Metal GPU is available");
                std::cout<<"METAL_DEVICE_UNAVAILABLE_SKIP\n";
                break;
            }
            std::cout<<(live ? "Native Metal" : "ShaderHost")<<" M21\n";
            m21::load_tests::panel(live);
            m21::load_tests::follower(live);
            m21::load_tests::blast_clock(live);
            m21::load_tests::owners(live);
            m21::load_tests::wave(live);
            m21::load_tests::cli(live);
            m21::cscm(live);
            m21::mixed(live);
        }
#endif
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
