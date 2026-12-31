#include "m14_foam_cases.hpp"
#include "m14_shell_cases.hpp"
#include "m14_deck_cases.hpp"
#include "m14_engineering_cases.hpp"
#include <cstdint>
#include <iostream>

int main() {
    try {
        m14_rubber::cases(false);
#ifdef FHY_HAS_CUDA
        if (fhy::structural_gpu_available()) m14_rubber::cases(true);
#endif
        m14_deck_cases();
        m14_shell_cases();
        m14_foam_cases();
        m14_engineering::cases<double>();
        m14_engineering::cases<float>();
        std::cout<<"M14 hyperelasticity, foams, laminates and brittle damage passed\n";
        return 0;
    } catch (const std::exception& err) {
        std::cerr<<err.what()<<'\n';
        return 1;
    }
}
