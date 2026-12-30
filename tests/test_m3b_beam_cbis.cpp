#include "m3b_beam.hpp"
#include "m3b_cbis.hpp"

int main() {
    try {
        test_m3b_beam();
        test_m3b_cbis();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "M3b failure: " << e.what() << '\n';
        return 1;
    }
}
