#include "m5_frontend.hpp"
#include "m5_solids.hpp"
#include "m5_rigid.hpp"
#include "m5_column.hpp"
#include <iostream>

int main() {
    try {
        test_m5_frontend();
        test_m5_solids();
        test_m5_rigid();
        test_m5_column();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "M5 failure: " << e.what() << '\n';
        return 1;
    }
}
