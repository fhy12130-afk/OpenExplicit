#pragma once
#include <stdexcept>

namespace fhy {
namespace implicit_detail {

// Trial configurations may invert a cell or collapse a frame or shell.
// This failure is recoverable by line search and adaptive step cutback.
struct InvalidGeometry : std::runtime_error {
    InvalidGeometry() : std::runtime_error("Invalid implicit trial element geometry") {}
};

} // namespace implicit_detail
} // namespace fhy
