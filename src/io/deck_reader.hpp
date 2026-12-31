#pragma once

#include "abaqus_reader.hpp"
#include "gmsh_reader.hpp"
#include "k_reader.hpp"

namespace fhy {

// Preserve the original keyword reader for .key, .dyn, extensionless
// inputs and custom LS-DYNA extensions used in existing workflows.
inline std::string deck_format(const std::string& path) {
    const auto ext=k_detail::uppercase(std::filesystem::path(path).extension().string());
    if (ext==".INP") return "abaqus";
    if (ext==".MSH") return "gmsh";
    return "lsdyna";
}

inline DeckCheckReport check_deck(const std::string& path,const std::string& config={}) {
    const auto format=deck_format(path);
    if (format=="abaqus") return check_abaqus_deck(path);
    if (format=="gmsh") return check_gmsh_deck(path,config);
    return check_k_deck(path);
}

enum class DeckPurpose { Solve, Inspect };

template<class T>
StructuralModel<T> load_deck(const std::string& path,DeckInfo* info=nullptr,
                              const std::string& config={},DeckPurpose purpose=DeckPurpose::Solve) {
    const auto format=deck_format(path);
    if (format=="abaqus") return load_abaqus_deck<T>(path,info);
    if (format=="gmsh") {
        if (config.empty() && purpose==DeckPurpose::Solve)
            throw std::invalid_argument("Solving a Gmsh mesh requires --gmsh-config [FILE.json]");
        return load_gmsh_deck<T>(path,info,config);
    }
    if (purpose==DeckPurpose::Inspect) return k_detail::Reader<T>(path,true).run(info);
    return load_k_deck<T>(path,info);
}

} // namespace fhy
