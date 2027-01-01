#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace fhy {

enum class KeywordSupport { Supported, CompatIgnored, UnsupportedBlocker };

struct DeckKeyword {
    std::string keyword, file;
    std::size_t line;
    KeywordSupport support;
    std::string reason;
};

struct DeckCheckReport {
    std::size_t raw_node_count = 0, raw_solid_count = 0, raw_beam_count = 0;
    std::size_t raw_shell_count = 0, raw_discrete_count = 0, raw_mass_count = 0;
    std::size_t raw_element_count = 0, part_count = 0, curve_count = 0;
    std::map<std::string,std::size_t> supported, compat_ignored;
    std::vector<DeckKeyword> keywords, unsupported_blockers;
    std::vector<std::string> files;
    std::string deck_format = "lsdyna";
};

namespace k_detail {

using Text = std::string_view;
struct DeckLocation { std::size_t file = 0, line = 0; };

inline Text rtrim(Text s) {
    while (!s.empty() && (s.back()==' ' || s.back()=='\t')) s.remove_suffix(1);
    return s;
}

inline Text trim(Text s) {
    while (!s.empty() && (s.front()==' ' || s.front()=='\t')) s.remove_prefix(1);
    return rtrim(s);
}

inline std::string uppercase(Text s) {
    std::string out(s);
    for (char& c : out) c = char(std::toupper(static_cast<unsigned char>(c)));
    return out;
}

inline bool name_char(char c) { return std::isalnum(static_cast<unsigned char>(c)) || c=='_'; }

struct Keyword {
    std::string name;
    bool heading = false, local = false;

    explicit Keyword(Text raw) : name(uppercase(raw)) {
        auto drop = [&](Text suffix) {
            if (name.size()<=suffix.size() ||
                name.compare(name.size()-suffix.size(),suffix.size(),suffix)!=0) return false;
            name.resize(name.size()-suffix.size());
            return true;
        };
        for (;;) {
            if (drop("_TITLE") || drop("_ID")) heading = true;
            else if (drop("_LOCAL")) local = true;
            else break;
        }
    }

    KeywordSupport support() const {
        static constexpr Text modeled[] = {
            "*KEYWORD","*TITLE","*END","*INCLUDE","*INCLUDE_PATH","*INCLUDE_PATH_RELATIVE",
            "*PARAMETER","*PARAMETER_EXPRESSION","*DELETE_PART","*DELETE_ELEMENT_SOLID",
            "*DELETE_ELEMENT_BEAM","*DELETE_ELEMENT_SHELL","*NODE","*ELEMENT_SOLID","*ELEMENT_SOLID_TET4",
            "*ELEMENT_BEAM","*PART","*SECTION_SOLID","*SECTION_BEAM","*HOURGLASS",
            "*ELEMENT_SHELL","*ELEMENT_SHELL_THICKNESS","*SECTION_SHELL","*CONTROL_SHELL",
            "*INTEGRATION_BEAM","*ELEMENT_DISCRETE","*SECTION_DISCRETE",
            "*ELEMENT_MASS","*ELEMENT_MASS_NODE_SET","*MAT_CABLE_DISCRETE_BEAM","*MAT_071",
            "*MAT_SPRING_ELASTIC","*MAT_S01","*MAT_DAMPER_VISCOUS","*MAT_S02",
            "*MAT_SPRING_ELASTOPLASTIC","*MAT_S03",
            "*MAT_SPRING_GENERAL_NONLINEAR","*MAT_S06","*MAT_SPRING_MAXWELL","*MAT_S07",
            "*MAT_SPRING_NONLINEAR_ELASTIC","*MAT_S04","*MAT_DAMPER_NONLINEAR_VISCOUS",
            "*MAT_S05","*MAT_SPRING_INELASTIC","*MAT_S08",
            "*MAT_ELASTIC","*MAT_001","*MAT_PLASTIC_KINEMATIC","*MAT_003",
            "*MAT_015","*MAT_JOHNSON_COOK","*MAT_005","*MAT_SOIL_AND_FOAM",
            "*MAT_173","*MAT_MOHR_COULOMB","*MAT_193","*MAT_DRUCKER_PRAGER",
            "*MAT_025","*MAT_GEOLOGIC_CAP_MODEL",
            "*MAT_027","*MAT_MOONEY-RIVLIN_RUBBER","*MAT_077_O","*MAT_OGDEN_RUBBER",
            "*MAT_063","*MAT_CRUSHABLE_FOAM","*MAT_057","*MAT_LOW_DENSITY_FOAM",
            "*MAT_096","*MAT_BRITTLE_DAMAGE","*MAT_054","*MAT_055",
            "*MAT_ENHANCED_COMPOSITE_DAMAGE","*PART_COMPOSITE",
            "*EOS_LINEAR_POLYNOMIAL","*EOS_GRUNEISEN","*EOS_TABULATED_COMPACTION",
            "*EOS_001","*EOS_004","*EOS_008","*EOS_1","*EOS_4","*EOS_8",
            "*MAT_024","*MAT_PIECEWISE_LINEAR_PLASTICITY","*MAT_159","*MAT_CSCM",
            "*MAT_159_CONCRETE","*MAT_CSCM_CONCRETE","*SET_SEGMENT","*SET_SEGMENT_LIST",
            "*LOAD_BLAST_ENHANCED","*LOAD_BLAST_SEGMENT","*LOAD_BLAST_SEGMENT_SET",
            "*LOAD_NODE_POINT","*LOAD_NODE_SET","*LOAD_SEGMENT","*LOAD_SEGMENT_SET",
            "*INITIAL_VELOCITY","*INITIAL_VELOCITY_GENERATION","*INITIAL_VELOCITY_NODE",
            "*DEFINE_BOX","*BOUNDARY_NON_REFLECTING",
            "*MAT_CONCRETE_DAMAGE_REL3","*MAT_072R3","*MAT_RIGID","*MAT_020","*MAT_ADD_EROSION",
            "*SET_NODE","*SET_NODE_LIST","*SET_PART","*SET_PART_LIST","*SET_BEAM","*SET_BEAM_LIST",
            "*SET_SHELL","*SET_SHELL_LIST","*SET_SOLID","*DEFINE_CURVE",
            "*BOUNDARY_SPC_SET","*BOUNDARY_SPC_NODE","*BOUNDARY_PRESCRIBED_MOTION_SET",
            "*BOUNDARY_PRESCRIBED_MOTION_NODE","*BOUNDARY_PRESCRIBED_MOTION_RIGID",
            "*DAMPING_FREQUENCY_RANGE","*DAMPING_PART_STIFFNESS","*FREQUENCY_DOMAIN_RESPONSE_SPECTRUM",
            "*DAMPING_GLOBAL","*LOAD_BODY_X","*LOAD_BODY_Y","*LOAD_BODY_Z","*LOAD_BODY_PARTS",
            "*CONTROL_IMPLICIT_GENERAL","*CONTROL_IMPLICIT_AUTO","*CONTROL_IMPLICIT_SOLUTION",
            "*CONTROL_IMPLICIT_DYNAMICS","*CONTROL_IMPLICIT_EIGENVALUE","*CONTROL_IMPLICIT_BUCKLE",
            "*CONTROL_SOLUTION","*CONTROL_THERMAL_SOLVER","*CONTROL_THERMAL_TIMESTEP",
            "*MAT_THERMAL_ISOTROPIC","*MAT_ADD_THERMAL_EXPANSION","*MAT_ADD_THERMAL_DEGRADATION",
            "*INITIAL_TEMPERATURE_NODE","*INITIAL_TEMPERATURE_SET",
            "*BOUNDARY_TEMPERATURE_NODE","*BOUNDARY_TEMPERATURE_SET",
            "*BOUNDARY_CONVECTION_SET","*BOUNDARY_RADIATION_SET",
            "*LOAD_THERMAL_CONSTANT_NODE","*LOAD_THERMAL_VARIABLE_NODE",
            "*CONTROL_PORE_FLUID","*MAT_ADD_PERMEABILITY",
            "*INITIAL_PORE_PRESSURE_SET","*BOUNDARY_PORE_PRESSURE_SET",
            "*LOAD_RIGID_BODY","*CONTROL_TIMESTEP","*CONTROL_TERMINATION","*CONTROL_BULK_VISCOSITY",
            "*CONSTRAINED_BEAM_IN_SOLID","*CONSTRAINED_NODAL_RIGID_BODY",
            "*CONSTRAINED_NODAL_RIGID_BODY_SPC","*CONSTRAINED_EXTRA_NODES_NODE",
            "*CONSTRAINED_EXTRA_NODES_SET","*CONSTRAINED_RIGID_BODIES",
            "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE","*CONTACT_SURFACE_TO_SURFACE",
            "*CONTACT_AUTOMATIC_NODES_TO_SURFACE","*CONTACT_NODES_TO_SURFACE",
            "*CONTACT_AUTOMATIC_SINGLE_SURFACE","*CONTACT_ERODING_SINGLE_SURFACE",
            "*CONTACT_ERODING_SURFACE_TO_SURFACE","*CONTACT_ERODING_NODES_TO_SURFACE",
            "*CONTACT_TIED_SURFACE_TO_SURFACE","*CONTACT_TIED_NODES_TO_SURFACE",
            "*CONTACT_TIED_SHELL_EDGE_TO_SURFACE","*DATABASE_CROSS_SECTION_PLANE",
            "*INITIAL_STRESS_SOLID","*INITIAL_STRESS_BEAM","*INITIAL_STRESS_SHELL",
            "*DATABASE_BINARY_D3PLOT","*INTERFACE_SPRINGBACK_LSDYNA","*SET_SOLID_LIST",
            "*DATABASE_GLSTAT","*DATABASE_MATSUM","*DATABASE_RCFORC","*DATABASE_SPCFORC",
            "*DATABASE_RBDOUT","*DATABASE_NODOUT","*DATABASE_SECFORC","*DATABASE_ELOUT",
            "*DATABASE_HISTORY_NODE","*DATABASE_HISTORY_NODE_SET",
            "*DATABASE_HISTORY_SOLID","*DATABASE_HISTORY_SOLID_SET",
            "*DATABASE_HISTORY_BEAM","*DATABASE_HISTORY_BEAM_SET",
            "*DATABASE_HISTORY_SHELL","*DATABASE_HISTORY_SHELL_SET",
        };
        static constexpr Text ignored[] = {
            "*DATABASE_TRHIST","*DATABASE_TRACER","*DATABASE_EXTENT_BINARY","*DATABASE_TPRINT",
            "*CONTROL_ENERGY","*CONTROL_OUTPUT",
            "*CONTROL_PARALLEL","*CONTROL_ACCURACY","*CONTROL_SOLID","*CONTROL_CONTACT"
        };
        for (Text k : modeled) if (name==k) return KeywordSupport::Supported;
        for (Text k : ignored) if (name==k) return KeywordSupport::CompatIgnored;
        if (name.find("*DATABASE_BINARY_")==0 ||
            name.find("*CONTROL_MPP_")==0)
            return KeywordSupport::CompatIgnored;
        return KeywordSupport::UnsupportedBlocker;
    }
};

using ParameterTable = std::unordered_map<std::string,double>;

struct Parameters {
    ParameterTable global;
    std::vector<ParameterTable> local;

    double value(Text token) const {
        if (!token.empty() && token.front()=='&') token.remove_prefix(1);
        const bool negative = !token.empty() && token.front()=='-';
        if (negative) token.remove_prefix(1);
        const auto name = uppercase(token);
        for (auto i=local.rbegin(); i!=local.rend(); ++i) {
            auto it = i->find(name);
            if (it!=i->end()) return negative ? -it->second : it->second;
        }
        auto it = global.find(name);
        if (it==global.end()) throw std::runtime_error("Undefined parameter &"+name);
        return negative ? -it->second : it->second;
    }

    // Numbers on LS-DYNA cards are looked up only after slicing the fields.
    // Textual substitution is reserved for strings such as include paths.
    std::string expand(Text s, bool title=false) const {
        std::string result;
        while (!s.empty()) {
            const auto pos = s.find('&');
            if (pos==Text::npos) { result.append(s); break; }
            result.append(s.substr(0,pos));
            // Titles also contain literal ampersands, e.g. K&C concrete.
            const bool literal=title && ((pos && name_char(s[pos-1])) || pos+1==s.size() ||
                (!name_char(s[pos+1]) && s[pos+1]!='-'));
            s.remove_prefix(pos+1);
            if (literal) { result+='&'; continue; }
            std::size_t n = !s.empty() && s.front()=='-' ? 1 : 0;
            while (n<s.size() && name_char(s[n])) ++n;
            std::ostringstream out;
            out << std::setprecision(std::numeric_limits<double>::max_digits10) << value(s.substr(0,n));
            result += out.str();
            s.remove_prefix(n);
        }
        return result;
    }

    void define(Text card, bool expression, bool scoped);
};

// Power associates to the right and binds more tightly than unary minus.
// strtod receives a bounded, null-terminated literal, never the card tail.
class Expression {
    Text rest;
    const Parameters& variables;

    bool take(Text op) {
        rest = trim(rest);
        if (rest.substr(0,op.size())!=op) return false;
        rest.remove_prefix(op.size());
        return true;
    }

    void expect(Text op) {
        if (!take(op)) throw std::runtime_error("Expected "+std::string(op)+" in parameter expression");
    }

    double atom() {
        if (take("(")) {
            const auto x = sum();
            expect(")");
            return x;
        }
        if (rest.empty()) throw std::runtime_error("Missing parameter operand");
        if (rest.front()=='.' || std::isdigit(static_cast<unsigned char>(rest.front()))) {
            std::size_t n=0;
            while (n<rest.size() && (rest[n]=='.' || std::isdigit(static_cast<unsigned char>(rest[n])))) ++n;
            std::string number(rest.substr(0,n));
            rest.remove_prefix(n);
            if (!rest.empty() && Text("eEdD").find(rest.front())!=Text::npos) {
                number += 'e';
                rest.remove_prefix(1);
                if (!rest.empty() && (rest.front()=='-' || rest.front()=='+')) {
                    number += rest.front();
                    rest.remove_prefix(1);
                }
                while (!rest.empty() && std::isdigit(static_cast<unsigned char>(rest.front()))) {
                    number += rest.front();
                    rest.remove_prefix(1);
                }
            }
            char* end = nullptr;
            const double x = std::strtod(number.c_str(),&end);
            if (*end || !std::isfinite(x)) throw std::runtime_error("Invalid number in parameter");
            return x;
        }
        const bool explicit_name = take("&");
        const bool negative = explicit_name && take("-");
        std::size_t n=0;
        while (n<rest.size() && name_char(rest[n])) ++n;
        if (!n) throw std::runtime_error("Invalid parameter operand");
        const auto name = uppercase(rest.substr(0,n));
        rest.remove_prefix(n);
        if (explicit_name || !take("(")) {
            const auto x = variables.value(name);
            return negative ? -x : x;
        }
        const double x = sum();
        if (name=="MIN" || name=="MAX" || name=="ATAN2") {
            expect(",");
            double y = sum();
            if (name=="ATAN2") { expect(")"); return std::atan2(x,y); }
            const auto combine = [&](double a, double b) { return name=="MIN" ? std::min(a,b) : std::max(a,b); };
            y = combine(x,y);
            while (take(",")) y = combine(y,sum());
            expect(")");
            return y;
        }
        expect(")");
        if (name=="SIN") return std::sin(x);
        if (name=="COS") return std::cos(x);
        if (name=="TAN") return std::tan(x);
        if (name=="ASIN") return std::asin(x);
        if (name=="ACOS") return std::acos(x);
        if (name=="ATAN") return std::atan(x);
        if (name=="SQRT") return std::sqrt(x);
        if (name=="ABS") return std::abs(x);
        if (name=="EXP") return std::exp(x);
        if (name=="LOG") return std::log(x);
        throw std::runtime_error("Unknown function "+name);
    }

    static double finite(double x) {
        if (!std::isfinite(x)) throw std::runtime_error("Nonfinite parameter expression");
        return x;
    }
    double unary() {
        if (take("-")) return -unary();
        if (take("+")) return unary();
        const auto x = finite(atom());
        return take("**") || take("^") ? finite(std::pow(x,unary())) : x;
    }
    double product() {
        double x = unary();
        for (;;) {
            if (take("*")) x = finite(x*unary());
            else if (take("/")) {
                const double y = unary();
                if (!y) throw std::runtime_error("Division by zero in parameter");
                x = finite(x/y);
            } else return x;
        }
    }
    double sum() {
        double x = product();
        for (;;) {
            if (take("+")) x = finite(x+product());
            else if (take("-")) x = finite(x-product());
            else return x;
        }
    }
public:
    Expression(Text s, const Parameters& p) : rest(s), variables(p) {}
    double evaluate() {
        const double x = sum();
        if (!trim(rest).empty()) throw std::runtime_error("Trailing input in parameter expression");
        return x;
    }
};

inline void Parameters::define(Text card, bool expression, bool scoped) {
    const auto assign = [&](Text field, Text rhs) {
        field = trim(field);
        if (field.empty() && trim(rhs).empty()) return;
        if (field.empty()) throw std::runtime_error("Expected parameter type and name");
        const char type = char(std::toupper(static_cast<unsigned char>(field.front())));
        const auto name = trim(field.substr(1));
        if ((type!='R' && type!='I') || name.empty() || !std::all_of(name.begin(),name.end(),name_char))
            throw std::runtime_error("Expected R or I parameter and name");
        const double x = Expression(rhs,*this).evaluate();
        (scoped ? local.back() : global)[uppercase(name)] = type=='I' ? std::trunc(x) : x;
    };
    if (expression) {
        // A comma inside e.g. atan2(y,x) must not split a fixed-field card.
        const auto p = card.find_first_of(",=(");
        if (p!=Text::npos && card[p]!='(') assign(card.substr(0,p),card.substr(p+1));
        else if (card.size()>10 && trim(card.substr(0,10)).find_first_of("()+-*/^&")==Text::npos)
            assign(card.substr(0,10),card.substr(10));
        else {
            const Text body = trim(trim(card).substr(1));
            const auto sep = body.find_first_of(" \t");
            if (sep==Text::npos) throw std::runtime_error("Missing parameter expression");
            const Text rhs = body.substr(sep);
            assign(card.substr(0,card.size()-rhs.size()),rhs);
        }
    } else if (card.find(',')!=Text::npos) {
        while (!trim(card).empty()) {
            const auto p = card.find(',');
            if (p==Text::npos) throw std::runtime_error("Missing parameter value");
            const auto field = card.substr(0,p);
            card.remove_prefix(p+1);
            const auto q = card.find(',');
            assign(field,card.substr(0,q));
            if (q==Text::npos) break;
            card.remove_prefix(q+1);
        }
    } else {
        while (!trim(card).empty()) {
            if (card.size()<=10) throw std::runtime_error("Missing fixed-width parameter value");
            assign(card.substr(0,10),card.substr(10,10));
            card.remove_prefix(std::min<std::size_t>(20,card.size()));
        }
    }
}

// A frame owns its stream and its local parameter scope. Only active files
// participate in cycle detection, so a file may be included again later.
class DeckSource {
    using Path = std::filesystem::path;
    struct File {
        std::size_t id, line = 0;
        bool more_includes = false;
        Path canonical;
        std::vector<char> buffer;
        std::ifstream input;
        File(std::size_t index, const Path& path)
            : id(index), canonical(std::filesystem::canonical(path)), buffer(1<<16) {
            input.rdbuf()->pubsetbuf(buffer.data(),std::streamsize(buffer.size()));
            input.open(path,std::ios::binary);
            if (!input) throw std::runtime_error("Cannot open deck: "+path.string());
        }
    };
    std::vector<std::unique_ptr<File>> stack;
    std::vector<Path> search;
    void open(Path path) {
        path = path.lexically_normal();
        path.make_preferred();
        auto child = std::make_unique<File>(files.size(),path);
        for (const auto& file : stack)
            if (child->canonical==file->canonical || std::filesystem::equivalent(child->canonical,file->canonical))
                throw std::runtime_error("Include cycle at "+path.string());
        stack.push_back(std::move(child));
        variables.local.emplace_back();
        files.push_back(path.string());
    }
    Path resolve(Text value) const {
        value = trim(value);
        if (value.size()>=2 && (value.front()=='"' || value.front()=='\'') && value.front()==value.back())
            value = trim(value.substr(1,value.size()-2));
        if (value.empty()) throw std::runtime_error("Missing include path");
        return variables.expand(value);
    }

public:
    std::vector<std::string> files;
    Parameters variables;
    explicit DeckSource(const std::string& path) { open(path); }

    bool close() {
        stack.pop_back();
        variables.local.pop_back();
        return !stack.empty();
    }
    bool read(std::string& line, DeckLocation& where) {
        while (!stack.empty()) {
            auto& f = *stack.back();
            if (std::getline(f.input,line)) {
                where = {f.id,++f.line};
                if (!line.empty() && line.back()=='\r') line.pop_back();
                if (f.line==1 && line.compare(0,3,"\xef\xbb\xbf")==0) line.erase(0,3);
                return true;
            }
            if (f.input.bad()) throw std::runtime_error("Read failed");
            close();
        }
        line.clear();
        return false;
    }
    void add_path(Text line, DeckLocation where, bool relative) {
        const Path dir = resolve(line);
        const auto base = Path(files[where.file]).parent_path();
        search.push_back(base/dir);
        if (!relative && !dir.is_absolute() && base!=Path(files.front()).parent_path())
            search.push_back(Path(files.front()).parent_path()/dir);
    }
    void include(Text line, DeckLocation where) {
        const auto name = resolve(line);
        stack.back()->more_includes = true;
        auto path = Path(files[where.file]).parent_path()/name;
        if (std::filesystem::is_regular_file(path)) { open(path); return; }
        for (const auto& dir : search) {
            path = dir/name;
            if (std::filesystem::is_regular_file(path)) { open(path); return; }
        }
        throw std::runtime_error("Cannot open include: "+name.string());
    }
    bool continuation(const std::string& line, DeckLocation where) {
        auto& frame = *stack.back();
        if (line.front()=='*') frame.more_includes = false;
        if (!frame.more_includes) return false;
        include(line,where);
        return true;
    }
};

} // namespace k_detail
} // namespace fhy
