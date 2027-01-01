#pragma once

#include "k_reader.hpp"

namespace fhy::abaqus_detail {

using k_detail::DeckLocation;
using k_detail::Text;
using k_detail::trim;
using k_detail::uppercase;
using Fields = std::vector<std::string>;

inline void require(bool valid, Text message) {
    if (!valid) throw std::runtime_error(std::string(message));
}

inline std::string unquote(Text s) {
    s=trim(s);
    if (s.size()>=2 && (s.front()=='"' || s.front()=='\'') && s.back()==s.front())
        s=s.substr(1,s.size()-2);
    return std::string(s);
}

// Retain interior empty fields (notably the blank stable time increment).
inline Fields split(Text s) {
    Fields result;
    while (!s.empty()) {
        std::size_t p=0;
        char quote=0;
        for (;p<s.size();++p) {
            const char c=s[p];
            if (quote) {
                if (c==quote) quote=0;
            } else if (c=='"' || c=='\'') quote=c;
            else if (c==',') break;
        }
        require(!quote,"Unmatched quote in input");
        result.push_back(unquote(s.substr(0,p)));
        s.remove_prefix(std::min(s.size(),p+1));
    }
    while (!result.empty() && result.back().empty()) result.pop_back();
    return result;
}

inline double real(Text s) {
    double value=0;
    if (s.empty() || s.front()=='&' || !k_detail::number(s,value))
        throw std::runtime_error("Invalid number '"+std::string(s)+"'");
    return value;
}

inline int positive(Text s) {
    const int i=k_detail::integer(real(s));
    require(i>0,"Expected a positive integer");
    return i;
}

inline double field(const Fields& row,std::size_t i,double fallback=0) {
    return i>=row.size() || row[i].empty() ? fallback : real(row[i]);
}

struct Row {
    DeckLocation source;
    std::string data;
};

struct Block {
    DeckLocation source;
    std::string key;
    std::map<std::string,std::string> options;
    std::vector<Row> rows;

    std::string option(const std::string& name,const std::string& fallback={}) const {
        const auto i=options.find(name);
        return i==options.end() ? fallback : uppercase(i->second);
    }
    std::string need(const std::string& name) const {
        const auto value=option(name);
        require(!value.empty(),"Missing "+name+" on "+key);
        return value;
    }
    Fields row(std::size_t i=0) const {
        require(i<rows.size(),"Missing data for "+key);
        return split(rows[i].data);
    }
};

enum class Kind { Solid, Shell, Beam, Truss, Mass };
struct Type {
    Kind kind;
    int count;
    SolidForm form=SolidForm::Hex8_1Pt;
};

inline const std::map<std::string,Type>& types() {
    static const std::map<std::string,Type> map={
        {"C3D8R",{Kind::Solid,8}},{"C3D8",{Kind::Solid,8,SolidForm::Hex8_8Pt}},
        {"C3D8I",{Kind::Solid,8,SolidForm::Hex8_8Pt}},
        {"DC3D8",{Kind::Solid,8,SolidForm::Hex8_8Pt}},
        {"C3D8T",{Kind::Solid,8,SolidForm::Hex8_8Pt}},{"C3D8RT",{Kind::Solid,8}},
        {"DC3D4",{Kind::Solid,4,SolidForm::Tet4_NodalPressure}},
        {"C3D4T",{Kind::Solid,4,SolidForm::Tet4_NodalPressure}},
        {"DC3D6",{Kind::Solid,6,SolidForm::Wedge6_2Pt}},
        {"C3D6T",{Kind::Solid,6,SolidForm::Wedge6_2Pt}},
        {"C3D4",{Kind::Solid,4,SolidForm::Tet4_NodalPressure}},
        {"C3D6",{Kind::Solid,6,SolidForm::Wedge6_2Pt}},
        {"S4R",{Kind::Shell,4}},{"S4",{Kind::Shell,4}},{"S3",{Kind::Shell,3}},
        {"S3R",{Kind::Shell,3}},{"B31",{Kind::Beam,2}},{"T3D2",{Kind::Truss,2}},
        {"MASS",{Kind::Mass,1}}
    };
    return map;
}

inline bool thermal_step(const std::string& k) {
    return k=="*HEAT TRANSFER" || k=="*COUPLED TEMPERATURE-DISPLACEMENT";
}

inline bool analysis(const std::string& k) {
    return k=="*STATIC" || k=="*DYNAMIC" || k=="*FREQUENCY" || k=="*BUCKLE" || thermal_step(k);
}

inline bool property(const std::string& k) {
    return k=="*ELASTIC" || k=="*PLASTIC" || k=="*DENSITY" || k=="*HYPERELASTIC" ||
           k=="*EXPANSION" || k=="*CONDUCTIVITY" || k=="*SPECIFIC HEAT" || k=="*DAMPING";
}

// Classify the entire input before resolving any connectivity. A missing
// material on an unsupported element must not mask the actual blocker.
class Input {
    k_detail::DeckSource source;
    int steps=0, gravity_vectors=0;
    bool in_step=false,can_preload=false,has_procedure=false,frequency=false;
    bool multiple=false,riks=false,heat_only=false,coupled=false;
    bool gravity_active=false;
    std::string gravity_target;
    std::map<std::string,std::string> operations;

    // A trailing comma can also stand for an omitted optional field.
    // Continue incomplete records, but leave e.g. successive 2D nodes
    // and lists of set members on their own source lines.
    static bool continues(const Block& b,const std::string& next) {
        if (b.rows.empty() || b.rows.back().data.back()!=',') return false;
        const auto& k=b.key;
        const auto& previous=b.rows.back().data;
        if (k=="*ELEMENT") {
            const auto type=types().find(b.option("TYPE"));
            return type!=types().end() && int(split(previous).size())<=type->second.count;
        }
        if (k=="*ELASTIC" || k=="*SHELL SECTION" || k=="*STATIC" || k=="*DYNAMIC" ||
            k=="*HYPERELASTIC" || thermal_step(k)) return true;
        if (k=="*NODE" || k=="*INSTANCE" || k=="*BEAM SECTION" || k=="*BOUNDARY" ||
            k=="*CLOAD" || k=="*DLOAD" || k=="*PLASTIC" || k=="*INITIAL CONDITIONS") {
            const auto f=split(previous);
            if (k=="*NODE") return f.size()<3 || (f.size()==3 && split(next).size()==1);
            if (k=="*INSTANCE") return f.size()!=3 && f.size()<7;
            if (k=="*BEAM SECTION") {
                const auto shape=b.option("SECTION");
                const std::size_t width=shape=="CIRC"?1:shape=="RECT"?2:shape=="BOX"?6:7;
                return f.size()<(b.rows.size()==1 ? width : 3);
            }
            if (k=="*BOUNDARY") return f.size()<2 || (f.size()<4 && split(next).size()==1);
            if (k=="*INITIAL CONDITIONS" && b.option("TYPE")=="TEMPERATURE") return f.size()<2;
            if (k=="*PLASTIC") return f.size()<2;
            if (k=="*DLOAD" && f.size()>=2 && uppercase(f[1])=="GRAV") return f.size()<6;
            return f.size()<3;
        }
        return false;
    }

    std::string expand(std::string line) const {
        std::size_t start=0;
        while ((start=line.find('<',start))!=std::string::npos) {
            const auto end=line.find('>',start+1);
            require(end!=std::string::npos,"Missing '>' in parameter reference");
            const auto name=trim(Text(line).substr(start+1,end-start-1));
            std::ostringstream value;
            value<<std::setprecision(std::numeric_limits<double>::max_digits10)<<source.variables.value(name);
            line.replace(start,end-start+1,value.str());
            start+=value.str().size();
        }
        return line;
    }

    void parameter(const std::string& line) {
        for (const auto& entry:split(line)) {
            const auto pos=entry.find('=');
            require(pos!=std::string::npos,"Expected name=value in *PARAMETER");
            const auto name=uppercase(trim(Text(entry).substr(0,pos)));
            require(!name.empty() && std::all_of(name.begin(),name.end(),k_detail::name_char),
                    "Invalid parameter name");
            source.variables.global[name]=real(trim(Text(entry).substr(pos+1)));
        }
    }

    bool read(std::string& line,DeckLocation& loc) {
        while (source.read(line,loc)) {
            line=std::string(trim(line));
            if (!line.empty() && line.compare(0,2,"**")!=0) return true;
        }
        return false;
    }

    void record(const Block& b,KeywordSupport support,const std::string& reason={}) {
        report.keywords.push_back({b.key,source.files.at(b.source.file),b.source.line,support,reason});
        if (support==KeywordSupport::UnsupportedBlocker)
            report.unsupported_blockers.push_back(report.keywords.back());
        else ++(support==KeywordSupport::Supported ? report.supported : report.compat_ignored)[b.key];
    }

    std::string blocker(const Block& b) {
        static const std::map<std::string,std::set<std::string>> allowed={
            {"*HEADING",{}},{"*PART",{"NAME"}},{"*ASSEMBLY",{"NAME"}},{"*INSTANCE",{"NAME","PART"}},
            {"*END PART",{}},{"*END INSTANCE",{}},{"*END ASSEMBLY",{}},{"*END STEP",{}},
            {"*NODE",{"NSET","SYSTEM"}},{"*ELEMENT",{"TYPE","ELSET"}},
            {"*ELSET",{"ELSET","INSTANCE","GENERATE","UNSORTED","INTERNAL"}},
            {"*NSET",{"NSET","INSTANCE","GENERATE","UNSORTED","INTERNAL"}},
            {"*MATERIAL",{"NAME"}},{"*DENSITY",{}},{"*ELASTIC",{"TYPE"}},{"*PLASTIC",{"HARDENING"}},
            {"*SOLID SECTION",{"ELSET","MATERIAL"}},{"*SHELL SECTION",{"ELSET","MATERIAL"}},
            {"*BEAM SECTION",{"ELSET","MATERIAL","SECTION"}},{"*MASS",{"ELSET","TYPE"}},
            {"*HYPERELASTIC",{"NEO HOOKE","MOONEY-RIVLIN","OGDEN","N"}},
            {"*EXPANSION",{"TYPE"}},{"*CONDUCTIVITY",{"TYPE"}},{"*SPECIFIC HEAT",{}},
            {"*DAMPING",{"ALPHA","BETA"}},{"*HEAT TRANSFER",{}},{"*COUPLED TEMPERATURE-DISPLACEMENT",{}},
            {"*SURFACE",{"NAME","TYPE"}},{"*TIE",{"NAME"}},{"*CONTACT PAIR",{"INTERACTION","TYPE"}},
            {"*SURFACE INTERACTION",{"NAME"}},{"*FRICTION",{}},
            {"*AMPLITUDE",{"NAME","DEFINITION","TIME"}},{"*BOUNDARY",{"TYPE","AMPLITUDE","OP"}},
            {"*CLOAD",{"AMPLITUDE","OP"}},{"*DLOAD",{"AMPLITUDE","OP"}},{"*INITIAL CONDITIONS",{"TYPE"}},
            {"*TEMPERATURE",{"AMPLITUDE"}},
            {"*STEP",{"NAME","NLGEOM","INC","PERTURBATION"}},{"*STATIC",{"DIRECT","RIKS"}},
            {"*DYNAMIC",{"EXPLICIT","DIRECT USER CONTROL","DIRECT","ALPHA"}},
            {"*FREQUENCY",{"EIGENSOLVER","NORMALIZATION"}},{"*BUCKLE",{"EIGENSOLVER"}}
        };
        const auto& k=b.key;
        const auto options=allowed.find(k);
        if (options==allowed.end()) return "Unsupported Abaqus physics keyword "+k;
        const auto type=b.option("TYPE");
        if (k=="*ELEMENT") {
            if (!types().count(b.need("TYPE"))) return "Unsupported element type "+type;
            if (type.compare(0,4,"DC3D")==0 && !heat_only)
                return "Diffusion elements require *HEAT TRANSFER";
            if (type.compare(0,3,"C3D")==0 && type.back()=='T' && !coupled)
                return "Coupled elements require *COUPLED TEMPERATURE-DISPLACEMENT";
        }
        if (k=="*STEP") {
            if (in_step || (!steps && has_procedure)) return "Unexpected or nested step";
            in_step=true;
            operations.clear();
            gravity_vectors=0;
            has_procedure=false;
            frequency=false;
            if (++steps>2) return "At most two analysis steps are supported";
            if (steps==2 && !can_preload) return "A two-step analysis requires an initial *STATIC preload";
        } else if (k=="*END STEP") {
            if (!in_step) return "Unexpected end of step";
            in_step=false;
            if (!has_procedure) return "Missing step procedure";
        } else if (analysis(k)) {
            if (has_procedure || (steps && !in_step)) return "Expected one procedure per step";
            has_procedure=true;
            can_preload=k=="*STATIC" && !b.options.count("RIKS");
            frequency=k=="*FREQUENCY";
            if (steps==2 && !frequency && !(k=="*STATIC" && b.options.count("RIKS")) &&
                !(k=="*DYNAMIC" && b.options.count("EXPLICIT")))
                return "After *STATIC use *DYNAMIC, EXPLICIT, *FREQUENCY or *STATIC, RIKS";
        }
        for (const auto& entry:b.options)
            if (!options->second.count(entry.first)) return "Unsupported "+k+" option "+entry.first;
        if (heat_only && (k=="*CLOAD" || k=="*DLOAD" || k=="*CONTACT PAIR" || k=="*TIE" ||
                          (k=="*INITIAL CONDITIONS" && type=="VELOCITY")))
            return "Mechanical loading or constraints are incompatible with *HEAT TRANSFER";
        if (k=="*TEMPERATURE" && (frequency || riks || (steps && (!in_step || !has_procedure))))
            return "Prescribed temperature requires a compatible analysis procedure";
        if (k=="*INITIAL CONDITIONS" && type=="TEMPERATURE" && riks)
            return "Riks requires a mechanical analysis";
        if (k=="*INITIAL CONDITIONS" && type=="VELOCITY" && multiple)
            return "Initial velocities are incompatible with static preload";
        if (k=="*BOUNDARY" || k=="*CLOAD" || k=="*DLOAD") {
            if (steps && (!in_step || !has_procedure)) return "Action outside an analysis procedure";
            if (frequency && k!="*BOUNDARY") return "Loads cannot be changed in a frequency extraction";
            const auto op=b.option("OP","MOD");
            if (op!="NEW" && op!="MOD") return "Unsupported load or boundary operation "+op;
            const auto operation=operations.emplace(k,op);
            if (operation.first->second!=op) return "Inconsistent OP for "+k+" in one step";
            if (k=="*DLOAD" && operation.second && op=="NEW") gravity_active=false;
        }
        if (k=="*HYPERELASTIC") {
            const auto count=b.options.count("NEO HOOKE")+b.options.count("MOONEY-RIVLIN")+b.options.count("OGDEN");
            if (count!=1 || b.rows.empty()) return "Expected direct Neo Hooke, Mooney-Rivlin or Ogden parameters";
            if (b.options.count("N") && (!b.options.count("OGDEN") || positive(b.need("N"))>3))
                return "Only Ogden N=1..3 is supported";
        }
        if (k=="*SURFACE" && !type.empty() && type!="NODE" && type!="ELEMENT")
            return "Expected element or node surface";
        if (k=="*SURFACE") for (const auto& row:b.rows) {
            const auto f=split(row.data);
            if (type=="NODE") {
                if (f.size()>2 || field(f,1,1)!=1) return "Only unit node surface weights are supported";
            } else {
                const auto label=f.size()==2?uppercase(f[1]):std::string{};
                if (label!="SPOS" && label!="SNEG" &&
                    !(label.size()==2 && label[0]=='S' && label[1]>='1' && label[1]<='6'))
                    return "Expected solid S1..S6 or shell SPOS/SNEG";
            }
        }
        if (k=="*SURFACE INTERACTION" && !b.rows.empty() &&
            (b.rows.size()!=1 || b.row().size()!=1 || field(b.row(),0)!=1))
            return "Only default unit surface thickness is supported";
        if (k=="*CONTACT PAIR" && (b.option("INTERACTION").empty() || b.rows.empty() ||
            (!type.empty() && type!="SURFACE TO SURFACE" && type!="NODE TO SURFACE")))
            return "Expected a named interaction and a node-to-surface or surface-to-surface pair";
        if ((k=="*CONTACT PAIR" || k=="*TIE") && steps>1)
            return "Changing contact topology between steps is unsupported";
        if (k=="*FRICTION" && (b.rows.size()!=1 || b.row().size()!=1))
            return "Only constant isotropic Coulomb friction is supported";
        if (k=="*EXPANSION" || k=="*CONDUCTIVITY" || k=="*SPECIFIC HEAT") {
            if (!type.empty() && type!="ISO" && type!="ISOTROPIC") return "Expected isotropic thermal property";
            if (b.rows.size()!=1 || b.row().size()!=1) return "Only constant thermal properties are supported";
        }
        if (k=="*DAMPING" && (!b.rows.empty() || b.options.empty()))
            return "Expected constant ALPHA and/or BETA";
        if (k=="*NODE" && b.option("SYSTEM","R")!="R") return "Only Cartesian nodal coordinates are supported";
        if (k=="*ELASTIC" && b.option("TYPE","ISOTROPIC")!="ISOTROPIC") return "Expected isotropic elasticity";
        if (k=="*PLASTIC" && b.option("HARDENING","ISOTROPIC")!="ISOTROPIC") return "Expected isotropic hardening";
        if (k=="*MASS" && b.option("TYPE","ISOTROPIC")!="ISOTROPIC") return "Expected isotropic point mass";
        if (k=="*BOUNDARY" && !type.empty() && type!="VELOCITY" && type!="DISPLACEMENT")
            return "Unsupported boundary type "+type;
        if (k=="*INITIAL CONDITIONS" && (steps || (type!="VELOCITY" && type!="TEMPERATURE") || b.rows.empty()))
            return "Expected initial velocities or temperatures before the first step";
        if (k=="*BEAM SECTION") {
            const auto shape=b.need("SECTION");
            if (shape!="RECT" && shape!="CIRC" && shape!="BOX" && shape!="I")
                return "Unsupported beam section "+shape;
        }
        if (k=="*AMPLITUDE") {
            const auto def=b.option("DEFINITION","TABULAR");
            if (def!="TABULAR" && def!="SMOOTH STEP") return "Unsupported amplitude definition "+def;
            const auto time=b.option("TIME","STEP TIME");
            if (time!="STEP TIME" && time!="TOTAL TIME") return "Unsupported amplitude time basis "+time;
        }
        if (k=="*DENSITY" || k=="*ELASTIC" || k=="*PLASTIC") {
            if (k!="*PLASTIC" && b.rows.size()>1) return "Temperature-dependent material data are unsupported";
            for (const auto& row:b.rows)
                if (split(row.data).size()>(k=="*DENSITY" ? 1u : 2u))
                    return "Temperature and field-dependent material data are unsupported";
        }
        if (k=="*DLOAD" || k=="*BOUNDARY") for (const auto& row:b.rows) {
            const auto f=split(row.data);
            if (f.size()<2) continue;
            const auto name=uppercase(f[1]);
            if (k=="*DLOAD") {
                if (name=="GRAV") {
                    if (++gravity_vectors>1) return "Only one GRAV vector per step is supported";
                    const auto target=uppercase(f[0]);
                    if (gravity_active && gravity_target!=target)
                        return "Changing a GRAV region requires OP=NEW";
                    gravity_target=target;
                    gravity_active=true;
                }
                if (name!="GRAV" && name!="P" && !(name.size()==2 && name[0]=='P' && name[1]>='1' && name[1]<='6'))
                    return "Unsupported distributed load "+name;
            } else if (heat_only && name!="11") return "Only temperature DOF 11 is active in heat transfer";
            else if (name=="11" && !heat_only && !coupled) return "Temperature DOF 11 requires a thermal procedure";
            else if (riks && field(f,3)!=0) return "Riks requires homogeneous displacement constraints";
            else if (frequency && field(f,3)!=0) return "Frequency extraction requires homogeneous increments";
            else if (multiple && steps<2 && type=="VELOCITY" && field(f,3)!=0)
                return "Static preload cannot prescribe nonzero velocity";
            else if (!name.empty() && std::isalpha(static_cast<unsigned char>(name.front())) &&
                       name!="PINNED" && name!="ENCASTRE" && name!="XSYMM" && name!="YSYMM" && name!="ZSYMM")
                return "Unsupported boundary preset "+name;
        }
        return {};
    }

    void classify(const Block& b) {
        static const std::set<std::string> ignored={
            "*OUTPUT","*NODE OUTPUT","*ELEMENT OUTPUT","*HISTORY OUTPUT","*RESTART","*PREPRINT",
            "*NODE PRINT","*EL PRINT","*FILE OUTPUT","*ENERGY OUTPUT"
        };
        if (ignored.count(b.key)) {
            if (b.key=="*RESTART" && b.options.count("READ"))
                record(b,KeywordSupport::UnsupportedBlocker,"Cannot import Abaqus restart state");
            else record(b,KeywordSupport::CompatIgnored,"Output controls are not imported");
        } else if (b.key=="*SYSTEM") {
            if (!b.rows.empty() || !b.options.empty())
                record(b,KeywordSupport::UnsupportedBlocker,"Transformed nodal coordinate system");
            else record(b,KeywordSupport::CompatIgnored,"Reset to global Cartesian coordinates");
        } else {
            const auto reason=blocker(b);
            record(b,reason.empty()?KeywordSupport::Supported:KeywordSupport::UnsupportedBlocker,reason);
        }
    }

public:
    DeckLocation where{};
    std::vector<Block> blocks;
    DeckCheckReport report;
    explicit Input(const std::string& path):source(path) { report.deck_format="abaqus"; }
    bool chained() const { return multiple; }

    std::runtime_error error(const std::exception& e) const {
        return std::runtime_error(source.files.at(where.file)+":"+std::to_string(where.line)+": "+e.what());
    }

    void parse() {
        std::string line;
        bool defining=false;
        while (read(line,where)) {
            if (line.front()!='*') {
                if (defining) { parameter(expand(line)); continue; }
                require(!blocks.empty(),"Expected an Abaqus keyword");
                auto& b=blocks.back();
                if (b.key!="*HEADING") line=expand(std::move(line));
                if (continues(b,line)) b.rows.back().data+=line;
                else b.rows.push_back({where,std::move(line)});
                continue;
            }
            while (line.back()==',') {
                std::string next;
                DeckLocation at;
                require(read(next,at) && next.front()!='*',"Missing keyword continuation");
                line+=next;
            }
            const auto header=split(expand(line));
            Block b{where,uppercase(header.at(0)),{},{}};
            for (std::size_t j=1;j<header.size();++j) {
                const auto p=header[j].find('=');
                const auto key=uppercase(trim(Text(header[j]).substr(0,p)));
                const auto value=p==std::string::npos ? std::string{} : unquote(Text(header[j]).substr(p+1));
                require(!key.empty() && b.options.emplace(key,value).second,"Invalid or duplicate option "+key);
            }
            if (b.key=="*INCLUDE") {
                record(b,KeywordSupport::Supported);
                b.need("INPUT");
                source.include(b.options.at("INPUT"),where);
                continue;
            }
            defining=b.key=="*PARAMETER";
            if (defining) record(b,KeywordSupport::Supported);
            else blocks.push_back(std::move(b));
        }
        multiple=std::count_if(blocks.begin(),blocks.end(),[](const Block& b){return b.key=="*STEP";})>1;
        for (const auto& b:blocks) {
            if (b.key=="*STATIC" && b.options.count("RIKS")) riks=true;
            if (b.key=="*HEAT TRANSFER") heat_only=true;
            if (b.key=="*COUPLED TEMPERATURE-DISPLACEMENT") coupled=true;
        }
        for (const auto& b:blocks) {
            where=b.source;
            classify(b);
        }
        if (in_step) record(blocks.back(),KeywordSupport::UnsupportedBlocker,"Missing *END STEP");
        report.files=source.files;
    }
};

} // namespace fhy::abaqus_detail
