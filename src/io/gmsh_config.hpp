#pragma once

#include "common/structural_model.hpp"
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fhy::gmsh_detail {

// Narrow JSON reader for the sidecar. No nulls/booleans in the schema.
// Keep type checks here so an unrecognized field never changes a solve silently.
struct Json {
    enum class Type { Object, List, Number, String } type=Type::Object;
    std::map<std::string,Json> object;
    std::vector<Json> list;
    double number{};
    std::string text;

    void require(Type kind) const {
        if (type!=kind) throw std::runtime_error("Wrong JSON value type");
    }
    void keys(std::initializer_list<const char*> allowed) const {
        require(Type::Object);
        for (const auto& p:object)
            if (std::find(allowed.begin(),allowed.end(),p.first)==allowed.end())
                throw std::runtime_error("Unknown field '"+p.first+"'");
    }
    const Json& get(const std::string& name) const {
        require(Type::Object);
        const auto i=object.find(name);
        if (i==object.end()) throw std::runtime_error("Missing field '"+name+"'");
        return i->second;
    }
    const std::string& str() const { require(Type::String); return text; }
    double num() const { require(Type::Number); return number; }
    double optional(const std::string& name,double fallback) const {
        return object.count(name) ? get(name).num() : fallback;
    }
    int integer(int low,int high) const {
        if (num()<low || number>high || std::floor(number)!=number)
            throw std::runtime_error("Integer outside allowed range");
        return int(number);
    }
    const std::vector<Json>& array() const { require(Type::List); return list; }
};

class JsonParser {
    std::string data;
    std::size_t pos=0;

    [[noreturn]] void fail() const {
        throw std::runtime_error("Invalid sidecar JSON near byte "+std::to_string(pos+1));
    }
    char peek() const { return data[pos]; }
    char read() {
        if (pos==data.size()) fail();
        return data[pos++];
    }
    void ws() {
        while (peek()==' ' || peek()=='\n' || peek()=='\r' || peek()=='\t') ++pos;
    }
    bool take(char c) {
        if (peek()!=c) return false;
        ++pos;
        return true;
    }
    unsigned hex4() {
        unsigned n=0;
        for (int i=0;i<4;++i) {
            const char c=read();
            if (c>='0' && c<='9') n=16*n+unsigned(c-'0');
            else if (c>='A' && c<='F') n=16*n+10+unsigned(c-'A');
            else if (c>='a' && c<='f') n=16*n+10+unsigned(c-'a');
            else fail();
        }
        return n;
    }
    void unicode(std::string& s) {
        unsigned c=hex4();
        if (c>=0xd800 && c<=0xdbff) {
            if (read()!='\\' || read()!='u') fail();
            const unsigned low=hex4();
            if (low<0xdc00 || low>0xdfff) fail();
            c=0x10000+(c-0xd800)*1024+low-0xdc00;
        } else if (c>=0xdc00 && c<=0xdfff) fail();
        if (c<128) { s+=char(c); return; }
        if (c>=0x10000) s+=char(0xf0|(c>>18));
        if (c>=0x800) s+=char((c>=0x10000 ? 0x80 : 0xe0)|((c>>12)&63));
        s+=char((c>=0x800 ? 0x80 : 0xc0)|((c>>6)&63));
        s+=char(0x80|(c&63));
    }
    std::string string() {
        if (!take('"')) fail();
        std::string s;
        while (!take('"')) {
            char c=read();
            if (static_cast<unsigned char>(c)<32) fail();
            if (c!='\\') s+=c;
            else switch (c=read()) {
                case '\\': case '/': case '"': s+=c; break;
                case 'b': s+='\b'; break;
                case 'f': s+='\f'; break;
                case 'n': s+='\n'; break;
                case 'r': s+='\r'; break;
                case 't': s+='\t'; break;
                case 'u': unicode(s); break;
                default: fail();
            }
        }
        return s;
    }
    void digits() {
        const auto begin=pos;
        while (peek()>='0' && peek()<='9') ++pos;
        if (begin==pos) fail();
    }
    Json value(int depth) {
        if (depth>32) fail();
        ws();
        Json v;
        if (take('{')) {
            ws();
            if (!take('}')) {
                do {
                    ws();
                    auto name=string();
                    ws();
                    if (!take(':') || !v.object.emplace(name,value(depth+1)).second) fail();
                    ws();
                } while (take(','));
                if (!take('}')) fail();
            }
        } else if (take('[')) {
            v.type=Json::Type::List;
            ws();
            if (!take(']')) {
                do {
                    v.list.push_back(value(depth+1));
                    ws();
                } while (take(','));
                if (!take(']')) fail();
            }
        } else if (peek()=='"') {
            v.type=Json::Type::String;
            v.text=string();
        } else {
            v.type=Json::Type::Number;
            const auto start=pos;
            take('-');
            if (!take('0')) digits();
            if (take('.')) digits();
            if (take('e') || take('E')) {
                if (!take('-')) take('+');
                digits();
            }
            std::istringstream num(data.substr(start,pos-start));
            num.imbue(std::locale::classic());
            if (!(num>>v.number) || !std::isfinite(v.number)) fail();
        }
        return v;
    }
public:
    Json parse(const std::string& path) {
        std::ifstream file(std::filesystem::u8path(path),std::ios::binary);
        if (!file) throw std::runtime_error("Cannot read Gmsh configuration");
        data.assign(std::istreambuf_iterator<char>(file),std::istreambuf_iterator<char>());
        pos=data.compare(0,3,"\xef\xbb\xbf")==0 ? 3 : 0;
        Json v=value(0);
        ws();
        if (pos!=data.size()) fail();
        return v;
    }
};

struct Part {
    std::string material, kind;
    double thickness=0, width=0, height=0, diameter=0, area=0;
    Vec<double> orientation{};
};

struct Action {
    std::string group;
    int dof=0; // zero-based
    enum Kind { Fixed, Displacement, Velocity, Load } kind=Fixed;
    double scale=0;
    TimeCurve curve;
};

struct Config {
    std::map<std::string,SolverConfig> materials;
    std::map<std::string,Part> parts;
    std::vector<Action> actions;
    ImplicitConfig implicit;
    double tend=1,dt=0;
    bool raw=true;

    Config() {
        auto& ref=materials[""];
        ref.young=210.e9;
        ref.rho=7850;
        ref.poisson=.3;
        ref.etan=0;
    }

    void analysis(const Json& a) {
        a.keys({"type","tend","dt","neig"});
        const auto& type=a.get("type").str();
        tend=a.optional("tend",1);
        dt=a.optional("dt",0);
        if (!(tend>0 && dt>=0)) throw std::runtime_error("Expected tend > 0 and dt >= 0");
        if (type=="static" || type=="modal") {
            implicit.enabled=true;
            implicit.imflag=1;
            implicit.dt0=dt>0 ? dt : tend;
            if (type=="modal") implicit.neig=a.get("neig").integer(1,INT_MAX);
            implicit.validate();
        } else if (type!="explicit") throw std::runtime_error("Expected explicit, static or modal");
        if (type!="modal" && a.object.count("neig")) throw std::runtime_error("neig requires modal analysis");
    }

    void material(const std::string& name,const Json& a) {
        if (name.empty()) throw std::runtime_error("Missing material name");
        auto& m=materials[name];
        const auto& type=a.get("type").str();
        m.young=a.get("E").num();
        m.poisson=a.get("nu").num();
        m.rho=a.get("rho").num();
        m.etan=0;
        if (type=="j2") {
            a.keys({"type","E","nu","rho","sigy","etan","beta"});
            m.material=MaterialModel::J2Plastic;
            m.sigy=a.get("sigy").num();
            m.etan=a.optional("etan",0);
            m.beta=a.optional("beta",1);
        } else if (type=="elastic") a.keys({"type","E","nu","rho"});
        else throw std::runtime_error("Unsupported material '"+type+"'");
        m.validate();
    }

    void part(const std::string& name,const Json& a) {
        auto& p=parts[name];
        if (a.object.count("kind")) p.kind=a.get("kind").str();
        if (p.kind=="boundary") {
            a.keys({"kind"});
            return;
        }
        p.material=a.get("material").str();
        if (!materials.count(p.material)) throw std::runtime_error("Unknown material '"+p.material+"'");
        if (p.kind.empty() || p.kind=="solid") {
            a.keys({"kind","material"});
            p.kind="solid";
        } else if (p.kind=="shell" || p.kind=="truss") {
            const char* key=p.kind=="truss" ? "area" : "thickness";
            a.keys({"kind","material",key});
            double& dim=p.kind=="truss" ? p.area : p.thickness;
            dim=a.get(key).num();
            if (dim<=0) throw std::runtime_error("Expected positive section dimensions");
        } else if (p.kind=="beam") {
            if (a.object.count("diameter")) {
                a.keys({"kind","material","diameter","orientation"});
                p.diameter=a.get("diameter").num();
                if (p.diameter<=0) throw std::runtime_error("Expected positive beam diameter");
            } else {
                a.keys({"kind","material","width","height","orientation"});
                p.width=a.get("width").num();
                p.height=a.get("height").num();
                if (!(p.width>0 && p.height>0)) throw std::runtime_error("Expected positive beam width and height");
            }
            if (a.object.count("orientation")) {
                const auto& v=a.get("orientation").array();
                if (v.size()!=3) throw std::runtime_error("Expected orientation [x,y,z]");
                p.orientation={v[0].num(),v[1].num(),v[2].num()};
                if (!dot(p.orientation,p.orientation)) throw std::runtime_error("Zero beam orientation");
            }
        } else throw std::runtime_error("Unsupported section kind '"+p.kind+"'");
    }

    void action(const std::string& key,const Json& a) {
        Action act;
        act.group=a.get("group").str();
        if (key=="fixed") {
            a.keys({"group","dofs"});
            const auto& axes=a.get("dofs").array();
            if (axes.empty()) throw std::runtime_error("Missing fixed DOFs");
            for (const auto& dof:axes) {
                act.dof=dof.integer(1,6)-1;
                actions.push_back(act);
            }
            return;
        }
        if (key=="loads") {
            a.keys({"group","dof","value","curve"});
            act.kind=Action::Load;
        } else {
            a.keys({"group","dof","value","curve","type"});
            const auto type=a.object.count("type") ? a.get("type").str() : "displacement";
            if (type=="displacement") act.kind=Action::Displacement;
            else if (type=="velocity") act.kind=Action::Velocity;
            else throw std::runtime_error("Unknown prescribed motion type");
        }
        act.dof=a.get("dof").integer(1,6)-1;
        act.scale=a.get("value").num();
        if (a.object.count("curve")) {
            for (const auto& row:a.get("curve").array()) {
                const auto& pair=row.array();
                if (pair.size()!=2) throw std::runtime_error("Expected [time,factor]");
                act.curve.push_back({pair[0].num(),pair[1].num()});
            }
            if (act.curve.empty()) throw std::runtime_error("Empty factor curve");
            TimeCurve checked;
            structural_detail::append(checked,act.curve);
        } else act.curve={{0,0},{tend,1}};
        actions.push_back(std::move(act));
    }

    void load(const std::string& path) {
        if (path.empty()) return;
        raw=false;
        try {
            const Json cfg=JsonParser().parse(path);
            cfg.keys({"analysis","materials","parts","fixed","prescribed","loads"});
            analysis(cfg.get("analysis"));
            materials.clear();
            cfg.get("materials").require(Json::Type::Object);
            for (const auto& p:cfg.get("materials").object) material(p.first,p.second);
            cfg.get("parts").require(Json::Type::Object);
            for (const auto& p:cfg.get("parts").object) part(p.first,p.second);
            for (const auto key:{"fixed","prescribed","loads"})
                if (cfg.object.count(key))
                    for (const auto& a:cfg.get(key).array()) action(key,a);
        } catch (const std::exception& e) {
            throw std::runtime_error(path+": "+e.what());
        }
    }
};

} // namespace fhy::gmsh_detail
