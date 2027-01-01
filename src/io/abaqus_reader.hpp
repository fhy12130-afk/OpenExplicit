#pragma once

#include "abaqus_preprocessor.hpp"

namespace fhy {
class UnsupportedAbaqusBlocker : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
} // namespace fhy

namespace fhy::abaqus_detail {

using V = Vec<double>;
using Sets = std::map<std::string,std::vector<int>>;

inline V vector3(const Fields& f,std::size_t i=0) {
    return {field(f,i),field(f,i+1),field(f,i+2)};
}

template<class T>
Vec<T> cast(V x) { return {T(x.x),T(x.y),T(x.z)}; }

struct Instance {
    std::string prefix;
    int node_base=0, element_base=0;
    int node_end=INT_MAX, element_end=INT_MAX;
    V translation{}, center{}, axis{};
    double angle=0;

    void transform(const Block& b) {
        require(b.rows.size()<=2,"Expected translation and/or rotation on *INSTANCE");
        for (std::size_t j=0;j<b.rows.size();++j) {
            const auto f=b.row(j);
            if (j==0 && f.size()==3) translation=vector3(f);
            else {
                require(j+1==b.rows.size() && f.size()==7,"Expected two axis points and rotation angle");
                center=vector3(f);
                const auto direction=vector3(f,3)-center;
                const auto length=std::sqrt(dot(direction,direction));
                require(length>0,"Zero rotation axis");
                axis=direction*(1./length);
                angle=real(f[6])*(3.14159265358979323846/180.);
            }
        }
    }
    V rotate(V v) const {
        if (!angle) return v;
        const double c=std::cos(angle);
        return v*c+cross(axis,v)*std::sin(angle)+axis*(dot(axis,v)*(1-c));
    }
    V point(V p) const { return center+rotate((p+translation)-center); }
    int global(int local,bool node) const {
        const int base=node ? node_base : element_base;
        require(local<=INT_MAX-base,"Instance numbering exceeds 32-bit IDs");
        require(base+local<=(node?node_end:element_end),"Reference outside instance "+prefix);
        return base+local;
    }
};

struct Node {
    V x{};
    int solid=-1, beam=-1;
};
struct Element {
    Type type;
    std::array<int,8> nodes{};
    DeckLocation source;
    int pid=0;
};
struct Section {
    const Block* block;
    std::string name;
    V orientation{};
};
struct ScopedBlock {
    const Block* block;
    std::string prefix;
    int step=0;
};

inline TimeCurve amplitude(const Block& b) {
    TimeCurve points;
    Fields flat;
    for (const auto& row:b.rows) {
        const auto f=split(row.data);
        flat.insert(flat.end(),f.begin(),f.end());
    }
    require(!flat.empty() && flat.size()%2==0,"Expected amplitude time,value pairs");
    const bool smooth=b.option("DEFINITION")=="SMOOTH STEP";
    for (std::size_t j=0;j<flat.size();j+=2) {
        const TimePoint end{real(flat[j]),real(flat[j+1])};
        if (!points.empty()) {
            const auto start=points.back();
            require(start.time<end.time,"Amplitude times must increase");
            // Abaqus smooth step is the C2 quintic, not the cubic interpolant.
            if (smooth) for (int i=1;i<128;++i) {
                const double s=i/128.;
                const double u=s*s*s*(10+s*(-15+6*s));
                points.push_back({start.time+s*(end.time-start.time),start.value+u*(end.value-start.value)});
            }
        }
        points.push_back(end);
    }
    return points;
}

inline void procedure(const Block& b,SolverConfig& cfg,ImplicitConfig& c) {
    const auto f=b.rows.empty() ? Fields{} : b.row();
    require(b.rows.size()<=1,"Expected one procedure control row");
    const bool dynamic=b.key=="*DYNAMIC";
    if (dynamic && b.options.count("EXPLICIT")) {
        require(!f.empty() && f.size()<=2,"Expected [fixed dt], time period on *DYNAMIC, EXPLICIT");
        cfg.tend=field(f,f.size()==1 ? 0 : 1);
        cfg.dt=f.size()==1 ? 0 : field(f,0);
        require(cfg.tend>0 && cfg.dt>=0,"Expected a positive dynamic period and nonnegative time increment");
        return;
    }
    c.enabled=true;
    c.imflag=1;
    if (b.key=="*FREQUENCY" || b.key=="*BUCKLE") {
        require(!f.empty(),"Missing requested mode count");
        cfg.tend=c.dt0=1;
        c.iform=1;
        if (b.key=="*FREQUENCY") c.neig=positive(f[0]);
        else c.buckling_modes=positive(f[0]);
    } else if (b.key=="*STATIC" && b.options.count("RIKS")) {
        require(!b.options.count("DIRECT") && f.size()<=5,
                "Expected Riks initial arc, total arc, minimum, maximum and optional max LPF");
        c.nsolvr=9;
        c.iauto=1;
        c.arclen=field(f,0);
        cfg.tend=field(f,1,1);
        c.dtmin=field(f,2);
        c.dtmax=field(f,3);
        c.arcalf=field(f,4);
        require(cfg.tend>0,"Expected positive total arc length");
    } else {
        require(f.size()<=4,"Expected initial increment, period, minimum and maximum increments");
        cfg.tend=field(f,1,1);
        c.dt0=field(f,0,cfg.tend);
        c.dtmin=field(f,2);
        c.dtmax=field(f,3);
        c.iauto=b.options.count("DIRECT") ? 0 : 1;
        require(cfg.tend>0,"Expected a positive analysis period");
        if (dynamic) {
            c.imass=1;
            c.alpha=real(b.option("ALPHA","0"));
            c.gamma=.5-c.alpha;
            c.beta=.25*(1-c.alpha)*(1-c.alpha);
        }
    }
    c.validate();
}

inline void hyperelastic(const Block& b,SolverConfig& cfg) {
    require(!cfg.young && cfg.material==MaterialModel::Elastic,"Conflicting elasticity models");
    auto& r=cfg.extended().rubber;
    auto f=b.row();
    if (b.rows.size()==2 && b.options.count("OGDEN") && b.option("N")=="3" && f.size()==8) {
        const auto continuation=b.row(1);
        require(continuation.size()==1,"Expected one final Ogden D3 value");
        f.push_back(continuation.front());
    } else require(b.rows.size()==1,"Expected constant hyperelastic parameters");
    double d1=0;
    if (b.options.count("OGDEN")) {
        cfg.material=MaterialModel::Ogden;
        r.n=positive(b.option("N","1"));
        const auto terms=std::size_t(r.n);
        require(terms<=3 && f.size()>=2*terms && f.size()<=3*terms,
                "Expected Ogden mu1, alpha1, ..., muN, alphaN, D1, ..., DN");
        for (std::size_t i=0;i<terms;++i) {
            const double a=real(f[2*i+1]);
            require(a!=0,"Zero Ogden exponent");
            // Abaqus W_i=2 mu_i/alpha_i^2 (sum(lambda_bar^alpha_i)-3).
            // The kernel uses mu_kernel/alpha_i as its energy multiplier.
            r.alpha[i]=a;
            r.mu[i]=2*real(f[2*i])/a;
        }
        d1=field(f,2*terms);
        const double d2=field(f,2*terms+1),d3=field(f,2*terms+2);
        require(d2>=0 && d3>=0,"Negative Ogden compressibility");
        r.inv_d2=d2 ? 1/d2 : 0;
        r.inv_d3=d3 ? 1/d3 : 0;
    } else {
        cfg.material=MaterialModel::MooneyRivlin;
        const std::size_t terms=b.options.count("NEO HOOKE") ? 1 : 2;
        require(f.size()>=terms && f.size()<=terms+1,"Expected C10, [C01], D1");
        r.a=real(f[0]);
        if (terms==2) r.b=real(f[1]);
        d1=field(f,terms);
    }
    require(d1>=0,"Negative hyperelastic compressibility");
    const double g=r.shear();
    constexpr double nu=.495;
    r.bulk=d1 ? 2/d1 : (2*g*(1+nu))/(3*(1-2*nu));
    r.validate();
    cfg.young=9*r.bulk*g/(3*r.bulk+g);
    cfg.poisson=(3*r.bulk-2*g)/(6*r.bulk+2*g);
}

// Flanges and webs are disjoint rectangles. 2x2 Gauss fibers per rectangle
// integrate area and both second moments exactly, including unsymmetric I's.
template<class T>
void beam_section(BeamMaterial<T>& m,const Block& b) {
    const auto shape=b.need("SECTION");
    const auto f=b.row();
    auto rectangle=[&](double width,double depth,double y,double z) {
        require(width>0 && depth>0,"Invalid flange or web dimensions");
        const double g=.5/std::sqrt(3.);
        for (int j=0;j<4;++j) {
            const T a=T(.25*width*depth);
            m.fibers[m.nfiber++]={a,T(y+(j&2?g:-g)*width),T(z+(j&1?g:-g)*depth)};
            m.A+=a;
        }
    };
    if (shape=="RECT") {
        require(f.size()==2,"Expected width and height for RECT");
        m.cst=0; m.b=T(real(f[0])); m.h=T(real(f[1]));
    } else if (shape=="CIRC") {
        require(f.size()==1,"Expected radius for CIRC");
        m.D=T(2*real(f[0]));
    } else if (shape=="BOX") {
        require(f.size()==6,"Expected width, height and four wall thicknesses for BOX");
        const double w=real(f[0]),h=real(f[1]),left=real(f[2]),bottom=real(f[3]),
                     right=real(f[4]),top=real(f[5]),web=h-bottom-top;
        require(w>left+right,"Invalid BOX width");
        rectangle(w,bottom,0,.5*(bottom-h));
        rectangle(w,top,0,.5*(h-top));
        rectangle(left,web,.5*(left-w),.5*(bottom-top));
        rectangle(right,web,.5*(w-right),.5*(bottom-top));
        const double a=w-.5*(left+right), d=h-.5*(bottom+top);
        m.J=T(4*a*a*d*d/(a/top+a/bottom+d/left+d/right));
    } else {
        require(f.size()==7,"Expected origin height, depth, flange widths and three thicknesses for I");
        const double offset=real(f[0]),h=real(f[1]),bw=real(f[2]),tw=real(f[3]),
                     bottom=real(f[4]),top=real(f[5]),t=real(f[6]),web=h-bottom-top;
        require(t<=std::min(bw,tw),"Invalid I web thickness");
        rectangle(bw,bottom,0,.5*bottom-offset);
        rectangle(tw,top,0,h-.5*top-offset);
        rectangle(t,web,0,bottom+.5*web-offset);
        m.J=T((bw*bottom*bottom*bottom+tw*top*top*top+web*t*t*t)/3.);
    }
}

// Outward winding, indexed by Abaqus P1...Pn. The pressure kernel applies
// -p times the area vector. The fourth entry repeats on triangular faces.
inline std::array<int,4> face(const Type& t,int number) {
    static constexpr int hex[][4]={{0,3,2,1},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
    static constexpr int tet[][4]={{0,2,1,1},{0,1,3,3},{1,2,3,3},{2,0,3,3}};
    static constexpr int prism[][4]={{0,2,1,1},{3,4,5,5},{0,1,4,3},{1,2,5,4},{2,0,3,5}};
    if (t.kind==Kind::Shell) {
        require(number<=2,"Expected shell P, P1 or P2");
        return {0,1,2,t.count-1};
    }
    require(t.kind==Kind::Solid,"Pressure requires a solid or shell");
    require(number<=(t.count==8 ? 6 : t.count==6 ? 5 : 4),"Invalid solid pressure face");
    const int idx=(number>1 ? number : 1)-1;
    const auto* f=(t.count==8 ? hex : t.count==6 ? prism : tet)[idx];
    return {f[0],f[1],f[2],f[3]};
}

template<class T>
class Reader {
    Input input;
    DeckLocation& where;
    StructuralModel<T> model;
    std::map<int,Node> nodes;
    std::map<int,Element> elements;
    std::vector<int> node_order, element_order;
    std::map<std::string,Instance> instances;
    std::vector<ScopedBlock> sets, actions, surfaces, contacts;
    std::vector<Section> sections;
    std::map<std::string,SolverConfig> materials;
    std::map<std::string,ThermalMaterial> thermal;
    std::map<std::string,double> interactions;
    std::map<std::string,TimeCurve> amplitudes;
    std::set<std::string> total_time;
    const Block* headers[3]{};
    const Block* procedures[3]{};
    int step=0;

    const Instance& scope(const std::string& prefix) const {
        const auto i=instances.find(prefix);
        require(i!=instances.end(),"Unknown instance "+prefix);
        return i->second;
    }

    std::vector<int> ids(std::string text,const std::string& prefix,bool node) const {
        text=uppercase(text);
        const auto dotpos=text.rfind('.');
        const auto& local=dotpos==std::string::npos ? prefix : text.substr(0,dotpos+1);
        const auto name=dotpos==std::string::npos ? text : text.substr(dotpos+1);
        int id=0;
        if (!name.empty() && k_detail::number(name,id)) {
            require(id>0,"Invalid node or element number");
            id=scope(local).global(id,node);
            require((node ? nodes.count(id) : elements.count(id))!=0,"Undefined node or element "+text);
            return {id};
        }
        const auto& names=node ? model.named_node_sets : model.named_element_sets;
        const auto it=names.find(local+name);
        require(it!=names.end(),"Unknown set "+local+name);
        return it->second;
    }

    void add_mesh(const Block& b,const Instance& inst) {
        require(!b.rows.empty(),"Missing data for "+b.key);
        const bool is_node=b.key=="*NODE";
        const auto name=b.option(is_node?"NSET":"ELSET");
        auto& names=is_node ? model.named_node_sets : model.named_element_sets;
        auto* set=name.empty()?nullptr:&names[inst.prefix+name];
        const auto type=is_node?Type{Kind::Solid,0}:types().at(b.need("TYPE"));
        for (const auto& row:b.rows) {
            where=row.source;
            const auto f=split(row.data);
            require(!f.empty(),"Missing node or element ID");
            const int id=inst.global(positive(f[0]),is_node);
            if (is_node) {
                require(f.size()>=2 && f.size()<=4,"Expected node ID and Cartesian coordinates");
                require(nodes.emplace(id,Node{inst.point(vector3(f,1))}).second,"Duplicate node ID");
                node_order.push_back(id);
            } else {
                if (int(f.size())!=type.count+1)
                    throw std::runtime_error("Unexpected connectivity size on "+b.need("TYPE"));
                Element e{type,{},where};
                for (int i=0;i<type.count;++i) e.nodes[i]=inst.global(positive(f[i+1]),true);
                require(elements.emplace(id,e).second,"Duplicate element ID");
                element_order.push_back(id);
            }
            if (set) set->push_back(id);
        }
    }

    void add_set(const ScopedBlock& pending) {
        const auto& b=*pending.block;
        where=b.source;
        const bool node=b.key=="*NSET";
        const auto name=pending.prefix+b.need(node?"NSET":"ELSET");
        auto& set=(node?model.named_node_sets:model.named_element_sets)[name];
        const auto prefix=b.options.count("INSTANCE") ? b.need("INSTANCE")+"." : pending.prefix;
        for (const auto& row:b.rows) {
            where=row.source;
            const auto f=split(row.data);
            if (b.options.count("GENERATE")) {
                require(f.size()==2 || f.size()==3,"Expected first, last, [increment] in GENERATE");
                const int first=positive(f[0]),last=positive(f[1]),stride=f.size()==3?positive(f[2]):1;
                require(last>=first && (last-first)%stride==0,"Invalid GENERATE range");
                const auto& inst=scope(prefix);
                for (int i=first;;i+=stride) {
                    const int id=inst.global(i,node);
                    require((node ? nodes.count(id) : elements.count(id))!=0,"Unknown generated ID");
                    set.push_back(id);
                    if (i==last) break;
                }
            } else for (const auto& value:f) {
                const auto source=ids(value,prefix,node);
                set.insert(set.end(),source.begin(),source.end());
            }
        }
    }

    void add_block(const Block& b,const Instance& inst,int phase=0) {
        where=b.source;
        const auto& k=b.key;
        if (k=="*NODE" || k=="*ELEMENT") add_mesh(b,inst);
        else if (k=="*NSET" || k=="*ELSET") sets.push_back({&b,inst.prefix});
        else if (k=="*SOLID SECTION" || k=="*SHELL SECTION" || k=="*BEAM SECTION" || k=="*MASS") {
            Section section{&b,inst.prefix+b.need("ELSET")};
            if (k=="*BEAM SECTION") {
                require(b.rows.size()<=2,"Expected beam dimensions and optional orientation");
                if (b.rows.size()==2) {
                    where=b.rows[1].source;
                    const auto direction=b.row(1);
                    require(direction.size()==3,"Expected three beam orientation components");
                    section.orientation=inst.rotate(vector3(direction));
                    require(dot(section.orientation,section.orientation)>0,"Zero beam orientation");
                }
            }
            sections.push_back(section);
        } else if (k=="*SURFACE") surfaces.push_back({&b,inst.prefix});
        else if (k=="*TIE" || k=="*CONTACT PAIR") contacts.push_back({&b,inst.prefix});
        else if (k=="*BOUNDARY" || k=="*CLOAD" || k=="*DLOAD" || k=="*INITIAL CONDITIONS" ||
                 k=="*TEMPERATURE") actions.push_back({&b,inst.prefix,phase});
    }

    void material(const Block& b,SolverConfig& cfg,ThermalMaterial& heat) {
        if (!b.rows.empty()) where=b.rows[0].source;
        if (b.key=="*HYPERELASTIC") hyperelastic(b,cfg);
        else if (b.key=="*DAMPING") {
            cfg.rayleigh_alpha=real(b.option("ALPHA","0"));
            cfg.rayleigh_beta=real(b.option("BETA","0"));
            require(cfg.rayleigh_alpha>=0 && cfg.rayleigh_beta>=0,"Negative damping coefficient");
        } else if (b.key=="*EXPANSION" || b.key=="*CONDUCTIVITY" || b.key=="*SPECIFIC HEAT") {
            const double value=real(b.row().at(0));
            if (b.key=="*EXPANSION") for (auto& curve:heat.alpha) curve={{0,value}};
            else if (b.key=="*CONDUCTIVITY") {
                require(value>=0,"Negative conductivity");
                heat.k=value;
            } else {
                require(value>0,"Expected positive specific heat");
                heat.cp=value;
            }
        } else if (b.key=="*PLASTIC") {
            require(cfg.material==MaterialModel::Elastic && !b.rows.empty(),"Expected one plasticity table with *ELASTIC");
            cfg.material=MaterialModel::J2Plastic;
            cfg.etan=0; cfg.beta=1;
            for (const auto& row:b.rows) {
                where=row.source;
                const auto f=split(row.data);
                require(f.size()==2,"Expected yield stress, equivalent plastic strain");
                const TimePoint point{real(f[1]),real(f[0])};
                require(point.value>0 && (cfg.hardening.empty()?point.time==0:point.time>cfg.hardening.back().time),
                        "Expected positive yield stress and increasing plastic strain from zero");
                cfg.hardening.push_back(point);
            }
            cfg.sigy=cfg.hardening.front().value;
            if (cfg.hardening.size()==1) cfg.hardening.clear();
        } else {
            const auto f=b.row();
            if (b.key=="*ELASTIC") {
                require(!cfg.young,"Conflicting elasticity models");
                require(b.rows.size()==1 && f.size()==2,"Expected constant E, nu");
                cfg.young=real(f[0]); cfg.poisson=real(f[1]);
                require(cfg.young>0 && cfg.poisson>-1 && cfg.poisson<.5,"Invalid E or Poisson ratio");
            } else {
                require(b.rows.size()==1 && f.size()==1,"Expected constant density");
                cfg.rho=real(f[0]);
                require(cfg.rho>0,"Density must be positive");
            }
        }
    }

    void flatten() {
        using Blocks=std::vector<const Block*>;
        std::map<std::string,Blocks> parts;
        std::vector<std::pair<const Block*,Blocks>> copies;
        auto& root=instances[""];
        Blocks* current=nullptr;
        std::string mat,interaction;
        std::set<std::string> properties;
        int phase=0;
        bool assembly=false;
        for (const auto& b:input.blocks) {
            where=b.source;
            const auto& k=b.key;
            if (k!="*FRICTION") interaction.clear();
            if (!property(k)) mat.clear();
            if (k=="*PART") {
                const auto it=parts.try_emplace(b.need("NAME"));
                require(it.second && !current,"Invalid or duplicate part");
                current=&it.first->second;
            } else if (k=="*ASSEMBLY") assembly=true;
            else if (k=="*INSTANCE") {
                require(!current,"Unexpected instance inside part or instance");
                copies.emplace_back(&b,Blocks{});
                current=&copies.back().second;
            } else if (k=="*END PART" || k=="*END INSTANCE") {
                require(current!=nullptr,"Unexpected "+k);
                current=nullptr;
            } else if (k=="*HEADING" && !b.rows.empty()) model.title=b.rows.front().data;
            else if (k=="*MATERIAL") {
                mat=b.need("NAME");
                properties.clear();
                const auto it=materials.try_emplace(mat);
                require(it.second,"Duplicate material name");
                it.first->second.young=it.first->second.rho=0;
            } else if (property(k)) {
                require(!mat.empty(),"Material property without *MATERIAL");
                require(properties.insert(k).second,"Duplicate material property "+k);
                material(b,materials.at(mat),thermal[mat]);
            } else if (k=="*SURFACE INTERACTION") {
                interaction=b.need("NAME");
                require(interactions.emplace(interaction,0.).second,"Duplicate surface interaction");
            } else if (k=="*FRICTION") {
                require(!interaction.empty(),"Expected *FRICTION below *SURFACE INTERACTION");
                const double mu=real(b.row().at(0));
                require(mu>=0,"Negative friction coefficient");
                interactions.at(interaction)=mu;
                interaction.clear();
            } else if (k=="*AMPLITUDE") {
                require(amplitudes.emplace(b.need("NAME"),amplitude(b)).second,"Duplicate amplitude name");
                if (b.option("TIME")=="TOTAL TIME") total_time.insert(b.need("NAME"));
            } else if (k=="*STEP") {
                headers[++phase]=&b;
            } else if (analysis(k)) procedures[std::max(phase,1)]=&b;
            else if (current) current->push_back(&b);
            else add_block(b,root,phase);
        }
        require(!current,"Unclosed part or instance");
        if (!assembly && copies.empty() && parts.size()==1)
            for (const auto* b:parts.begin()->second) add_block(*b,root);
        for (const auto& copy:copies) {
            const auto& b=*copy.first;
            where=b.source;
            const auto part=parts.find(b.need("PART"));
            require(part!=parts.end(),"Unknown instance part "+b.need("PART"));
            const auto name=b.need("NAME")+".";
            const auto result=instances.try_emplace(name);
            require(result.second,"Duplicate instance name");
            auto& inst=result.first->second;
            inst.prefix=name;
            inst.node_base=nodes.empty()?0:nodes.rbegin()->first;
            inst.element_base=elements.empty()?0:elements.rbegin()->first;
            inst.transform(b);
            const auto begin=element_order.size();
            for (const auto* block:part->second) add_block(*block,inst);
            for (const auto* block:copy.second) add_block(*block,inst);
            inst.node_end=nodes.empty()?0:nodes.rbegin()->first;
            inst.element_end=elements.empty()?0:elements.rbegin()->first;
            for (std::size_t i=begin;i<element_order.size();++i) {
                const auto& e=elements.at(element_order[i]);
                where=e.source;
                for (int j=0;j<e.type.count;++j)
                    require(e.nodes[j]<=inst.node_end,"Connectivity outside instance "+name);
            }
        }
        // Part-local set definitions precede assembly sets even though the
        // assembly's flat records have already reserved their external IDs.
        for (const bool local:{true,false})
            for (const auto& set:sets) if (local!=set.prefix.empty()) add_set(set);
        for (Sets* names:{&model.named_node_sets,&model.named_element_sets}) for (auto& entry:*names) {
            auto& set=entry.second;
            std::sort(set.begin(),set.end());
            set.erase(std::unique(set.begin(),set.end()),set.end());
        }
    }

    struct Properties {
        BeamMaterial<T> line;
        T mass{}, thickness{};
        int nip=5, material=0;
        const RubberConfig* rubber=nullptr;
    };

    void configure(int stage) {
        step=stage;
        auto& c=model.implicit;
        if (const auto* h=headers[stage]) {
            where=h->source;
            if (h->option("NLGEOM")=="NO") c.iform=1;
            if (h->options.count("INC")) c.lsmtp=positive(h->need("INC"));
        }
        const auto* b=procedures[stage];
        auto& heat=model.multiphysics;
        if (b) {
            where=b->source;
            procedure(*b,model.cfg,c);
            if (thermal_step(b->key)) {
                heat.soln=b->key=="*HEAT TRANSFER" ? 1 : 2;
                heat.its=c.dt0;
                heat.tmin=c.dtmin;
                heat.tmax=c.dtmax;
            }
        }
        if (stage==1 && !heat.thermal()) for (const auto& a:actions) {
            const auto& k=a.block->key;
            if (k=="*TEMPERATURE" || (k=="*INITIAL CONDITIONS" && a.block->option("TYPE")=="TEMPERATURE")) {
                // A prescribed temperature field has no thermal evolution.
                // A diagonal capacity operator leaves every free node unchanged.
                heat.soln=2;
                heat.fwork=0;
            }
        }
        if (stage==2) {
            const auto& first=*model.preload;
            if (c.neig) {
                model.cfg.tend=first.cfg.tend;
                c.dt0=std::min(first.implicit.dt0,.5*model.cfg.tend);
            } else {
                model.cfg.tend+=first.cfg.tend;
                require(model.cfg.tend>first.cfg.tend,"Second step cannot advance the total clock");
            }
        }
    }

    std::vector<Properties> bind_sections() {
        std::vector<Properties> properties(sections.size()+1);
        std::map<std::string,int> mat_index;
        for (std::size_t i=0;i<sections.size();++i) {
            const auto& s=sections[i];
            const auto& b=*s.block;
            where=b.source;
            const int pid=int(i)+1;
            auto& p=properties[pid];
            const auto group=model.named_element_sets.find(s.name);
            require(group!=model.named_element_sets.end() && !group->second.empty(),"Missing or empty ELSET "+s.name);
            model.named_part_ids.emplace(s.name,pid);
            bool solid=false,truss=false;
            for (int id:group->second) {
                auto& e=elements.at(id);
                require(!e.pid,"Overlapping section assignments");
                e.pid=pid;
                const auto kind=e.type.kind;
                const auto expected=kind==Kind::Mass ? "*MASS" : kind==Kind::Shell ? "*SHELL SECTION" :
                                    kind==Kind::Beam ? "*BEAM SECTION" : "*SOLID SECTION";
                require(b.key==expected,"Section does not match element "+std::to_string(id));
                solid|=kind==Kind::Solid;
                truss|=kind==Kind::Truss;
            }
            if (b.key=="*MASS") {
                if (!b.rows.empty()) where=b.rows.front().source;
                const auto f=b.row();
                require(f.size()==1 && b.rows.size()==1 && real(f[0])>0,"Expected one positive mass");
                p.mass=T(real(f[0]));
                continue;
            }
            const auto name=b.need("MATERIAL");
            const auto mat=materials.find(name);
            require(mat!=materials.end(),"Missing material "+name);
            auto& cfg=mat->second;
            cfg.dt=model.cfg.dt;
            cfg.tend=model.cfg.tend;
            require(!rubber_model(cfg.material) || (solid && !truss) || b.key=="*SHELL SECTION",
                    "Hyperelastic material requires a solid or shell section");
            auto& fields=model.multiphysics;
            if (fields.soln==1 && !cfg.young) {
                // The thermal-only solver never evaluates a mechanical tangent.
                cfg.young=1;
                cfg.poisson=0;
            }
            require(cfg.young>0 && cfg.rho>0,"Expected mechanical material and *DENSITY for "+name);
            cfg.validate();
            if (cfg.rayleigh_alpha) model.part_rayleigh_alpha[pid]=cfg.rayleigh_alpha;
            if (cfg.rayleigh_beta) model.part_rayleigh_beta[pid]=cfg.rayleigh_beta;
            const auto& heat=thermal.at(name);
            if (fields.thermal() || heat.k || heat.cp || !heat.alpha[0].empty()) {
                require(solid && !truss,"Thermal materials require a solid section");
                auto& law=fields.thermal_material[pid];
                law=heat;
                law.rho=cfg.rho;
                if (fields.thermal()) {
                    if (procedures[1] && thermal_step(procedures[1]->key))
                        require(law.cp>0,"Thermal analysis requires *SPECIFIC HEAT");
                    else {
                        law.k=0;
                        if (!law.cp) law.cp=1;
                    }
                }
            }
            if (!b.rows.empty()) where=b.rows.front().source;
            if (b.key=="*SOLID SECTION" && !b.rows.empty()) {
                const auto f=b.row();
                require(b.rows.size()==1 && f.size()<=1 && field(f,0,1)>0,"Expected optional positive section area");
            }
            if (solid) {
                auto it=mat_index.emplace(name,int(model.solid_materials.size()));
                if (it.second) model.solid_materials.push_back(cfg);
                p.material=it.first->second;
            }
            if (solid && !truss) continue;
            auto& m=p.line;
            if (rubber_model(cfg.material)) p.rubber=&cfg.extended().rubber;
            m.rho=T(cfg.rho); m.E=T(cfg.young); m.nu=T(cfg.poisson);
            m.sigy=cfg.material==MaterialModel::J2Plastic ? T(cfg.sigy) : T(1.e30);
            m.fs_fail=T(1.e30); m.beta=T(cfg.beta); m.etan=T(0);
            m.dynamic.hardening=structural_detail::append(model.beam_tables,cfg.hardening);
            if (truss) {
                m.elform=3;
                m.A=b.rows.empty()?T(1):T(field(b.row(),0,1));
            } else if (b.key=="*BEAM SECTION") beam_section(m,b);
            else {
                const auto f=b.row();
                require(b.rows.size()==1 && !f.empty() && f.size()<=2,"Expected thickness, [integration points]");
                p.thickness=T(real(f[0]));
                p.nip=k_detail::integer(field(f,1,5));
                require(p.thickness>0 && p.nip>=2 && p.nip<=9,"Expected positive thickness and 2..9 points");
            }
            m.validate();
        }
        if (!model.solid_materials.empty()) model.cfg=model.solid_materials.front();
        if (model.solid_materials.size()==1) model.solid_materials.clear();
        // A common material coefficient also works for beam-only models.
        // Keep only genuinely heterogeneous coefficients in the PID maps.
        auto global=[&](std::map<int,double>& values) {
            if (values.size()!=sections.size() || values.empty()) return 0.;
            const double value=values.begin()->second;
            for (const auto& item:values) if (item.second!=value) return 0.;
            values.clear();
            return value;
        };
        model.cfg.rayleigh_alpha=global(model.part_rayleigh_alpha);
        model.cfg.rayleigh_beta=global(model.part_rayleigh_beta);
        return properties;
    }

    void mesh() {
        require(!elements.empty(),"No instantiated elements");
        require(elements.size()<=INT_MAX/8 && nodes.size()<INT_MAX/2,"Model exceeds 32-bit index limits");
        const auto props=bind_sections();
        for (const auto& entry:elements) {
            const auto& e=entry.second;
            where=e.source;
            require(e.pid>0,"Missing section for element "+std::to_string(entry.first));
            for (int i=0;i<e.type.count;++i) {
                auto it=nodes.find(e.nodes[i]);
                require(it!=nodes.end(),"Unknown connectivity node "+std::to_string(e.nodes[i]));
                (e.type.kind==Kind::Solid ? it->second.solid : it->second.beam)=0;
            }
        }
        auto& m=model.solid;
        for (int id:node_order) {
            auto& n=nodes.at(id);
            const auto x=cast<T>(n.x);
            if (n.solid>=0) {
                n.solid=m.node_count();
                m.X0.push_back(x.x); m.Y0.push_back(x.y); m.Z0.push_back(x.z);
                model.solid_node_ids.push_back(id);
            }
            if (n.beam>=0) {
                n.beam=int(model.beam_x.size());
                model.beam_x.push_back(x);
                model.beam_node_ids.push_back(id);
                if (n.solid>=0) model.shared_nodes.push_back({n.solid,n.beam});
            } else if (n.solid<0) model.extra_nodes.emplace_back(id,n.x);
        }
        m.bc.resize(m.X0.size());
        model.solid_bc.resize(m.X0.size());
        model.beam_bc.resize(model.beam_x.size());
        const auto ne=input.report.raw_solid_count;
        m.nodes.assign(8*ne,-1);
        for (int id:element_order) {
            const auto& e=elements.at(id);
            const auto& p=props[e.pid];
            where=e.source;
            auto beam=[&](int corner) { return nodes.at(e.nodes[corner]).beam; };
            if (e.type.kind==Kind::Solid) {
                for (int j=0;j<e.type.count;++j)
                    m.nodes[ne*j+m.forms.size()]=nodes.at(e.nodes[j]).solid;
                m.forms.push_back(e.type.form);
                model.solid_ids.push_back(id);
                model.solid_part_id.push_back(e.pid);
                if (!model.solid_materials.empty()) model.solid_material_id.push_back(p.material);
            } else if (e.type.kind==Kind::Mass) {
                model.point_masses.push_back({beam(0),p.mass,e.pid});
                model.point_mass_ids.push_back(id);
            } else if (e.type.kind==Kind::Shell) {
                ShellElement<T> shell;
                shell.mat=p.line;
                shell.count=e.type.count; shell.h=p.thickness; shell.nip=p.nip;
                for (int j=0;j<4;++j) shell.node[j]=beam(std::min(j,shell.count-1));
                if (p.rubber) model.shell_rubber.emplace(int(model.shells.size()),*p.rubber);
                model.shells.push_back(shell);
                model.shell_ids.push_back(id);
                model.shell_part_id.push_back(e.pid);
            } else {
                model.beams.push_back({beam(0),beam(1),p.line,cast<T>(sections[e.pid-1].orientation)});
                model.beam_ids.push_back(id);
                model.beam_part_id.push_back(e.pid);
                model.beam_guide_ids.push_back(0);
            }
        }
        if (ne) {
            if (std::all_of(m.forms.begin(),m.forms.end(),[](SolidForm form){return form==SolidForm::Hex8_1Pt;}))
                m.forms.clear();
            m.build_adjacency();
            m.validate();
        }
    }

    void interfaces() {
        struct Side {
            std::vector<ContactPoint> points;
            std::vector<ContactFace> faces;
        };
        std::map<std::string,Side> sides;
        std::map<int,int> shell_index;
        for (std::size_t i=0;i<model.shell_ids.size();++i) shell_index.emplace(model.shell_ids[i],int(i));
        for (const auto& pending:surfaces) {
            const auto& b=*pending.block;
            where=b.source;
            const auto added=sides.try_emplace(pending.prefix+b.need("NAME"));
            require(added.second && !b.rows.empty(),"Duplicate or empty surface");
            auto& side=added.first->second;
            const bool nodal=b.option("TYPE","ELEMENT")=="NODE";
            for (const auto& row:b.rows) {
                where=row.source;
                const auto f=split(row.data);
                require(!f.empty() && f.size()<=2,"Expected a set and a face label or nodal weight");
                for (int id:ids(f[0],pending.prefix,nodal)) {
                    if (nodal) {
                        require(field(f,1,1)==1,"Only unit weights are supported on node surfaces");
                        const auto& n=nodes.at(id);
                        require(n.solid>=0 || n.beam>=0,"Inactive surface node");
                        side.points.push_back(n.solid>=0 ? ContactPoint{n.solid,-1} : ContactPoint{n.beam,-2});
                        continue;
                    }
                    const auto& e=elements.at(id);
                    require(f.size()==2,"Missing element face label");
                    const auto label=uppercase(f[1]);
                    const bool shell=e.type.kind==Kind::Shell;
                    ContactFace face_data;
                    int number=1;
                    if (shell) {
                        require(label=="SPOS" || label=="SNEG","Expected shell SPOS or SNEG");
                        face_data.shell=shell_index.at(id);
                        const auto& sh=model.shells[face_data.shell];
                        face_data.thickness=sh.h;
                        face_data.bulk=double(sh.mat.E)/(3*(1-2*double(sh.mat.nu)));
                    } else {
                        require(e.type.kind==Kind::Solid && label.size()==2 && label[0]=='S' &&
                                label[1]>='1' && label[1]<='6',"Expected solid S1..S6");
                        number=label[1]-'0';
                    }
                    auto corners=face(e.type,number);
                    face_data.count=corners[2]==corners[3] ? 3 : 4;
                    if (label=="SNEG") std::reverse(corners.begin()+1,corners.begin()+face_data.count);
                    if (face_data.count==3) corners[3]=corners[2];
                    for (int j=0;j<4;++j) {
                        const auto& n=nodes.at(e.nodes[corners[j]]);
                        face_data.p[j]=shell ? ContactPoint{n.beam,-2} : ContactPoint{n.solid,-1};
                    }
                    side.faces.push_back(face_data);
                }
            }
            require(!side.points.empty() || !side.faces.empty(),"Empty surface selection");
        }
        std::set<std::string> ties;
        for (const auto& pending:contacts) {
            const auto& b=*pending.block;
            where=b.source;
            const bool tied=b.key=="*TIE";
            double mu=0;
            if (tied) {
                if (b.options.count("NAME"))
                    require(ties.insert(pending.prefix+b.need("NAME")).second,"Duplicate tie name");
            } else {
                const auto found=interactions.find(b.need("INTERACTION"));
                require(found!=interactions.end(),"Unknown surface interaction");
                mu=found->second;
            }
            require(!b.rows.empty(),"Empty surface pair");
            for (const auto& row:b.rows) {
                where=row.source;
                const auto f=split(row.data);
                require(f.size()==2,"Expected slave, master surface names");
                const auto slave=sides.find(pending.prefix+uppercase(f[0]));
                const auto master=sides.find(pending.prefix+uppercase(f[1]));
                require(slave!=sides.end() && master!=sides.end() && slave!=master,
                        "Expected two distinct, defined surfaces");
                const bool nodal=!slave->second.points.empty();
                require(!master->second.faces.empty(),"A master surface requires element faces");
                require(!nodal || b.option("TYPE")!="SURFACE TO SURFACE","Nodal slave requires node-to-surface contact");
                ContactSpec c;
                c.id=int(model.contacts.size())+1;
                c.kind=tied ? (nodal?ContactKind::TiedNodes:ContactKind::TiedSurface)
                            : (nodal?ContactKind::Nodes:ContactKind::Surface);
                c.fs=c.fd=mu;
                c.explicit_slave=c.explicit_master=true;
                c.sstyp=nodal?4:0;
                c.slave_nodes=slave->second.points;
                c.slave_faces=slave->second.faces;
                c.master_faces=master->second.faces;
                model.contacts.push_back(std::move(c));
            }
        }
    }

    TimeCurve history(const ScopedBlock& action,bool displacement=false) const {
        const auto& b=*action.block;
        const bool second=action.step==2;
        const auto& phase=model.preload && !second ? *model.preload : model;
        const double start=second ? model.preload->cfg.tend : 0.;
        const auto name=b.option("AMPLITUDE");
        if (name.empty()) {
            const bool ramp=displacement || (phase.implicit.enabled && !phase.implicit.imass);
            if (phase.cfg.tend==start) return {{start,1}};
            return {{start,ramp?0.:1.},{phase.cfg.tend,1}};
        }
        const auto it=amplitudes.find(name);
        require(it!=amplitudes.end(),"Undefined amplitude "+name);
        if (total_time.count(name)) return it->second;
        auto result=it->second;
        if (second) for (auto& p:result) p.time+=start;
        else if (model.preload) {
            // A step-time amplitude propagated from the preload is held at
            // its terminal value even if its table extends past that step.
            const double end=phase.cfg.tend,value=scalar_value(result,end);
            while (!result.empty() && result.back().time>=end) result.pop_back();
            result.push_back({end,value});
        }
        return result;
    }

    static int axis(const Fields& f,int i) {
        const int dof=positive(f.at(i));
        require(dof<=6,"Expected DOF in 1..6");
        return dof-1;
    }

    using Key=std::pair<int,int>;
    using Stages=std::map<Key,int>;

    void boundary(const ScopedBlock& action,const Fields& f,const std::vector<int>& selected,
                  Stages& assigned,const std::map<Key,double>& previous) {
        const auto& b=*action.block;
        require(f.size()>=2 && f.size()<=4,"Expected target, DOF or preset, [end DOF], [value]");
        const auto name=uppercase(f[1]);
        const bool velocity=b.option("TYPE")=="VELOCITY";
        unsigned char mask=0;
        if (name=="ENCASTRE") mask=63;
        else if (name=="PINNED") mask=7;
        else if (name=="XSYMM") mask=FixX|FixRY|FixRZ;
        else if (name=="YSYMM") mask=FixY|FixRX|FixRZ;
        else if (name=="ZSYMM") mask=FixZ|FixRX|FixRY;
        const bool preset=mask!=0;
        const double value=field(f,3);
        if (!preset) {
            const int first=axis(f,1), last=f.size()>2 && !f[2].empty()?axis(f,2):first;
            require(first<=last,"Invalid boundary DOF range");
            for (int i=first;i<=last;++i) mask|=static_cast<unsigned char>(1<<i);
        } else require(f.size()==2,"Unexpected data after boundary preset");
        auto curve=history(action,!velocity);
        for (auto& p:curve) p.value*=value;
        for (int id:selected) {
            const auto& n=nodes.at(id);
            for (int i=0;i<6;++i) if ((mask>>i)&1) {
                const Key key{id,i};
                const auto inserted=assigned.emplace(key,action.step);
                if (!inserted.second) {
                    if (inserted.first->second!=action.step) continue;
                    require(!value,"Duplicate prescribed motion");
                    continue;
                }
                const auto it=previous.find(key);
                const double start=it!=previous.end() && action.step==2 && !velocity &&
                                   !b.options.count("AMPLITUDE") ? it->second : 0.;
                if (!value && !start) {
                    const auto bit=static_cast<unsigned char>(1<<i);
                    if (n.solid>=0 && i<3) model.solid_bc[n.solid]|=bit;
                    if (n.beam>=0) model.beam_bc[n.beam]|=bit;
                    continue;
                }
                if (action.step==2 && !velocity && !b.options.count("AMPLITUDE") && curve.size()==2)
                    curve.front().value=start;
                require(i<3 || n.beam>=0,"Prescribed rotation requires a beam or shell node");
                if (n.solid>=0 && i<3) model.solid_motion.push_back({n.solid,i,curve,velocity});
                if (n.beam>=0) model.beam_motion.push_back({n.beam,i,curve,velocity});
            }
        }
    }

    void initial_velocity(const Fields& f,const std::vector<int>& selected) {
        require(f.size()==3,"Expected target, DOF, initial velocity");
        const int i=axis(f,1);
        const T value=T(real(f[2]));
        model.solid_v.resize(model.solid.X0.size());
        model.beam_v.resize(model.beam_x.size());
        model.beam_omega.resize(model.beam_x.size());
        auto set=[&](Vec<T>& v){(i%3==0 ? v.x : i%3==1 ? v.y : v.z)=value;};
        for (int id:selected) {
            const auto& n=nodes.at(id);
            require(i<3 || n.beam>=0,"Angular velocity requires a beam or shell node");
            if (n.solid>=0 && i<3) set(model.solid_v[n.solid]);
            if (n.beam>=0) set((i<3 ? model.beam_v : model.beam_omega)[n.beam]);
        }
    }

    // Gravity is filtered by part in the solver. Split a partially selected
    // part instead of leaking acceleration onto the rest of its elements.
    void gravity(const Fields& f,const std::vector<int>& selected,const TimeCurve& curve) {
        require(f.size()==6,"Expected target, GRAV, magnitude, x, y, z");
        require(model.load_body_x.empty() && model.load_body_y.empty() && model.load_body_z.empty(),
                "Only one GRAV vector is supported");
        const auto dir=vector3(f,3);
        const double length=std::sqrt(dot(dir,dir));
        require(length>0,"GRAV direction cannot vanish");
        const auto g=dir*(real(f[2])/length);
        auto assign=[&](TimeCurve& out,double factor) {
            if (factor) for (const auto& p:curve) out.push_back({p.time,p.value*factor});
        };
        assign(model.load_body_x,g.x);
        assign(model.load_body_y,g.y);
        assign(model.load_body_z,g.z);
        if (selected.size()==elements.size()) return;
        std::map<int,std::size_t> totals,counts;
        for (const auto& e:elements) ++totals[e.second.pid];
        for (int id:selected) ++counts[elements.at(id).pid];
        int next=int(sections.size());
        model.load_body_psid=1;
        std::map<int,int> part;
        for (const auto& entry:counts) {
            const int id=entry.first;
            part[id]=entry.second==totals.at(id) ? id : ++next;
            model.part_sets[1].push_back(part[id]);
            if (part[id]!=id) {
                auto copy=[&](auto& table) {
                    if (table.count(id)) table.emplace(part[id],table.at(id));
                };
                copy(model.multiphysics.thermal_material);
                copy(model.part_rayleigh_alpha);
                copy(model.part_rayleigh_beta);
            }
        }
        const std::set<int> region(selected.begin(),selected.end());
        auto pid=[&](int id) {
            const int original=elements.at(id).pid;
            return region.count(id) ? part.at(original) : original;
        };
        auto update=[&](const auto& keys,auto& pids) {
            for (std::size_t j=0;j<keys.size();++j) pids[j]=pid(keys[j]);
        };
        update(model.solid_ids,model.solid_part_id);
        update(model.shell_ids,model.shell_part_id);
        update(model.beam_ids,model.beam_part_id);
        for (std::size_t j=0;j<model.point_mass_ids.size();++j)
            model.point_masses[j].pid=pid(model.point_mass_ids[j]);
        input.report.part_count=std::max(input.report.part_count,std::size_t(next));
    }

    void loads() {
        auto& loads=model.applied;
        const int ns=model.solid.node_count();
        Stages prescribed,concentrated,pressure,temperatures;
        std::map<Key,double> previous;
        if (model.preload) {
            const auto& first=*model.preload;
            auto save=[&](const auto& motions,const auto& labels) {
                for (const auto& d:motions) {
                    const auto& p=d.displacement;
                    const double t=first.cfg.tend;
                    previous[{labels.at(d.node),d.axis}]=d.velocity ?
                        structural_detail::Curve{0,int(p.size())}.integral(p.data(),0,t) : scalar_value(p,t);
                }
            };
            save(first.solid_motion,first.solid_node_ids);
            save(first.beam_motion,first.beam_node_ids);
        }
        // Resolve by external ID and component, not set name. OP=MOD may
        // replace a single member of an inherited set. OP=NEW drops only
        // older rows of that keyword, including model-level boundaries.
        std::map<std::string,int> reset;
        for (const auto& a:actions) if (a.step<=step && a.block->option("OP")=="NEW")
            reset[a.block->key]=std::max(reset[a.block->key],a.step);
        bool gravity_set=false;
        for (int stage=step;stage>=0;--stage) for (const auto& action:actions) {
            const auto& b=*action.block;
            if (action.step!=stage || stage<reset[b.key]) continue;
            where=b.source;
            if (b.rows.empty() && b.option("OP")=="NEW") continue;
            require(!b.rows.empty(),"Missing data for "+b.key);
            const bool distributed=b.key=="*DLOAD";
            const int index=int(loads.curves.size());
            if (distributed || b.key=="*CLOAD") loads.curves.push_back(history(action));
            for (const auto& row:b.rows) {
                where=row.source;
                const auto f=split(row.data);
                require(f.size()>=2,"Missing data for "+b.key);
                const bool grav=distributed && uppercase(f[1])=="GRAV";
                const auto selected=grav && f[0].empty() ? element_order : ids(f[0],action.prefix,!distributed);
                const bool initial=b.key=="*INITIAL CONDITIONS";
                const bool thermal_dof=b.key=="*BOUNDARY" && f[1]=="11";
                if (b.key=="*TEMPERATURE" || (initial && b.option("TYPE")=="TEMPERATURE") || thermal_dof) {
                    require(model.multiphysics.thermal(),"Temperature requires a thermal analysis");
                    if (thermal_dof)
                        require(f.size()==4 && (f[2].empty() || f[2]=="11") && b.option("TYPE").empty(),
                                "Expected target, 11, 11, temperature");
                    else require(f.size()==2,"Expected target and temperature");
                    auto& heat=model.multiphysics;
                    auto& data=initial ? heat.initial_temp : heat.temp_bc;
                    const double value=real(f[thermal_dof?3:1]);
                    auto curve=b.options.count("AMPLITUDE") ? history(action) : TimeCurve{{0,1}};
                    for (auto& p:curve) p.value*=value;
                    for (int id:selected) {
                        const int node=nodes.at(id).solid;
                        require(node>=0,"Expected a solid thermal node");
                        const auto item=temperatures.emplace(Key{id,initial?0:1},stage);
                        if (item.second) data.push_back({node,curve});
                        else require(item.first->second!=stage,"Duplicate nodal temperature");
                    }
                } else if (initial) initial_velocity(f,selected);
                else if (b.key=="*BOUNDARY") boundary(action,f,selected,prescribed,previous);
                else if (grav) {
                    if (!gravity_set) gravity(f,selected,loads.curves[index]);
                    gravity_set=true;
                } else if (!distributed) {
                    require(f.size()==3,"Expected target, DOF, concentrated load");
                    const int i=axis(f,1);
                    const auto scale=real(f[2]);
                    for (int id:selected) {
                        if (concentrated.emplace(Key{id,i},stage).first->second!=stage) continue;
                        const auto& n=nodes.at(id);
                        const int node=n.beam>=0?ns+n.beam:i<3?n.solid:-1;
                        require(node>=0,"CLOAD requires an active DOF");
                        loads.nodes.push_back({node,i,index,scale});
                    }
                } else {
                    require(f.size()==3,"Expected target, face, pressure");
                    const int number=f[1].size()==1 ? 0 : f[1][1]-'0';
                    for (int id:selected) {
                        if (pressure.emplace(Key{id,number},stage).first->second!=stage) continue;
                        const auto& e=elements.at(id);
                        const auto corners=face(e.type,number);
                        const bool shell=e.type.kind==Kind::Shell;
                        SurfaceLoad load;
                        load.history=index;
                        load.scale=real(f[2])*(shell && number!=2 ? -1 : 1);
                        for (int j=0;j<4;++j) {
                            const auto& n=nodes.at(e.nodes[corners[j]]);
                            load.node[j]=shell ? ns+n.beam : n.solid;
                        }
                        loads.faces.push_back(load);
                    }
                }
            }
        }
    }

    void read() {
        input.parse();
        auto& report=input.report;
        if (!report.unsupported_blockers.empty()) {
            // Unsupported records may prevent resolving sets or sections.
            // Report the raw card counts without trying to solve a subset.
            for (const auto& b:input.blocks) {
                if (b.key=="*NODE") report.raw_node_count+=b.rows.size();
                if (b.key=="*ELEMENT") report.raw_element_count+=b.rows.size();
                if (b.key=="*AMPLITUDE") ++report.curve_count;
                if (b.key=="*PART") ++report.part_count;
            }
            return;
        }
        flatten();
        report.raw_node_count=nodes.size();
        report.raw_element_count=elements.size();
        report.part_count=sections.size();
        report.curve_count=amplitudes.size();
        for (const auto& item:elements) {
            switch(item.second.type.kind) {
            case Kind::Solid: ++report.raw_solid_count; break;
            case Kind::Shell: ++report.raw_shell_count; break;
            case Kind::Beam: case Kind::Truss: ++report.raw_beam_count; break;
            case Kind::Mass: ++report.raw_mass_count; break;
            }
        }
        configure(1);
        mesh();
        interfaces();
        if (procedures[2]) {
            auto next=model;
            loads();
            model.cfg.validate();
            next.preload=std::make_shared<StructuralModel<T>>(std::move(model));
            model=std::move(next);
            model.implicit={};
            model.cfg.dt=0;
            configure(2);
        }
        loads();
        model.cfg.validate();
    }

public:
    explicit Reader(const std::string& path):input(path),where(input.where) {}

    DeckCheckReport check() {
        try {
            read();
            return std::move(input.report);
        } catch (const std::exception& e) { throw input.error(e); }
    }

    StructuralModel<T> run(DeckInfo* summary) {
        try {
            read();
            if (input.report.unsupported_blockers.empty()) {
                if (summary) {
                    *summary=DeckInfo{};
                    summary->input_files=input.report.files;
                    summary->title=model.title;
                    summary->raw_node_count=nodes.size();
                    summary->deformable_solid_count=model.solid_ids.size();
                    summary->beam_count=model.beams.size();
                    summary->shell_count=model.shells.size();
                    summary->mass_count=model.point_masses.size();
                }
                return std::move(model);
            }
        } catch (const std::exception& e) { throw input.error(e); }
        const auto& b=input.report.unsupported_blockers.front();
        const auto message=b.file+":"+std::to_string(b.line)+": "+b.keyword+" "+b.reason;
        if (input.chained()) throw UnsupportedAbaqusBlocker(message);
        throw std::runtime_error(message);
    }
};

} // namespace fhy::abaqus_detail

namespace fhy {

inline DeckCheckReport check_abaqus_deck(const std::string& path) {
    return abaqus_detail::Reader<double>(path).check();
}

template<class T>
StructuralModel<T> load_abaqus_deck(const std::string& path,DeckInfo* info=nullptr) {
    return abaqus_detail::Reader<T>(path).run(info);
}

} // namespace fhy
