#pragma once

#include "lsdyna_database.hpp"
#include <cstring>
#include <cstdint>
#include <sstream>
#include <utility>

namespace fhy {
namespace lsda_detail {

// R12.1 MPP LSDA profile: length and offset are little-endian 64-bit,
// command and type are one byte. Every record length includes its header.
inline constexpr unsigned char header[]={8,8,8,1,1,1,0,0};
enum Command : unsigned char { cd=2, data=3, variable=4, begin_table=5, end_table=6, table_offset=7 };
enum Type : unsigned char { i1=1, i4=3, i8=4, r4=9, r8=10 };

inline unsigned width(unsigned type) {
    if (!type || type>10) throw std::runtime_error("Unsupported LSDA type");
    return type>8 ? (type==9 ? 4u : 8u) : 1u<<((type-1)%4);
}

inline bool little_endian() {
    const std::uint16_t one=1;
    return *reinterpret_cast<const unsigned char*>(&one)==1;
}

template<class U>
void put(std::ostream& out,U value) {
    auto* p=reinterpret_cast<char*>(&value);
    if (!little_endian()) std::reverse(p,p+sizeof(U));
    out.write(p,sizeof(U));
}

template<class U>
U get(std::istream& in) {
    U value;
    auto* p=reinterpret_cast<char*>(&value);
    in.read(p,sizeof(U));
    if (!little_endian()) std::reverse(p,p+sizeof(U));
    return value;
}

struct Symbol {
    unsigned char type;
    std::uint64_t offset,count;
};

class Archive {
    std::ofstream out;
    std::uint64_t link=17;
    std::map<std::string,std::map<std::string,Symbol>> index;
    std::string cwd;

    std::uint64_t position() { return std::uint64_t(std::streamoff(out.tellp())); }
    void record(Command command,std::uint64_t payload) {
        put(out,payload+9); put(out,command);
    }
    void change(const std::string& path) {
        record(cd,path.size());
        out.write(path.data(),std::streamsize(path.size()));
    }
    void field(const std::string& name,Type type,std::uint64_t count) {
        if (name.empty() || name.size()>255) throw std::invalid_argument("Invalid LSDA variable name");
        index[cwd][name]={type,position(),count};
        record(data,2+name.size()+width(type)*count);
        put(out,type);
        put(out,static_cast<unsigned char>(name.size()));
        out.write(name.data(),std::streamsize(name.size()));
    }
public:
    explicit Archive(const std::filesystem::path& path) {
        if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path());
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out.open(path,std::ios::binary);
        out.write(reinterpret_cast<const char*>(header),sizeof(header));
        record(table_offset,8);
        put(out,std::uint64_t(0));
        change("/");
    }
    void directory(const std::string& path) { cwd=path; change(path); }
    void text(const std::string& name,const std::string& value) {
        field(name,i1,value.size());
        out.write(value.data(),std::streamsize(value.size()));
    }
    void integer(const std::string& name,std::int32_t value) {
        field(name,i4,1); put(out,value);
    }
    void integer64(const std::string& name,std::int64_t value) {
        field(name,i8,1); put(out,value);
    }
    void integers(const std::string& name,const std::vector<int>& values,bool wide=false) {
        if (values.empty()) return;
        field(name,wide ? i8 : i4,values.size());
        for (int v : values) {
            if (wide) put(out,std::int64_t(v));
            else put(out,std::int32_t(v));
        }
    }
    void number(const std::string& name,double value,bool wide=false) {
        field(name,wide ? r8 : r4,1);
        if (wide) put(out,value);
        else put(out,float(value));
    }
    void numbers(const std::string& name,const std::vector<double>& values) {
        if (values.empty()) return;
        field(name,r4,values.size());
        for (double x : values) put(out,float(x));
    }

    // R12 chains symbol tables through the offset in the *preceding*
    // END record (or the file's first offset record). Publish last so a
    // live reader sees a complete prefix. Memory is bounded by one sample.
    void publish() {
        if (index.empty()) return;
        const auto start=position();
        record(begin_table,0);
        for (const auto& dir : index) {
            change(dir.first);
            for (const auto& entry : dir.second) {
                const auto& name=entry.first;
                const auto& sym=entry.second;
                record(variable,name.size()+17);
                out.write(name.data(),std::streamsize(name.size()));
                put(out,sym.type); put(out,sym.offset); put(out,sym.count);
            }
        }
        record(end_table,8);
        const auto next=position();
        put(out,std::uint64_t(0));
        const auto end=position();
        out.seekp(std::streamoff(start)); put(out,end-start);
        out.seekp(std::streamoff(link)); put(out,start);
        out.seekp(std::streamoff(end));
        out.flush();
        link=next;
        index.clear();
    }
    void close() { if (out.is_open()) { publish(); out.close(); } }
};

} // namespace lsda_detail

// Follow real LSDA symbol tables. Only the requested array is loaded,
// including on multi-table files with relative CD records and nested groups.
class BinoutReader {
    mutable std::ifstream in;
    std::map<std::string,lsda_detail::Symbol> index;

    static void check(bool ok) {
        if (!ok) throw std::runtime_error("Malformed R12 LSDA record");
    }
    static std::string resolve(std::string path,const std::string& name) {
        if (!name.empty() && name.front()=='/') path.clear();
        std::istringstream parts(name);
        std::string component;
        while (std::getline(parts,component,'/')) {
            if (component.empty() || component==".") continue;
            if (component=="..") path.resize(path.empty() ? 0 : path.rfind('/'));
            else path+="/"+component;
        }
        return path;
    }
    std::string bytes(std::uint64_t count) const {
        std::string result(std::size_t(count),'\0');
        if (count) in.read(result.data(),std::streamsize(count));
        return result;
    }
    void read_index() {
        using namespace lsda_detail;
        in.seekg(0,std::ios::end);
        const auto size=std::uint64_t(std::streamoff(in.tellg()));
        in.seekg(0);
        check(size>=25 && bytes(8)==std::string(reinterpret_cast<const char*>(header),8));
        check(get<std::uint64_t>(in)==17 && in.get()==table_offset);
        auto offset=get<std::uint64_t>(in);
        std::uint64_t lower=25;
        while (offset) {
            check(offset>=lower && offset<=size-9);
            in.seekg(std::streamoff(offset));
            const auto length=get<std::uint64_t>(in);
            check(in.get()==begin_table && length>=26 && length<=size-offset);
            const auto end=offset+length;
            std::string cwd;
            for (auto pos=offset+9; ; ) {
                check(end-pos>=9);
                const auto n=get<std::uint64_t>(in);
                const auto command=in.get();
                check(n>=9 && n<=end-pos);
                if (command==end_table) {
                    check(n==17 && pos+n==end);
                    offset=get<std::uint64_t>(in);
                    lower=end;
                    break;
                }
                if (command==cd) {
                    check(n<=65544);
                    cwd=resolve(cwd,bytes(n-9));
                    check(cwd.size()<=65535);
                } else {
                    check(command==variable && n>26 && n<=281);
                    const auto name=bytes(n-26);
                    const auto type=get<unsigned char>(in);
                    const auto at=get<std::uint64_t>(in);
                    const auto count=get<std::uint64_t>(in);
                    check(at>=25 && at<offset && count<=(offset-at)/width(type));
                    index[cwd+"/"+name]={type,at,count};
                }
                pos+=n;
            }
        }
    }
    lsda_detail::Symbol locate(const std::string& path) const {
        using namespace lsda_detail;
        const auto key=resolve("",path);
        const auto& sym=index.at(key);
        const auto name=key.substr(key.rfind('/')+1);
        in.seekg(std::streamoff(sym.offset));
        check(get<std::uint64_t>(in)==11+name.size()+width(sym.type)*sym.count &&
              in.get()==data && in.get()==sym.type && in.get()==int(name.size()) &&
              bytes(name.size())==name);
        return sym;
    }
public:
    explicit BinoutReader(const std::filesystem::path& path) {
        in.exceptions(std::ios::badbit|std::ios::failbit);
        in.open(path,std::ios::binary);
        read_index();
    }
    bool contains(const std::string& path) const { return index.count(resolve("",path))!=0; }
    const auto& symbols() const { return index; }
    std::string text(const std::string& path) const {
        const auto sym=locate(path);
        check(sym.type==1 || sym.type==5);
        return bytes(sym.count);
    }
    template<class U=double>
    std::vector<U> read(const std::string& path) const {
        using lsda_detail::get;
        const auto sym=locate(path);
        std::vector<U> result(std::size_t(sym.count));
        for (auto& value : result) {
            switch (sym.type) {
                case 1: value=U(get<std::int8_t>(in)); break;
                case 2: value=U(get<std::int16_t>(in)); break;
                case 3: value=U(get<std::int32_t>(in)); break;
                case 4: value=U(get<std::int64_t>(in)); break;
                case 5: value=U(get<std::uint8_t>(in)); break;
                case 6: value=U(get<std::uint16_t>(in)); break;
                case 7: value=U(get<std::uint32_t>(in)); break;
                case 8: value=U(get<std::uint64_t>(in)); break;
                case 9: value=U(get<float>(in)); break;
                case 10: value=U(get<double>(in)); break;
                default: check(false);
            }
        }
        return result;
    }
    double scalar(const std::string& path) const {
        const auto v=read(path);
        check(v.size()==1);
        return v.front();
    }
};

// R12 branch layout. The time base is independent for each database,
// including on decks that request a different DT for every history.
template<class T>
class BinoutWriter : private database_detail::Histories<T> {
    using History=database_detail::History;
    lsda_detail::Archive out;
    std::map<std::string,std::uint64_t> counters;

    void metadata(int slot,const History& h) {
        out.directory("/"+h.name+"/metadata");
        std::string title=this->m.title.empty() ? "OpenExplicit" : this->m.title;
        title.resize(80,' ');
        out.text("title",title);
        out.text("version","OpenExplicit");
        out.text("revision","1.9.0     ");
        out.text("date","01/01/2027");
        out.text("build_id","OpenExplicit v1.9.0  ");
        if (slot==0) {
            // R12 time-step controller enumeration, including reserved positions.
            out.text("element_types","node,solid,beam,shell,tshell,discrete,beam,sph,incpNS,CESEfl,"
                "DE sphere,madymo,seatbelt,load curve,user solid,user shell,iso1 solid,iso1 shell,"
                "rigid node, ,CPM,spg, , , , , , , ,seatbelt,seatbelt,slipring,retractor,pretesion.,"
                "sensor,accelerom.,beam pull.,inertia,beam sour., ,dt2ms,-----, , , , , , , , , , , , , , , , , ,subsystem, , , , ");
        } else if (slot==7) {
            out.text("states",h.name=="elout/solid" ? "elastic,plastic,failure,   ,temp" :
                     "elastic,plastic,failure,   ,temp,stress");
            if (h.name=="elout/shell") out.text("system","local ");
        } else if (slot==2) {
            out.integers("force_ids",h.ids);
            out.integers("moment_ids",h.ids);
            const std::vector<int> spc(h.ids.size());
            out.integers("spc_ids",spc); out.integers("spc_mids",spc);
        } else if (slot!=4 && !h.ids.empty()) {
            out.integers("ids",h.ids,slot==5);
            auto legend=h.ids;
            if (slot==3) {
                out.integers("side",h.tags.at("side"));
                legend.resize(h.ids.size()/2);
                for (std::size_t i=0;i<legend.size();++i) legend[i]=h.ids[2*i];
            }
            if (slot==6) {
                const std::vector<int> local(h.ids.size());
                out.integers("rigidbody",local);
                out.integers("accelerometer",local);
                out.integers("coordinate_system",local);
            }
            out.text("legend",std::string(80*legend.size(),' '));
            out.integers("legend_ids",legend,slot!=1);
        }
    }

    void write(int slot,const Step& step,const History& h) {
        auto& sequence=counters[h.name];
        if (sequence==0) metadata(slot,h);
        std::ostringstream path;
        path.imbue(std::locale::classic());
        path << '/' << h.name << "/d" << std::setw(6) << std::setfill('0') << ++sequence;
        out.directory(path.str());
        out.number("time",step.time,slot==5);
        if (slot==0 || slot==4 || slot==5 || slot==7) {
            if (!(step.step>=0 && step.step<std::numeric_limits<std::int32_t>::max()))
                throw std::overflow_error("LSDA cycle outside I4 range");
            out.integer("cycle",std::int32_t(step.step)+1);
        }
        if (slot==0) {
            // There is no element ID for a prescribed/global step.
            out.integer("ts_eltype",0); out.integer64("ts_part",0); out.integer64("ts_element",0);
            out.integer("nzc",0);
        }
        if (slot==4) out.integer("num_nodal",0);
        if (slot==4 || slot==7) out.integers("ids",h.ids);
        for (const auto& field : h.tags)
            if (field.first!="side") out.integers(field.first,field.second);
        for (const auto& field : h.values)
            if (field.first.find('/')==std::string::npos) out.numbers(field.first,field.second);
        if (slot==2 && !h.ids.empty()) {
            out.directory(path.str()+"/misc");
            for (const auto& field : h.values)
                if (field.first.compare(0,5,"misc/")==0) out.numbers(field.first.substr(5),field.second);
        }
    }
public:
    BinoutWriter(const std::filesystem::path& path,const StructuralModel<T>& model)
        : database_detail::Histories<T>(model), out(path) {}

    void append(const StructuralState<T>& s,const std::vector<SectionForce>& sections,
                unsigned mask=OutputSchedule::databases) {
        this->sample(s,sections,mask,[&](int slot,const History& h) { write(slot,s.step,h); });
        out.publish();
    }

    void close() { out.close(); }
};
} // namespace fhy
