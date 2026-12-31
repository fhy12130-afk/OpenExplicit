#pragma once

#include "contact_3d.hpp"
#include "structural_model.hpp"
#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <map>
#include <set>
#include <utility>

namespace fhy {
namespace contact3d {

struct Selection {
    std::map<int,std::vector<Owner>> nodes;
    std::map<int,double> skin;
    std::vector<int> faces;
    double max_skin=0;
};

template<class T>
struct Workspace {
    std::vector<Node> nodes;
    std::vector<Face> faces;
    std::vector<Query> queries;
    std::vector<Tie> ties;
    std::vector<Owner> owners;
    std::vector<Law> laws;
    std::vector<int> ranges;
    std::vector<Partial> partial;
    std::vector<int> excluded, ptr, body_ptr, body_nodes, heads, first, next;
    std::vector<Incidence> entries;
    std::vector<Particle<T>> points;
    std::vector<Vec<T>> forces;
    std::vector<Box<T>> boxes;
    std::vector<Hit<T>> hits;
    std::vector<Vec<double>> samples;
    double inverse_cell=0;
    int dirty=1;

    template<class Map>
    Engine<T> view(Map& map, StructuralResult<T>& result) {
        if (laws.empty()) return {};
        auto& s=result.state;
        return {int(nodes.size()),int(faces.size()),int(queries.size()),int(laws.size()),
                int(heads.size())-1,inverse_cell,map(laws),map(nodes),map(faces),map(queries),
                map(ties),map(owners),map(excluded),map(ptr),map(body_ptr),map(body_nodes),
                map(entries),map(points),map(forces),map(boxes),map(hits),map(heads),map(first),
                map(next),map.scalar(dirty),map(s.contact_springs),map(s.rigid_contact),
                map(s.contact_resultants),map(result.peak_contact_force),map(samples),
                map(result.exposed_contacts),int(partial.size()),map(ranges),map(partial)};
    }

    // Build contact topology in reference coordinates. The order depends
    // only on the input deck, never on the current deletion mask or restart.
    void build(const StructuralModel<T>& m) {
        if (m.contacts.empty()) return;
        if (m.contacts.size()>INT_MAX/2) throw std::length_error("Too many contact interfaces");
        const auto& mesh=m.solid;
        const int es=mesh.element_count();
        std::map<std::pair<int,int>,int> index;
        std::map<int,int> shared, reverse;
        for (auto a : m.shared_nodes) { shared[a.solid]=a.beam; reverse[a.beam]=a.solid; }
        auto canonical=[&](ContactPoint p) {
            if (p.body==-1 && shared.count(p.node)) return ContactPoint{shared.at(p.node),-2};
            return p;
        };
        std::map<std::pair<int,int>,int> member;
        for (int i=0; i<int(m.rigid_bodies.size()); ++i) {
            const auto& b=m.rigid_bodies[i];
            for (int n : b.solid_nodes) {
                const auto p=canonical({n,-1});
                member[{p.body,p.node}]=i;
            }
            for (int n : b.beam_nodes) member[{-2,n}]=i;
        }
        auto point=[&](ContactPoint p) {
            p=canonical(p);
            const auto key=std::make_pair(p.body,p.node);
            if (nodes.size()>=INT_MAX-1) throw std::length_error("Too many contact nodes");
            const auto it=index.emplace(key,int(nodes.size()));
            if (!it.second) return it.first->second;
            const int n=p.node;
            Vec<double> x{};
            if (p.body==-1) x={mesh.X0.at(n),mesh.Y0.at(n),mesh.Z0.at(n)};
            else if (p.body==-2) x=fp64(m.beam_x.at(n));
            else x=m.rigid_bodies.at(p.body).points.at(n).x;
            const double mass=p.body<0 ? 0. : m.rigid_bodies[p.body].points[n].mass;
            nodes.push_back({p,x,member.count(key) ? member.at(key) : p.body,mass});
            return it.first->second;
        };
        auto solid_point=[&](int n) { return point({n,-1}); };
        auto bulk=[](double e,double nu) { return e/(3*(1-2*nu)); };
        auto solid_bulk=[&](int e) {
            const auto& mat=m.material(e);
            if (mat.eos_model()!=EosModel::None) return mat.extended().eos.bulk(mat.rho);
            if (mat.material==MaterialModel::KCConcrete) return mat.kc.eos_Ku[0];
            if (mat.material==MaterialModel::CSCM) return mat.cscm.K;
            return bulk(mat.young,mat.poisson);
        };
        auto volume=[&](int e) {
            if (!m.restart_solid_mass.empty()) {
                const auto& cfg=m.material(e);
                return double(m.restart_solid_mass[e])/T(cfg.material==MaterialModel::KCConcrete ? cfg.kc.rho : cfg.rho);
            }
            Vec<double> x[8]{};
            for (int a=0; a<mesh.corners(e); ++a) {
                const int n=mesh.nodes[a*es+e];
                x[a]={mesh.X0[n],mesh.Y0[n],mesh.Z0[n]};
            }
            return solid_geometry(mesh.form(e),x).volume;
        };
        // Bulk penalties use original area squared divided by original
        // volume, even after a dynamic stage resets nodal displacements.
        const auto penalty_reference=[&](int i) {
            if (m.restart_contact_reference.empty() || nodes[i].point.body>=0) return nodes[i].ref;
            const auto p=m.restart_contact_reference.find(external_node(m,i));
            return p==m.restart_contact_reference.end() ? nodes[i].ref : p->second;
        };
        // A node-set slave can also be a shared corner or line end.
        std::map<int,std::vector<Owner>> six;
        std::map<int,double> thickness;
        for (int e=0; e<int(m.shells.size()); ++e) {
            const auto& h=m.shells[e];
            for (int a=0; a<h.count; ++a) {
                const int n=h.node[a];
                six[n].push_back({Owner::Shell,e});
                thickness[n]=std::max(thickness[n],double(h.h));
            }
        }
        for (int e=0; e<int(m.beams.size()); ++e) {
            six[m.beams[e].a].push_back({Owner::Beam,e});
            six[m.beams[e].b].push_back({Owner::Beam,e});
        }
        auto solid_owners=[&](int i, auto accept) {
            const auto p=nodes[i].point;
            const int n=p.body==-1 ? p.node : p.body==-2 && reverse.count(p.node) ? reverse.at(p.node) : -1;
            if (n>=0) for (int j=mesh.node_corner_ptr[n]; j<mesh.node_corner_ptr[n+1]; ++j)
                accept(mesh.node_corner_idx[j]%es);
        };
        auto select=[&](const ContactSpec& c, bool slave, int group, bool nodal) {
            const int id=slave ? c.ssid : c.msid;
            const bool all=c.kind==ContactKind::Single && !id;
            const int type=all ? 5 : slave ? c.sstyp : c.mstyp;
            const double size=slave ? c.sst : c.mst, mult=slave ? c.sfst : c.sfmt;
            auto skin=[&](double h) { return .5*(size>0 ? size : h*mult); };
            std::set<int> pids;
            if (type==2) {
                const auto& ids=m.part_sets.at(id);
                pids.insert(ids.begin(),ids.end());
            }
            auto selected=[&](int pid) { return type==5 || (type==3 && pid==id) || pids.count(pid); };
            Selection out;
            auto add_node=[&](int i, double h) {
                out.nodes.try_emplace(i);
                out.skin[i]=std::max(out.skin[i],h);
                out.max_skin=std::max(out.max_skin,h);
            };
            auto store=[&](Face f, double modulus, double height, double vol=0.) {
                if (faces.size()>=INT_MAX/8) throw std::length_error("Too many contact segments");
                const int j=int(faces.size());
                f.group=group;
                if (f.count==3) f.node[3]=f.node[2];
                const auto a=penalty_reference(f.node[2])-penalty_reference(f.node[0]);
                const auto b=penalty_reference(f.node[3])-penalty_reference(f.node[1]);
                const auto normal=cross(a,b);
                const double area=.5*std::sqrt(dot(normal,normal));
                if (!(area>0 && std::isfinite(area))) throw std::invalid_argument("Degenerate contact segment");
                f.length=std::sqrt(area);
                double depth=vol>0 ? vol/area : height>0 ? height : f.length;
                if (f.left>=0) {
                    modulus=solid_bulk(f.left);
                    depth=volume(f.left)/area;
                }
                if (modulus<=0) modulus=bulk(m.cfg.young,m.cfg.poisson);
                f.bulk=modulus;
                f.stiffness=modulus*area/depth;
                if (f.right>=0) {
                    f.reverse_bulk=solid_bulk(f.right);
                    f.reverse_stiffness=f.reverse_bulk*area*area/volume(f.right);
                }
                f.radius=.4*f.length;
                out.faces.push_back(j);
                faces.push_back(f);
                for (int a0=0; a0<f.count; ++a0) {
                    const int n=f.node[a0];
                    add_node(n,f.skin);
                    out.nodes[n].push_back({Owner::Segment,j});
                }
            };
            auto explicit_face=[&](const ContactFace& face) {
                Face f{};
                if (face.count!=3 && face.count!=4) throw std::invalid_argument("Invalid contact segment");
                f.count=face.count;
                f.shell=face.shell;
                f.sheet=f.shell>=0 || face.thickness>0;
                f.skin=skin(face.thickness);
                for (int a=0; a<f.count; ++a) f.node[a]=point(face.p[a]);
                if (!f.sheet) solid_owners(f.node[0],[&](int e) {
                    int found=0;
                    for (int a=0; a<mesh.corners(e); ++a) {
                        const int n=solid_point(mesh.nodes[a*es+e]);
                        for (int b=0; b<f.count; ++b) found+=n==f.node[b];
                    }
                    if (found==f.count) {
                        if (f.left<0) f.left=e;
                        else f.right=e;
                    }
                });
                store(f,face.bulk,face.thickness,face.volume);
            };
            if (slave ? c.explicit_slave : c.explicit_master) {
                for (auto p : (slave ? c.slave_nodes : c.master_nodes)) {
                    const int i=point(p);
                    p=nodes[i].point;
                    add_node(i,skin(p.body==-2 ? thickness[p.node] : 0.));
                    solid_owners(i,[&](int e) { out.nodes[i].push_back({Owner::Solid,e}); });
                    if (p.body==-2) for (auto o : six[p.node]) out.nodes[i].push_back(o);
                }
                for (const auto& f : (slave ? c.slave_faces : c.master_faces)) explicit_face(f);
            } else {
                using Key=std::array<int,4>;
                std::map<Key,Face> solid_faces;
                for (int e=0; e<es; ++e) {
                    if (!selected(m.solid_part_id.empty()?1:m.solid_part_id[e])) continue;
                    const int count=mesh.corners(e);
                    if (nodal) {
                        for (int a=0; a<count; ++a) {
                            const int i=solid_point(mesh.nodes[a*es+e]);
                            add_node(i,skin(0));
                            out.nodes[i].push_back({Owner::Solid,e});
                        }
                        continue;
                    }
                    const auto table=contact_faces(count);
                    for (int j=0; j<(count==8 ? 6 : count==6 ? 5 : 4); ++j) {
                        Face f{};
                        f.count=table[j][2]==table[j][3] ? 3 : 4;
                        f.left=e; f.skin=skin(0);
                        Key key{};
                        for (int a=0; a<4; ++a) {
                            f.node[a]=solid_point(mesh.nodes[table[j][a]*es+e]);
                            key[a]=a<f.count ? f.node[a] : -1;
                        }
                        std::sort(key.begin(),key.end());
                        auto entry=solid_faces.emplace(key,f);
                        if (!entry.second) {
                            auto& other=entry.first->second;
                            if (other.right>=0) throw std::invalid_argument("Non-manifold contact face");
                            other.right=e;
                        }
                    }
                }
                // A tet pair can cover one brick/wedge quad. Split only
                // across a diagonal actually used by adjacent triangles.
                // Keep the two halves independently exposable on deletion.
                if (!solid_faces.empty() && solid_faces.begin()->first[0]==-1) {
                    for (auto& item : solid_faces) {
                        auto& f=item.second;
                        if (f.count!=4 || f.right>=0) continue;
                        auto half=[&](int j) {
                            Key key{-1,f.node[j%4],f.node[(j+1)%4],f.node[(j+2)%4]};
                            std::sort(key.begin(),key.end());
                            return key;
                        };
                        for (int diagonal=0; diagonal<2; ++diagonal) {
                            if (!solid_faces.count(half(diagonal)) &&
                                !solid_faces.count(half(diagonal+2))) continue;
                            for (int j=diagonal; j<4; j+=2) {
                                Face tri=f;
                                tri.count=3;
                                for (int a=0; a<3; ++a) tri.node[a]=f.node[(j+a)%4];
                                tri.node[3]=tri.node[2];
                                auto entry=solid_faces.emplace(half(j),tri);
                                if (!entry.second) {
                                    auto& other=entry.first->second;
                                    if (other.right>=0) throw std::invalid_argument("Non-manifold mixed contact face");
                                    other.right=f.left;
                                }
                            }
                            f.count=0;
                            break;
                        }
                    }
                }
                for (const auto& kv : solid_faces) {
                    const auto& f=kv.second;
                    if (!f.count) continue;
                    if (f.right<0 || c.eroding || !m.initial_solid_alive.empty() ||
                        !m.initial_stress_solid.empty() || m.material(f.left).deletable() ||
                        m.material(f.right).deletable()) store(f,0,0);
                }
                for (int e=0; e<int(m.shells.size()); ++e) {
                    if (!selected(m.shell_part_id.empty()?3:m.shell_part_id[e])) continue;
                    const auto& h=m.shells[e];
                    Face f{};
                    f.count=h.count; f.shell=e; f.sheet=true; f.skin=skin(h.h);
                    for (int a=0; a<h.count; ++a) f.node[a]=point({h.node[a],-2});
                    store(f,bulk(h.mat.E,h.mat.nu),h.h);
                }
                if (nodal) {
                    for (int e=0; e<int(m.beams.size()); ++e) {
                        if (!selected(m.beam_part_id.empty()?2:m.beam_part_id[e])) continue;
                        for (int a=0; a<2; ++a) {
                            const int i=point({a ? m.beams[e].b : m.beams[e].a,-2});
                            add_node(i,skin(0));
                            out.nodes[i].push_back({Owner::Beam,e});
                        }
                    }
                    for (const auto& n : m.rigid_contact_nodes)
                        if (selected(n.first)) add_node(point(n.second),skin(0));
                }
                for (const auto& f : m.rigid_contact_faces)
                    if (selected(f.first)) explicit_face(f.second);
            }
            if (out.nodes.empty() || (group>=0 && out.faces.empty()))
                throw std::invalid_argument("Empty contact node or segment selection");
            return out;
        };

        for (const auto& c : m.contacts) {
            const double values[]={c.fs,c.fd,c.dc,c.vc,c.vdc,c.sst,c.mst,c.fsf,c.sfst,c.sfmt,
                                   c.sfs,c.sfm,c.sofscl};
            for (double x : values)
                if (!(x>=0 && std::isfinite(x))) throw std::invalid_argument("Invalid contact coefficient");
            if (!(c.dt>c.bt && std::isfinite(c.bt) && std::isfinite(c.dt)))
                throw std::invalid_argument("Invalid contact activation times");
            const bool single=c.kind==ContactKind::Single;
            const bool both=c.kind==ContactKind::Surface && (c.automatic || c.eroding || c.isym);
            const bool nodal=c.kind==ContactKind::Nodes || c.kind==ContactKind::TiedNodes;
            const bool tied=c.kind==ContactKind::TiedSurface || c.kind==ContactKind::TiedNodes ||
                            c.kind==ContactKind::TiedEdge;
            const int l=int(laws.size()), g=2*l;
            laws.push_back({c.fs*c.fsf,c.fd*c.fsf,c.dc,c.vc,c.vdc,c.bt,c.dt,c.sofscl,
                            c.soft,int(queries.size()),0,tied,single,c.eroding && c.erosop!=0});
            auto slave=select(c,true,single ? g : both ? g+1 : -1,nodal);
            auto master=single ? Selection{} : select(c,false,g,false);
            auto pass=[&](const Selection& from, const Selection& to, int group, int sign) {
                std::set<int> edge_nodes;
                if (c.kind==ContactKind::TiedEdge && !from.faces.empty()) {
                    std::map<std::pair<int,int>,int> edges;
                    for (int j : from.faces) {
                        const auto& f=faces[j];
                        if (!f.sheet) continue;
                        for (int a=0; a<f.count; ++a)
                            ++edges[std::minmax(f.node[a],f.node[(a+1)%f.count])];
                    }
                    for (const auto& e : edges) if (e.second==1) {
                        edge_nodes.insert(e.first.first); edge_nodes.insert(e.first.second);
                    }
                }
                for (int j : to.faces) {
                    auto& f=faces[j];
                    const double skin=f.skin+from.max_skin;
                    f.radius=std::hypot(std::max(f.radius,skin),.05*f.length+skin);
                }
                for (const auto& kv : from.nodes) {
                    const int i=kv.first;
                    if (c.kind==ContactKind::TiedEdge && !from.faces.empty() && !edge_nodes.count(i)) continue;
                    if (queries.size()>=INT_MAX/2 || owners.size()+kv.second.size()>INT_MAX)
                        throw std::length_error("Contact node adjacency exceeds CSR capacity");
                    const int begin=int(owners.size()), exclude=int(excluded.size());
                    owners.insert(owners.end(),kv.second.begin(),kv.second.end());
                    if (single) {
                        // The topological one-ring is fixed even when a
                        // folded hinge comes close to its own opposite edge.
                        std::set<int> adjacent;
                        for (auto own : kv.second) {
                            const auto& f=faces[own.index];
                            for (int a=0; a<f.count; ++a)
                                for (auto nbr : from.nodes.at(f.node[a])) adjacent.insert(nbr.index);
                        }
                        if (excluded.size()+adjacent.size()>INT_MAX)
                            throw std::length_error("Contact exclusions exceed CSR capacity");
                        excluded.insert(excluded.end(),adjacent.begin(),adjacent.end());
                    }
                    double modulus=0;
                    for (auto own : kv.second)
                        if (own.kind==Owner::Segment) modulus=std::max(modulus,faces[own.index].bulk);
                    const double scale=(sign>0 ? c.sfs : c.sfm)*(both || single ? .5 : 1.);
                    queries.push_back({i,l,group,sign,begin,int(owners.size()),exclude,
                                       int(excluded.size()),from.skin.at(i),scale,modulus});
                }
            };
            pass(slave,single ? slave : master,g,1);
            if (both) pass(master,slave,g+1,-1);
            laws.back().end=int(queries.size());
            if (laws.back().begin==laws.back().end) throw std::invalid_argument("Empty contact slave");
        }
    }

    int external_node(const StructuralModel<T>& m,int i) const {
        const auto p=nodes.at(i).point;
        if (p.body==-1) return m.solid_node_ids.at(p.node);
        if (p.body==-2) return m.beam_node_ids.at(p.node);
        return m.rigid_meshes.at(p.body).node_ids.at(p.node);
    }

    void restore_springs(const StructuralModel<T>& m,StructuralState<T>& s) const {
        std::map<std::array<int,3>,std::size_t> slave;
        std::map<std::array<int,5>,int> host;
        for (std::size_t i=0; i<queries.size(); ++i) {
            const auto& q=queries[i];
            slave[{q.group,nodes[q.node].point.body,external_node(m,q.node)}]=i;
        }
        for (std::size_t i=0; i<faces.size(); ++i) {
            const auto& f=faces[i];
            std::array<int,5> key{f.group};
            for (int a=0; a<4; ++a) key[1+a]=external_node(m,f.node[a]);
            host[key]=int(i);
        }
        for (const auto& a : m.restart_springs) {
            const auto q=slave.find({a.group,a.domain,a.nid});
            const auto f=host.find({a.group,a.host[0],a.host[1],a.host[2],a.host[3]});
            if (q==slave.end() || f==host.end() || s.contact_springs[q->second].face>=0)
                throw std::invalid_argument("Invalid restart contact point or host");
            s.contact_springs[q->second]={cast<T>(a.slip),f->second,a.side};
        }
    }

    void setup(const StructuralModel<T>& m, StructuralResult<T>& r, int capacity, bool restart) {
        if (m.contacts.empty()) return;
        build(m);
        auto& s=r.state;
        if (!restart) {
            s.contact_springs.resize(queries.size());
            if (!m.restart_springs.empty()) restore_springs(m,s);
            s.contact_resultants.resize(laws.size());
            s.rigid_contact.resize(m.rigid_bodies.size());
        }
        if (s.contact_springs.size()!=queries.size()) throw std::runtime_error("Contact history size mismatch");
        for (const auto& h : s.contact_springs)
            if (h.face < -1 || h.face>=int(faces.size()) || (h.face>=0 && h.side!=1 && h.side!=-1))
                throw std::runtime_error("Invalid contact spring host");
        ranges.push_back(0);
        for (const auto& law : laws) {
            int j=law.begin;
            while (j<law.end) {
                const int count=std::min(128,law.end-j);
                partial.push_back({j,j+count});
                j+=count;
            }
            ranges.push_back(int(partial.size()));
        }
        samples.resize(capacity*laws.size());
        r.peak_contact_force.resize(laws.size());
        r.exposed_contacts.resize(laws.size());
        boxes.resize(faces.size()); first.resize(faces.size());
        hits.resize(queries.size()); next.resize(queries.size());
        points.resize(nodes.size()); forces.resize(nodes.size());
        ptr.resize(nodes.size()+1);
        body_ptr.resize(m.rigid_bodies.size()+1);
        for (const auto& n : nodes) if (n.point.body>=0) ++body_ptr[n.point.body+1];
        for (int i=1; i<int(body_ptr.size()); ++i) body_ptr[i]+=body_ptr[i-1];
        body_nodes.resize(body_ptr.back());
        auto cursor=body_ptr;
        for (int i=0; i<int(nodes.size()); ++i) {
            const int b=nodes[i].point.body;
            if (b>=0) body_nodes[cursor[b]++]=i;
        }
        double total=0;
        for (const auto& f : faces) {
            total+=f.length;
            for (int a=0; a<f.count; ++a) ++ptr[f.node[a]+1];
        }
        for (const auto& q : queries) ++ptr[q.node+1];
        for (int i=1; i<int(ptr.size()); ++i) ptr[i]+=ptr[i-1];
        cursor=ptr;
        entries.resize(ptr.back());
        for (int i=0; i<int(queries.size()); ++i) entries[cursor[queries[i].node]++]={i,-1};
        for (int i=0; i<int(faces.size()); ++i) {
            const auto& f=faces[i];
            for (int a=0; a<f.count; ++a) entries[cursor[f.node[a]]++]={i,a};
        }
        inverse_cell=double(faces.size())/(2.25*total);
        heads.resize(faces.size()*4+2,-1);
        const bool bind=std::any_of(laws.begin(),laws.end(),[&](const Law& law){ return law.tied; });
        if (bind) bind_ties(m);
        // A restored exterior face is not a newly exposed surface. Preserve
        // that distinction even if a neighbor dies in the very first drift.
        if (restart) {
            for (std::size_t i=0; i<faces.size(); ++i)
                boxes[i].sense=faces[i].orientation(s.solid_alive.data(),s.shell_alive.data());
        }
    }

    void bind_ties(const StructuralModel<T>& m) {
        // Bind once, including on reload, always using the original mesh.
        ties.resize(queries.size());
        auto raw=[](auto& v) { return v.data(); };
        Engine<T> engine{};
        engine.nodes=raw(nodes); engine.points=raw(points); engine.faces=raw(faces);
        engine.heads=raw(heads); engine.buckets=int(heads.size())-1;
        engine.inverse_cell=inverse_cell; engine.dirty=&dirty; engine.first=raw(first);
        engine.boxes=raw(boxes); engine.excluded=raw(excluded);
        for (int i=0; i<int(nodes.size()); ++i) points[i].x=cast<T>(nodes[i].ref);
        const std::vector<unsigned char> alive(m.solid.element_count(),1), shells(m.shells.size(),1);
        for (int i=0; i<int(faces.size()); ++i)
            engine.insert(i,m.initial_solid_alive.empty()?alive.data():m.initial_solid_alive.data(),shells.data());
        for (int i=0; i<int(queries.size()); ++i) {
            const auto& q=queries[i];
            if (!laws[q.law].tied) continue;
            const auto match=engine.search(q,{},true,0);
            if (match.face<0) continue;
            auto& a=ties[i];
            a.face=match.face; a.xi=match.proj.xi; a.eta=match.proj.eta;
            a.offset=nodes[q.node].ref;
            for (int j=0; j<4; ++j) {
                a.w[j]=match.proj.w[j];
                a.offset=a.offset-nodes[faces[a.face].node[j]].ref*a.w[j];
            }
        }
    }
};

} // namespace contact3d
} // namespace fhy
