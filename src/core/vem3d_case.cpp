#include "eonsim/vem3d.hpp"
#include "collective_stage.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>

namespace eonsim::vem3d {
namespace {
using Y=YAML::Node;
void require(bool ok,const std::string& why) {
    if(!ok) throw std::invalid_argument(why);
}
void keys(const Y& map,const std::set<std::string>& allowed) {
    require(map.IsMap(),"Expected a YAML mapping");
    std::set<std::string> seen;
    for(const auto& entry:map) {
        auto key=entry.first.as<std::string>();
        require(allowed.count(key)&&seen.insert(key).second,"Unknown or duplicate key "+key);
    }
}
Y list(const Y& node,const char* name,bool required=false) {
    auto values=node[name];
    if(!values&&!required) return Y(YAML::NodeType::Sequence);
    require(values&&values.IsSequence()&&(!required||values.size()),std::string("Invalid list ")+name);
    return values;
}
void length(const Y& row,std::size_t n) {
    require(row.IsSequence()&&row.size()==n,"Wrong number of entries in YAML row");
}
double number(const Y& node) {
    const auto x=node.as<double>();
    require(std::isfinite(x),"Expected a finite number");
    return x;
}
Vec3 triple(const Y& row,int start=0) {
    length(row,start+3);
    return {number(row[start]),number(row[start+1]),number(row[start+2])};
}
Face key(Face ids) {
    std::sort(ids.begin(),ids.end());
    return ids;
}
struct Surface {
    Face ids;
    std::vector<double> area;
    bool internal=false;
    int center=-1;
};
using Surfaces=std::map<Face,Surface>;

std::vector<int> components(const Mesh& mesh) {
    std::vector<int> parent(mesh.nodes.size());
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int i) {
        while(i!=parent[i]) {parent[i]=parent[parent[i]];i=parent[i];}
        return i;
    };
    for(const auto& cell:mesh.cells)
        for(const auto& f:cell) for(int i:f) parent[root(i)]=root(cell.front().front());
    for(auto& id:parent) id=root(id);
    return parent;
}

// A free body at zero applied load would pass a residual-only test. Check that
// supports remove all six infinitesimal rigid motions of each connected body.
void supports(const Mesh& mesh,const std::vector<int>& parent) {
    std::map<int,Face> groups;
    for(int i=0;i<static_cast<int>(parent.size());++i) groups[parent[i]].push_back(i);
    using Row=std::array<double,6>;
    for(const auto& [id,nodes]:groups) {
        auto origin=mesh.nodes[id].x;
        double scale=0;
        for(int i:nodes) for(int c=0;c<3;++c)
            scale=std::max(scale,std::abs(mesh.nodes[i].x[c]-origin[c]));
        std::vector<Row> basis;
        for(int i:nodes) {
            const auto& node=mesh.nodes[i];
            auto p=node.x;
            for(int c=0;c<3;++c) p[c]=(p[c]-origin[c])/scale;
            for(int c=0;c<3;++c) if(node.mask[c]) {
                Row row{};
                row[c]=1;
                row[3+(c+1)%3]=p[(c+2)%3];
                row[3+(c+2)%3]=-p[(c+1)%3];
                for(const auto& v:basis) {
                    double dot=std::inner_product(row.begin(),row.end(),v.begin(),0.);
                    for(int j=0;j<6;++j) row[j]-=dot*v[j];
                }
                const double norm=std::sqrt(std::inner_product(row.begin(),row.end(),row.begin(),0.));
                if(norm>1.e-10) {
                    for(auto& x:row) x/=norm;
                    basis.push_back(row);
                }
            }
            if(basis.size()==6) break;
        }
        require(basis.size()==6,"Static Dirichlet constraints leave a rigid mode");
    }
}

struct Body {
    Vec3 value{},origin{};
    std::array<Vec3,3> gradient{};
    bool affine=false;
};

Body body_field(const Y& input) {
    Body field;
    if(!input) return field;
    if(input.IsSequence()) {
        field.value=triple(input);
        return field;
    }
    keys(input,{"value","origin","gradient"});
    require(input["value"]&&input["gradient"],"Affine body requires value and gradient");
    field.value=triple(input["value"]);
    if(input["origin"]) field.origin=triple(input["origin"]);
    const auto rows=input["gradient"];
    length(rows,3);
    for(int c=0;c<3;++c) field.gradient[c]=triple(rows[c]);
    field.affine=true;
    return field;
}

// Integrate reference loads and mass once before partitioning. Orient the
// original face rings outwards for VTK and verify conformity at shared faces.
Surfaces prepare(Mesh& mesh,const Body& body,double uniform_density,Formulation formulation,
                 bool integrate=true) {
    Surfaces surfaces;
    std::vector<bool> used(mesh.nodes.size());
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        auto& cell=mesh.cells[e];
        // Each incident cell contributes its own density, including at a
        // bonded interface. Body loads are already force per unit volume.
        const double density=mesh.materials.empty()?uniform_density:
            mesh.materials[mesh.cell_materials[e]].density;
        std::set<int> unique;
        for(const auto& f:cell) for(int id:f) {
            require(id>=0&&std::size_t(id)<mesh.nodes.size(),"Cell node out of range");
            used[id]=true;
            unique.insert(id);
        }
        std::vector<int> ids(unique.begin(),unique.end());
        std::vector<Vec3> x;
        for(int id:ids) x.push_back(mesh.nodes[id].x);
        auto local=cell;
        for(auto& f:local) for(int& i:f)
            i=static_cast<int>(std::lower_bound(ids.begin(),ids.end(),i)-ids.begin());
        // Build high-order moments only on the owning rank. The root
        // needs the same face orientation, masses and load weights.
        auto geom=cell_geometry(x,local,formulation);
        std::vector<Vec3> force;
        if(integrate&&body.affine) force=affine_body_load(x,local,body.value,body.gradient,body.origin);
        if(integrate) for(std::size_t i=0;i<ids.size();++i) {
            auto& node=mesh.nodes[ids[i]];
            node.mass+=density*geom.weights[i];
            for(int c=0;c<3;++c)
                node.load[c]+=body.affine?force[i][c]:body.value[c]*geom.weights[i];
        }
        for(std::size_t i=0;i<cell.size();++i) {
            Face& f=cell[i];
            auto& areas=geom.face_weights[i];
            if(geom.reverse[i]) {
                std::reverse(f.begin(),f.end());
                std::reverse(areas.begin(),areas.end());
            }
            auto& old=surfaces[key(f)];
            if(old.ids.empty()) old={f,std::move(areas)};
            else {
                const auto n=f.size();
                const auto at=std::find(f.begin(),f.end(),old.ids[0])-f.begin();
                require(!old.internal,"Non-manifold face");
                for(std::size_t j=0;j<n;++j)
                    require(f[(at+n-j)%n]==old.ids[j],"Inconsistent shared face or overlapping cells");
                old.internal=true;
            }
        }
    }
    require(std::find(used.begin(),used.end(),false)==used.end(),"Isolated node");
    // The exterior faces around a boundary vertex must form one oriented
    // cycle. Edge counts alone would miss bodies joined at a lone hinge.
    std::vector<std::map<int,int>> links(mesh.nodes.size());
    for(const auto& [_,s]:surfaces) if(!s.internal) {
        const auto n=s.ids.size();
        for(std::size_t j=0;j<n;++j)
            require(links[s.ids[j]].emplace(s.ids[(j+n-1)%n],s.ids[(j+1)%n]).second,
                    "Non-manifold exterior edge");
    }
    for(auto& link:links) if(!link.empty()) {
        const int start=link.begin()->first;
        int next=start;
        do {
            auto it=link.find(next);
            require(it!=link.end(),"Mismatched exterior faces");
            next=it->second;
            link.erase(it);
        } while(next!=start);
        require(link.empty(),"Non-manifold exterior vertex");
    }
    return surfaces;
}

// Keep the cell complex and all exterior patches, enriching only the
// displacement trace of shared planar faces. Validate the original rings
// first: a fan must never turn a warped input face into a valid mesh.
int enrich_internal_faces(Mesh& mesh) {
    auto original=prepare(mesh,{},0.,Formulation::sfvem_adaptive,false);
    const auto initial=mesh.nodes.size();
    // Sorted global vertex sets give deterministic IDs independent of face
    // traversal, cell order, orientation and the eventual MPI partition.
    for(auto& [vertices,surface]:original) if(surface.internal) {
        require(mesh.nodes.size()<std::size_t(std::numeric_limits<int>::max()/3),
                "Enriched VEM mesh exceeds supported index range");
        Node center;
        for(int c=0;c<3;++c) {
            const long double base=mesh.nodes[vertices.front()].x[c];
            long double sum=0;
            for(int id:vertices) sum+=mesh.nodes[id].x[c]-base;
            center.x[c]=static_cast<double>(base+sum/vertices.size());
        }
        surface.center=static_cast<int>(mesh.nodes.size());
        mesh.nodes.push_back(center);
    }
    if(initial==mesh.nodes.size()) return 0;
    for(auto& cell:mesh.cells) {
        std::vector<Face> faces;
        for(auto& ring:cell) {
            const int center=original.at(key(ring)).center;
            if(center<0) {
                faces.push_back(std::move(ring));
                continue;
            }
            // The vector nodal hat integrates to |face|/3. Its normal
            // component probes the pressure difference across this face.
            for(std::size_t j=0;j<ring.size();++j)
                faces.push_back({ring[j],ring[(j+1)%ring.size()],center});
        }
        cell.swap(faces);
    }
    return static_cast<int>(mesh.nodes.size()-initial);
}

// Reference AABB tree. A query only visits faces that can reach a slave
// under the declared total motion bound. Exact projections use trial geometry.
struct Box {
    Vec3 lo,hi;
    void include(const Vec3& p) {
        for(int d=0;d<3;++d) {
            lo[d]=std::min(lo[d],p[d]);
            hi[d]=std::max(hi[d],p[d]);
        }
    }
    bool near(const Vec3& p,double distance) const {
        for(int d=0;d<3;++d)
            if(p[d]<lo[d]-distance||p[d]>hi[d]+distance) return false;
        return true;
    }
};
struct Tree {
    struct Entry { Box bounds; int begin,end,left=-1,right=-1; };
    std::vector<Box> boxes;
    std::vector<int> order;
    std::vector<Entry> tree;
    int build(int begin,int end) {
        Box b=boxes[order[begin]];
        for(int i=begin+1;i<end;++i) {
            b.include(boxes[order[i]].lo);
            b.include(boxes[order[i]].hi);
        }
        int index=static_cast<int>(tree.size());
        tree.push_back({b,begin,end});
        if(end-begin>8) {
            int d=0;
            for(int c=1;c<3;++c) if(b.hi[c]-b.lo[c]>b.hi[d]-b.lo[d]) d=c;
            const int mid=begin+(end-begin)/2;
            std::nth_element(order.begin()+begin,order.begin()+mid,order.begin()+end,[&](int a,int z) {
                return boxes[a].lo[d]+boxes[a].hi[d]<boxes[z].lo[d]+boxes[z].hi[d];
            });
            tree[index].left=build(begin,mid);
            tree[index].right=build(mid,end);
        }
        return index;
    }
    void query(int k,const Vec3& p,double distance,Face& indices) const {
        const Entry& t=tree[k];
        if(!t.bounds.near(p,distance)) return;
        if(t.left<0) {
            for(int i=t.begin;i<t.end;++i)
                if(boxes[order[i]].near(p,distance)) indices.push_back(order[i]);
        } else {
            query(t.left,p,distance,indices);
            query(t.right,p,distance,indices);
        }
    }
};

void candidates(Mesh& mesh,const std::vector<int>& body_id,const std::vector<Face>& masters,
                bool self,double bound) {
    std::set<int> slave_bodies,master_bodies;
    Tree index;
    for(const Face& f:masters) {
        const auto x=mesh.nodes[f[0]].x;
        Box b{x,x};
        for(int j:f) {
            require(!mesh.nodes[j].contact_area,"Master and slave patches share a vertex");
            b.include(mesh.nodes[j].x);
            master_bodies.insert(body_id[j]);
            mesh.nodes[j].contact_master=1;
        }
        index.order.push_back(static_cast<int>(index.boxes.size()));
        index.boxes.push_back(b);
    }
    index.build(0,static_cast<int>(masters.size()));
    for(int j=0;j<static_cast<int>(mesh.nodes.size());++j) {
        if(!mesh.nodes[j].contact_area) continue;
        slave_bodies.insert(body_id[j]);
        Face hits;
        index.query(0,mesh.nodes[j].x,bound,hits);
        if(hits.empty()) continue;
        std::sort(hits.begin(),hits.end()); // deterministic tie order, also on partition boundaries
        Candidate point;
        point.slave=j;
        for(int k:hits) point.masters.push_back(masters[k]);
        mesh.contacts.push_back(std::move(point));
    }
    require(slave_bodies.size()==1&&master_bodies.size()==1,"One connected body per contact patch required");
    require(self==(slave_bodies==master_bodies),"Contact type does not match connected bodies");
    require(!mesh.contacts.empty(),"No master candidate within search_distance");
    if(self) for(const auto& cell:mesh.cells) {
        bool master=false,slave=false;
        for(const auto& face:cell) for(int i:face) {
            master|=mesh.nodes[i].contact_master!=0;
            slave|=mesh.nodes[i].contact_area>0;
        }
        require(!(master&&slave),"Self-contact patches must not be incident on the same cell");
    }
}

// VEM has its own input module. Keep the material_parameters mapping
// consistent with solid FEM and use the shared constitutive validation.
SolidCoefficients coefficients(const Y& p,SolidLaw law) {
    if(!uses_solid_coefficients(law)) {
        require(!p,"This VEM model does not accept material_parameters");
        return {};
    }
    require(p&&p.IsMap(),"Expected a material_parameters mapping");
    SolidCoefficients c;
    if(p["volume"]) {
        const auto v=p["volume"].as<std::string>();
        if(v=="m94") c.volume=VolumeLaw::m94;
        else if(v=="quad") c.volume=VolumeLaw::quad;
        else require(v=="st91","Expected material_parameters.volume st91, m94 or quad");
    }
    std::set<std::string> allowed{"volume"};
    if(law!=SolidLaw::mooney_rivlin) {
        allowed.insert({"fiber","sheet"});
        c.fiber=triple(p["fiber"]);
        c.sheet=triple(p["sheet"]);
    }
    const auto get=[&](const char* name) {
        allowed.insert(name);
        require(p[name]&&p[name].IsScalar(),std::string("Missing material_parameters.")+name);
        return number(p[name]);
    };
    switch(law) {
    case SolidLaw::mooney_rivlin:
        c.c1=get("c1"); c.c2=get("c2");
        break;
    case SolidLaw::hgo:
    case SolidLaw::hgo_ma:
        c.a4=get("a4"); c.b4=get("b4"); c.a6=get("a6"); c.b6=get("b6"); c.kappa=get("kappa");
        break;
    case SolidLaw::guccione:
        c.c=get("c"); c.bf=get("bf"); c.bs=get("bs"); c.bfs=get("bfs");
        break;
    case SolidLaw::ho:
    case SolidLaw::ho_ma:
        c.a=get("a"); c.b=get("b"); c.a4f=get("a4f"); c.b4f=get("b4f");
        c.a4s=get("a4s"); c.b4s=get("b4s"); c.afs=get("afs"); c.bfs=get("bfs"); c.k=get("k");
        break;
    default: throw std::logic_error("Missing VEM material parser");
    }
    keys(p,allowed);
    validate_solid_coefficients(law,c);
    return c;
}

Material material(const Y& entry,const Options& options) {
    static const std::map<std::string,SolidLaw> laws{
        {"linear",SolidLaw::linear},{"stvk",SolidLaw::stvk},{"modified_stvk",SolidLaw::modified_stvk},
        {"neo_hookean",SolidLaw::neo_hookean},{"nhk_m94",SolidLaw::nhk_m94},
        {"nhk_st91",SolidLaw::nhk_st91},{"nhk_quad",SolidLaw::nhk_quad},
        {"mooney_rivlin",SolidLaw::mooney_rivlin},{"hgo",SolidLaw::hgo},{"hgo_ma",SolidLaw::hgo_ma},
        {"guccione",SolidLaw::guccione},{"ho",SolidLaw::ho},{"ho_ma",SolidLaw::ho_ma}};
    Material m;
    const auto model=entry["model"].as<std::string>();
    require(laws.count(model),"Unsupported solid model "+model);
    m.law=laws.at(model);
    m.young=number(entry["young"]);
    m.poisson=number(entry["poisson"]);
    if(options.incompressible)
        require(m.young>0&&m.poisson==.5,"incompressible requires positive young and poisson = 0.5");
    else require(m.young>0&&m.poisson>-1&&m.poisson<.5,"Invalid Young modulus or Poisson ratio");
    if(entry["density"]) m.density=number(entry["density"]);
    require((!options.dt&&!entry["density"])||m.density>0,"Positive density required for dynamics");
    require(!options.boundary_volume||m.law!=SolidLaw::linear,
            "boundary_volume requires finite-strain materials");
    require(!options.follower_enrichment||m.law!=SolidLaw::linear,
            "follower requires finite-strain materials");
    if(options.mixed_pressure) {
        require(m.law==SolidLaw::linear||has_split_volume(m.law),
                "mixed_pressure requires linear, split Neo-Hookean, Mooney-Rivlin or a fiber law");
    }
    if(options.mixed_pressure&&!options.incompressible) {
        const double bulk=m.young/(3*(1-2*m.poisson));
        require(bulk>0&&std::isfinite(bulk),"mixed_pressure requires a finite positive bulk modulus");
    }
    m.coefficients=coefficients(entry["material_parameters"],m.law);
    return m;
}

double read_materials(const Y& y,Options& o,Mesh& mesh) {
    if(!y["materials"]) {
        require(!y["cell_materials"],"cell_materials requires materials");
        const auto m=material(y,o);
        o.law=m.law;
        o.young=m.young;
        o.poisson=m.poisson;
        o.coefficients=m.coefficients;
        return m.density;
    }
    const std::set<std::string> fields{"model","young","poisson","density","material_parameters"};
    for(const auto& name:fields) require(!y[name],"Cannot mix materials with "+name);
    const auto table=list(y,"materials",true),ids=list(y,"cell_materials",true);
    require(table.size()<=std::numeric_limits<int>::max(),"Too many VEM materials");
    require(ids.size()==mesh.cells.size(),"Expected one cell_materials index per cell");
    for(const auto& row:table) {
        try {
            keys(row,fields);
            mesh.materials.push_back(material(row,o));
        } catch(const std::exception& error) {
            throw std::invalid_argument("materials["+std::to_string(mesh.materials.size())+"]: "+error.what());
        }
    }
    for(const auto& id:ids) {
        const int k=id.as<int>(-1);
        require(k>=0&&std::size_t(k)<table.size(),"Invalid cell_materials index");
        mesh.cell_materials.push_back(k);
    }
    return 0.;
}

void parse(const Y& y,Options& o,Mesh& mesh) {
    keys(y,{"points","cells","formulation","model","young","poisson","density","material_parameters",
            "max_order","mixed_pressure","incompressible","boundary_volume","min_fan_jacobian",
            "pressure_pin","enrich_internal_faces",
            "matrix_free","matrix_free_pc","matrix_free_overlap",
            "materials","cell_materials","steps","dt","max_iterations",
            "dirichlet","velocity","loads","body","traction","contact","output_interval"});
    if(y["formulation"]) {
        const auto name=y["formulation"].as<std::string>();
        if(name=="sfvem_adaptive") o.formulation=Formulation::sfvem_adaptive;
        else if(name=="sfvem") o.formulation=Formulation::sfvem;
        else require(name=="standard","Expected VEM formulation standard, sfvem or sfvem_adaptive");
    }
    if(y["max_order"]) {
        require(o.formulation==Formulation::sfvem_adaptive,"max_order requires sfvem_adaptive");
        o.max_order=y["max_order"].as<int>(0);
        require(o.max_order>=1&&o.max_order<=6,"max_order must be an integer from 1 to 6");
    }
    if(y["mixed_pressure"]) o.mixed_pressure=y["mixed_pressure"].as<bool>();
    if(y["matrix_free"]) o.matrix_free=y["matrix_free"].as<bool>();
    if(y["incompressible"]) o.incompressible=y["incompressible"].as<bool>();
    if(o.incompressible) {
        require(!y["mixed_pressure"]||o.mixed_pressure,"incompressible requires mixed_pressure");
        require(!y["dt"],"incompressible requires statics");
        o.mixed_pressure=true;
    }
    if(y["boundary_volume"]) o.boundary_volume=y["boundary_volume"].as<bool>();
    require(!o.boundary_volume||(o.incompressible&&o.formulation==Formulation::sfvem_adaptive),
            "boundary_volume requires incompressible and sfvem_adaptive");
    if(y["min_fan_jacobian"]) {
        o.min_fan_jacobian=y["min_fan_jacobian"].as<double>();
        require(o.boundary_volume&&o.min_fan_jacobian>=0.&&o.min_fan_jacobian<1.,
                "min_fan_jacobian requires boundary_volume and a value in [0,1)");
    }
    const auto enrichment=y["enrich_internal_faces"];
    o.follower_enrichment=enrichment&&enrichment.as<std::string>()=="follower";
    o.normal_enrichment=o.follower_enrichment||(enrichment&&enrichment.as<std::string>()=="normal");
    const bool enrich=o.normal_enrichment||(enrichment&&enrichment.as<bool>());
    require(!enrich||(o.incompressible&&o.formulation==Formulation::sfvem_adaptive),
            "enrich_internal_faces requires incompressible and sfvem_adaptive");
    if(y["pressure_pin"]) {
        o.pressure_pin=y["pressure_pin"].as<int>(-1);
        require(o.incompressible&&o.pressure_pin>=0,"pressure_pin requires incompressible and a cell ID");
    }
    require(!o.mixed_pressure||o.formulation!=Formulation::standard,"mixed_pressure requires SFVEM");
    if(y["matrix_free_overlap"]) o.matrix_free_overlap=y["matrix_free_overlap"].as<bool>();
    require(!o.matrix_free_overlap||(o.matrix_free&&o.incompressible),
            "matrix_free_overlap requires matrix_free and incompressible");
    if(y["matrix_free_pc"]) {
        require(o.matrix_free,"matrix_free_pc requires matrix_free");
        const auto pc=y["matrix_free_pc"].as<std::string>();
        require(pc=="assembled"||pc=="jacobi"||pc=="gamg","matrix_free_pc must be assembled, jacobi or gamg");
        o.jacobi=pc=="jacobi";
        o.gamg=pc=="gamg";
        require(!o.incompressible||!o.jacobi,"incompressible pressure has zero diagonal, use assembled or gamg");
        require(!o.gamg||o.incompressible||!y["contact"],"contact gamg requires incompressible");
    }
    require(!o.matrix_free||o.formulation!=Formulation::standard,"matrix_free requires SFVEM");
    if(y["steps"]) o.steps=y["steps"].as<int>();
    if(y["max_iterations"]) o.max_iterations=y["max_iterations"].as<int>();
    if(y["output_interval"]) o.output_interval=y["output_interval"].as<int>();
    require(o.steps>0&&o.max_iterations>0&&o.output_interval>=0,"Invalid step, iteration or output count");
    if(y["dt"]) {
        o.dt=number(y["dt"]);
        require(o.dt>0&&std::isfinite(o.dt*o.steps)&&.25*o.dt*o.dt>0&&std::isfinite(.25*o.dt*o.dt),
                "Invalid time step");
    }
    const Y points=list(y,"points",true),cells=list(y,"cells",true);
    require(points.size()<=std::numeric_limits<int>::max()/3&&cells.size()<=std::numeric_limits<int>::max(),
            "Mesh exceeds supported index range");
    require(o.pressure_pin<0||std::size_t(o.pressure_pin)<cells.size(),"pressure_pin outside mesh");
    for(const auto& p:points) mesh.nodes.push_back(Node{triple(p)});
    for(const auto& cell:cells) mesh.cells.push_back(cell.as<std::vector<Face>>());
    const double density=read_materials(y,o,mesh);
    auto node_id=[&](const Y& row) {
        int i=row[0].as<int>();
        require(i>=0&&std::size_t(i)<mesh.nodes.size(),"Boundary node out of range");
        return i;
    };
    for(const auto& r:list(y,"dirichlet")) {
        length(r,3);
        Node& node=mesh.nodes[node_id(r)];
        int c=r[1].as<int>();
        require(c>=0&&c<3&&!node.mask[c],"Invalid or repeated Dirichlet component");
        node.mask[c]=1;
        node.fixed[c]=number(r[2]);
        require(!o.dt||node.fixed[c]==0,"Dynamic supports require zero displacement");
    }
    std::set<int> velocities;
    require(o.dt||!y["velocity"],"Initial velocity requires dt");
    for(const auto& r:list(y,"velocity")) {
        length(r,4);
        int i=node_id(r);
        require(velocities.insert(i).second,"Duplicate initial velocity");
        Node& node=mesh.nodes[i];
        node.velocity=triple(r,1);
        for(int c=0;c<3;++c)
            require(!node.mask[c]||node.velocity[c]==0,"Initial velocity conflicts with support");
    }
    for(const auto& r:list(y,"loads")) {
        auto force=triple(r,1);
        auto& load=mesh.nodes[node_id(r)].load;
        for(int c=0;c<3;++c) load[c]+=force[c];
    }
    // Nodal data may address only input vertices. Integrate body forces and
    // mass exactly once on the final shape functions, including new nodes.
    if(enrich) o.internal_face_nodes=enrich_internal_faces(mesh);
    const auto surfaces=prepare(mesh,body_field(y["body"]),density,o.formulation);
    const auto body_id=components(mesh);
    if(!o.dt) supports(mesh,body_id);
    auto exterior=[&](const Y& face)->const Surface& {
        auto it=surfaces.find(key(face.as<Face>()));
        require(it!=surfaces.end()&&!it->second.internal,"Expected an exterior face");
        return it->second;
    };
    for(const auto& r:list(y,"traction")) {
        keys(r,{"face","value"});
        const auto& face=exterior(r["face"]);
        const auto traction=triple(r["value"]);
        for(std::size_t i=0;i<face.ids.size();++i) for(int c=0;c<3;++c)
            mesh.nodes[face.ids[i]].load[c]+=traction[c]*face.area[i];
    }
    if(const Y contact=y["contact"]) {
        const auto type=contact["type"]?contact["type"].as<std::string>():"plane";
        require(type=="plane"||type=="deformable"||type=="self","Invalid contact type");
        auto& plane=o.contact;
        if(type=="plane") {
            keys(contact,{"type","normal","offset","penalty","faces","friction","tangential_penalty"});
            plane.normal=triple(contact["normal"]);
            double norm=std::hypot(plane.normal[0],plane.normal[1],plane.normal[2]);
            require(norm>0&&std::isfinite(norm),"Invalid plane normal");
            for(double& x:plane.normal) x/=norm;
            plane.offset=number(contact["offset"]);
        } else {
            keys(contact,{"type","penalty","faces","master_faces","search_distance","friction","tangential_penalty"});
            o.search_distance=number(contact["search_distance"]);
            require(o.search_distance>0,"Expected positive contact search_distance");
        }
        plane.penalty=number(contact["penalty"]);
        require(plane.penalty>0,"Non-positive contact penalty");
        if(contact["friction"]) plane.friction=number(contact["friction"]);
        if(contact["tangential_penalty"]) plane.tangential_penalty=number(contact["tangential_penalty"]);
        require(plane.friction>=0&&plane.tangential_penalty>=0&&
                ((plane.friction>0)==(plane.tangential_penalty>0)),
                "Positive friction and tangential_penalty must be supplied together");
        std::set<Face> seen;
        for(const auto& f:list(contact,"faces",true)) {
            const auto& face=exterior(f);
            require(seen.insert(face.ids).second,"Duplicate contact face");
            for(std::size_t i=0;i<face.ids.size();++i) mesh.nodes[face.ids[i]].contact_area+=face.area[i];
        }
        if(o.search_distance) {
            std::vector<Face> master;
            for(const auto& f:list(contact,"master_faces",true)) {
                const auto& face=exterior(f);
                require(seen.insert(face.ids).second,"Repeated contact master face");
                master.push_back(face.ids);
            }
            candidates(mesh,body_id,master,type=="self",o.search_distance);
        }
    }
    for(const Node& node:mesh.nodes) {
        require(std::isfinite(node.mass)&&(!o.dt||node.mass>0)&&std::isfinite(node.contact_area*o.contact.penalty)&&
                std::isfinite(node.contact_area*o.contact.tangential_penalty),
                "Invalid nodal mass or contact coefficient");
        for(double x:node.load) require(std::isfinite(x),"Non-finite assembled load");
    }
}
// Both cells contain the entire fan. Rebuild it locally, also on ghost
// copies, in global corner order. An edge chosen in local traversal order
// can reverse the sign of q across a partition boundary.
// Each consecutive pair in edges comes from a triangle in the fan.
// The same pair may occur twice on a rank that owns both incident cells.
// Use the smaller global neighbor of the smallest corner to fix the winding.
// Sorting all vertices by ID would give a self-intersecting polygon.
Face ordered_ring(const Partition& mesh,const Face& edges) {
    std::map<int,std::set<int>> adjacent;
    for(std::size_t i=0;i<edges.size();i+=2) {
        adjacent[edges[i]].insert(edges[i+1]);
        adjacent[edges[i+1]].insert(edges[i]);
    }
    require(adjacent.size()>=3,"Incomplete follower face");
    int start=adjacent.begin()->first;
    for(const auto& [i,neighbors]:adjacent) {
        require(neighbors.size()==2,"Invalid follower face edges");
        if(mesh.ids[i]<mesh.ids[start]) start=i;
    }
    Face ring{start};
    const auto& first=adjacent.at(start);
    int next=mesh.ids[*first.begin()]<mesh.ids[*first.rbegin()]?*first.begin():*first.rbegin();
    while(next!=start) {
        require(ring.size()<adjacent.size(),"Invalid follower face cycle");
        const auto& links=adjacent.at(next);
        int previous=ring.back();
        ring.push_back(next);
        next=*links.begin()==previous?*links.rbegin():*links.begin();
    }
    require(ring.size()==adjacent.size(),"Disconnected follower face");
    return ring;
}

std::vector<NormalFace> normal_traces(const Partition& mesh,int centers,bool follower) {
    const auto first=mesh.layout.global/3-centers;
    std::map<int,Face> fans;
    for(const auto& cell:mesh.cells) for(const auto& face:cell.faces) {
        for(int a:face) {
            const int i=cell.nodes[a];
            if(mesh.ids[i]<first) continue;
            require(face.size()==3,"Expected triangular internal fan");
            for(int b:face) if(b!=a) fans[i].push_back(cell.nodes[b]);
        }
    }
    std::vector<NormalFace> traces;
    for(auto& [center,corners]:fans) {
        if(follower) {
            auto ring=ordered_ring(mesh,corners);
            std::vector<Vec3> x;
            for(int j:ring) {
                require(mesh.ids[j]<first,"Unexpected center in follower face");
                x.push_back(mesh.nodes[j].x);
            }
            const NormalKinematics ref(x,std::vector<Vec3>(ring.size()),0.);
            traces.push_back({center,std::move(ring),ref.normal,true});
            continue;
        }
        std::sort(corners.begin(),corners.end(),[&](int i,int j){return mesh.ids[i]<mesh.ids[j];});
        corners.erase(std::unique(corners.begin(),corners.end()),corners.end());
        require(corners.size()>=3&&mesh.ids[corners.back()]<first,"Invalid shared normal face");
        const auto offset=[&](int i) {
            Vec3 v=mesh.nodes[i].x;
            for(int c=0;c<3;++c) v[c]-=mesh.nodes[center].x[c];
            return v;
        };
        Vec3 n{};
        double best=0.;
        // Pick the largest area with the first radius. This also works
        // when the original ring contains collinear vertices.
        const auto a=offset(corners.front());
        for(int j:corners) {
            const auto b=offset(j);
            Vec3 cross{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
            const double norm=std::hypot(cross[0],cross[1],cross[2]);
            if(norm>best) { n=cross; best=norm; }
        }
        require(best>0.&&std::isfinite(best),"Degenerate shared normal face");
        for(double& x:n) x/=best;
        traces.push_back({center,std::move(corners),n});
    }
    return traces;
}
} // namespace

PressureSpectrum case_pressure_spectrum(const Problem& problem,const std::vector<double>& displacement) {
    const auto& mesh=problem.mesh;
    const auto& o=problem.options;
    if(!o.incompressible||mesh.layout.owned!=mesh.layout.global)
        throw std::invalid_argument("Pressure spectrum requires incompressible statics on one rank");
    if(!displacement.empty()&&displacement.size()!=3*mesh.nodes.size())
        throw std::invalid_argument("Invalid displacement for pressure spectrum");
    std::vector<Vec3> points,u;
    std::vector<std::array<int,3>> fixed;
    std::vector<std::vector<Face>> cells;
    std::vector<SolidLaw> laws;
    for(const auto& node:mesh.nodes) {
        points.push_back(node.x);
        fixed.push_back(node.mask);
    }
    for(std::size_t i=0;i<displacement.size();i+=3)
        u.push_back({displacement[i],displacement[i+1],displacement[i+2]});
    for(const auto& cell:mesh.cells) {
        auto faces=cell.faces;
        for(auto& face:faces) for(auto& vertex:face) vertex=cell.nodes.at(vertex);
        cells.push_back(std::move(faces));
        if(!u.empty()) laws.push_back(mesh.materials.empty()?o.law:mesh.materials.at(cell.material_id).law);
    }
    return pressure_spectrum(points,cells,fixed,o.formulation,o.max_order,u,laws,problem.normal_faces,
                             o.boundary_volume,o.min_fan_jacobian);
}

Problem read_case(MPI_Comm comm,const std::filesystem::path& input) {
    int rank=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    Problem result;
    Mesh mesh;
    collective::local_stage(comm,"VEM3D input",[&] {
        if(rank) return;
        const auto docs=YAML::LoadAllFromFile(input.string());
        require(docs.size()==1,"Expected a single YAML document");
        parse(docs.front(),result.options,mesh);
    });
    static_assert(std::is_trivially_copyable_v<Options>);
    collective::check(comm,MPI_Bcast(&result.options,sizeof(Options),MPI_BYTE,0,comm));
    result.mesh=distribute(comm,mesh);
    if(result.options.normal_enrichment) collective::local_stage(comm,"VEM3D normal traces",[&] {
        result.normal_faces=normal_traces(result.mesh,result.options.internal_face_nodes,
                                          result.options.follower_enrichment);
    });
    return result;
}
} // namespace eonsim::vem3d
