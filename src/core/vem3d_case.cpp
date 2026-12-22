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
};
using Surfaces=std::map<Face,Surface>;

// A free body at zero applied load would pass a residual-only test. Check that
// supports remove all six infinitesimal rigid motions of each connected body.
void supports(const Mesh& mesh) {
    std::vector<int> parent(mesh.nodes.size());
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int i) {
        while(i!=parent[i]) {parent[i]=parent[parent[i]];i=parent[i];}
        return i;
    };
    for(const auto& cell:mesh.cells)
        for(const auto& f:cell) for(int i:f) parent[root(i)]=root(cell.front().front());
    std::map<int,Face> groups;
    for(int i=0;i<static_cast<int>(parent.size());++i) groups[root(i)].push_back(i);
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

// Integrate reference loads and mass once before partitioning. Orient the
// original face rings outwards for VTK and verify conformity at shared faces.
Surfaces prepare(Mesh& mesh,const Vec3& body,double density) {
    Surfaces surfaces;
    std::vector<bool> used(mesh.nodes.size());
    for(auto& cell:mesh.cells) {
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
        auto geom=project(x,local);
        for(std::size_t i=0;i<ids.size();++i) {
            auto& node=mesh.nodes[ids[i]];
            node.mass+=density*geom.weights[i];
            for(int c=0;c<3;++c) node.load[c]+=body[c]*geom.weights[i];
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

void parse(const Y& y,Options& o,Mesh& mesh) {
    keys(y,{"points","cells","model","young","poisson","density","steps","dt","max_iterations",
            "dirichlet","velocity","loads","body","traction","contact","output_interval"});
    const std::map<std::string,SolidLaw> laws{{"linear",SolidLaw::linear},{"stvk",SolidLaw::stvk},
        {"nhk_m94",SolidLaw::nhk_m94},{"neo_hookean",SolidLaw::neo_hookean}};
    const auto model=y["model"].as<std::string>();
    require(laws.count(model),"Unsupported solid model "+model);
    o.law=laws.at(model);
    o.young=number(y["young"]);
    o.poisson=number(y["poisson"]);
    require(o.young>0&&o.poisson>-1&&o.poisson<.5,"Invalid Young modulus or Poisson ratio");
    if(y["steps"]) o.steps=y["steps"].as<int>();
    if(y["max_iterations"]) o.max_iterations=y["max_iterations"].as<int>();
    if(y["output_interval"]) o.output_interval=y["output_interval"].as<int>();
    require(o.steps>0&&o.max_iterations>0&&o.output_interval>=0,"Invalid step, iteration or output count");
    if(y["dt"]) {
        o.dt=number(y["dt"]);
        require(o.dt>0&&std::isfinite(o.dt*o.steps)&&.25*o.dt*o.dt>0&&std::isfinite(.25*o.dt*o.dt),
                "Invalid time step");
    }
    const double density=y["density"]?number(y["density"]):0.;
    require((!o.dt&&!y["density"])||density>0,"Positive density required for dynamics");
    const Y points=list(y,"points",true),cells=list(y,"cells",true);
    require(points.size()<=std::numeric_limits<int>::max()/3&&cells.size()<=std::numeric_limits<int>::max(),
            "Mesh exceeds supported index range");
    for(const auto& p:points) mesh.nodes.push_back(Node{triple(p)});
    for(const auto& cell:cells) mesh.cells.push_back(cell.as<std::vector<Face>>());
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
    const auto surfaces=prepare(mesh,y["body"]?triple(y["body"]):Vec3{},density);
    if(!o.dt) supports(mesh);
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
        keys(contact,{"normal","offset","penalty","faces"});
        auto& plane=o.contact;
        plane.normal=triple(contact["normal"]);
        double norm=std::hypot(plane.normal[0],plane.normal[1],plane.normal[2]);
        require(norm>0&&std::isfinite(norm),"Invalid plane normal");
        for(double& x:plane.normal) x/=norm;
        plane.offset=number(contact["offset"]);
        plane.penalty=number(contact["penalty"]);
        require(plane.penalty>0,"Non-positive contact penalty");
        std::set<Face> seen;
        for(const auto& f:list(contact,"faces",true)) {
            const auto& face=exterior(f);
            require(seen.insert(face.ids).second,"Duplicate contact face");
            for(std::size_t i=0;i<face.ids.size();++i) mesh.nodes[face.ids[i]].contact_area+=face.area[i];
        }
    }
    for(const Node& node:mesh.nodes) {
        require(std::isfinite(node.mass)&&(!o.dt||node.mass>0)&&std::isfinite(node.contact_area*o.contact.penalty),
                "Invalid nodal mass or contact coefficient");
        for(double x:node.load) require(std::isfinite(x),"Non-finite assembled load");
    }
}
} // namespace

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
    return result;
}
} // namespace eonsim::vem3d
