#include "eonsim/meshopt_hex_transport.hpp"
#include <cmath>
#include <iomanip>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <set>
#include <stdexcept>
#include <string>

namespace eonsim::meshopt {
namespace {
void require(bool ok,const char* message) {
    if(!ok)throw std::runtime_error(message);
}
template<class T> T get(std::istream& in) {
    T x{};if(!(in>>x))throw std::runtime_error("Truncated or malformed EONHEX record");return x;
}
void word(std::istream& in,const char* expected) {
    require(get<std::string>(in)==expected,"Unexpected EONHEX section or magic");
}
void expected_integer(std::istream& in,GlobalId value,const char* error) {
    require(get<GlobalId>(in)==value,error);
}
void shape(const MeshPartition& mesh,const ScalarHexSpace& space) {
    const auto count=space.points.size();
    require(mesh.ranks==1&&mesh.rank==0&&mesh.general3d&&!mesh.reference_projection&&
            (space.degree==2||space.degree==3)&&count>0&&space.owned==count&&
            space.entities.size()==count&&space.entity_ids.size()==count&&
            space.cells.size()==mesh.cells3.size()&&space.boundaries.size()==mesh.faces3.size()&&
            !space.cells.empty(),"EONHEX requires complete conforming serial Hex geometry");
    const std::set<GlobalId> ids(space.entity_ids.begin(),space.entity_ids.end());
    require(ids.size()==count,"Duplicate EONHEX stable entity identity");
    const auto n=static_cast<std::size_t>(space.degree+1);
    const auto check=[&](const std::vector<LocalId>& v,std::size_t size) {
        require(v.size()==size,"Incorrect EONHEX connectivity width");
        std::set<LocalId> distinct;
        for(auto i:v)require(i>=0&&static_cast<std::size_t>(i)<count&&distinct.insert(i).second,
                            "Invalid EONHEX local connectivity");
    };
    for(std::size_t e=0;e<space.cells.size();++e) {
        require(mesh.cells3[e].vertices==8,"EONHEX requires Hex8 corner topology");
        check(space.cells[e],n*n*n);
    }
    for(std::size_t f=0;f<space.boundaries.size();++f) {
        require(mesh.faces3[f].vertices==4,"EONHEX requires Quad4 exterior topology");
        check(space.boundaries[f],n*n);
    }
}
void positive(const ScalarHexSpace& space,const std::vector<Point>& x) {
    require(x.size()==space.points.size(),"EONHEX coordinate count mismatch");
    for(const auto& p:x)for(double v:p)require(std::isfinite(v),"Nonfinite EONHEX coordinate");
    for(const auto& cell:space.cells) {
        std::vector<Point> local;local.reserve(cell.size());
        for(auto a:cell)local.push_back(x.at(a));
        (void)certify_hex_jacobian(space.degree,local);
    }
}
template<class Cells> void read_connectivity(std::istream& in,const char* label,
    const Cells& cells,const std::vector<std::vector<LocalId>>& dofs,const ScalarHexSpace& space) {
    word(in,label);expected_integer(in,cells.size(),"EONHEX element count mismatch");
    for(std::size_t e=0;e<cells.size();++e) {
        expected_integer(in,cells[e].global_id,"EONHEX element identity mismatch");
        expected_integer(in,cells[e].physical_tag,"EONHEX physical tag mismatch");
        for(auto a:dofs[e])expected_integer(in,space.entity_ids[a],"EONHEX ordered connectivity mismatch");
    }
}
template<class Cells> void write_connectivity(std::ostream& out,const char* label,
    const Cells& cells,const std::vector<std::vector<LocalId>>& dofs,const ScalarHexSpace& space) {
    out<<label<<' '<<cells.size()<<'\n';
    for(std::size_t e=0;e<cells.size();++e) {
        out<<cells[e].global_id<<' '<<cells[e].physical_tag;
        for(auto a:dofs[e])out<<' '<<space.entity_ids[a];
        out<<'\n';
    }
}
}
std::vector<Point> read_hex_geometry(std::istream& in,const MeshPartition& mesh,const ScalarHexSpace& space) {
    shape(mesh,space);in.imbue(std::locale::classic());
    word(in,"EONHEX");expected_integer(in,1,"Unsupported EONHEX version");
    word(in,"degree");expected_integer(in,space.degree,"EONHEX degree mismatch");
    word(in,"nodes");expected_integer(in,space.points.size(),"EONHEX node count mismatch");
    std::vector<Point> x(space.points.size());
    for(std::size_t a=0;a<x.size();++a) {
        const auto& key=space.entities[a];
        expected_integer(in,space.entity_ids[a],"EONHEX stable entity identity mismatch");
        expected_integer(in,key.dimension,"EONHEX entity dimension mismatch");
        expected_integer(in,key.cell,"EONHEX interior cell identity mismatch");
        for(auto v:key.vertices)expected_integer(in,v,"EONHEX entity vertex key mismatch");
        for(auto w:key.weights)expected_integer(in,w,"EONHEX entity weight key mismatch");
        for(auto& v:x[a])v=get<double>(in);
    }
    read_connectivity(in,"cells",mesh.cells3,space.cells,space);
    read_connectivity(in,"faces",mesh.faces3,space.boundaries,space);
    word(in,"end");
    in>>std::ws;require(in.eof()&&!in.bad(),"Unexpected trailing EONHEX records");
    positive(space,x);return x;
}
void write_hex_geometry(std::ostream& out,const MeshPartition& mesh,const ScalarHexSpace& space,
                        const std::vector<Point>& x) {
    shape(mesh,space);positive(space,x);out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"EONHEX 1\ndegree "<<space.degree<<"\nnodes "<<x.size()<<'\n';
    for(std::size_t a=0;a<x.size();++a) {
        const auto& key=space.entities[a];
        out<<space.entity_ids[a]<<' '<<static_cast<int>(key.dimension)<<' '<<key.cell;
        for(auto v:key.vertices)out<<' '<<v;
        for(auto w:key.weights)out<<' '<<static_cast<int>(w);
        for(double v:x[a])out<<' '<<v;
        out<<'\n';
    }
    write_connectivity(out,"cells",mesh.cells3,space.cells,space);
    write_connectivity(out,"faces",mesh.faces3,space.boundaries,space);
    out<<"end\n";require(bool(out),"Failed to write EONHEX geometry");
}
}
