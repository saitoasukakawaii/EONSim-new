#include "eonsim/sampled_output.hpp"
#include "vtu_arrays.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>
#include <sstream>

namespace eonsim {
namespace {
template<class Work> void stage(MPI_Comm comm,const Work& work) {
    int rank=0;MPI_Comm_rank(comm,&rank);std::string error;
    try {work();}catch(const std::exception& e){error=e.what();}
    int failed=error.empty()?std::numeric_limits<int>::max():rank,first=0;
    MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm);
    if(first==std::numeric_limits<int>::max())return;
    int length=static_cast<int>(error.size());MPI_Bcast(&length,1,MPI_INT,first,comm);
    error.resize(length);MPI_Bcast(error.data(),length,MPI_CHAR,first,comm);
    throw std::runtime_error("Sampled output failed on rank "+std::to_string(first)+": "+error);
}
std::string broadcast(MPI_Comm comm,std::string value) {
    int size=static_cast<int>(value.size());MPI_Bcast(&size,1,MPI_INT,0,comm);
    value.resize(size);MPI_Bcast(value.data(),size,MPI_CHAR,0,comm);return value;
}
int arity(unsigned char type) {
    switch(type) {case 3:return 2;case 5:return 3;case 9:case 10:return 4;
        case 12:return 8;case 13:case 22:return 6;case 14:return 5;default:return 0;}
}
void validate(const SampledGrid& grid,const std::vector<PointField>& fields,int ranks) {
    if(grid.owners.size()!=grid.points.size())throw std::runtime_error("Sample owners have the wrong length");
    for(std::size_t i=0;i<grid.points.size();++i) {
        if(grid.owners[i]<0||grid.owners[i]>=ranks||grid.points[i].global_id<0)
            throw std::runtime_error("Invalid sample owner or ID");
        for(double x:grid.points[i].position)if(!std::isfinite(x))throw std::runtime_error("Nonfinite sample position");
    }
    for(const auto& cell:grid.cells) {
        const int n=arity(cell.vtk_type);
        if(!n||cell.nodes.size()!=static_cast<std::size_t>(n))throw std::runtime_error("Unsupported sampled cell type or arity");
        for(auto node:cell.nodes)if(node<0||static_cast<std::size_t>(node)>=grid.points.size())
            throw std::runtime_error("Invalid sampled connectivity");
    }
    std::set<std::string> names={"sample_id","owner"};
    const auto field=[&](const auto& f) {
        if(f.name.empty()||f.components<1||!names.insert(f.name).second||
           f.values.size()!=output_detail::product(grid.points.size(),static_cast<std::uint64_t>(f.components)))
            throw std::runtime_error("Invalid sampled field name, components or length");
        for(unsigned char c:f.name)if(c<32)throw std::runtime_error("Control character in field name");
    };
    for(const auto& f:fields) {field(f);for(double value:f.values)if(!std::isfinite(value))throw std::runtime_error("Nonfinite physical field sample");}
    for(const auto& f:grid.integer_fields)field(f);
}
void write_piece(const std::filesystem::path& path,const SampledGrid& grid,
                 const std::vector<PointField>& fields,bool binary) {
    std::ofstream out;out.exceptions(std::ios::badbit|std::ios::failbit);out.open(path,std::ios::binary);
    out.imbue(std::locale::classic());out<<std::setprecision(17);
    out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"";
    if(binary)out<<" header_type=\"UInt64\"";
    out<<"><UnstructuredGrid><Piece NumberOfPoints=\""<<grid.points.size()<<"\" NumberOfCells=\""<<grid.cells.size()<<"\">\n";
    std::uint64_t connectivity=0;for(const auto& c:grid.cells)connectivity+=c.nodes.size();
    const auto arrays=[&](output_detail::ArrayWriter& w) {
        w.markup("<Points>\n");w.array<double>("Float64",{},3,output_detail::product(grid.points.size(),3),[&](const auto& emit){for(const auto& p:grid.points)for(double x:p.position)emit(x);});
        w.markup("</Points><Cells>\n");
        w.array<std::int64_t>("Int64","connectivity",1,connectivity,[&](const auto& emit){for(const auto& c:grid.cells)for(auto n:c.nodes)emit(n);});
        w.array<std::int64_t>("Int64","offsets",1,grid.cells.size(),[&](const auto& emit){std::int64_t n=0;for(const auto& c:grid.cells){n+=c.nodes.size();emit(n);}});
        w.array<std::uint8_t>("UInt8","types",1,grid.cells.size(),[&](const auto& emit){for(const auto& c:grid.cells)emit(c.vtk_type);});
        w.markup("</Cells><PointData>\n");
        for(const auto& f:fields)w.array<double>("Float64",f.name,f.components,f.values.size(),[&](const auto& emit){for(auto x:f.values)emit(x);});
        w.array<GlobalId>("Int64","sample_id",1,grid.points.size(),[&](const auto& emit){for(const auto& p:grid.points)emit(p.global_id);});
        w.array<std::int32_t>("Int32","owner",1,grid.owners.size(),[&](const auto& emit){for(auto owner:grid.owners)emit(owner);});
        for(const auto& f:grid.integer_fields)w.array<GlobalId>("Int64",f.name,f.components,f.values.size(),[&](const auto& emit){for(auto x:f.values)emit(x);});
        w.markup("</PointData><CellData>\n");
        w.array<GlobalId>("Int64","mesh_element_id",1,grid.cells.size(),[&](const auto& emit){for(const auto& c:grid.cells)emit(c.global_id);});
        w.array<std::int32_t>("Int32","physical_tag",1,grid.cells.size(),[&](const auto& emit){for(const auto& c:grid.cells)emit(c.physical_tag);});
        w.markup("</CellData>\n");
    };
    output_detail::ArrayWriter meta(out,binary);arrays(meta);out<<"</Piece></UnstructuredGrid>\n";
    if(binary){out<<"<AppendedData encoding=\"raw\">\n_";output_detail::ArrayWriter payload(out,true,true);arrays(payload);out<<"\n</AppendedData>\n";}
    out<<"</VTKFile>\n";out.close();
}
void write_index(const std::filesystem::path& path,const std::string& generation,int ranks,
                 const SampledGrid& grid,const std::vector<PointField>& fields) {
    std::ofstream out;out.exceptions(std::ios::badbit|std::ios::failbit);out.open(path);
    out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"PUnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><PUnstructuredGrid GhostLevel=\"0\">\n"
         "<PPoints><PDataArray type=\"Float64\" NumberOfComponents=\"3\"/></PPoints><PPointData";
    for(const auto& f:fields)if(f.components==1){out<<" Scalars=\""<<output_detail::xml_escape(f.name)<<"\"";break;}
    for(const auto& f:fields)if(f.components==3){out<<" Vectors=\""<<output_detail::xml_escape(f.name)<<"\"";break;}
    out<<">\n";
    const auto array=[&](const char* type,const std::string& name,int components){out<<"<PDataArray type=\""<<type<<"\" Name=\""<<output_detail::xml_escape(name)<<"\" NumberOfComponents=\""<<components<<"\"/>\n";};
    for(const auto& f:fields)array("Float64",f.name,f.components);
    array("Int64","sample_id",1);array("Int32","owner",1);
    for(const auto& f:grid.integer_fields)array("Int64",f.name,f.components);
    out<<"</PPointData><PCellData>";array("Int64","mesh_element_id",1);array("Int32","physical_tag",1);out<<"</PCellData>\n";
    for(int r=0;r<ranks;++r)out<<"<Piece Source=\""<<output_detail::xml_escape(generation+"/rank"+std::to_string(r)+".vtu")<<"\"/>\n";
    out<<"</PUnstructuredGrid></VTKFile>\n";out.close();
}
}
SampledGrid sample_tet_grid(const MeshPartition& mesh) {
    SampledGrid grid;
    grid.points=mesh.nodes;
    grid.owners=mesh.owners;
    IntegerPointField ids{"mesh_node_id",1,{}};
    ids.values.reserve(mesh.nodes.size());
    for(const auto& node:mesh.nodes)ids.values.push_back(node.global_id);
    grid.integer_fields.push_back(std::move(ids));
    grid.integer_fields.push_back({"algebra_node_id",1,mesh.algebra_ids});
    grid.cells.reserve(mesh.cells.size());
    for(const auto& cell:mesh.cells)
        grid.cells.push_back({cell.global_id,cell.physical_tag,10,{cell.nodes.begin(),cell.nodes.end()}});
    return grid;
}
void write_sampled_fields(MPI_Comm comm,const std::filesystem::path& path,
                          const SampledGrid& grid,const std::vector<PointField>& fields) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    const auto options=output_detail::claim_vtu_output();std::string schema;
    stage(comm,[&]{
        if(options.hdf5)throw std::runtime_error("Sampled spaces require ASCII or binary VTU output");
        if(path.extension()!=".vtu")throw std::runtime_error("Sampled output requires a .vtu path");
        for(unsigned char c:path.string())if(c<32)throw std::runtime_error("Control character in output path");
        validate(grid,fields,ranks);
        std::ostringstream s;s<<path.lexically_normal().string()<<'\n'<<options.binary<<'\n';
        for(const auto& f:fields)s<<'D'<<f.name.size()<<':'<<f.name<<':'<<f.components<<';';
        for(const auto& f:grid.integer_fields)s<<'I'<<f.name.size()<<':'<<f.name<<':'<<f.components<<';';
        schema=s.str();if(schema.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))throw std::runtime_error("Output schema exceeds MPI count");
    });
    const auto expected=broadcast(comm,rank==0?schema:std::string{});
    stage(comm,[&]{if(schema!=expected)throw std::runtime_error("Output path, format or field schemas disagree between ranks");});
    std::string generation;
    stage(comm,[&]{if(rank==0){
        auto parent=path.parent_path();if(!parent.empty())std::filesystem::create_directories(parent);
        const auto base=path.stem().string()+"_pieces";std::filesystem::create_directories(parent/base);
        for(std::uint64_t serial=0;;++serial) {
            generation=base+"/g"+std::to_string(serial);
            if(std::filesystem::create_directory(parent/generation))break;
            if(serial==std::numeric_limits<std::uint64_t>::max())throw std::runtime_error("Output generation space exhausted");
        }
    }});
    generation=broadcast(comm,generation);const auto directory=path.parent_path()/generation;
    const auto piece=directory/("rank"+std::to_string(rank)+".vtu");
    stage(comm,[&]{write_piece(piece,grid,fields,options.binary);});
    stage(comm,[&]{if(rank==0){
        if(ranks==1)std::filesystem::rename(piece,path);
        else {auto target=path;target.replace_extension(".pvtu");const auto temporary=directory/"index.pvtu";
            write_index(temporary,generation,ranks,grid,fields);std::filesystem::rename(temporary,target);}
    }});
}
} // namespace eonsim
