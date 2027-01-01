#include "eonsim/vem3d.hpp"
#include "../core/collective_stage.hpp"
#include "vtu_arrays.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace eonsim::vem3d {
namespace {
namespace fs=std::filesystem;
using output_detail::xml_escape;

fs::path piece(const fs::path& path,int rank) {
    return path.parent_path()/(path.stem().string()+"_rank"+std::to_string(rank)+".vtu");
}
std::ofstream open(const fs::path& path) {
    std::ofstream out(path);
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<std::setprecision(17);
    return out;
}
constexpr const char* names[]={"displacement","velocity","acceleration","reaction","contact_force"};

void write_piece(const fs::path& path,const Partition& m,const Step& s,const Options& o) {
    const int added=o.internal_face_nodes;
    auto out=open(path);
    // Extra contact ghosts do not belong to this VTU piece's geometry.
    const std::size_t np=m.cell_nodes,nc=m.cells.size();
    out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
        <<"<UnstructuredGrid><Piece NumberOfPoints=\""<<np<<"\" NumberOfCells=\""<<nc<<"\">\n";
    output_detail::ArrayWriter writer(out,false);
    auto field=[&](const char* name,int n,const std::vector<double>& v,std::size_t size) {
        writer.array<double>("Float64",name,n,size,[&](auto emit){for(std::size_t i=0;i<size;++i) emit(v[i]);});
    };
    writer.markup("<PointData>\n");
    writer.array<int>("Int32","GlobalId",1,np,[&](auto emit){for(std::size_t i=0;i<np;++i) emit(m.ids[i]);});
    if(added) writer.array<int>("Int32","internal_face_node",1,np,[&](auto emit){
        const auto first=m.layout.global/3-added;
        for(std::size_t i=0;i<np;++i) emit(int(m.ids[i]>=first));
    });
    const std::vector<double>* fields[]={&s.displacement,&s.velocity,&s.acceleration,&s.reaction,&s.contact};
    for(int i=0;i<5;++i) field(names[i],3,*fields[i],3*np);
    writer.markup("</PointData><CellData>\n");
    writer.array<int>("Int32","GlobalId",1,nc,[&](auto emit){for(const auto& e:m.cells) emit(e.id);});
    writer.array<int>("Int32","material_id",1,nc,[&](auto emit){for(const auto& e:m.cells) emit(e.material_id);});
    writer.array<int>("Int32","projection_order",1,nc,[&](auto emit){
        for(int order:s.projection_order) emit(order);
    });
    field("pressure",1,s.pressure,nc);
    if(o.pressure_pin>=0) writer.array<double>("Float64","pressure_zero_mean",1,nc,[&](auto emit){
        for(double p:s.pressure) emit(p-s.pressure_mean);
    });
    field("fiber_stretch",1,s.fiber_stretch,nc);
    field("sheet_stretch",1,s.sheet_stretch,nc);
    field("J",1,s.jacobian,nc);
    field("J_min",1,s.min_jacobian,nc);
    if(o.boundary_volume) {
        field("J_boundary",1,s.boundary_jacobian,nc);
        field("J_fan_min",1,s.min_fan_jacobian,nc);
    }
    field("cauchy",9,s.cauchy,9*nc);
    writer.markup("</CellData><Points>\n");
    writer.array<double>("Float64","Points",3,3*np,[&](auto emit){
        for(std::size_t i=0;i<np;++i) for(double x:m.nodes[i].x) emit(x);
    });
    writer.markup("</Points><Cells>\n");
    std::size_t connectivity=0,faces=0;
    for(const auto& e:m.cells) {
        connectivity+=e.nodes.size();
        faces+=1+e.faces.size();
        for(const auto& f:e.faces) faces+=f.size();
    }
    writer.array<std::int64_t>("Int64","connectivity",1,connectivity,[&](auto emit){
        for(const auto& e:m.cells) for(int i:e.nodes) emit(i);
    });
    writer.array<std::int64_t>("Int64","offsets",1,nc,[&](auto emit){
        std::size_t end=0;
        for(const auto& e:m.cells) emit(end+=e.nodes.size());
    });
    writer.array<std::uint8_t>("UInt8","types",1,nc,[&](auto emit){
        for(std::size_t i=0;i<nc;++i) emit(42); // VTK_POLYHEDRON
    });
    writer.array<std::int64_t>("Int64","faces",1,faces,[&](auto emit){
        for(const auto& e:m.cells) {
            emit(e.faces.size());
            for(const auto& f:e.faces) {
                emit(f.size());
                for(int i:f) emit(e.nodes[i]);
            }
        }
    });
    writer.array<std::int64_t>("Int64","faceoffsets",1,nc,[&](auto emit){
        std::size_t end=0;
        for(const auto& e:m.cells) {
            end+=1+e.faces.size();
            for(const auto& f:e.faces) end+=f.size();
            emit(end);
        }
    });
    writer.markup("</Cells></Piece></UnstructuredGrid></VTKFile>\n");
    out.close();
}

void index(const fs::path& path,int ranks,const Options& o) {
    auto out=open(path);
    out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"PUnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
        <<"<PUnstructuredGrid GhostLevel=\"0\"><PPointData>\n"
        <<"<PDataArray type=\"Int32\" Name=\"GlobalId\"/>\n";
    if(o.internal_face_nodes) out<<"<PDataArray type=\"Int32\" Name=\"internal_face_node\"/>\n";
    for(const auto* name:names)
        out<<"<PDataArray type=\"Float64\" Name=\""<<name<<"\" NumberOfComponents=\"3\"/>\n";
    out<<"</PPointData><PCellData>\n<PDataArray type=\"Int32\" Name=\"GlobalId\"/>\n"
        <<"<PDataArray type=\"Int32\" Name=\"material_id\"/>\n"
        <<"<PDataArray type=\"Int32\" Name=\"projection_order\"/>\n"
        <<"<PDataArray type=\"Float64\" Name=\"pressure\"/>\n"
        <<"<PDataArray type=\"Float64\" Name=\"fiber_stretch\"/>\n"
        <<"<PDataArray type=\"Float64\" Name=\"sheet_stretch\"/>\n"
        <<"<PDataArray type=\"Float64\" Name=\"J\"/>\n"
        <<"<PDataArray type=\"Float64\" Name=\"J_min\"/>\n";
    if(o.pressure_pin>=0) out<<"<PDataArray type=\"Float64\" Name=\"pressure_zero_mean\"/>\n";
    if(o.boundary_volume) out<<"<PDataArray type=\"Float64\" Name=\"J_boundary\"/>\n"
                      "<PDataArray type=\"Float64\" Name=\"J_fan_min\"/>\n";
    out<<"<PDataArray type=\"Float64\" Name=\"cauchy\" NumberOfComponents=\"9\"/>\n"
        <<"</PCellData><PPoints><PDataArray type=\"Float64\" NumberOfComponents=\"3\"/></PPoints>\n";
    for(int r=0;r<ranks;++r) out<<"<Piece Source=\""<<xml_escape(piece(path,r).filename().string())<<"\"/>\n";
    out<<"</PUnstructuredGrid></VTKFile>\n";
    out.close();
}
} // namespace

void run(MPI_Comm comm,const Problem& problem,const std::filesystem::path& output) {
    int rank=0,ranks=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    const auto& o=problem.options;
    if(o.pressure_history&&(ranks!=1||!o.incompressible))
        throw std::invalid_argument("-pressure_history requires a single-rank incompressible solve");
    std::vector<std::pair<double,fs::path>> frames;
    std::ostringstream history;
    collective::local_stage(comm,"VEM3D output directory",[&] {
        if(rank) return;
        if(output.extension()!=".pvtu") throw std::runtime_error("Expected a .pvtu output");
        if(output.has_parent_path()) fs::create_directories(output.parent_path());
        history<<std::setprecision(17)
               <<"step,time,iterations,residual,min_J,strain_energy,kinetic_energy,contact_energy,"
                 "contact_force,active_nodes,linear_iterations,domain_rejections,"
                 "friction_force,friction_dissipation,sliding_nodes,matrix_free_actions,diagonal_updates,pressure_dofs,volume_constraint"
               <<(o.boundary_volume?",min_J_fan":"")<<(o.pressure_pin>=0?",pressure_mean":"")<<'\n';
    });
    // Store only the history and file names on rank zero, never the global solution.
    // Write the indices after all ranks have closed the data of every accepted frame.
    const auto last=solve(comm,problem,[&](const Step& s) {
        if(!rank) {
            history<<s.index<<','<<s.time<<','<<s.iterations<<','<<s.residual<<','<<s.min_j<<','
                   <<s.strain<<','<<s.kinetic<<','<<s.contact_energy<<','<<s.contact_force<<','
                   <<s.active_nodes<<','<<s.linear_iterations<<','<<s.rejections<<','
                   <<s.friction_force<<','<<s.friction_dissipation<<','<<s.sliding_nodes<<','
                   <<s.matrix_free_actions<<','<<s.diagonal_updates<<','<<s.pressure_dofs<<','<<s.volume_constraint;
            if(o.boundary_volume) history<<','<<s.min_j_fan;
            if(o.pressure_pin>=0) history<<','<<s.pressure_mean;
            history<<'\n';
        }
        if(o.pressure_history) {
            const auto diag=case_pressure_spectrum(problem,s.displacement);
            std::ostringstream line;
            line<<std::setprecision(16)<<"sfvem_pressure_history step="<<s.index
                <<" cells="<<problem.mesh.cells.size()<<" free_dofs="<<diag.free_dofs
                <<" internal_face_nodes="<<o.internal_face_nodes
                <<" constant_modes="<<diag.constant_modes<<" extra_null="<<diag.extra_null<<" beta=";
            if(diag.constant_modes==s.pressure_dofs) line<<"undefined";
            else line<<diag.beta;
            line<<" eigenvalues=";
            for(std::size_t i=0;i<diag.eigenvalues.size();++i) line<<(i?",":"")<<diag.eigenvalues[i];
            std::cout<<line.str()<<std::endl;
            if(diag.extra_null)
                throw std::runtime_error("Additional pressure null mode at accepted step "+std::to_string(s.index));
        }
        if(s.index!=o.steps&&(!o.output_interval||s.index%o.output_interval)) return;
        auto path=output;
        if(s.index!=o.steps)
            path=output.parent_path()/(output.stem().string()+"_step"+std::to_string(s.index)+".pvtu");
        write_piece(piece(path,rank),problem.mesh,s,o);
        if(!rank) frames.emplace_back(s.time,path);
    });
    collective::local_stage(comm,"VEM3D output manifests",[&] {
        if(rank) return;
        for(const auto& frame:frames) index(frame.second,ranks,o);
        auto csv=open(fs::path(output).replace_extension(".csv"));
        csv<<history.str();
        csv.close();
        if(o.output_interval) {
            auto pvd=open(fs::path(output).replace_extension(".pvd"));
            pvd<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n<Collection>\n";
            for(const auto& [time,path]:frames)
                pvd<<"<DataSet timestep=\""<<time<<"\" part=\"0\" file=\""<<xml_escape(path.filename().string())<<"\"/>\n";
            pvd<<"</Collection></VTKFile>\n";
            pvd.close();
        }
        std::cout<<"vem3d ranks="<<ranks<<" dofs="<<(problem.mesh.layout.global-(o.normal_enrichment?2*o.internal_face_nodes:0)+last.pressure_dofs)<<" steps="<<last.index
                 <<" residual="<<last.residual<<" min_J="<<last.min_j<<" contact_force="<<last.contact_force<<'\n';
    });
}
} // namespace eonsim::vem3d
