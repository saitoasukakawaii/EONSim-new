#include "eonsim/meshopt.hpp"
#include "eonsim/meshopt_metric.hpp"
#include "eonsim/meshopt_slide.hpp"
#include "../src/core/collective_stage.hpp"
#include <vector>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>

namespace fs=std::filesystem;
using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
void write_mesh(const fs::path& path,const MeshPartition& m,const Result& r) {
    std::ofstream out(path);out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<std::setprecision(std::numeric_limits<double>::max_digits10);
    out<<"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
    if(!m.physical_names.empty()) {
        out<<"$PhysicalNames\n"<<m.physical_names.size()<<'\n';
        for(const auto& p:m.physical_names)out<<p.first.first<<' '<<p.first.second<<' '<<std::quoted(p.second)<<'\n';
        out<<"$EndPhysicalNames\n";
    }
    out<<"$Nodes\n"<<m.nodes.size()<<'\n';
    for(std::size_t i=0;i<m.nodes.size();++i)
        out<<m.nodes[i].global_id<<' '<<r.coordinates[i][0]<<' '<<r.coordinates[i][1]<<' '<<r.coordinates[i][2]<<'\n';
    out<<"$EndNodes\n$Elements\n"<<m.cells.size()+m.boundary.size()<<'\n';
    for(const auto& e:m.boundary) {
        out<<e.global_id<<" 2 2 "<<e.physical_tag<<' '<<e.physical_tag;
        for(auto n:e.nodes)out<<' '<<m.nodes[n].global_id;
        out<<'\n';
    }
    for(const auto& e:m.cells) {
        out<<e.global_id<<" 4 2 "<<e.physical_tag<<' '<<e.physical_tag;
        for(auto n:e.nodes)out<<' '<<m.nodes[n].global_id;
        out<<'\n';
    }
    out<<"$EndElements\n";out.close();
}
// Gather only at the file-export boundary; optimization itself uses owned/ghost
// vectors. The root verifies that every original node has exactly one owner.
void gather_coordinates(MPI_Comm comm,const MeshPartition& local,const MeshPartition& root_mesh,Result& result) {
    int rank=0,size=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    std::vector<int> counts(size),offsets(size),counts3(size),offsets3(size);
    std::vector<GlobalId> ids,all_ids;
    std::vector<double> xyz,all_xyz;
    int n=0;
    collective::local_stage(comm,"Meshopt export packing",[&]{
        if(local.owned_nodes>static_cast<std::size_t>(std::numeric_limits<int>::max()/3)||
           result.coordinates.size()!=local.nodes.size())throw std::runtime_error("Meshopt export size mismatch");
        n=static_cast<int>(local.owned_nodes);
        ids.reserve(n);xyz.reserve(3*static_cast<std::size_t>(n));
        for(int i=0;i<n;++i){ids.push_back(local.nodes[i].global_id);for(double v:result.coordinates[i])xyz.push_back(v);}
    });
    collective::check(comm,MPI_Gather(&n,1,MPI_INT,counts.data(),1,MPI_INT,0,comm));
    collective::local_stage(comm,"Meshopt export allocation",[&]{
        if(rank!=0)return;
        std::int64_t total=0;
        for(int r=0;r<size;++r){
            if(counts[r]<0||total+counts[r]>std::numeric_limits<int>::max()/3)
                throw std::runtime_error("Meshopt export MPI count limit exceeded");
            offsets[r]=static_cast<int>(total);counts3[r]=3*counts[r];offsets3[r]=3*offsets[r];total+=counts[r];
        }
        if(static_cast<std::size_t>(total)!=root_mesh.nodes.size())throw std::runtime_error("Meshopt export owner count mismatch");
        all_ids.resize(total);all_xyz.resize(3*total);
    });
    collective::check(comm,MPI_Gatherv(ids.data(),n,MPI_INT64_T,all_ids.data(),counts.data(),offsets.data(),MPI_INT64_T,0,comm));
    collective::check(comm,MPI_Gatherv(xyz.data(),3*n,MPI_DOUBLE,all_xyz.data(),counts3.data(),offsets3.data(),MPI_DOUBLE,0,comm));
    collective::local_stage(comm,"Meshopt export identity",[&]{
        if(rank!=0)return;
        std::map<GlobalId,Point> positions;
        for(std::size_t i=0;i<all_ids.size();++i)
            if(!positions.emplace(all_ids[i],Point{all_xyz[3*i],all_xyz[3*i+1],all_xyz[3*i+2]}).second)
                throw std::runtime_error("Duplicate Meshopt node owner");
        result.coordinates.clear();result.coordinates.reserve(root_mesh.nodes.size());
        for(const auto& node:root_mesh.nodes)result.coordinates.push_back(positions.at(node.global_id));
    });
}
void report_quality(std::ostream& out,const Quality& q) {
    out<<"{\"minimum\":"<<q.minimum<<",\"mean\":"<<q.mean<<",\"min_volume\":"<<q.min_volume<<",\"volume\":"<<q.volume<<'}';
}
double number(const std::string& s) {
    std::size_t n=0;auto v=std::stod(s,&n);if(n!=s.size()||!std::isfinite(v))throw std::invalid_argument("Invalid numeric option");return v;
}
int integer(const std::string& s) {
    std::size_t n=0;auto v=std::stoi(s,&n);if(n!=s.size())throw std::invalid_argument("Invalid integer option");return v;
}
}
int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="--version"){std::cout<<"eonsim-meshopt protocol 1\n";return 0;}
    if(argc==2&&std::string(argv[1])=="--help"){
        std::cout<<"eonsim-meshopt --input mesh.msh --output out.msh --report report.json --method laplace|weighted-laplace|metric-graph|linear-elasticity|hyperelastic|winslow|mmpde|tmop-tet4|elliptic-tensor [--iterations N] [--min-ratio Q] [--min-relative-volume V] [--weight-power P] [--metric-x X --metric-y Y --metric-z Z | --metric-file EONMETRIC] [--matrix-free 0|1] [--slide-tag TAG for elliptic-tensor] [--partition-dir NEW_DIRECTORY for MPI] [-- PETSc options]\n";return 0;
    }
    try {
        Options o;std::string method="laplace";fs::path input,output,report,partition,metric_file;
        bool constant_metric=false;int slide_tag=0;
        int end=argc;
        for(int i=1;i<argc;++i) {
            std::string k=argv[i];if(k=="--"){end=i;break;}
            if(i+1==argc)throw std::invalid_argument("Missing meshopt option value");
            std::string v=argv[++i];
            if(k=="--input")input=v;else if(k=="--output")output=v;else if(k=="--report")report=v;else if(k=="--partition-dir")partition=v;
            else if(k=="--metric-file")metric_file=v;
            else if(k=="--slide-tag"){slide_tag=integer(v);if(slide_tag<=0)throw std::invalid_argument("slide-tag must be positive");}
            else if(k=="--method")method=v;else if(k=="--iterations")o.iterations=integer(v);
            else if(k=="--min-ratio")o.min_ratio=number(v);else if(k=="--min-relative-volume")o.min_relative_volume=number(v);
            else if(k=="--matrix-free"){const auto flag=integer(v);if(flag!=0&&flag!=1)throw std::invalid_argument("matrix-free must be 0 or 1");o.matrix_free=flag!=0;}
            else if(k=="--weight-power")o.weight_power=number(v);else if(k=="--poisson")o.poisson=number(v);
            else if(k=="--metric-x"){o.metric[0]=number(v);constant_metric=true;}
            else if(k=="--metric-y"){o.metric[4]=number(v);constant_metric=true;}
            else if(k=="--metric-z"){o.metric[8]=number(v);constant_metric=true;}
            else throw std::invalid_argument("Unknown meshopt option: "+k);
        }
        const std::map<std::string,Options::Method> methods{
            {"laplace",Options::Method::laplace},{"weighted-laplace",Options::Method::weighted_laplace},
            {"metric-graph",Options::Method::metric_graph},{"linear-elasticity",Options::Method::linear_elasticity},
            {"hyperelastic",Options::Method::hyperelastic},{"winslow",Options::Method::winslow},{"mmpde",Options::Method::mmpde},{"tmop-tet4",Options::Method::tmop_tet4},{"elliptic-tensor",Options::Method::elliptic_tensor}};
        o.method=methods.at(method);
        if(slide_tag&&(o.method!=Options::Method::elliptic_tensor||o.matrix_free))
            throw std::invalid_argument("slide-tag requires assembled elliptic-tensor");
        if(!metric_file.empty()&&(constant_metric||(method!="metric-graph"&&method!="mmpde"&&method!="tmop-tet4"&&method!="elliptic-tensor")))
            throw std::invalid_argument("Cell metric deck requires metric-graph, mmpde, tmop-tet4 or elliptic-tensor without constant metric flags");
        if(input.empty()||output.empty()||report.empty()||fs::exists(output)||fs::exists(report)||
           fs::absolute(output).lexically_normal()==fs::absolute(report).lexically_normal())
            throw std::invalid_argument("Require input and distinct new output/report paths");
        std::vector<char*> petsc_args{argv[0]};
        for(int i=end+1;i<argc;++i)petsc_args.push_back(argv[i]);
        int n=static_cast<int>(petsc_args.size());petsc_args.push_back(nullptr);char** p=petsc_args.data();
        if(PetscInitialize(&n,&p,nullptr,nullptr))return 1;
        int status=0;
        try {
            int size=0,rank=0;
            collective::check(PETSC_COMM_WORLD,MPI_Comm_size(PETSC_COMM_WORLD,&size));
            collective::check(PETSC_COMM_WORLD,MPI_Comm_rank(PETSC_COMM_WORLD,&rank));
            MeshPartition m,local;
            collective::local_stage(PETSC_COMM_WORLD,"Meshopt input and partition",[&]{
                if(size>1&&partition.empty())throw std::invalid_argument("MPI meshopt requires --partition-dir NEW_DIRECTORY");
                if(rank!=0)return;
                m=read_gmsh22(input);
                if(size>1){
                    const auto p=fs::absolute(partition).lexically_normal();
                    if(fs::exists(p)||p==fs::absolute(output).lexically_normal()||p==fs::absolute(report).lexically_normal()||
                       p==fs::absolute(output.string()+".tmp").lexically_normal()||p==fs::absolute(report.string()+".tmp").lexically_normal())
                        throw std::invalid_argument("Partition directory must be new and distinct");
                    prepare_partitions(m,size,partition);
                }
            });
            collective::local_stage(PETSC_COMM_WORLD,"Meshopt local partition read",[&]{
                local=size>1?read_partition(partition,rank,size):m;
            });
            if(!metric_file.empty())o.cell_metrics=load_cell_metric_deck(PETSC_COMM_WORLD,metric_file,m,local);
            GlobalId sliding_nodes=0;
            auto result=slide_tag?optimize_planar_slide(PETSC_COMM_WORLD,m,local,o,slide_tag,sliding_nodes):optimize(PETSC_COMM_WORLD,local,o);
            if(size>1)gather_coordinates(PETSC_COMM_WORLD,local,m,result);
            collective::local_stage(PETSC_COMM_WORLD,"Meshopt publish",[&]{
            if(rank!=0)return;
            const fs::path temp=output.string()+".tmp",rt=report.string()+".tmp";
            if(fs::exists(temp)||fs::exists(rt)||temp==report||rt==output)throw std::runtime_error("Meshopt temporary path collision");
            bool published_report=false;
            try {
                write_mesh(temp,m,result);
                const auto check=read_gmsh22(temp);
                if(check.nodes.size()!=m.nodes.size()||check.cells.size()!=m.cells.size()||
                   check.boundary.size()!=m.boundary.size()||check.physical_names!=m.physical_names)
                    throw std::runtime_error("Meshopt output roundtrip count/name mismatch");
                for(std::size_t i=0;i<m.nodes.size();++i)
                    if(check.nodes[i].global_id!=m.nodes[i].global_id||check.nodes[i].position!=result.coordinates[i])
                        throw std::runtime_error("Meshopt output roundtrip vertex mismatch");
                for(std::size_t i=0;i<m.cells.size();++i)
                    if(check.cells[i].global_id!=m.cells[i].global_id||check.cells[i].nodes!=m.cells[i].nodes||
                       check.cells[i].physical_tag!=m.cells[i].physical_tag)
                        throw std::runtime_error("Meshopt output roundtrip cell mismatch");
                for(std::size_t i=0;i<m.boundary.size();++i)
                    if(check.boundary[i].global_id!=m.boundary[i].global_id||check.boundary[i].nodes!=m.boundary[i].nodes||
                       check.boundary[i].physical_tag!=m.boundary[i].physical_tag)
                        throw std::runtime_error("Meshopt output roundtrip face mismatch");
                std::ofstream out(rt);out.exceptions(std::ios::failbit|std::ios::badbit);
                out<<std::setprecision(17)<<"{\"protocol\":1,\"method\":\""<<method<<"\",\"status\":\""<<result.status
                   <<"\",\"accepted_steps\":"<<result.accepted_steps<<",\"rejected_steps\":"<<result.rejected_steps
                   <<",\"linear_iterations\":"<<result.linear_iterations<<",\"nonlinear_iterations\":"<<result.nonlinear_iterations
                   <<",\"ranks\":"<<size<<",\"metric_cells\":"<<(metric_file.empty()?0:m.cells.size())<<",\"objective_before\":"<<result.objective_before<<",\"objective_after\":"<<result.objective_after<<",\"before\":";
                report_quality(out,result.before);out<<",\"after\":";report_quality(out,result.after);
                if(slide_tag)out<<",\"slide_tag\":"<<slide_tag<<",\"sliding_nodes\":"<<sliding_nodes;
                out<<"}\n";out.close();
                fs::rename(rt,report);published_report=true;fs::rename(temp,output);
            } catch(...) {
                std::error_code error;fs::remove(temp,error);fs::remove(rt,error);
                if(published_report)fs::remove(report,error);
                throw;
            }
            });
        } catch(const std::exception& e) {std::cerr<<"eonsim-meshopt: "<<e.what()<<'\n';status=1;}
        if(PetscFinalize())status=1;
        return status;
    } catch(const std::exception& e){std::cerr<<"eonsim-meshopt: "<<e.what()<<'\n';return 1;}
}
