#include "eonsim/meshopt.hpp"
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
        std::cout<<"eonsim-meshopt --input mesh.msh --output out.msh --report report.json --method laplace|weighted-laplace|metric-graph|linear-elasticity|hyperelastic|winslow|mmpde|tmop-tet4 [--iterations N] [--min-ratio Q] [--min-relative-volume V] [--weight-power P] [--metric-x X --metric-y Y --metric-z Z] [--matrix-free 0|1] [-- PETSc options]\n";return 0;
    }
    try {
        Options o;std::string method="laplace";fs::path input,output,report;
        int end=argc;
        for(int i=1;i<argc;++i) {
            std::string k=argv[i];if(k=="--"){end=i;break;}
            if(i+1==argc)throw std::invalid_argument("Missing meshopt option value");
            std::string v=argv[++i];
            if(k=="--input")input=v;else if(k=="--output")output=v;else if(k=="--report")report=v;
            else if(k=="--method")method=v;else if(k=="--iterations")o.iterations=integer(v);
            else if(k=="--min-ratio")o.min_ratio=number(v);else if(k=="--min-relative-volume")o.min_relative_volume=number(v);
            else if(k=="--matrix-free"){const auto flag=integer(v);if(flag!=0&&flag!=1)throw std::invalid_argument("matrix-free must be 0 or 1");o.matrix_free=flag!=0;}
            else if(k=="--weight-power")o.weight_power=number(v);else if(k=="--poisson")o.poisson=number(v);
            else if(k=="--metric-x")o.metric[0]=number(v);else if(k=="--metric-y")o.metric[4]=number(v);else if(k=="--metric-z")o.metric[8]=number(v);
            else throw std::invalid_argument("Unknown meshopt option: "+k);
        }
        const std::map<std::string,Options::Method> methods{
            {"laplace",Options::Method::laplace},{"weighted-laplace",Options::Method::weighted_laplace},
            {"metric-graph",Options::Method::metric_graph},{"linear-elasticity",Options::Method::linear_elasticity},
            {"hyperelastic",Options::Method::hyperelastic},{"winslow",Options::Method::winslow},{"mmpde",Options::Method::mmpde},{"tmop-tet4",Options::Method::tmop_tet4}};
        o.method=methods.at(method);
        if(input.empty()||output.empty()||report.empty()||fs::exists(output)||fs::exists(report)||
           fs::absolute(output).lexically_normal()==fs::absolute(report).lexically_normal())
            throw std::invalid_argument("Require input and distinct new output/report paths");
        std::vector<char*> petsc_args{argv[0]};
        for(int i=end+1;i<argc;++i)petsc_args.push_back(argv[i]);
        int n=static_cast<int>(petsc_args.size());petsc_args.push_back(nullptr);char** p=petsc_args.data();
        if(PetscInitialize(&n,&p,nullptr,nullptr))return 1;
        int status=0;
        try {
            int size=0;MPI_Comm_size(PETSC_COMM_WORLD,&size);
            if(size!=1)throw std::invalid_argument("meshopt CLI v1 requires one MPI rank");
            const auto m=read_gmsh22(input);
            const auto result=optimize(PETSC_COMM_WORLD,m,o);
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
                   <<",\"objective_before\":"<<result.objective_before<<",\"objective_after\":"<<result.objective_after<<",\"before\":";
                report_quality(out,result.before);out<<",\"after\":";report_quality(out,result.after);out<<"}\n";out.close();
                fs::rename(rt,report);published_report=true;fs::rename(temp,output);
            } catch(...) {
                std::error_code error;fs::remove(temp,error);fs::remove(rt,error);
                if(published_report)fs::remove(report,error);
                throw;
            }
        } catch(const std::exception& e) {std::cerr<<"eonsim-meshopt: "<<e.what()<<'\n';status=1;}
        if(PetscFinalize())status=1;
        return status;
    } catch(const std::exception& e){std::cerr<<"eonsim-meshopt: "<<e.what()<<'\n';return 1;}
}
