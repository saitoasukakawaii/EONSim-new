#include "eonsim/meshopt_mixed.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
using namespace eonsim;
using namespace eonsim::meshopt;
namespace fs=std::filesystem;
namespace {
using Tensor=Space3::Tensor<double>;
using Matrix=std::array<Point,3>;
void require(bool v,const char* message){if(!v)throw std::runtime_error(message);}
GlobalId node_id(int i){return 101+17*i;}
Point cross(const Point& a,const Point& b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double dot(const Point& a,const Point& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double det(const Matrix& A){return dot(A[0],cross(A[1],A[2]));}
Matrix inverse(const Matrix& A){
    Matrix r{cross(A[1],A[2]),cross(A[2],A[0]),cross(A[0],A[1])},out{};
    const auto d=det(A);require(d>0,"Mixed oracle positive map");
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)out[i][j]=r[j][i]/d;
    return out;
}
Matrix multiply(const Matrix& A,const Matrix& B){
    Matrix C{};for(int i=0;i<3;++i)for(int j=0;j<3;++j)for(int k=0;k<3;++k)C[i][j]+=A[i][k]*B[k][j];return C;
}
Point centered(Point p,GlobalId id){
    if(id==node_id(9)||id==node_id(14)){p[0]=.5;p[1]=.5;}return p;
}
Tensor metric(const MeshPartition& m,const Cell3D& c){
    // Independent analytic shape derivatives at the reference center.
    // A=J_source J_target^-1 and D=A A^T/det(A), constant per cell.
    const std::array<Point,6> dt{{{-1,-1,-1},{1,0,0},{0,1,0}}};
    std::array<Point,6> d=dt;
    if(c.vertices==4)d[3]={0,0,1};
    else{
        d={{{-.5,-.5,-1./3},{.5,0,-1./3},{0,.5,-1./3},
            {-.5,-.5,1./3},{.5,0,1./3},{0,.5,1./3}}};
    }
    Matrix J{},T{};
    for(int a=0;a<c.vertices;++a){
        const auto& n=m.nodes[c.nodes[a]];const auto q=centered(n.position,n.global_id);
        for(int i=0;i<3;++i)for(int j=0;j<3;++j){J[i][j]+=n.position[i]*d[a][j];T[i][j]+=q[i]*d[a][j];}
    }
    const auto A=multiply(J,inverse(T));const double determinant=det(A);
    require(determinant>0,"Mixed oracle metric determinant");
    Tensor D{};for(int i=0;i<3;++i)for(int j=i;j<3;++j)D[3*j+i]=D[3*i+j]=dot(A[i],A[j])/determinant;
    return D;
}
void fixture(const fs::path& path){
    const std::array<std::array<double,2>,5> section{{{0,0},{1,0},{1,1},{0,1},{.5,.5}}};
    std::vector<Point> points;
    for(int k=0;k<3;++k)for(const auto& q:section)points.push_back({q[0],q[1],double(k)});
    points.push_back({.5,.5,3});points[9]={.35,.46,1};points[14]={.42,.48,2};
    const std::array<std::array<int,3>,4> triangles{{{0,1,4},{1,2,4},{2,3,4},{3,0,4}}};
    std::vector<std::vector<int>> cells;
    for(const auto& t:triangles)cells.push_back({t[0]+10,t[1]+10,t[2]+10,15});
    for(int k=0;k<2;++k)for(const auto& t:triangles)
        cells.push_back({t[0]+5*k,t[1]+5*k,t[2]+5*k,t[0]+5*(k+1),t[1]+5*(k+1),t[2]+5*(k+1)});
    std::map<std::vector<int>,std::pair<int,std::vector<int>>> faces;
    for(const auto& cell:cells){
        const std::vector<std::vector<int>> local=cell.size()==4?
            std::vector<std::vector<int>>{{1,2,3},{0,3,2},{0,1,3},{0,2,1}}:
            std::vector<std::vector<int>>{{0,2,1},{3,4,5},{0,1,4,3},{1,2,5,4},{2,0,3,5}};
        for(const auto& indices:local){
            std::vector<int> f;for(auto a:indices)f.push_back(cell[a]);
            auto key=f;std::sort(key.begin(),key.end());auto& occurrence=faces[key];
            ++occurrence.first;occurrence.second=f;
        }
    }
    int nf=0;for(const auto& f:faces)if(f.second.first==1)++nf;
    std::ofstream out(path);out.exceptions(std::ios::badbit|std::ios::failbit);out<<std::setprecision(17);
    out<<"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n"<<points.size()<<'\n';
    for(std::size_t i=0;i<points.size();++i)out<<node_id(int(i))<<' '<<points[i][0]<<' '<<points[i][1]<<' '<<points[i][2]<<'\n';
    out<<"$EndNodes\n$Elements\n"<<nf+cells.size()<<'\n';
    int id=1;for(const auto& f:faces)if(f.second.first==1){
        const auto& a=f.second.second;out<<id++<<' '<<(a.size()==3?2:3)<<" 2 3 3";
        for(auto j:a)out<<' '<<node_id(j);out<<'\n';
    }
    for(std::size_t i=0;i<cells.size();++i){
        const auto& c=cells[i];out<<1000+int(i)<<' '<<(c.size()==4?4:6)<<" 2 10 10";
        for(auto j:c)out<<' '<<node_id(j);out<<'\n';
    }
    out<<"$EndElements\n";
}
}
int main(int argc,char** argv){
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    int rank=0,size=0;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);MPI_Comm_size(PETSC_COMM_WORLD,&size);
    try{
        require(argc==2,"Expected mixed test work directory");
        const fs::path dir=argv[1];MeshPartition mesh;
        if(rank==0){
            fs::remove_all(dir);fs::create_directories(dir);fixture(dir/"source.msh");
            mesh=read_gmsh3d(dir/"source.msh");
            if(size>1)prepare_partitions(mesh,size,dir/"parts");
        }
        if(size>1){MPI_Barrier(PETSC_COMM_WORLD);mesh=read_partition(dir/"parts",rank,size);}
        MixedOptions uniform;uniform.weight_power=0;
        uniform.solver.relative_tolerance=1e-12;uniform.solver.absolute_tolerance=1e-14;
        const auto rest=optimize_mixed(PETSC_COMM_WORLD,mesh,uniform);
        require(rest.status=="stationary","Constant conductivity coordinate patch must be stationary");
        for(std::size_t a=0;a<mesh.nodes.size();++a)require(rest.coordinates[a]==mesh.nodes[a].position,"Stationary geometry changed");
        auto o=uniform;for(const auto& c:mesh.cells3)o.cell_metrics.push_back(metric(mesh,c));
        const auto result=optimize_mixed(PETSC_COMM_WORLD,mesh,o);
        require(result.status=="stationary_solution"&&result.step_fraction==1,"Mixed nontrivial PDE candidate did not pass");
        require(result.linear_iterations>0&&result.energy_after<result.energy_before,"Mixed PDE did not descend");
        require(result.before.size()==2&&result.after.size()==2,"Mixed family receipts missing");
        require(result.after[0].vertices==4&&result.after[0].cells==4&&result.after[1].vertices==6&&result.after[1].cells==8,
                "Mixed family ownership mismatch");
        require(result.after[0].minimum>result.before[0].minimum&&result.after[1].minimum>result.before[1].minimum,
                "Mixed shape quality did not improve");
        require(result.max_relative_layer_change<=o.max_layer_change,"Mixed layer guard");
        require(std::abs(result.after[0].volume+result.after[1].volume-7./3)<1e-11,"Mixed analytic regional volume");
        // Independent dense 2-free-node Galerkin solution, obtained with
        // analytic Tet/Prism gradients and 4-point tensor/Duffy quadrature.
        const Point expected9{.46811196478037387,.49129337829271247,1.};
        const Point expected14{.5137677345285628,.503865353599096,2.};
        double error=0.;
        for(std::size_t a=0;a<mesh.nodes.size();++a){
            const auto& node=mesh.nodes[a];
            const auto expected=node.global_id==node_id(9)?expected9:
                node.global_id==node_id(14)?expected14:node.position;
            for(int k=0;k<3;++k)error=std::max(error,std::abs(result.coordinates[a][k]-expected[k]));
            if(node.global_id!=node_id(9)&&node.global_id!=node_id(14))
                require(result.coordinates[a]==node.position,"Mixed exterior coordinate changed");
        }
        MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD);
        require(error<2e-9,"Mixed independent Galerkin solution mismatch");
        auto impossible=o;impossible.min_tet_ratio=1;
        bool rejected=false;try{(void)optimize_mixed(PETSC_COMM_WORLD,mesh,impossible);}catch(const StepRejected&){rejected=true;}
        require(rejected,"Impossible mixed shape floor accepted");
        if(rank==0&&!o.cell_metrics.empty())o.cell_metrics[0][0]=-1;
        rejected=false;try{(void)optimize_mixed(PETSC_COMM_WORLD,mesh,o);}catch(const std::exception&){rejected=true;}
        require(rejected,"Invalid mixed SPD cell tensor accepted");
        if(rank==0)std::cout<<"Mixed Tet4/Prism6 affine patch, nontrivial Galerkin solution and collective guards passed\n";
    }catch(const std::exception& e){std::cerr<<rank<<": "<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);return 1;}
    return PetscFinalize()?1:0;
}
