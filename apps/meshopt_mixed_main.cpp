#include "eonsim/meshopt_mixed.hpp"
#include "eonsim/meshopt_metric.hpp"
#include "../src/core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <map>
#include <stdexcept>

namespace fs=std::filesystem;
using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
bool occupied(const fs::path& p){return fs::exists(p)||fs::is_symlink(p);}
bool contains(const fs::path& a,const fs::path& b){
    auto i=a.begin(),j=b.begin();for(;i!=a.end()&&j!=b.end()&&*i==*j;++i,++j){}
    return i==a.end();
}
double number(const std::string& s){
    std::size_t n=0;const auto v=std::stod(s,&n);
    if(n!=s.size()||!std::isfinite(v))throw std::invalid_argument("Invalid mixed real option");return v;
}
int integer(const std::string& s){
    std::size_t n=0;const auto v=std::stoi(s,&n);
    if(n!=s.size())throw std::invalid_argument("Invalid mixed integer option");return v;
}
void gather(MPI_Comm comm,const MeshPartition& root,const MeshPartition& local,
            std::vector<Point>& coordinates){
    int rank=0,ranks=0;collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    const int limit=std::numeric_limits<int>::max()/3;
    std::vector<int> pairs,counts,offsets,counts3,offsets3;
    std::vector<GlobalId> ids,all_ids;
    std::vector<double> xyz,all_xyz;
    int n=0;int pair[2]{};
    collective::local_stage(comm,"Mixed output local coordinates",[&]{
        if(local.nodes.size()>static_cast<std::size_t>(limit)||
           local.owned_nodes>local.nodes.size()||coordinates.size()!=local.nodes.size())
            throw std::runtime_error("Invalid mixed output node layout");
        n=static_cast<int>(local.nodes.size());pair[0]=n;pair[1]=static_cast<int>(local.owned_nodes);
        ids.reserve(n);xyz.reserve(3*static_cast<std::size_t>(n));
        for(int i=0;i<n;++i){ids.push_back(local.nodes[i].global_id);
            for(double v:coordinates[i]){
                if(!std::isfinite(v))throw std::runtime_error("Nonfinite mixed output");
                xyz.push_back(v);
            }
        }
        if(rank==0)pairs.resize(2*static_cast<std::size_t>(ranks));
    });
    collective::check(comm,MPI_Gather(pair,2,MPI_INT,pairs.data(),2,MPI_INT,0,comm));
    collective::local_stage(comm,"Mixed output gather counts",[&]{
        if(rank!=0)return;
        counts.resize(ranks);offsets.resize(ranks);counts3.resize(ranks);offsets3.resize(ranks);
        int total=0;std::int64_t owned=0;
        for(int i=0;i<ranks;++i){
            const int c=pairs[2*i],o=pairs[2*i+1];
            if(c<0||o<0||o>c||c>limit-total)throw std::runtime_error("Mixed output MPI count limit");
            counts[i]=c;offsets[i]=total;counts3[i]=3*c;offsets3[i]=3*total;total+=c;owned+=o;
        }
        if(owned!=static_cast<std::int64_t>(root.nodes.size()))throw std::runtime_error("Mixed output ownership count mismatch");
        all_ids.resize(total);all_xyz.resize(3*static_cast<std::size_t>(total));
    });
    collective::check(comm,MPI_Gatherv(ids.data(),n,MPI_INT64_T,all_ids.data(),counts.data(),offsets.data(),MPI_INT64_T,0,comm));
    collective::check(comm,MPI_Gatherv(xyz.data(),3*n,MPI_DOUBLE,all_xyz.data(),counts3.data(),offsets3.data(),MPI_DOUBLE,0,comm));
    collective::local_stage(comm,"Mixed output stable identity and ghost equality",[&]{
        if(rank!=0)return;
        std::map<GlobalId,Point> owners;
        const auto position=[&](int i){return Point{all_xyz[3*i],all_xyz[3*i+1],all_xyz[3*i+2]};};
        for(int r=0;r<ranks;++r)for(int i=offsets[r];i<offsets[r]+pairs[2*r+1];++i)
            if(!owners.emplace(all_ids[i],position(i)).second)throw std::runtime_error("Duplicate mixed node owner");
        for(std::size_t i=0;i<all_ids.size();++i)
            if(owners.at(all_ids[i])!=position(static_cast<int>(i)))throw std::runtime_error("Mixed owner/ghost coordinate mismatch");
        coordinates.clear();coordinates.reserve(root.nodes.size());
        for(const auto& x:root.nodes)coordinates.push_back(owners.at(x.global_id));
    });
}
void write(const fs::path& path,const MeshPartition& mesh,const std::vector<Point>& x){
    if(x.size()!=mesh.nodes.size())throw std::runtime_error("Mixed output node count mismatch");
    std::ofstream out(path);out.exceptions(std::ios::failbit|std::ios::badbit);out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10);
    out<<"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
    if(!mesh.physical_names.empty()){
        out<<"$PhysicalNames\n"<<mesh.physical_names.size()<<'\n';
        for(const auto& p:mesh.physical_names)out<<p.first.first<<' '<<p.first.second<<' '<<std::quoted(p.second)<<'\n';
        out<<"$EndPhysicalNames\n";
    }
    out<<"$Nodes\n"<<mesh.nodes.size()<<'\n';
    for(std::size_t a=0;a<mesh.nodes.size();++a)
        out<<mesh.nodes[a].global_id<<' '<<x[a][0]<<' '<<x[a][1]<<' '<<x[a][2]<<'\n';
    out<<"$EndNodes\n$Elements\n"<<mesh.faces3.size()+mesh.cells3.size()<<'\n';
    for(const auto& f:mesh.faces3){
        out<<f.global_id<<' '<<(f.vertices==3?2:3)<<" 2 "<<f.physical_tag<<' '<<f.physical_tag;
        for(int a=0;a<f.vertices;++a)out<<' '<<mesh.nodes[f.nodes[a]].global_id;
        out<<'\n';
    }
    for(const auto& c:mesh.cells3){
        out<<c.global_id<<' '<<(c.vertices==4?4:6)<<" 2 "<<c.physical_tag<<' '<<c.physical_tag;
        for(int a=0;a<c.vertices;++a)out<<' '<<mesh.nodes[c.nodes[a]].global_id;
        out<<'\n';
    }
    out<<"$EndElements\n";out.close();
    const auto check=read_gmsh3d(path);
    if(check.nodes.size()!=x.size()||check.cells3.size()!=mesh.cells3.size()||
       check.faces3.size()!=mesh.faces3.size()||check.physical_names!=mesh.physical_names)
        throw std::runtime_error("Mixed output roundtrip size or names mismatch");
    for(std::size_t i=0;i<x.size();++i)if(check.nodes[i].global_id!=mesh.nodes[i].global_id||
        check.nodes[i].position!=x[i])throw std::runtime_error("Mixed output roundtrip node mismatch");
    const auto compare=[](const auto& before,const auto& after){
        for(std::size_t i=0;i<before.size();++i){
            const auto& a=before[i];const auto& b=after[i];
            if(a.global_id!=b.global_id||a.physical_tag!=b.physical_tag||a.vertices!=b.vertices||
               !std::equal(a.nodes.begin(),a.nodes.begin()+a.vertices,b.nodes.begin()))
                throw std::runtime_error("Mixed output roundtrip cell/face mismatch");
        }
    };
    compare(mesh.cells3,check.cells3);compare(mesh.faces3,check.faces3);
}
void quality(std::ostream& out,const std::vector<MixedRegionQuality>& data){
    out<<'[';
    for(std::size_t i=0;i<data.size();++i){
        if(i)out<<',';const auto& q=data[i];
        out<<"{\"physical_tag\":"<<q.physical_tag<<",\"vertices\":"<<q.vertices
           <<",\"cells\":"<<q.cells<<",\"minimum\":"<<q.minimum<<",\"mean\":"<<q.mean
           <<",\"volume\":"<<q.volume<<",\"minimum_jacobian\":"<<q.minimum_jacobian<<'}';
    }
    out<<']';
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--version"){std::cout<<"eonsim-meshopt-mixed protocol 1 EONMETRIC 2\n";return 0;}
    if(argc==2&&std::string(argv[1])=="--help"){
        std::cout<<"eonsim-meshopt-mixed --input mesh.msh --output NEW_DIRECTORY [--partition-dir NEW_DIRECTORY for MPI] [--metric-file EONMETRIC2 | --metric-x X --metric-y Y --metric-z Z] [--weight-power P] [--min-relative-volume V] [--max-layer-change L] [--min-tet-ratio Q] [--min-prism-quality Q] [--backtracks N] [-- PETSc options]\n";return 0;
    }
    try{
        MixedOptions o;fs::path input,output,partition,metric;bool constant=false;int end=argc;
        std::map<std::string,bool> seen;
        for(int i=1;i<argc;++i){
            const std::string key=argv[i];if(key=="--"){end=i;break;}
            if(i+1>=argc||!seen.emplace(key,true).second)throw std::invalid_argument("Missing or duplicate mixed option");
            const std::string value=argv[++i];
            if(key=="--input")input=value;
            else if(key=="--output")output=value;
            else if(key=="--partition-dir")partition=value;
            else if(key=="--metric-file")metric=value;
            else if(key=="--metric-x"){o.metric[0]=number(value);constant=true;}
            else if(key=="--metric-y"){o.metric[4]=number(value);constant=true;}
            else if(key=="--metric-z"){o.metric[8]=number(value);constant=true;}
            else if(key=="--weight-power")o.weight_power=number(value);
            else if(key=="--min-relative-volume")o.min_relative_volume=number(value);
            else if(key=="--max-layer-change")o.max_layer_change=number(value);
            else if(key=="--min-tet-ratio")o.min_tet_ratio=number(value);
            else if(key=="--min-prism-quality")o.min_prism_quality=number(value);
            else if(key=="--backtracks")o.backtracks=integer(value);
            else throw std::invalid_argument("Unknown mixed option: "+key);
        }
        if(input.empty()||output.empty()||(!metric.empty()&&constant))throw std::invalid_argument("Require input, new output and exclusive metric options");
        std::vector<char*> args{argv[0]};for(int i=end+1;i<argc;++i)args.push_back(argv[i]);
        int n=static_cast<int>(args.size());args.push_back(nullptr);char** ptr=args.data();
        if(PetscInitialize(&n,&ptr,nullptr,nullptr))return 1;
        int status=0;
        try{
            auto comm=PETSC_COMM_WORLD;int rank=0,ranks=0;
            collective::check(comm,MPI_Comm_rank(comm,&rank));collective::check(comm,MPI_Comm_size(comm,&ranks));
            MeshPartition root,local;const fs::path stage=output.string()+".tmp";
            collective::local_stage(comm,"Mixed input and partition",[&]{
                if((ranks>1)==partition.empty())throw std::invalid_argument("Mixed MPI requires new partition directory; serial forbids it");
                if(rank!=0)return;
                if(occupied(output)||occupied(stage))throw std::invalid_argument("Mixed output and staging must be new");
                for(const auto& target:{output,stage}){
                    const auto p=fs::weakly_canonical(fs::absolute(target));
                    if(contains(p,fs::canonical(input))||(!metric.empty()&&contains(p,fs::canonical(metric))))
                        throw std::invalid_argument("Mixed output overlaps input");
                    if(ranks>1){const auto q=fs::weakly_canonical(fs::absolute(partition));
                        if(occupied(partition)||contains(p,q)||contains(q,p))throw std::invalid_argument("Mixed partition and output must be disjoint new directories");
                    }
                }
                root=read_gmsh3d(input);
                if(static_cast<std::size_t>(ranks)>root.cells3.size())throw std::invalid_argument("Mixed rank count exceeds cell count");
                if(ranks>1)prepare_partitions(root,ranks,partition);
            });
            collective::local_stage(comm,"Mixed local partition",[&]{local=ranks>1?read_partition(partition,rank,ranks):root;});
            if(!metric.empty())o.cell_metrics=load_cell_metric_deck(comm,metric,root,local);
            auto result=optimize_mixed(comm,local,o);
            if(ranks>1)gather(comm,root,local,result.coordinates);
            collective::local_stage(comm,"Mixed output publication",[&]{
                if(rank!=0)return;
                if(occupied(output)||occupied(stage))throw std::runtime_error("Mixed output appeared during solve");
                if(!output.parent_path().empty())fs::create_directories(output.parent_path());
                if(!fs::create_directory(stage))throw std::runtime_error("Cannot create mixed output staging");
                try{
                    write(stage/"optimized.msh",root,result.coordinates);
                    std::ofstream out(stage/"report.json");out.exceptions(std::ios::failbit|std::ios::badbit);out.imbue(std::locale::classic());
                    out<<std::setprecision(17)<<"{\"protocol\":1,\"method\":\"mixed-elliptic\",\"ranks\":"<<ranks
                       <<",\"nodes\":"<<root.nodes.size()<<",\"cells\":"<<root.cells3.size()
                       <<",\"metric_cells\":"<<(metric.empty()?0:root.cells3.size())
                       <<",\"status\":\""<<result.status<<"\",\"energy_before\":"<<result.energy_before
                       <<",\"energy_after\":"<<result.energy_after<<",\"step_fraction\":"<<result.step_fraction
                       <<",\"max_relative_layer_change\":"<<result.max_relative_layer_change
                       <<",\"linear_iterations\":"<<result.linear_iterations<<",\"rejected_steps\":"<<result.rejected_steps
                       <<",\"before\":";quality(out,result.before);out<<",\"after\":";quality(out,result.after);out<<"}\n";out.close();
                    if(occupied(output))throw std::runtime_error("Mixed output appeared during publication");
                    fs::rename(stage,output);
                }catch(...){std::error_code ec;fs::remove_all(stage,ec);throw;}
            });
        }catch(const std::exception& e){std::cerr<<"eonsim-meshopt-mixed: "<<e.what()<<'\n';status=1;}
        if(PetscFinalize())status=1;return status;
    }catch(const std::exception& e){std::cerr<<"eonsim-meshopt-mixed: "<<e.what()<<'\n';return 1;}
}
