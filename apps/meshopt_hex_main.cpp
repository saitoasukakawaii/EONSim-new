#include "eonsim/meshopt_hex_transport.hpp"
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
#include <set>
#include <stdexcept>

namespace fs=std::filesystem;
using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
int integer(const std::string& s) {
    std::size_t count=0;const int x=std::stoi(s,&count);
    if(count!=s.size())throw std::invalid_argument("Invalid integer option");
    return x;
}
double real(const std::string& s) {
    std::size_t count=0;const double x=std::stod(s,&count);
    if(count!=s.size()||!std::isfinite(x))throw std::invalid_argument("Invalid real option");
    return x;
}
bool occupied(const fs::path& p){return fs::exists(p)||fs::is_symlink(p);}
bool contains_path(const fs::path& a,const fs::path& b) {
    auto i=a.begin(),j=b.begin();
    for(;i!=a.end()&&j!=b.end()&&*i==*j;++i,++j){}
    return i==a.end();
}
void check_partition_path(const fs::path& partition,const fs::path& output) {
    if(occupied(partition))throw std::invalid_argument("Hex partition directory must be new");
    const auto p=fs::weakly_canonical(fs::absolute(partition));
    for(const auto& target:{output,fs::path(output.string()+".tmp")}) {
        const auto t=fs::weakly_canonical(fs::absolute(target));
        if(contains_path(p,t)||contains_path(t,p))
            throw std::invalid_argument("Hex partition and output directories must be distinct and disjoint");
    }
}
// The serial transport is authoritative. Exchange only local entity coordinates;
// no rank except root needs the complete geometry or a global connectivity deck.
// Root verifies exactly one owner per imported stable ID and every returned ghost.
struct CoordinateExchange {
    MPI_Comm comm;
    int rank=0,ranks=0,n=0;
    std::vector<int> counts,offsets,counts3,offsets3,ownership;
    std::vector<std::size_t> serial_index;
    std::vector<std::size_t> owner_record;
    CoordinateExchange(MPI_Comm c,const ScalarHexSpace& serial,const ScalarHexSpace& local):comm(c) {
        collective::check(comm,MPI_Comm_rank(comm,&rank));
        collective::check(comm,MPI_Comm_size(comm,&ranks));
        const auto limit=std::numeric_limits<int>::max()/3;
        std::vector<int> layout;
        std::vector<GlobalId> ids;
        int pair[2]{};
        collective::local_stage(comm,"Hex transport local entity layout",[&]{
            if(local.entity_ids.size()!=local.points.size()||local.owned>local.points.size()||
               local.points.size()>static_cast<std::size_t>(limit))
                throw std::runtime_error("Invalid local Hex entity count");
            n=static_cast<int>(local.points.size());
            pair[0]=n;pair[1]=static_cast<int>(local.owned);
            if(rank==0)layout.resize(2*static_cast<std::size_t>(ranks));
        });
        collective::check(comm,MPI_Gather(pair,2,MPI_INT,layout.data(),2,MPI_INT,0,comm));
        collective::local_stage(comm,"Hex transport exchange allocation",[&]{
            if(rank!=0)return;
            counts.resize(ranks);offsets.resize(ranks);counts3.resize(ranks);offsets3.resize(ranks);
            ownership.resize(ranks);
            int total=0;
            for(int r=0;r<ranks;++r) {
                const int count=layout[2*r],owned=layout[2*r+1];
                if(count<0||owned<0||owned>count||count>limit-total)
                    throw std::runtime_error("Hex transport MPI count limit exceeded");
                counts[r]=count;ownership[r]=owned;offsets[r]=total;
                counts3[r]=3*count;offsets3[r]=3*total;total+=count;
            }
            ids.resize(total);
        });
        collective::check(comm,MPI_Gatherv(local.entity_ids.data(),n,MPI_INT64_T,ids.data(),
                          counts.data(),offsets.data(),MPI_INT64_T,0,comm));
        collective::local_stage(comm,"Hex transport stable identity",[&]{
            if(rank!=0)return;
            std::map<GlobalId,std::size_t> lookup;
            if(serial.entity_ids.size()!=serial.points.size())
                throw std::runtime_error("Invalid serial Hex entity count");
            for(std::size_t a=0;a<serial.entity_ids.size();++a)
                if(!lookup.emplace(serial.entity_ids[a],a).second)
                    throw std::runtime_error("Duplicate serial Hex entity ID");
            const auto missing=std::numeric_limits<std::size_t>::max();
            owner_record.assign(serial.points.size(),missing);serial_index.resize(ids.size());
            for(int r=0;r<ranks;++r) {
                std::set<GlobalId> seen;
                for(int a=0;a<counts[r];++a) {
                    const auto i=static_cast<std::size_t>(offsets[r])+a;
                    if(!seen.insert(ids[i]).second)
                        throw std::runtime_error("Duplicate local Hex entity ID");
                    const auto j=lookup.at(ids[i]);serial_index[i]=j;
                    if(a<ownership[r]) {
                        if(owner_record[j]!=missing)throw std::runtime_error("Duplicate Hex entity owner");
                        owner_record[j]=i;
                    }
                }
            }
            if(std::find(owner_record.begin(),owner_record.end(),missing)!=owner_record.end())
                throw std::runtime_error("Missing Hex entity owner");
        });
    }
    std::vector<Point> scatter(const std::vector<Point>& global) const {
        std::vector<double> send,receive;
        std::vector<Point> x;
        collective::local_stage(comm,"Hex input geometry packing",[&]{
            receive.resize(3*static_cast<std::size_t>(n));x.resize(n);
            if(rank!=0)return;
            if(global.size()!=owner_record.size())throw std::runtime_error("Hex input geometry size mismatch");
            send.reserve(3*serial_index.size());
            for(auto a:serial_index)for(double v:global.at(a))send.push_back(v);
        });
        collective::check(comm,MPI_Scatterv(send.data(),counts3.data(),offsets3.data(),MPI_DOUBLE,
                          receive.data(),3*n,MPI_DOUBLE,0,comm));
        for(int a=0;a<n;++a)for(int j=0;j<3;++j)x[a][j]=receive[3*a+j];
        return x;
    }
    std::vector<Point> gather(const std::vector<Point>& local) const {
        std::vector<double> send,receive;
        std::vector<Point> x;
        collective::local_stage(comm,"Hex output geometry packing",[&]{
            if(local.size()!=static_cast<std::size_t>(n))throw std::runtime_error("Hex output geometry size mismatch");
            send.reserve(3*local.size());
            for(const auto& p:local)for(double v:p) {
                if(!std::isfinite(v))throw std::runtime_error("Nonfinite Hex output coordinate");
                send.push_back(v);
            }
            if(rank==0)receive.resize(3*serial_index.size());
        });
        collective::check(comm,MPI_Gatherv(send.data(),3*n,MPI_DOUBLE,receive.data(),
                          counts3.data(),offsets3.data(),MPI_DOUBLE,0,comm));
        collective::local_stage(comm,"Hex output owner and ghost identity",[&]{
            if(rank!=0)return;
            x.resize(owner_record.size());
            for(std::size_t a=0;a<x.size();++a)
                for(int j=0;j<3;++j)x[a][j]=receive[3*owner_record[a]+j];
            for(std::size_t i=0;i<serial_index.size();++i)
                for(int j=0;j<3;++j)if(receive[3*i+j]!=x[serial_index[i]][j])
                    throw std::runtime_error("Hex output ghost differs from owner");
        });
        return x;
    }
};
void quality(std::ostream& out,const HexQuality& q) {
    out<<"{\"certified_minimum\":"<<q.certified_minimum<<",\"sample_mean_ratio\":"
       <<q.sample_mean_ratio<<",\"volume\":"<<q.volume<<'}';
}
}
int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="--version") {
        std::cout<<"eonsim-meshopt-hex EONHEX 1\n";return 0;
    }
    if(argc==2&&std::string(argv[1])=="--help") {
        std::cout<<"eonsim-meshopt-hex --topology HEX8.msh --degree 2|3 --output NEW_DIR "
                   "[--geometry-in geometry.eonhex] [--initialize-only] [--iterations N] "
                   "[--matrix-free 0|1] [--min-relative-jacobian V] "
                   "[--partition-dir NEW_DIR for MPI optimization] "
                   "[--metric-x X --metric-y Y --metric-z Z] [-- PETSc options]\n";
        return 0;
    }
    try {
        fs::path topology,input,output,partition;int degree=0,end=argc;bool initialize=false;HexOptions options;
        for(int i=1;i<argc;++i) {
            const std::string key=argv[i];if(key=="--"){end=i;break;}
            if(key=="--initialize-only"){initialize=true;continue;}
            if(i+1>=argc)throw std::invalid_argument("Missing curved meshopt option value");
            const std::string v=argv[++i];
            if(key=="--topology")topology=v;
            else if(key=="--geometry-in")input=v;
            else if(key=="--output")output=v;
            else if(key=="--partition-dir")partition=v;
            else if(key=="--degree")degree=integer(v);
            else if(key=="--iterations")options.iterations=integer(v);
            else if(key=="--min-relative-jacobian")options.min_relative_jacobian=real(v);
            else if(key=="--metric-x")options.target.metric[0]=real(v);
            else if(key=="--metric-y")options.target.metric[4]=real(v);
            else if(key=="--metric-z")options.target.metric[8]=real(v);
            else if(key=="--matrix-free") {
                const auto flag=integer(v);
                if(flag!=0&&flag!=1)throw std::invalid_argument("matrix-free requires 0 or 1");
                options.matrix_free=flag!=0;
            } else throw std::invalid_argument("Unknown curved meshopt option: "+key);
        }
        if(topology.empty()||output.empty()||(degree!=2&&degree!=3)||
           (initialize&&!input.empty()))throw std::invalid_argument("Require Hex8 topology, degree 2/3 and a new output directory");
        std::vector<char*> args{argv[0]};for(int i=end+1;i<argc;++i)args.push_back(argv[i]);
        int n=static_cast<int>(args.size());args.push_back(nullptr);char** p=args.data();
        if(PetscInitialize(&n,&p,nullptr,nullptr))return 1;
        int code=0;
        try {
            const auto comm=PETSC_COMM_WORLD;
            int rank=0,ranks=0;
            collective::check(comm,MPI_Comm_rank(comm,&rank));
            collective::check(comm,MPI_Comm_size(comm,&ranks));
            MeshPartition mesh;
            ScalarHexSpace space;
            std::vector<Point> x;
            collective::local_stage(comm,"Hex transport input and partition",[&]{
                if(rank!=0)return;
                if(occupied(output)||occupied(output.string()+".tmp"))
                    throw std::invalid_argument("Hex output and staging directories must be new");
                if(ranks>1&&(partition.empty()||initialize))
                    throw std::invalid_argument("MPI Hex optimization requires --partition-dir NEW_DIR and no --initialize-only");
                if(ranks==1&&!partition.empty())
                    throw std::invalid_argument("--partition-dir requires multiple MPI ranks");
                mesh=read_gmsh3d(topology);
                space=prepare_scalar_hex_space(mesh,std::vector<int>(mesh.cells3.size(),0),mesh,degree);
                x=space.points;
                if(!input.empty()) {
                    std::ifstream in(input);if(!in)throw std::runtime_error("Cannot open EONHEX geometry");
                    x=read_hex_geometry(in,mesh,space);
                }
                if(ranks>1) {
                    check_partition_path(partition,output);
                    if(static_cast<std::size_t>(ranks)>mesh.cells3.size())
                        throw std::invalid_argument("Hex rank count exceeds cell count");
                    prepare_partitions(mesh,ranks,partition,degree);
                }
            });
            HexResult result;
            if(initialize) {
                result.coordinates=x;result.status="initialized";
                result.before={std::numeric_limits<double>::infinity(),1,0};
                for(const auto& cell:space.cells) {
                    std::vector<Point> local;for(auto a:cell)local.push_back(x.at(a));
                    const auto q=hex_quality(degree,local);
                    result.before.certified_minimum=std::min(result.before.certified_minimum,q.certified_minimum);
                    result.before.sample_mean_ratio=std::min(result.before.sample_mean_ratio,q.sample_mean_ratio);
                    result.before.volume+=q.volume;
                }
                result.after=result.before;
            }else if(ranks==1)result=optimize_hex(comm,mesh,space,x,options);
            else {
                MeshPartition local_mesh;
                ScalarHexSpace local_space;
                collective::local_stage(comm,"Hex transport local partition read",[&]{
                    local_mesh=read_partition(partition,rank,ranks);
                    local_space=read_scalar_hex_space(partition,local_mesh,degree);
                });
                const CoordinateExchange exchange(comm,space,local_space);
                const auto local_x=exchange.scatter(x);
                result=optimize_hex(comm,local_mesh,local_space,local_x,options);
                result.coordinates=exchange.gather(result.coordinates);
            }
            collective::local_stage(comm,"Hex transport publish",[&]{
            if(rank!=0)return;
            // One atomic directory publication, never merge with old output.
            const fs::path stage=output.string()+".tmp";
            if(occupied(output)||occupied(stage)||!fs::create_directory(stage))
                throw std::runtime_error("Curved meshopt staging path collision");
            try {
                fs::copy_file(topology,stage/"topology.msh");
                {
                    std::ofstream out(stage/"geometry.eonhex");
                    out.exceptions(std::ios::failbit|std::ios::badbit);
                    write_hex_geometry(out,mesh,space,result.coordinates);out.close();
                }
                {
                    std::ifstream in(stage/"geometry.eonhex");
                    if(read_hex_geometry(in,mesh,space)!=result.coordinates)
                        throw std::runtime_error("EONHEX roundtrip coordinate mismatch");
                }
                std::ofstream out(stage/"report.json");out.exceptions(std::ios::failbit|std::ios::badbit);
                out.imbue(std::locale::classic());
                out<<std::setprecision(17)<<"{\"protocol\":1,\"degree\":"<<degree<<",\"nodes\":"<<space.points.size()
                   <<",\"cells\":"<<space.cells.size()<<",\"ranks\":"<<ranks<<",\"status\":\""<<result.status
                   <<"\",\"energy_before\":"<<result.energy_before<<",\"energy_after\":"<<result.energy_after
                   <<",\"linear_iterations\":"<<result.linear_iterations<<",\"nonlinear_iterations\":"<<result.nonlinear_iterations
                   <<",\"rejected_trials\":"<<result.rejected_trials<<",\"before\":";
                quality(out,result.before);out<<",\"after\":";quality(out,result.after);out<<"}\n";out.close();
                if(occupied(output))throw std::runtime_error("Curved meshopt output already exists");
                fs::rename(stage,output);
            }catch(...) {
                std::error_code error;fs::remove_all(stage,error);throw;
            }
            });
        }catch(const std::exception& e){std::cerr<<"eonsim-meshopt-hex: "<<e.what()<<'\n';code=1;}
        if(PetscFinalize())code=1;
        return code;
    }catch(const std::exception& e){std::cerr<<"eonsim-meshopt-hex: "<<e.what()<<'\n';return 1;}
}
