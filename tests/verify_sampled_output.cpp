#include "eonsim/sampled_output.hpp"
#include <csignal>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#if defined(__unix__)
#include <sys/resource.h>
#endif
using namespace eonsim;
namespace {
void require(bool ok,const char* what){if(!ok)throw std::runtime_error(what);}
std::string contents(const std::filesystem::path& path){std::ifstream in(path,std::ios::binary);require(bool(in),"Missing published output");return {std::istreambuf_iterator<char>(in),{}};}
void verify(MPI_Comm comm,const std::filesystem::path& directory,bool binary){
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    if(rank==0){std::filesystem::remove_all(directory);std::filesystem::create_directories(directory);}
    MPI_Barrier(comm);VtuOptions options;options.binary=binary;configure_vtu_output(options,comm);
    SampledGrid grid;std::vector<PointField> fields={{"velocity & sample",3,{}},{"pressure \"P1\"",1,{}}};
    grid.integer_fields={{"entity endpoints",2,{}}};
    if(rank<2){
        const Point points[8]={{{0,0,0}},{{1,0,0}},{{1,1,0}},{{0,1,0}},{{0,0,1}},{{1,0,1}},{{1,1,1}},{{0,1,1}}};
        for(int i=0;i<8;++i){grid.points.push_back({9007199254740993LL+8*rank+i,points[i]});grid.owners.push_back(rank);
            for(int c=0;c<3;++c)fields[0].values.push_back(points[i][c]+rank+1);
            fields[1].values.push_back(points[i][0]+2*points[i][1]-1.5);
            grid.integer_fields[0].values.push_back(9007199254740993LL+i);grid.integer_fields[0].values.push_back(9007199254741993LL+i);
        }
        if(rank==0)grid.cells.push_back({101,10,12,{0,1,2,3,4,5,6,7}});
        if(rank==1||ranks==1)grid.cells.push_back({102,20,13,{0,1,2,4,5,6}});
    }
    const auto path=directory/"mixed & quoted \"result\".vtu";
    auto entry=path;if(ranks>1)entry.replace_extension(".pvtu");
    write_sampled_fields(comm,path,grid,fields);
    std::string published;if(rank==0)published=contents(entry);
    // Every rank must keep the same schema even with no local points/cells.
    auto malformed=fields;if(rank==ranks-1)malformed[1].name="different";
    if(ranks>1){bool caught=false;try{write_sampled_fields(comm,path,grid,malformed);}catch(const std::runtime_error&){caught=true;}
        require(caught,"Rank-local schema mismatch was not rejected collectively");}
    auto invalid=fields;if(rank==0)invalid[0].values[0]=std::numeric_limits<double>::quiet_NaN();
    bool caught=false;try{write_sampled_fields(comm,path,grid,invalid);}catch(const std::runtime_error&){caught=true;}
    require(caught,"Nonfinite physical sample was published");
    if(rank==0)require(contents(entry)==published,"Validation failure changed the published entry");
    caught=false;try{write_sampled_fields(comm,directory/"invalid\npath.vtu",grid,fields);}catch(const std::runtime_error&){caught=true;}
    require(caught,"An XML-normalized control character in a path was not rejected");
#if defined(__unix__)
    // Actual local disk write failure, without a production fault-injection hook.
    // Ignore SIGXFSZ so ostream reports EFBIG and the communicator can synchronize.
    struct rlimit previous{};void (*handler)(int)=SIG_DFL;
    if(rank==ranks-1){require(getrlimit(RLIMIT_FSIZE,&previous)==0,"getrlimit failed");handler=std::signal(SIGXFSZ,SIG_IGN);
        auto limit=previous;limit.rlim_cur=0;require(setrlimit(RLIMIT_FSIZE,&limit)==0,"setrlimit failed");}
    caught=false;try{write_sampled_fields(comm,path,grid,fields);}catch(const std::runtime_error&){caught=true;}
    if(rank==ranks-1){require(setrlimit(RLIMIT_FSIZE,&previous)==0,"restore file limit failed");std::signal(SIGXFSZ,handler);}
    require(caught,"A local failed file write was not rejected collectively");
    if(rank==0){require(contents(entry)==published,"A local failed write changed the published index");
        if(ranks>1){const auto old_piece=directory/"mixed & quoted \"result\"_pieces/g0/rank0.vtu";require(!contents(old_piece).empty(),"Published old generation was removed");}}
#endif
    for(auto& f:fields)for(auto& value:f.values)value+=10;
    write_sampled_fields(comm,path,grid,fields);
    if(rank==0){const auto current=contents(entry);require(current!=published,"A successful later generation was not published");
        if(ranks>1){require(current.find("Scalars=\"pressure &quot;P1&quot;\"")!=std::string::npos,"Active scalar name was fabricated");
            require(current.find("Vectors=\"velocity &amp; sample\"")!=std::string::npos,"Vector schema was not escaped");
            require(current.find("mixed &amp; quoted &quot;result&quot;_pieces/")!=std::string::npos,"Piece path was not escaped");}
        const auto piece=ranks==1?entry:directory/"mixed & quoted \"result\"_pieces/g2/rank0.vtu";
        const auto bytes=contents(piece);
        if(!binary)require(bytes.find("9007199254740993")!=std::string::npos,"Integer entity IDs lost precision");
        std::cout<<"Sampled output: mixed topology, exact IDs, empty pieces, schema, XML escaping, actual local I/O failure and generation recovery passed on "<<ranks<<" ranks, binary="<<binary<<'\n';}
}
}
int main(int argc,char** argv){
    if(MPI_Init(&argc,&argv)!=MPI_SUCCESS)return 1;
    try{if(argc<2)throw std::runtime_error("Provide output directory");verify(MPI_COMM_WORLD,argv[1],argc>2&&std::string(argv[2])=="binary");}
    catch(const std::exception& error){std::cerr<<error.what()<<'\n';MPI_Abort(MPI_COMM_WORLD,1);}
    return MPI_Finalize();
}
