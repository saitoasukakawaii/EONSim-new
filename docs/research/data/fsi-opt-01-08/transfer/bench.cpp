#include "data.hpp"
#include <algorithm>
#include <iostream>

namespace eonsim::fsi_mg_detail {
std::vector<Candidate> gather_candidates(Mat,const LevelData&,const std::vector<PetscInt>&,const std::vector<unsigned char>&,std::vector<unsigned char>*);
}

int main(int argc,char** argv) {
    using namespace eonsim;
    using namespace eonsim::fsi_mg_detail;
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int rank,size;
    MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
    MPI_Comm_size(PETSC_COMM_WORLD,&size);
    int rc=0;
    {
        // One empty coarse owner still requests data. The row and column layouts differ.
        const PetscInt per_owner=4096,local=(size>1&&rank==size-1)?0:per_owner;
        PetscOwner<Mat,MatDestroy> mat;
        EONSIM_PETSC(MatCreateAIJ(PETSC_COMM_WORLD,32,local,PETSC_DETERMINE,PETSC_DETERMINE,0,nullptr,0,nullptr,mat.put()));
        PetscInt begin,end,global;
        EONSIM_PETSC(MatGetOwnershipRangeColumn(mat.get(),&begin,&end));
        EONSIM_PETSC(MatGetSize(mat.get(),nullptr,&global));
        LevelData data;
        std::vector<unsigned char> tags;
        for(PetscInt i=begin;i<end;++i) {
            Candidate c;
            for(size_t j=0;j<c.size();++j) c[j]=(i*64+j)*0.03125;
            data.candidates.push_back(c);
            tags.push_back(i%4);
        }
        std::vector<PetscInt> columns;
        for(PetscInt i=0;i<1536;++i) columns.push_back((i*127+rank*79)%global);
        for(int include_tags=0;include_tags<=1;++include_tags) {
            std::vector<unsigned char> received;
            bool same=true;
            MPI_Barrier(PETSC_COMM_WORLD);
            double start=0.;
            constexpr int repeats=35;
            for(int repeat=-3;repeat<repeats;++repeat) {
                if(!repeat){MPI_Barrier(PETSC_COMM_WORLD);start=MPI_Wtime();}
                auto values=gather_candidates(mat.get(),data,columns,tags,include_tags?&received:nullptr);
                if(repeat==-1) for(size_t i=0;i<columns.size();++i) {
                    if(include_tags) same=same&&received.at(i)==columns[i]%4;
                    for(size_t j=0;j<candidate_count;++j) same=same&&values.at(i)[j]==(columns[i]*64+j)*0.03125;
                }
            }
            double elapsed=(MPI_Wtime()-start)/repeats,maximum;
            int valid=same,all;
            MPI_Allreduce(&valid,&all,1,MPI_INT,MPI_MIN,PETSC_COMM_WORLD);
            MPI_Reduce(&elapsed,&maximum,1,MPI_DOUBLE,MPI_MAX,0,PETSC_COMM_WORLD);
            if(!rank)std::cout<<"ranks="<<size<<" tagged="<<include_tags<<" correct="<<all<<" ms="<<maximum*1000<<std::endl;
            if(!all)rc=1;
        }
        // A nonempty owner can have no requests while another rank has remote-only leaves.
        if(rank==0) columns.clear();
        std::vector<unsigned char> received;
        auto values=gather_candidates(mat.get(),data,columns,tags,&received);
        bool same=values.size()==columns.size()&&received.size()==columns.size();
        for(size_t i=0;i<columns.size();++i) for(size_t j=0;j<candidate_count;++j)
            same=same&&values[i][j]==(columns[i]*64+j)*0.03125&&received[i]==columns[i]%4;
        if(!same)rc=1;
    }
    PetscFinalize();
    return rc;
}
