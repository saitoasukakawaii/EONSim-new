#include "eonsim/form_graph.hpp"

#include <algorithm>
#include <limits>
#include <string>
#include <utility>

namespace eonsim {
namespace {
template<class Work> void graph_stage(MPI_Comm comm,const Work& work) {
    int rank=0;MPI_Comm_rank(comm,&rank);std::string message;
    try {work();} catch(const std::exception& error) {message=error.what();}
    int failed=message.empty()?std::numeric_limits<int>::max():rank,first=0;
    MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm);
    if(first==std::numeric_limits<int>::max())return;
    int length=static_cast<int>(message.size());MPI_Bcast(&length,1,MPI_INT,first,comm);
    message.resize(length);MPI_Bcast(message.data(),length,MPI_CHAR,first,comm);
    throw std::runtime_error("Form graph failed on rank "+std::to_string(first)+": "+message);
}
}

FormGraph build_form_graph(MPI_Comm comm,const AlgebraLayout& layout,
                           const std::vector<FormSupport>& forms,bool include_coo) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    graph_stage(comm,[&] {
        if(layout.owned<0||layout.global<=0||layout.begin<0)
            throw std::runtime_error("Invalid algebra ownership");
    });
    std::vector<PetscInt> counts(ranks),offsets(ranks+1);
    MPI_Allgather(&layout.owned,1,MPIU_INT,counts.data(),1,MPIU_INT,comm);
    graph_stage(comm,[&] {
        for(int r=0;r<ranks;++r) {
            if(counts[r]<0||counts[r]>std::numeric_limits<PetscInt>::max()-offsets[r])
                throw std::runtime_error("Global DoF count exceeds PetscInt");
            offsets[r+1]=offsets[r]+counts[r];
        }
        if(offsets.back()!=layout.global||offsets[rank]!=layout.begin)
            throw std::runtime_error("Algebra ownership intervals disagree");
        for(const auto& form:forms) {
            for(auto row:form.rows)if(row<0||row>=layout.global)
                throw std::runtime_error("Form row is outside the global layout");
            for(auto column:form.columns)if(column<0||column>=layout.global)
                throw std::runtime_error("Form column is outside the global layout");
        }
    });
    FormGraph result;
    std::vector<std::vector<std::pair<PetscInt,PetscInt>>> outgoing(ranks);
    std::vector<PetscInt> send,receive;
    std::vector<int> send_counts(ranks),send_offsets(ranks),receive_counts(ranks),receive_offsets(ranks);
    graph_stage(comm,[&] {
        if(include_coo)result.coo_form_offsets.reserve(forms.size()+1);
        for(const auto& form:forms) {
            if(include_coo)result.coo_form_offsets.push_back(result.coo_rows.size());
            for(auto row:form.rows) {
                const int owner=static_cast<int>(std::upper_bound(offsets.begin(),offsets.end(),row)-offsets.begin())-1;
                for(auto column:form.columns) {
                    outgoing[owner].emplace_back(row,column);
                    if(include_coo) {
                        result.coo_rows.push_back(row);result.coo_columns.push_back(column);
                    }
                }
            }
        }
        if(include_coo)result.coo_form_offsets.push_back(result.coo_rows.size());
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto row=layout.begin+i;outgoing[rank].emplace_back(row,row);
            if(include_coo) {result.coo_rows.push_back(row);result.coo_columns.push_back(row);}
        }
        std::size_t packed=0;
        for(int r=0;r<ranks;++r) {
            auto& edges=outgoing[r];std::sort(edges.begin(),edges.end());
            edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
            if(edges.size()>static_cast<std::size_t>(std::numeric_limits<int>::max())/2||
               2*edges.size()>static_cast<std::size_t>(std::numeric_limits<int>::max())-packed)
                throw std::runtime_error("Form graph exchange exceeds MPI int count");
            send_offsets[r]=static_cast<int>(packed);send_counts[r]=static_cast<int>(2*edges.size());
            packed+=2*edges.size();
        }
        send.reserve(packed);
        for(const auto& edges:outgoing)for(const auto& edge:edges) {
            send.push_back(edge.first);send.push_back(edge.second);
        }
    });
    MPI_Alltoall(send_counts.data(),1,MPI_INT,receive_counts.data(),1,MPI_INT,comm);
    graph_stage(comm,[&] {
        std::size_t packed=0;
        for(int r=0;r<ranks;++r) {
            if(receive_counts[r]<0||receive_counts[r]%2||
               static_cast<std::size_t>(receive_counts[r])>static_cast<std::size_t>(std::numeric_limits<int>::max())-packed)
                throw std::runtime_error("Invalid form graph receive count");
            receive_offsets[r]=static_cast<int>(packed);packed+=receive_counts[r];
        }
        receive.resize(packed);
    });
    MPI_Alltoallv(send.data(),send_counts.data(),send_offsets.data(),MPIU_INT,
                  receive.data(),receive_counts.data(),receive_offsets.data(),MPIU_INT,comm);
    graph_stage(comm,[&] {
        std::vector<std::vector<PetscInt>> rows(static_cast<std::size_t>(layout.owned));
        for(std::size_t i=0;i<receive.size();i+=2) {
            const auto row=receive[i],column=receive[i+1];
            if(row<layout.begin||row>=layout.begin+layout.owned||column<0||column>=layout.global)
                throw std::runtime_error("Received form support disagrees with its row owner");
            rows[static_cast<std::size_t>(row-layout.begin)].push_back(column);
        }
        result.row_offsets.push_back(0);
        result.diagonal.resize(layout.owned);result.off_diagonal.resize(layout.owned);
        for(PetscInt i=0;i<layout.owned;++i) {
            auto& columns=rows[static_cast<std::size_t>(i)];std::sort(columns.begin(),columns.end());
            columns.erase(std::unique(columns.begin(),columns.end()),columns.end());
            if(columns.size()>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max())-result.row_columns.size())
                throw std::runtime_error("Owned form graph exceeds PetscInt CSR offsets");
            for(auto column:columns) {
                if(column>=layout.begin&&column<layout.begin+layout.owned)++result.diagonal[i];
                else ++result.off_diagonal[i];
                result.row_columns.push_back(column);
            }
            result.row_offsets.push_back(static_cast<PetscInt>(result.row_columns.size()));
        }
    });
    return result;
}
} // namespace eonsim
