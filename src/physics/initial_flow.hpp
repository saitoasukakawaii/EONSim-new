#pragma once
#include "eonsim/config.hpp"
#include "eonsim/mesh.hpp"
#include "../core/collective_stage.hpp"
#include <fstream>
#include <locale>
#include <sstream>

namespace eonsim::fluid_detail {

// Parse once. A rank retains only the rows for its own nodes and their ghosts.
template<class Include> InitialField initial_field(MPI_Comm comm,const MeshPartition& mesh,
    const std::filesystem::path& path,Include include) {
    if(path.empty()) return {};
    using Row=std::array<double,8>;
    const auto point=[](const Row& r){return Point{r[0],r[1],r[2]};};
    std::vector<Row> rows;
    InitialField field;
    std::int64_t local=0,count=0;
    for(std::size_t n=0;n<mesh.owned_nodes;++n) local+=include(n);
    collective::check(comm,MPI_Allreduce(&local,&count,1,MPI_INT64_T,MPI_SUM,comm));
    collective::local_stage(comm,"FSI initial field input",[&]{
        if(count<=0||count>std::numeric_limits<int>::max()/8)
            throw std::runtime_error("FSI initial field size out of range");
        field.resize(mesh.nodes.size());
        rows.resize(count);
        if(mesh.rank!=0) return;
        std::ifstream input(path);
        if(!input) throw std::runtime_error("Cannot open FSI initial field file");
        std::string line;
        std::istringstream row;
        row.imbue(std::locale::classic());
        std::size_t i=0;
        while(std::getline(input,line)) {
            if(line.find_first_not_of(" \t\r")==std::string::npos) continue;
            if(i==rows.size()) throw std::runtime_error("Extra FSI initial field row");
            row.clear(); row.str(line);
            for(auto& x:rows[i]) if(!(row>>x)||!std::isfinite(x))
                throw std::runtime_error("Invalid FSI initial field value");
            if(!(row>>std::ws).eof()||rows[i][7]<0)
                throw std::runtime_error("Invalid FSI initial field profile or trailing column");
            ++i;
        }
        if(input.bad()||i!=rows.size()) throw std::runtime_error("Incomplete FSI initial field");
        std::sort(rows.begin(),rows.end());
        for(i=1;i<rows.size();++i) if(point(rows[i])==point(rows[i-1]))
            throw std::runtime_error("Duplicate FSI initial field coordinate");
    });
    static_assert(sizeof(Row)==8*sizeof(double));
    collective::check(comm,MPI_Bcast(rows.data(),static_cast<int>(8*count),MPI_DOUBLE,0,comm));
    collective::local_stage(comm,"FSI initial field mapping",[&]{
        for(std::size_t n=0;n<field.size();++n) if(include(n)) {
            const auto& x=mesh.nodes[n].position;
            const auto it=std::lower_bound(rows.begin(),rows.end(),x,
                [&](const Row& r,const Point& p){return point(r)<p;});
            if(it==rows.end()||point(*it)!=x) throw std::runtime_error("Missing FSI initial field coordinate");
            std::copy(it->begin()+3,it->end(),field[n].begin());
        }
    });
    return field;
}
}
