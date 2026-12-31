#pragma once

#include "../../src/core/collective_stage.hpp"
#include "../../src/physics/valve/partition.hpp"
#include <algorithm>
#include <map>
#include <stdexcept>
#include <vector>

namespace eonsim::valve {

/// Compare compact slabs against an independent unpartitioned mesh in
/// this small regression only. All ranks must call with the same comm.
inline void check_partition(MPI_Comm comm) {
    int rank=0,ranks=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    const auto require=[](bool ok,const char* why) {
        if (!ok) throw std::runtime_error(why);
    };
    collective::local_stage(comm,"valve partition arguments",[&] {
        require(ranks<=36,"no admissible sector count for communicator");
        Parameters p;
        for (auto [r,size]:{std::pair<int,int>{-1,2},{0,0},{2,2},{0,p.sectors+1}}) {
            try { partition(p,r,size); }
            catch (const std::invalid_argument&) { continue; }
            throw std::runtime_error("accepted invalid volume partition");
        }
    });

    for (auto mode:{Case::single,Case::double_valve,Case::triple,Case::elastic,Case::root})
        for (int n=6;n<=36;n+=mode==Case::double_valve ? 2 : 3) {
            if (n<ranks) continue;
            std::vector<int> counts,owner;
            // Resolve local failures before entering the count reduction.
            collective::local_stage(comm,"valve local slab",[&] {
                Parameters p;
                p.model=mode;
                p.sectors=n;
                const auto full=anatomy(p);
                const auto part=partition(p,rank,ranks);
                const auto& m=part.local;
                const auto& ids=part.global_node;
                const auto nn=full.grid.size(),nf=full.fluid.size();
                owner=part.owner;
                require(owner.size()==nn,"wrong owner map size");
                require(m.nf>0 && !m.fluid.empty() && m.wall.empty()==full.wall.empty(),
                        "unloaded volume slab");
                require(ids.size()==m.grid.size() && m.tags.size()==ids.size() &&
                        part.fluid_id.size()==m.fluid.size(),"incomplete local map");
                require(std::is_sorted(ids.begin(),ids.end()) &&
                        std::adjacent_find(ids.begin(),ids.end())==ids.end(),"local node order");
                require(m.leaf==full.leaf && m.faces==full.faces && m.label==full.label &&
                        m.tips==full.tips && m.seam.size()==full.seam.size(),"shell patch mismatch");

                // First reduce the owners, followed by one hit per owned
                // volume node and per local cell, indexed in global order.
                counts=owner;
                counts.resize(2*nn+nf+full.wall.size());
                for (int i=0;i<static_cast<int>(ids.size());++i) {
                    const int g=ids[i];
                    require(m.grid[i]==full.grid.at(g) && (i<m.nf)==(g<full.nf) &&
                            m.end(i)==full.end(g) && m.inlet(i)==(g<full.stride) &&
                            m.boundary(i)==full.boundary(g),"volume node or boundary tag mismatch");
                    if (owner[g]==rank) ++counts[nn+g];
                }
                for (std::size_t k=0;k<m.fluid.size();++k) {
                    auto t=m.fluid[k];
                    for (int& i:t) i=ids.at(i);
                    const int j=part.fluid_id[k];
                    require(t==full.fluid.at(j),"fluid host ID or orientation mismatch");
                    ++counts[2*nn+j];
                }
                std::map<Tet,std::size_t> wall_id;
                for (std::size_t k=0;k<full.wall.size();++k) wall_id.emplace(full.wall[k],k);
                for (auto t:m.wall) {
                    for (int& i:t) i=ids.at(i);
                    ++counts[2*nn+nf+wall_id.at(t)];
                }
                for (std::size_t i=0;i<m.seam.size();++i) {
                    const auto& a=m.seam[i];
                    const auto& b=full.seam[i];
                    const auto global=[&](int j) { return j<0 ? j : ids.at(j); };
                    require(global(a.left)==b.left && global(a.right)==b.right &&
                            a.fraction==b.fraction,"attachment mapping changed");
                }
            });
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,counts.data(),
                              static_cast<int>(counts.size()),MPI_INT,MPI_SUM,comm));
            collective::local_stage(comm,"valve slab coverage",[&] {
                for (std::size_t i=0;i<owner.size();++i)
                    require(counts[i]==ranks*owner[i],"inconsistent node owner across ranks");
                for (std::size_t i=owner.size();i<counts.size();++i)
                    require(counts[i]==1,"missing or duplicate volume node owner or cell");
            });
        }
}

} // namespace eonsim::valve
