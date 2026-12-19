#include "assembly_plan.hpp"
#include "rcr_coupling.hpp"
#include <algorithm>
#include <limits>
#include <numeric>

namespace eonsim::fsi_detail {
PetscInt fsi_local_index(const AlgebraLayout& algebra,PetscInt global) {
    if(global>=algebra.begin&&global-algebra.begin<algebra.owned) return global-algebra.begin;
    const auto& ids=algebra.local_to_global;
    const auto found=std::lower_bound(ids.begin()+algebra.owned,ids.end(),global);
    if(found==ids.end()||*found!=global) throw std::logic_error("Missing FSI index in local algebra layout");
    return static_cast<PetscInt>(found-ids.begin());
}

FsiAssemblyPlan::FsiAssemblyPlan(const MeshPartition& mesh,const ReducedLayout& reduced,const FsiDomains* domains,
                    bool coo,FsiCouplingPattern blocks,std::vector<PetscInt>& coo_rows,std::vector<PetscInt>& coo_columns,
                    std::vector<PetscInt>* residual_rows) {
    constexpr std::size_t max_dofs=FsiCellComponents::max_dofs;
    static_assert(max_dofs*max_dofs-1<=std::numeric_limits<std::uint16_t>::max(),
                  "The largest local tangent index must fit the COO slot type");
    if(mesh.general3d || mesh.topological_dimension!=3)
        throw std::runtime_error("Monolithic FSI assembly requires a native Tet4 partition");
    const int nc=reduced.components;
    weighted=mesh.reference_projection;
    std::size_t slots=0;
    for(const auto& cell:mesh.cells) {
        const auto active=fsi_cell_components(nc,domains,cell.physical_tag,cell.nodes.size());
        if(slots>std::numeric_limits<std::size_t>::max()-active.dofs())
            throw std::overflow_error("Too many local FSI assembly slots");
        slots+=active.dofs();
    }
    cells.reserve(mesh.cells.size()); rows.reserve(slots); columns.reserve(slots); mesh_trace.reserve(slots);
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const auto& cell=mesh.cells[e];
        const auto active=fsi_cell_components(nc,domains,cell.physical_tag,cell.nodes.size());
        const auto offset=rows.size();
        bool touches_interface=false;
        for(const auto node:cell.nodes) {
            touches_interface=touches_interface||reduced.interface_nodes[node];
            for(int c=active.first;c<active.first+active.count;++c) {
                const auto map=reduced.slot(static_cast<std::size_t>(nc)*node+c,1.);
                rows.push_back(map.test_row); columns.push_back(map.column);
                mesh_trace.push_back(reduced.is_mesh_trace(static_cast<std::size_t>(nc)*node+c));
                if(weighted)maps.push_back(map);
            }
        }
        if(touches_interface) interface_cells.push_back(e);
        FsiCellAssembly entry{active,offset,0,0};
        if(!coo) {
            // A block permutation is safe only if every repeated algebraic
            // test row sees its physical rows in their original order.
            // Columns within each block retain physical order, including
            // duplicates. This stronger row check also preserves each
            // (row,column) accumulation order under interface/rigid aliases.
            std::array<std::size_t,max_dofs> row_blocks;
            const int nd=active.dofs();
            for(int row=0;row<nd;++row) {
                const int component=active.first+row%active.count;
                row_blocks[row]=blocks.count;
                for(std::size_t b=0;b<blocks.count;++b) {
                    const auto& block=blocks.first[b];
                    if(component>=block.row_first&&component<block.row_first+block.row_count) {
                        row_blocks[row]=b; break;
                    }
                }
                if(rows[offset+row]<0) continue;
                if(row_blocks[row]==blocks.count) entry.compact_aij=false;
                for(int before=0;before<row;++before)
                    if(rows[offset+row]==rows[offset+before]&&row_blocks[before]>row_blocks[row])
                        entry.compact_aij=false;
            }
        }
        cells.push_back(entry);
    }
    if(weighted) {
        test_offsets.push_back(0);
        for(const auto& map:maps) {
            map.test([&](PetscInt row,double weight){test_rows.push_back(row);test_weights.push_back(weight);});
            test_offsets.push_back(test_rows.size());
        }
        for(auto& cell:cells){cell.residual_begin=test_offsets[cell.offset];cell.residual_end=test_offsets[cell.offset+cell.active.dofs()];}
        cell_residual_entries=test_rows.size();
    } else cell_residual_entries=rows.size();
    if(residual_rows) {
        *residual_rows=weighted?test_rows:rows;
        const auto append=[&](PetscInt row,double) {residual_rows->push_back(row);};
        for(const auto& outlet:reduced.outlets)
            outlet_residual_entries(reduced,outlet,nullptr,0.,0.,append);
        if(reduced.body>=0&&mesh.rank==mesh.ranks-1) append(reduced.body,0.);
        residual_entries=residual_rows->size();
    }
    if(coo) {
        const auto visit_cell=[&](const FsiCellAssembly& cell,const auto& visit) {
            const auto active=cell.active;
            const int nd=active.dofs();
            if(weighted) {
                for(int row=0;row<nd;++row)for(int col=0;col<nd;++col) {
                    if(!fsi_cell_coupling(active.first+row%active.count,active.first+col%active.count,blocks))continue;
                    maps[cell.offset+row].test([&](PetscInt r,double rw) {
                        maps[cell.offset+col].trial([&](PetscInt c,double cw){visit(r,c,static_cast<std::uint16_t>(nd*row+col),rw*cw);});
                    });
                }
                return;
            }
            for(int row=0;row<nd;++row) {
                if(rows[cell.offset+row]<0) continue;
                for(int col=0;col<nd;++col) {
                    if(columns[cell.offset+col]<0||!fsi_cell_coupling(active.first+row%active.count,active.first+col%active.count,blocks)) continue;
                    visit(rows[cell.offset+row],columns[cell.offset+col],static_cast<std::uint16_t>(nd*row+col),1.);
                }
            }
        };
        // Count before allocation, avoiding vector growth/copies of the large
        // COO index arrays. Numeric evaluation uses only compact local slots.
        std::size_t cell_entries=0,port_entries=0;
        for(const auto& cell:cells) visit_cell(cell,[&](PetscInt,PetscInt,std::uint16_t,double){++cell_entries;});
        for(const auto& outlet:reduced.outlets)
            outlet_jacobian_entries(reduced,outlet,nullptr,1.,0.,0.,mesh.rank==mesh.ranks-1,
                [&](PetscInt,PetscInt,double){++port_entries;});
        const auto count=cell_entries+port_entries+(reduced.body>=0&&mesh.rank==mesh.ranks-1);
        coo_rows.reserve(count); coo_columns.reserve(count); tangent_slots.reserve(cell_entries);
        for(auto& cell:cells) {
            cell.coo_begin=tangent_slots.size();
            visit_cell(cell,[&](PetscInt row,PetscInt column,std::uint16_t slot,double weight) {
                coo_rows.push_back(row); coo_columns.push_back(column); tangent_slots.push_back(slot);
                if(weighted)tangent_weights.push_back(weight);
            });
            cell.coo_end=tangent_slots.size();
        }
        const auto append=[&](PetscInt row,PetscInt column,double) {
            coo_rows.push_back(row); coo_columns.push_back(column);
        };
        for(const auto& outlet:reduced.outlets)
            outlet_jacobian_entries(reduced,outlet,nullptr,1.,0.,0.,mesh.rank==mesh.ranks-1,append);
        if(reduced.body>=0&&mesh.rank==mesh.ranks-1) append(reduced.body,reduced.body,0.);
        coo_contributions=coo_rows.size();
        if(coo_contributions>std::numeric_limits<std::uint32_t>::max())
            throw std::runtime_error("Too many local FSI COO contributions for compact scatter indices");
        // Merge local duplicate coordinates once. The contribution sequence
        // stays unchanged; the numerical scatter below follows that sequence.
        // Bucket by local row before sorting columns, avoiding a K-wide
        // indirect coordinate sort. Owned rows are contiguous and the ghost
        // suffix is sorted; repeated cell rows need only one lookup.
        const auto& algebra=reduced.algebra;
        const auto& local_to_global=algebra.local_to_global;
        std::vector<std::size_t> row_offsets(local_to_global.size()+1,0);
        PetscInt cached_row=-1,cached_local=-1;
        for(auto& row:coo_rows) {
            if(row!=cached_row||cached_local<0) {
                cached_row=row;
                cached_local=fsi_local_index(algebra,row);
            }
            row=cached_local;
            ++row_offsets[static_cast<std::size_t>(row)+1];
        }
        std::partial_sum(row_offsets.begin(),row_offsets.end(),row_offsets.begin());
        std::vector<std::uint32_t> order(coo_contributions);
        {
            auto cursor=row_offsets;
            for(std::size_t i=0;i<coo_contributions;++i)
                order[cursor[static_cast<std::size_t>(coo_rows[i])]++]=static_cast<std::uint32_t>(i);
        }
        // The temporary contribution rows are now dead. Reuse their vector
        // for unique global rows without retaining its K-entry allocation.
        std::vector<PetscInt>().swap(coo_rows);
        std::vector<std::size_t> row_order(local_to_global.size());
        std::iota(row_order.begin(),row_order.end(),std::size_t(0));
        std::sort(row_order.begin(),row_order.end(),[&](std::size_t a,std::size_t b) {
            return local_to_global[a]<local_to_global[b];
        });
        value_slots.resize(coo_contributions);
        std::vector<PetscInt> unique_columns;
        for(const auto row:row_order) {
            const auto begin=row_offsets[row],end=row_offsets[row+1];
            std::sort(order.begin()+begin,order.begin()+end,[&](std::uint32_t a,std::uint32_t b) {
                return coo_columns[a]<coo_columns[b];
            });
            for(auto k=begin;k<end;++k) {
                const auto contribution=order[k];
                const auto column=coo_columns[contribution];
                if(k==begin||column!=unique_columns.back()) {
                    coo_rows.push_back(local_to_global[row]); unique_columns.push_back(column);
                }
                value_slots[contribution]=static_cast<std::uint32_t>(coo_rows.size()-1);
            }
        }
        coo_columns=std::move(unique_columns);
        coo_entries=coo_rows.size();
    }
}
} // namespace eonsim::fsi_detail
