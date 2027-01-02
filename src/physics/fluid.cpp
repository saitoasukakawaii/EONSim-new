#include "eonsim/fluid_residual.hpp"
#include "../core/kernel_threads.hpp"
#include "initial_flow.hpp"
#include "eonsim/fixed_ale_flow.hpp"
#include "fluid_ports.hpp"
#include <set>
#include "eonsim/fluid.hpp"
#include "flow_heat.hpp"
#include "eonsim/fluid_pressure_correction.hpp"
#include "eonsim/fluid_projection.hpp"
#include "eonsim/solve_progress.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/regions.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/checkpoint.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/mesh_import.hpp"
#include "eonsim/fluid_element.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/problem_plan.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iostream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace eonsim {
namespace fluid_detail {
// The typed tables live for exactly one fixed-mesh solve. Store one pointer
// per mapped cell; affine cells already have their constant gradients.
template<class T> struct FixedCell : VolumeGeometry<T> {
    const FixedVolumeRule<T>* rule=nullptr;
};
template<> struct FixedCell<Tet4Topology> : Tet4Geometry {
    static constexpr const FixedVolumeRule<Tet4Topology>* rule=nullptr;
};

// A local node pair contributes one dense (velocity,pressure) block, even
// when several cells share it. PETSc still combines contributions from
// different ranks. The graph and slot order live for one fixed-mesh solve.
struct BlockCoo {
    static constexpr int width=FlowNode::components;
    static constexpr int block=width*width;
    std::vector<std::uint32_t> slots;

    bool prepare(MPI_Comm comm,const MechanicsCells<FixedCell>& cells,const AlgebraLayout& layout,std::size_t limit,
                 NonlinearSystem& system,std::size_t& entries,std::size_t& bytes) {
        // Budget covers persistent application storage per rank, excluding
        // transient planning arrays, thread scratch and PETSc internals.
        std::vector<PetscInt> rows,columns;
        int fits=0,all_fit=0;
        collective::local_stage(comm,"Fixed fluid block graph",[&] {
            const auto nodes=layout.local_to_global.size()/width;
            if(!limit||nodes>limit/(block*sizeof(PetscScalar))||cells.size()>limit/(16*sizeof(slots[0]))) return;
            std::size_t pairs=0;
            cells.visit([&](auto,std::size_t,const auto& ids,const auto&) { pairs+=ids.size()*ids.size(); });
            const auto fixed=pairs*sizeof(slots[0])+static_cast<std::size_t>(layout.owned)*sizeof(PetscScalar);
            if(fixed>limit) return;
            // The partition CSR only covers owned rows. Include the ghost
            // rows touched by local cells without replicating their full stars.
            std::vector<std::vector<LocalId>> neighbors(nodes);
            cells.visit([&](auto,std::size_t,const auto& ids,const auto&) {
                for(auto a:ids) neighbors[a].insert(neighbors[a].end(),ids.begin(),ids.end());
            });
            std::vector<std::size_t> base(nodes+1);
            for(std::size_t a=0;a<nodes;++a) {
                auto& row=neighbors[a];
                std::sort(row.begin(),row.end());
                row.erase(std::unique(row.begin(),row.end()),row.end());
                base[a+1]=base[a]+row.size();
            }
            if(base.back()>(limit-fixed)/(block*sizeof(PetscScalar))||
               base.back()>std::numeric_limits<std::uint32_t>::max()/block) return;
            const auto count=base.back()*block;
            rows.reserve(count);
            columns.reserve(count);
            for(std::size_t a=0;a<nodes;++a)for(auto b:neighbors[a])
                for(int i=0;i<width;++i)for(int j=0;j<width;++j) {
                    rows.push_back(layout.local_to_global[FlowNode::dof(a,i)]);
                    columns.push_back(layout.local_to_global[FlowNode::dof(b,j)]);
                }
            slots.reserve(pairs);
            cells.visit([&](auto,std::size_t,const auto& ids,const auto&) {
                for(auto a:ids)for(auto b:ids) {
                    const auto& row=neighbors[a];
                    const auto k=std::lower_bound(row.begin(),row.end(),b)-row.begin();
                    slots.push_back(static_cast<std::uint32_t>((base[a]+k)*block));
                }
            });
            fits=1;
        });
        collective::check(comm,MPI_Allreduce(&fits,&all_fit,1,MPI_INT,MPI_MIN,comm));
        if(!all_fit) {
            std::vector<std::uint32_t>().swap(slots);
            return false;
        }
        system.set_jacobian_coo(rows,columns);
        entries=rows.size();
        bytes=(entries+layout.owned)*sizeof(PetscScalar)+slots.size()*sizeof(slots[0]);
        return true;
    }

    template<class Flow> void add(PetscScalar* values,std::size_t& offset,const double* tangent) const {
        static_assert(Flow::components==width);
        for(int a=0;a<Flow::nodes;++a)for(int b=0;b<Flow::nodes;++b) {
            auto* target=values+slots[offset++];
            for(int i=0;i<width;++i) {
                const auto* source=tangent+Flow::matrix(Flow::dof(a,i),Flow::dof(b));
#if EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#pragma omp simd
#endif
                for(int j=0;j<width;++j) target[i*width+j]+=source[j];
            }
        }
    }
};

// On one rank, each row of the partition graph is the exact sorted node
// star. Expand one star at a time into PETSc's own SeqAIJ storage. Only
// the ordinal of each trial node in that star survives setup. In particular
// no second scalar graph, coordinate list or numerical buffer is needed.
struct AijSlots {
    static constexpr int width=FlowNode::components;
    static constexpr int block=width*width;
    std::vector<std::uint8_t> narrow;
    std::vector<std::uint32_t> wide;
    PetscObjectId id=0;
    PetscObjectState graph=0;

    // A node pair maps to four contiguous columns in each of four
    // consecutive CSR rows. Verify the actual matrix, including diagonals
    // needed for row replacement, before using this address calculation.
    void verify(Mat j,const MeshPartition& mesh) {
        PetscBool seq=PETSC_FALSE,done=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(j),MATSEQAIJ,&seq));
        if(!seq) throw std::runtime_error("-fluid_aij_slots requires a CPU SeqAIJ Jacobian");
        PetscInt size=0;
        const PetscInt *offsets=nullptr,*columns=nullptr;
        EONSIM_PETSC(MatGetRowIJ(j,0,PETSC_FALSE,PETSC_FALSE,&size,&offsets,&columns,&done));
        if(!done) throw std::runtime_error("Cannot inspect fluid SeqAIJ graph");
        bool valid=size==static_cast<PetscInt>(mesh.owned_nodes*width)&&offsets[0]==0;
        PetscInt next=0;
        for(std::size_t a=0;valid&&a<mesh.owned_nodes;++a) for(int i=0;valid&&i<width;++i) {
            const auto row=FlowNode::dof(a,i);
            const auto begin=mesh.row_offsets[a],end=mesh.row_offsets[a+1];
            valid=offsets[row+1]-offsets[row]==(end-begin)*width;
            for(auto b=begin;valid&&b<end;++b) for(int k=0;k<width;++k)
                valid&=columns[next++]==mesh.row_columns[b]*width+k;
        }
        EONSIM_PETSC(MatRestoreRowIJ(j,0,PETSC_FALSE,PETSC_FALSE,&size,&offsets,&columns,&done));
        if(!valid) throw std::runtime_error("Fluid SeqAIJ graph differs from the fixed node layout");
        EONSIM_PETSC(MatGetNonzeroState(j,&graph));
    }

    void prepare(MPI_Comm comm,const MeshPartition& mesh,const MechanicsCells<FixedCell>& cells,
                 const AlgebraLayout& layout,std::size_t budget,PetscOwner<Mat,MatDestroy>& matrix,
                 std::size_t& entries,std::size_t& bytes) {
        if(layout.begin||layout.owned!=layout.global||mesh.owned_nodes!=mesh.nodes.size()||
           mesh.row_columns.size()>std::size_t(std::numeric_limits<PetscInt>::max())/block)
            throw std::runtime_error("-fluid_aij_slots requires a local graph addressable by PetscInt");
        std::size_t max_neighbors=0;
        for(std::size_t a=0;a<mesh.owned_nodes;++a) {
            const auto first=mesh.row_columns.begin()+mesh.row_offsets[a];
            const auto last=mesh.row_columns.begin()+mesh.row_offsets[a+1];
            if(mesh.algebra_ids[a]!=static_cast<GlobalId>(a)||!std::is_sorted(first,last)||
               std::adjacent_find(first,last)!=last||!std::binary_search(first,last,mesh.algebra_ids[a]))
                throw std::runtime_error("Fluid SeqAIJ requires sorted unique node stars with a diagonal");
            max_neighbors=std::max(max_neighbors,static_cast<std::size_t>(last-first));
        }
        const bool small=max_neighbors<=256;
        std::size_t pairs=0;
        cells.visit_batches([&](auto tag,const auto& batch) {
            pairs+=batch.size()*decltype(tag)::nodes*decltype(tag)::nodes;
        });
        const auto slot_bytes=small?sizeof(narrow[0]):sizeof(wide[0]);
        if(pairs>budget/slot_bytes)
            throw std::runtime_error("-fluid_aij_slots exceeds -fluid_matrix_cache_mb");
        if(small) narrow.reserve(pairs); else wide.reserve(pairs);
        cells.visit([&](auto,std::size_t,const auto& nodes,const auto&) {
            for(auto a:nodes) {
                const auto first=mesh.row_columns.begin()+mesh.row_offsets[a];
                const auto last=mesh.row_columns.begin()+mesh.row_offsets[a+1];
                for(auto b:nodes) {
                    const auto found=std::lower_bound(first,last,b);
                    if(found==last||*found!=b) throw std::runtime_error("Missing node pair in fluid SeqAIJ graph");
                    if(small) narrow.push_back(static_cast<std::uint8_t>(found-first));
                    else wide.push_back(static_cast<std::uint32_t>(found-first));
                }
            }
        });
        entries=mesh.row_columns.size()*block;
        bytes=pairs*slot_bytes;
        EONSIM_PETSC(MatCreateSeqAIJ(comm,layout.owned,layout.owned,0,layout.diagonal.data(),matrix.put()));
        auto j=matrix.get();
        EONSIM_PETSC(MatSetOption(j,MAT_IGNORE_ZERO_ENTRIES,PETSC_FALSE));
        std::vector<PetscInt> columns(max_neighbors*width);
        const std::vector<PetscScalar> zeros(max_neighbors*block,0.);
        for(std::size_t a=0;a<mesh.owned_nodes;++a) {
            PetscInt n=0;
            for(auto b=mesh.row_offsets[a];b<mesh.row_offsets[a+1];++b)
                for(int k=0;k<width;++k) columns[n++]=static_cast<PetscInt>(mesh.row_columns[b]*width+k);
            EONSIM_PETSC(MatSetValues(j,width,layout.local_to_global.data()+a*width,n,columns.data(),
                                      zeros.data(),INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(j,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(j,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(j),&id));
        verify(j,mesh);
    }

    // Context clears all values before the callback and handles final assembly
    // and constraints after it. Restore the writable array first on either
    // exit so PETSc sees the updated numerical state, including after retries.
    template<class Action> void update(Mat j,const MeshPartition& mesh,const Action& action) {
        PetscObjectId current=0;
        PetscObjectState state=0;
        EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(j),&current));
        EONSIM_PETSC(MatGetNonzeroState(j,&state));
        if(current!=id) throw std::runtime_error("Fluid SeqAIJ Jacobian object changed");
        if(state!=graph) verify(j,mesh);
        PetscScalar* values=nullptr;
        EONSIM_PETSC(MatSeqAIJGetArray(j,&values));
        try { action(values); }
        catch(...) {
            EONSIM_PETSC(MatSeqAIJRestoreArray(j,&values));
            throw;
        }
        EONSIM_PETSC(MatSeqAIJRestoreArray(j,&values));
    }

    template<class Flow,class Slot>
    static void add(const MeshPartition& mesh,PetscScalar* values,const Slot* slots,std::size_t& offset,
                    const PetscInt* ids,const double* matrix,int count) {
        static_assert(Flow::components==width);
        for(int cell=0;cell<count;++cell) {
            const auto* tangent=matrix+cell*Flow::dofs*Flow::dofs;
            for(int a=0;a<Flow::nodes;++a) {
                const auto node=ids[cell*Flow::dofs+Flow::dof(a)]/width;
                auto* base=values+mesh.row_offsets[node]*block;
                const auto stride=(mesh.row_offsets[node+1]-mesh.row_offsets[node])*width;
                for(int b=0;b<Flow::nodes;++b) {
                    auto* target=base+slots[offset++]*width;
                    for(int i=0;i<width;++i) {
                        const auto* source=tangent+Flow::matrix(Flow::dof(a,i),Flow::dof(b));
#if EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#pragma omp simd
#endif
                        for(int k=0;k<width;++k) target[i*stride+k]+=source[k];
                    }
                }
            }
        }
    }
};

// A rank owns one bounded tile reused across all topology batches, Newton
// calls and retries. Workers only fill disjoint slices. The main thread
// publishes the tile in source order, including duplicate and ghost rows.
struct ThreadTile {
    static constexpr int matrix_cells=512,residual_cells=2048;
    std::vector<PetscInt> ids;
    std::vector<double> residual,tangent;
    void prepare(const MechanicsCells<FixedCell>& cells) {
        std::size_t rows=0,entries=0;
        cells.visit_batches([&](auto tag,const auto& batch) {
            constexpr auto n=FluidLayout<decltype(tag)>::dofs;
            rows=std::max(rows,std::min<std::size_t>(residual_cells,batch.size())*n);
            entries=std::max(entries,std::min<std::size_t>(matrix_cells,batch.size())*n*n);
        });
        ids.resize(rows);
        residual.resize(rows);
        tangent.resize(entries);
    }
};

// Join before propagating an exception to the nonlinear callback's MPI
// agreement. If multiple cells failed, preserve the serial failure order.
template<class Action>
void evaluate_tile(int count,int threads,int& used,const Action& evaluate) {
    std::exception_ptr error;
    int first=count;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for(int i=0;i<count;++i) {
#ifdef _OPENMP
        if(i==0) used=std::max(used,omp_get_num_threads());
#endif
        try { evaluate(i); }
        catch(...) {
#ifdef _OPENMP
#pragma omp critical(eonsim_fluid_tile_error)
#endif
            {
                if(i<first) { first=i; error=std::current_exception(); }
            }
        }
    }
    if(error) std::rethrow_exception(error);
}

void validate_fluid_tet4_partition(MPI_Comm comm,const MeshPartition& mesh) {
    int ranks=0;
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    if(ranks==1) {
        if(!mesh.verified_tet4_faces)validate_tet4_faces(mesh.cells,mesh.nodes.size(),nullptr,true);
        return;
    }
    // New partitions carry the global import check, independent of the
    // physics used to prepare them. Older and packed files need a fallback.
    const int verified=mesh.verified_tet4_faces;
    int all_verified=0;
    collective::check(comm,MPI_Allreduce(&verified,&all_verified,1,MPI_INT,MPI_MIN,comm));
    if(all_verified)return;

    // A rank's local cells can legitimately meet only at a vertex because
    // the intervening cells belong to a peer. Complete each owned star by
    // sending just the interface cells, once per remote vertex owner.
    std::vector<int> counts,offsets,recv_counts,recv_offsets;
    std::vector<GlobalId> sent,received;
    constexpr auto limit=std::numeric_limits<int>::max();
    collective::local_stage(comm,"Tet4 interface cells",[&] {
        counts.resize(ranks);offsets.resize(ranks);
        recv_counts.resize(ranks);recv_offsets.resize(ranks);
        std::vector<std::vector<GlobalId>> buckets(ranks);
        for(const auto& cell:mesh.cells) {
            Tet4Topology::Nodal<int> owners{};
            for(int i=0;i<Tet4Topology::nodes;++i)owners[i]=mesh.owners.at(cell.nodes[i]);
            std::sort(owners.begin(),owners.end());
            const auto end=std::unique(owners.begin(),owners.end());
            for(auto it=owners.begin();it!=end;++it)if(*it!=mesh.rank)
                for(auto n:cell.nodes)buckets.at(*it).push_back(mesh.algebra_ids.at(n));
        }
        for(int r=0;r<ranks;++r) {
            if(buckets[r].size()>limit-sent.size())throw std::runtime_error("Tet4 interface exceeds MPI count range");
            offsets[r]=static_cast<int>(sent.size());
            counts[r]=static_cast<int>(buckets[r].size());
            sent.insert(sent.end(),buckets[r].begin(),buckets[r].end());
        }
    });
    collective::check(comm,MPI_Alltoall(counts.data(),1,MPI_INT,recv_counts.data(),1,MPI_INT,comm));
    collective::local_stage(comm,"Tet4 interface sizes",[&] {
        int total=0;
        for(int r=0;r<ranks;++r) {
            if(recv_counts[r]>limit-total)throw std::runtime_error("Tet4 interface exceeds MPI count range");
            recv_offsets[r]=total;
            total+=recv_counts[r];
        }
        received.resize(total);
    });
    collective::check(comm,MPI_Alltoallv(sent.data(),counts.data(),offsets.data(),MPI_INT64_T,
        received.data(),recv_counts.data(),recv_offsets.data(),MPI_INT64_T,comm));
    collective::local_stage(comm,"Tet4 fluid topology",[&] {
        std::unordered_map<GlobalId,LocalId> nodes;
        for(std::size_t i=0;i<mesh.algebra_ids.size();++i)nodes.emplace(mesh.algebra_ids[i],static_cast<LocalId>(i));
        auto cells=mesh.cells;
        for(std::size_t i=0;i<received.size();) {
            Tet4 cell{};
            for(auto& node:cell.nodes) {
                if(nodes.size()>=std::numeric_limits<LocalId>::max())throw std::runtime_error("Tet4 interface exceeds local index range");
                node=nodes.emplace(received[i++],static_cast<LocalId>(nodes.size())).first->second;
            }
            cells.push_back(cell);
        }
        validate_tet4_faces(cells,mesh.owned_nodes,nullptr,true);
    });
}

} // namespace fluid_detail

FluidResult solve_fluid(MPI_Comm comm,const MeshPartition& mesh,const Config& config)
{
    const auto& f=config.fluid;
    using Coupling=FluidConfig::Coupling;
    const bool monolithic=f.coupling==Coupling::monolithic;
    const bool iterated=f.coupling==Coupling::piso||f.coupling==Coupling::simple;
    PetscInt depth=iterated?6:0;
    PetscBool element_report=PETSC_FALSE,coo=PETSC_FALSE,coo_set=PETSC_FALSE;
    PetscBool boundary_history=PETSC_FALSE,domain_report=PETSC_FALSE;
    PetscInt cache_mb=32;
    constexpr std::size_t mib=1024*1024;
    std::vector<double> rheology_signature;
    collective::local_stage(comm,"Fluid execution options",[&] {
        validate_fluid_coupling(config);
        append_rheology_signature(rheology_signature,f.rheology);
        for(const auto& r:f.regions) {
            append_rheology_signature(rheology_signature,r.second.rheology,r.first);
        }
        if(rheology_signature.size()>std::size_t(std::numeric_limits<int>::max()))
            throw std::runtime_error("Fluid rheology exceeds MPI count range");
        PetscBool explicit_depth=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fluid_anderson_depth",&depth,&explicit_depth));
        if(explicit_depth&&(!iterated||depth<0||depth>12))
            throw std::runtime_error("-fluid_anderson_depth requires PISO or SIMPLE and a depth between 0 and 12");
        if(!monolithic)for(const char* key:{"-pc_recipe","-schur_pc","-block_pc"}) {
            PetscBool present=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,key,&present));
            if(present)throw std::runtime_error(std::string(key)+
                " requires monolithic fluid. Use -fluid_momentum_* and -fluid_pressure_* for block solves");
        }
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_element_report",&element_report,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_coo",&coo,&coo_set));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_domain_report",&domain_report,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_boundary_history",&boundary_history,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fluid_geometry_cache_mb",&cache_mb,nullptr));
        if(cache_mb<0||static_cast<std::size_t>(cache_mb)>std::numeric_limits<std::size_t>::max()/mib)
            throw std::runtime_error("-fluid_geometry_cache_mb requires a nonnegative, addressable size");
    });
    auto* progress=config.solver.progress;
    const bool measure_elements=element_report||(progress&&progress->profiling());
    const bool tagged=!f.boundaries.empty();
    const bool transient=f.mode==FluidConfig::Mode::transient;
    // Library calls bypass CLI agreement. A rank-local exception here or
    // a divergent inspect/report path would strand peers in later collectives.
    const auto inlets=std::count_if(f.boundaries.begin(),f.boundaries.end(),[](const auto& b){return bool(b.flow_rate);});
    const bool rcr=!f.rcr_outlets.empty();
    const bool special=f.regular_tet_stabilization||f.backflow_stabilization>0;
    const std::array<int,25> execution{static_cast<int>(f.regions.size()),static_cast<int>(rheology_signature.size()),
        f.heat.has_value(),f.initial_field_file.empty(),static_cast<int>(inlets),static_cast<int>(f.rcr_outlets.size()),
        special,f.endpoint_rcr,f.svfsi_time_integration,static_cast<int>(f.coupling),f.piso_correctors,static_cast<int>(depth),domain_report,boundary_history,config.inspect,tagged,mesh.general3d,
        static_cast<int>(f.mode),f.mean_pressure,f.pressure_gauge.has_value(),config.restart.empty(),
        config.checkpoint.empty(),config.stop_after,f.steps,static_cast<int>(config.time_integration.scheme)};
    auto minimum=execution,maximum=execution;
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,minimum.data(),execution.size(),MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,maximum.data(),execution.size(),MPI_INT,MPI_MAX,comm));
    if(minimum!=maximum)throw std::runtime_error("Fluid execution options differ between ranks");
    if(!rheology_signature.empty()) {
        auto reference=rheology_signature;
        collective::check(comm,MPI_Bcast(reference.data(),static_cast<int>(reference.size()),MPI_DOUBLE,0,comm));
        int mismatch=reference!=rheology_signature;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&mismatch,1,MPI_INT,MPI_MAX,comm));
        if(mismatch)throw std::runtime_error("Fluid rheology differs between ranks");
    }
    if((special||rcr||inlets||f.svfsi_time_integration)&&(!transient||!monolithic))
        throw std::runtime_error("Vascular physics requires transient monolithic fluid");
    if(f.svfsi_time_integration&&config.time_integration.scheme!=TimeScheme::generalized_alpha)
        throw std::runtime_error("svfsi_time_integration requires generalized_alpha");
    if(f.endpoint_rcr&&!f.svfsi_time_integration)
        throw std::runtime_error("endpoint_linear requires svfsi_time_integration");
    const auto method=fluid_detail::coupling_name(f.coupling);
    if(f.coupling==Coupling::simple) {
        double relaxation=f.pressure_relaxation;
        collective::check(comm,MPI_Bcast(&relaxation,1,MPI_DOUBLE,0,comm));
        int mismatch=relaxation!=f.pressure_relaxation;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&mismatch,1,MPI_INT,MPI_MAX,comm));
        if(mismatch)throw std::runtime_error("Fluid pressure relaxation differs between ranks");
    }
    if(!transient&&(!config.time_control.step_sizes.empty()||!config.time_control.events.empty()))
        throw std::runtime_error("Time step sizes and events require transient fluid");
    if(domain_report&&!tagged)
        throw std::runtime_error("-fluid_domain_report requires tagged fluid boundaries");
    if(boundary_history&&(!tagged||!transient))
        throw std::runtime_error("-fluid_boundary_history requires transient fluid with tagged boundaries");
    if(!mesh.general3d)fluid_detail::validate_fluid_tet4_partition(comm,mesh);
    // Material data and time coefficients share one cell array. Laws stay
    // in the configuration so even a large mesh has one copy per region.
    const auto parameters_for=[&](const auto& m) {
        return FluidParameters{m.density,m.viscosity,0,0,f.mode!=FluidConfig::Mode::stokes,
                               f.grad_div_viscosity,m.rheology.variable_ptr()};
    };
    std::map<int,FluidParameters> region_parameters;
    for(const auto& [tag,m]:f.regions)region_parameters.emplace(tag,parameters_for(m));
    auto parameters=cell_materials(comm,mesh,region_parameters,parameters_for(f));
    // The implicit channel prescribes a Poiseuille velocity and uses that
    // same reference for its error norm. Both need the actual uniform mu.
    double channel_viscosity=f.viscosity;
    if(!tagged&&!f.regions.empty()) {
        channel_viscosity=f.regions.begin()->second.viscosity;
        for(const auto& region:f.regions)if(region.second.viscosity!=channel_viscosity)
            throw std::runtime_error("Channel requires uniform viscosity; use tagged fluid boundaries for varying viscosity");
    }
    auto layout=make_field_layout(mesh,FlowNode::components,{{"velocity",{0,1,2}},{"pressure",{FlowNode::pressure}}},
        {{DofDomain::fluid,DofQuantity::velocity,0},{DofDomain::fluid,DofQuantity::velocity,1},
         {DofDomain::fluid,DofQuantity::velocity,2},{DofDomain::fluid,DofQuantity::pressure,0}});
    const std::size_t budget=static_cast<std::size_t>(cache_mb)*mib;
    std::size_t remaining=budget,cached_cells=0;
    using fluid_detail::FixedCell;
    using fluid_detail::FixedVolumeTable;
    std::tuple<FixedVolumeTable<Pyramid5Topology>,FixedVolumeTable<Prism6Topology>,
               FixedVolumeTable<Hex8Topology>> tables;
    MechanicsCells<FixedCell> cells;
    // Accumulate rank-local nodal moments once. The volume mean and the
    // pressure shift in reaction rows both use the original physical map.
    struct Moment { double weight=0; Point gradient{}; };
    std::vector<Moment> moments;
    collective::local_stage(comm,"Fixed fluid geometry",[&] {
        cells.prepare(mesh,[&](auto tag,const auto& xyz) {
            using T=decltype(tag);
            FixedCell<T> g{make_volume_geometry<T>(xyz)};
            if constexpr(!T::affine) {
                g.rule=std::get<FixedVolumeTable<T>>(tables).acquire(g,remaining);
                if(g.rule)++cached_cells;
            }
            return g;
        });
    });
    auto initial_flow=fluid_detail::initial_field(comm,mesh,f.initial_field_file,[](std::size_t){return true;});
    auto boundary_plan=prepare_fluid_boundaries(comm,mesh,layout,f,initial_flow);
    fluid_detail::FixedPorts ports(comm,boundary_plan,layout,f);
    std::vector<FsiElementData> fixed;
    if(special) collective::local_stage(comm,"Fixed ALE physics",[&] {
        std::set<int> tags;
        if(f.backflow_stabilization>0) {
            for(const auto& b:f.boundaries) if(b.type==FluidBoundary::Type::pressure) {
                const bool port=std::any_of(f.rcr_outlets.begin(),f.rcr_outlets.end(),[&](const auto& o){return o.tag==b.tag;});
                if(port&&!f.backflow_on_rcr) continue;
                if(b.components.size()!=3) throw std::runtime_error("Backflow requires full pressure faces");
                tags.insert(b.tag);
            }
            if(tags.empty()) throw std::runtime_error("Backflow requires an active pressure or RCR face");
        }
        std::set<std::array<LocalId,3>> faces;
        if(!tags.empty()) visit_mechanics_faces(mesh,[&](const auto& face,const auto&) {
            if(!tags.count(face.physical_tag)) return;
            std::array<LocalId,3> key{face.nodes[0],face.nodes[1],face.nodes[2]};
            std::sort(key.begin(),key.end());
            faces.insert(key);
        });
        fixed.reserve(cells.size());
        cells.visit([&](auto tag,std::size_t e,const auto& nodes,const auto&) {
            if constexpr(!std::is_same_v<decltype(tag),Tet4Topology>)
                throw std::runtime_error("Metric VMS and backflow require Tet4");
            else {
                if(e!=fixed.size()) throw std::runtime_error("Invalid fixed Tet4 ordering");
                Tet4Topology::Nodal<Point> xyz;
                for(int a=0;a<4;++a) xyz[a]=mesh.nodes[nodes[a]].position;
                fixed.emplace_back(xyz);
                auto& data=fixed.back();
                data.residual_vms=f.residual_vms;
                data.backflow_stabilization=f.backflow_stabilization;
                for(int skip=0;skip<4&&!faces.empty();++skip) {
                    std::array<LocalId,3> key{};
                    Tri3Topology::Nodal<int> face{};
                    for(int a=0,i=0;a<4;++a) if(a!=skip) {key[i]=nodes[a];face[i++]=a;}
                    std::sort(key.begin(),key.end());
                    if(faces.erase(key)) data.rcr_backflow_faces.push_back(face);
                }
            }
        });
        if(!faces.empty()) throw std::runtime_error("Unmatched backflow face");
    });
    const auto& domains=boundary_plan.domains;
    std::vector<double> local_integrals,integrals,shift;
    if(f.mean_pressure)collective::local_stage(comm,"Fluid pressure moments",[&] {
        shift.resize(domains.minimum.size());
        local_integrals.resize(2*shift.size());
        integrals.resize(local_integrals.size());
        moments.resize(mesh.nodes.size());
        cells.visit([&](auto tag,std::size_t,const auto& nodes,const auto& g) {
            const auto d=domains.node[nodes[0]];
            if(domains.open[d])return;
            local_integrals[2*d+1]+=g.volume;
            for_each_gradient_point<decltype(tag)>(g,[&](const auto& q) {
                for(std::size_t a=0;a<nodes.size();++a) {
                    auto& m=moments[nodes[a]];
                    m.weight+=q.weight*q.value[a];
                    for(int c=0;c<3;++c)m.gradient[c]+=q.weight*q.gradient[a][c];
                }
            });
        });
    });
    struct ChannelEnd { LocalId node; int side; double weight,traction; };
    std::vector<ChannelEnd> ends;
    if(!tagged) {
        int seen[6]{},all[6]{};
        // Pressure is fixed by the free outlet trace or by a single point.
        int reference_nodes=0,total_reference_nodes=0;
        double flux[2]{},total[2]{};
        collective::local_stage(comm,"Channel topology",[&] {
            for(const auto& node:mesh.nodes)for(double v:node.position)
                if(v < -1e-12 || v>1+1e-12)throw std::runtime_error("Channel requires unit cube geometry");
            visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
                if(face.physical_tag<1 || face.physical_tag>6)throw std::runtime_error("Channel requires boundary tags 1..6");
                const int axis=(face.physical_tag-1)/2,side=(face.physical_tag-1)%2;
                for(auto n:face.nodes)if(std::abs(mesh.nodes[n].position[axis]-side)>1e-12)
                    throw std::runtime_error("Channel tag does not match its coordinate plane");
                seen[face.physical_tag-1]=1;
                if(axis!=0)return;
                // Integrate the given shear once and retain the same trace
                // moments for validating the discrete profiles and reporting.
                for(std::size_t a=0;a<face.nodes.size();++a) {
                    ChannelEnd end{face.nodes[a],side,0,0};
                    for(const auto& q:rule) {
                        const double w=q.weight*q.value[a];
                        end.weight+=w;
                        end.traction+=w*f.pressure_drop/2*(1-2*q.position[1]);
                    }
                    const double y=mesh.nodes[end.node].position[1];
                    flux[side]+=end.weight*y*(1-y);
                    ends.push_back(end);
                }
            });
            // The channel profile has fixed support and a common time ramp.
            // Prepare the same owned rows for inspection, retries and all steps.
            for(std::size_t n=0;n<mesh.owned_nodes;++n) {
                const auto& tags=mesh.node_boundary_tags[n];
                auto has=[&](int tag){return std::find(tags.begin(),tags.end(),tag)!=tags.end();};
                const auto& xyz=mesh.nodes[n].position;
                const bool fixed=has(1)||(has(2)&&!f.traction_outlet)||has(3)||has(4);
                if(has(2)&&!fixed) ++reference_nodes;
                for(int c=0;c<Space3::dimension;++c) if(fixed||(c==2&&(has(5)||has(6)))) {
                    const double value=c==0?f.pressure_drop/(2*channel_viscosity)*xyz[1]*(1-xyz[1]):0.;
                    if(!std::isfinite(value)) throw std::runtime_error("Nonfinite channel boundary velocity");
                    boundary_plan.constraints.push_back({layout.local_to_global[FlowNode::dof(n,c)],value,f.ramp_time});
                }
                if(!f.traction_outlet&&std::abs(xyz[0])+std::abs(xyz[1])+std::abs(xyz[2])<1e-12) {
                    boundary_plan.constraints.push_back({layout.local_to_global[FlowNode::dof(n,FlowNode::pressure)],f.pressure_drop,f.ramp_time});
                    ++reference_nodes;
                }
            }
        });
        collective::check(comm,MPI_Allreduce(seen,all,6,MPI_INT,MPI_MAX,comm));
        for(int v:all) if(!v) throw std::runtime_error("Channel boundary tag missing");
        collective::check(comm,MPI_Allreduce(&reference_nodes,&total_reference_nodes,1,MPI_INT,MPI_SUM,comm));
        if(f.traction_outlet&&!total_reference_nodes)
            throw std::runtime_error("Channel traction outlet requires a free normal velocity node");
        if(!f.traction_outlet&&total_reference_nodes!=1) throw std::runtime_error("Channel needs exactly one pressure gauge at origin");
        if(!f.traction_outlet && f.pressure_drop!=0) {
            collective::check(comm,MPI_Allreduce(flux,total,2,MPI_DOUBLE,MPI_SUM,comm));
            if(std::abs(total[1]-total[0])>1e-11*std::max(total[0],total[1]))
                throw std::runtime_error("Incompatible channel end fluxes; use matching end grids or outlet: traction");
        }
    }
    std::vector<PetscInt> bc;
    bc.reserve(boundary_plan.constraints.size());
    for(const auto& c:boundary_plan.constraints) bc.push_back(c.id);
    std::vector<double> accepted(layout.local_to_global.size(),0);
    FluidResult result;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    if(alpha&&!transient) throw std::runtime_error("generalized_alpha requires transient fluid");
    std::vector<double> accepted_rate(alpha?accepted.size():0,0);
    bool alpha_ready=f.svfsi_time_integration;
    // Empty partitions still participate in the initial-field agreement.
    if(!f.initial_field_file.empty()) collective::local_stage(comm,"Fixed initial constraints",[&] {
        for(std::size_t n=0;n<initial_flow.size();++n) for(int c=0;c<4;++c)
            accepted[FlowNode::dof(n,c)]=initial_flow[n][c];
        for(const auto& c:boundary_plan.constraints) if(c.flow_index<0&&
            accepted[c.id-layout.begin]!=c.value*boundary_scale(c.ramp_time,0.,true))
            throw std::runtime_error("Initial flow conflicts with a prescribed constraint");
    });
    if(inlets) {
        for(const auto& c:boundary_plan.constraints) if(c.flow_index>=0) {
            const auto& b=f.boundaries[c.flow_index];
            accepted[c.id-layout.begin]=c.value*flow_scale(b,*b.flow_rate,0.);
        }
        PetscOwner<Vec,VecDestroy> initial;
        EONSIM_PETSC(VecCreateGhostWithArray(comm,layout.owned,layout.global,layout.local_to_global.size()-layout.owned,
            layout.local_to_global.data()+layout.owned,accepted.data(),initial.put()));
        EONSIM_PETSC(VecGhostUpdateBegin(initial.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecGhostUpdateEnd(initial.get(),INSERT_VALUES,SCATTER_FORWARD));
    }
    if(bdf2&&!transient) throw std::runtime_error("BDF2 requires transient fluid");
    TimeHistory history(bdf2?accepted.size():0);
    const int steps=transient ? f.steps : 1;
    std::vector<double> signature_parameters{double(f.mode),f.density,channel_viscosity,f.pressure_drop,f.dt,f.ramp_time,double(f.traction_outlet)};
    if(tagged) {
        const auto boundary_parameters=fluid_boundary_signature(f);
        signature_parameters.insert(signature_parameters.end(),boundary_parameters.begin(),boundary_parameters.end());
        // Older disconnected runs used one pressure datum for the entire mesh.
        if(domains.minimum.size()>1)signature_parameters.insert(signature_parameters.end(),{20510.,double(domains.minimum.size())});
    }
    for(const auto& r:f.regions) signature_parameters.insert(signature_parameters.end(),{double(r.first),r.second.density,r.second.viscosity});
    signature_parameters.insert(signature_parameters.end(),rheology_signature.begin(),rheology_signature.end());
    // Preserve the original checkpoint signature for the monolithic default.
    if(!monolithic) {
        signature_parameters.insert(signature_parameters.end(),{20511.,double(f.coupling)});
        if(f.coupling==Coupling::piso)signature_parameters.push_back(f.piso_correctors);
        if(f.coupling==Coupling::simple)signature_parameters.push_back(f.pressure_relaxation);
    }
    if(bdf2) signature_parameters.insert(signature_parameters.end(),{20501.,2.});
    if(alpha) signature_parameters.insert(signature_parameters.end(),{20501.,3.,config.time_integration.rho_infinity});
    if(f.stabilization_time_scale) signature_parameters.insert(signature_parameters.end(),{20505.,*f.stabilization_time_scale});
    if(f.stabilization_tau) signature_parameters.insert(signature_parameters.end(),{20503.,*f.stabilization_tau});
    if(f.grad_div_viscosity>0) signature_parameters.insert(signature_parameters.end(),{20509.,f.grad_div_viscosity});
    if(!config.time_control.events.empty()) {
        signature_parameters.push_back(20502.);
        signature_parameters.insert(signature_parameters.end(),config.time_control.events.begin(),config.time_control.events.end());
    }
    if(!config.time_control.step_sizes.empty()) {
        signature_parameters.insert(signature_parameters.end(),{20504.,double(config.time_control.step_sizes.size())});
        signature_parameters.insert(signature_parameters.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    }
    std::optional<fluid_detail::FlowHeat> heat;
    if(f.heat)heat.emplace(comm,mesh,config,domains,signature_parameters);
    if(special||rcr||f.svfsi_time_integration) {
        signature_parameters.insert(signature_parameters.end(),{20513.,double(f.regular_tet_stabilization),
            double(f.residual_vms),double(f.svfsi_grad_div),f.backflow_stabilization,double(f.backflow_on_rcr),
            double(f.endpoint_rcr),double(f.svfsi_time_integration),double(f.rcr_outlets.size())});
        for(const auto& o:f.rcr_outlets) {
            signature_parameters.insert(signature_parameters.end(),{double(o.tag),o.proximal_resistance,o.distal_resistance,
                o.compliance,o.distal_pressure,o.initial_capacitor_pressure,double(bool(o.distal_pressure_time))});
            if(o.distal_pressure_time) {
                const auto& p=*o.distal_pressure_time;
                signature_parameters.insert(signature_parameters.end(),{p.amplitude,p.period,p.ramp_time});
                p.append_sample_signature(signature_parameters);
            }
        }
    }
    if(!f.initial_field_file.empty()) {
        signature_parameters.push_back(20514.);
        for(const auto& row:initial_flow) signature_parameters.insert(signature_parameters.end(),row.begin(),row.end());
        InitialField{}.swap(initial_flow);
    }
    const auto signature=state_signature(mesh,tagged?"fluid_tagged":"fluid",signature_parameters);
    TimeStepper clock(f.dt,steps,config.time_control);
    if(!config.restart.empty()) {
        std::map<std::string,std::size_t> sizes{{"fluid",accepted.size()}};
        if(heat) {
            sizes["temperature"]=heat->temperature.size();
            if(bdf2||alpha)sizes["temperature_history"]=heat->history.size();
        }
        if(bdf2) { sizes["time_previous"]=accepted.size(); sizes["time_metadata"]=1; }
        if(alpha) { sizes["time_rate"]=accepted.size(); sizes["time_metadata"]=1; }
        if(rcr) sizes["rcr_history"]=3*ports.history.size();
        const auto saved=read_standalone_checkpoint(comm,config.time_integration.scheme,false,[&] {
            return read_checkpoint(config.restart,mesh,signature,sizes);
        });
        if(heat) {
            heat->temperature=saved.fields.at("temperature");
            if(bdf2||alpha)heat->history=saved.fields.at("temperature_history");
        }
        if(rcr) {
            const auto& data=saved.fields.at("rcr_history");
            auto root=data;
            collective::check(comm,MPI_Bcast(root.data(),static_cast<int>(root.size()),MPI_DOUBLE,0,comm));
            collective::local_stage(comm,"RCR restart history",[&] {
                if(root!=data) throw std::runtime_error("Inconsistent RCR history across ranks");
                ports.restore(data);
            });
        }
        accepted=saved.fields.at("fluid"); clock.restore(saved.step,saved.time,saved.next_dt,config.inspect,saved.time_correction);
        if(bdf2) {
            history.previous=saved.fields.at("time_previous"); history.previous_dt=saved.fields.at("time_metadata")[0];
            if(history.previous_dt<0||history.previous_dt>saved.time||
               (history.previous_dt==0&&!clock.at_event()))
                throw std::runtime_error("Invalid BDF2 checkpoint history step");
        }
        if(alpha) {
            accepted_rate=saved.fields.at("time_rate");
            const double ready=saved.fields.at("time_metadata")[0];
            if((ready!=0&&ready!=1)||(ready==0&&!clock.at_event())) throw std::runtime_error("Invalid alpha checkpoint history");
            alpha_ready=ready==1;
        }
        if(!config.inspect&&!clock.active(config.stop_after)) throw std::runtime_error("Restart must precede requested final step");
    }
    PetscInt threads=1,matrix_cache_mb=64;
    PetscBool aij_slots=PETSC_FALSE;
    fluid_detail::ThreadTile tile;
    collective::local_stage(comm,"Fluid assembly options",[&] {
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_aij_slots",&aij_slots,nullptr));
        if(rcr&&(coo||aij_slots)) throw std::runtime_error("RCR requires standard AIJ insertion");
        if(aij_slots) {
            int ranks=0;
            collective::check(comm,MPI_Comm_size(comm,&ranks));
            if(ranks!=1) throw std::runtime_error("-fluid_aij_slots requires one MPI rank");
            if(coo_set) throw std::runtime_error("-fluid_aij_slots cannot be combined with -fluid_coo");
        }
        EONSIM_PETSC(kernel_threads("-eon_threads_assembly","-fluid_threads",&threads));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fluid_matrix_cache_mb",&matrix_cache_mb,nullptr));
        if(matrix_cache_mb<0||static_cast<std::uintmax_t>(matrix_cache_mb)>std::numeric_limits<std::size_t>::max()/mib)
            throw std::runtime_error("-fluid_matrix_cache_mb requires a nonnegative, addressable size");
        if(threads<1||threads>256) throw std::runtime_error("-fluid_threads must be between 1 and 256");
        if(threads>1) {
#ifndef _OPENMP
            throw std::runtime_error("-fluid_threads > 1 requires an OpenMP-enabled build");
#else
            int provided=0;
            collective::check(comm,MPI_Query_thread(&provided));
            if(provided<MPI_THREAD_FUNNELED) throw std::runtime_error("Fluid threads require MPI_THREAD_FUNNELED");
            tile.prepare(cells);
#endif
        }
    });
    // Explicit -fluid_coo true/false keeps the full COO/reference paths.
    // Only amortize a new plan by default across multiple transient steps.
    fluid_detail::BlockCoo blocks;
    fluid_detail::AijSlots direct;
    std::size_t matrix_entries=0,matrix_cache_bytes=0;
    // Library clients may bypass CLI option agreement. All ranks must enter
    // the same collective plan, including ranks with no local elements.
    const bool use_blocks=!rcr&&!aij_slots&&!coo_set&&transient&&steps>1;
    const std::array<std::int64_t,4> choices{aij_slots?3:coo?1:use_blocks?2:0,threads,matrix_cache_mb,element_report};
    std::array<std::int64_t,4> low{},high{};
    collective::check(comm,MPI_Allreduce(choices.data(),low.data(),choices.size(),MPI_INT64_T,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(choices.data(),high.data(),choices.size(),MPI_INT64_T,MPI_MAX,comm));
    if(low!=high) throw std::runtime_error("Fluid assembly options must agree on every rank");
    const auto matrix_budget=static_cast<std::size_t>(matrix_cache_mb)*mib;
    PetscOwner<Mat,MatDestroy> pattern;
    const auto direct_begin=std::chrono::steady_clock::now();
    if(aij_slots) direct.prepare(comm,mesh,cells,layout,matrix_budget,pattern,matrix_entries,matrix_cache_bytes);
    const auto direct_end=std::chrono::steady_clock::now();
    NonlinearSystem system(comm,layout,std::move(pattern));
    const auto plan_begin=std::chrono::steady_clock::now();
    const bool block_coo=use_blocks&&blocks.prepare(comm,cells,layout,matrix_budget,system,matrix_entries,matrix_cache_bytes);
    if(coo) {
        std::vector<PetscInt> rows,columns;
        // One immutable local-cell contribution order, reused across Newton steps and retries.
        // Duplicate and off-process row contributions are summed by PETSc's COO plan.
        cells.visit([&](auto tag,std::size_t,const auto& nodes,const auto&) {
            using Flow=FluidLayout<decltype(tag)>;
            typename Flow::template State<PetscInt> ids;
            for(int a=0;a<Flow::nodes;++a)for(int c=0;c<Flow::components;++c)
                ids[Flow::dof(a,c)]=layout.local_to_global[Flow::dof(nodes[a],c)];
            for(auto row:ids)for(auto column:ids) { rows.push_back(row); columns.push_back(column); }
        });
        system.set_jacobian_coo(rows,columns);
        matrix_entries=rows.size();
        matrix_cache_bytes=(rows.size()+static_cast<std::size_t>(layout.owned))*sizeof(PetscScalar);
    }
    const auto elapsed=aij_slots?direct_end-direct_begin:std::chrono::steady_clock::now()-plan_begin;
    const double setup_seconds=std::chrono::duration<double>(elapsed).count();
    if(coo) {
        EONSIM_PETSC(PetscSynchronizedPrintf(comm,
            "fluid_coo_plan rank=%d local_cells=%zu entries=%zu value_bytes=%zu setup_seconds=%.17g\n",
            mesh.rank,cells.size(),matrix_entries,matrix_cache_bytes,setup_seconds));
        EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    }
    if(config.inspect) {
        system.validate_constraints(config.solver,bc);
        ProblemPlan plan;
        plan.model="fluid";
        plan.native_entry="solve_fluid";
        plan.fields={{"velocity","",3,static_cast<GlobalId>(layout.fields.at("velocity").size()),true},
                     {"pressure","",1,static_cast<GlobalId>(layout.fields.at("pressure").size()),true}};
        plan.owned_constraints=bc.size();
        // Count unique owned graph entries, independent of repeated COO coordinates.
        for(std::size_t i=0;i<layout.diagonal.size();++i)
            plan.owned_graph_entries+=layout.diagonal[i]+layout.off_diagonal[i];
        if(f.mean_pressure) plan.gauge="mean";
        else if(f.pressure_gauge||(!tagged&&!f.traction_outlet)) plan.gauge="point";
        plan.fluid_domains=tagged?domains.minimum.size():1;
        plan.closed_fluid_domains=tagged?std::count(domains.open.begin(),domains.open.end(),0):!f.traction_outlet;
        plan.preconditioner=!monolithic?std::string(method)+" momentum/pressure block solves":
            config.solver.pc_recipe.empty()?"LU default, PETSc options apply at solve":config.solver.pc_recipe;
        if(heat)heat->describe(plan);
        if(transient) {
            plan.time_scheme=alpha?"generalized_alpha":bdf2?"bdf2":"be";
            plan.restart_supported=true;
            // Checkpoints validate a separate signature on each rank. Report
            // them in rank order without changing the on-disk format.
            std::vector<std::uint64_t> signatures(mesh.rank==0?mesh.ranks:0);
            collective::check(comm,MPI_Gather(&signature,1,MPI_UINT64_T,signatures.data(),1,MPI_UINT64_T,0,comm));
            for(auto value:signatures) {
                if(!plan.restart_signature.empty())plan.restart_signature+=",";
                plan.restart_signature+=std::to_string(value);
            }
            plan.evaluation_time=clock.time;
            plan.events=config.time_control.events;
        }
        plan.output=config.output;
        plan.relative_tolerance=config.solver.relative_tolerance;
        plan.absolute_tolerance=config.solver.absolute_tolerance;
        emit_problem_plan(comm,mesh,plan);
        return result;
    }
    if(domain_report)prepare_fluid_domain_report(comm,boundary_plan);
    const auto observe_boundaries=[&] {
        result.boundaries=summarize_fluid_boundaries(comm,boundary_plan,f,accepted,domain_report?&result.domains:nullptr);
    };
    // The optional step history and the final report share the same quadrature.
    const auto observe_volume=[&] {
        const auto size=8+2*result.domains.size();
        std::vector<double> metrics(size),global(size);
        for(const auto& end:ends) {
            metrics[end.side]+=end.weight*accepted[FlowNode::dof(end.node)];
            metrics[2+end.side]+=end.weight*accepted[FlowNode::dof(end.node,FlowNode::pressure)];
            metrics[4+end.side]+=end.weight;
        }
        cells.visit([&](auto tag,std::size_t,const auto& nodes,const auto& geometry) {
            const auto offset=domain_report?8+2*std::size_t(domains.node[nodes[0]]):0;
            if(domain_report)metrics[offset]+=geometry.volume;
            const auto evaluate=[&](const auto& q) {
                double div=0,y=0; Point u{};
                for(std::size_t a=0;a<nodes.size();++a) {
                    const auto n=nodes[a];
                    for(int c=0;c<3;++c)
                        div+=(accepted[FlowNode::dof(n,c)]-accepted[FlowNode::dof(nodes[0],c)])*q.gradient[a][c];
                    if(tagged)continue;
                    y+=q.value[a]*mesh.nodes[n].position[1];
                    for(int c=0;c<3;++c)u[c]+=q.value[a]*accepted[FlowNode::dof(n,c)];
                }
                const double squared=q.weight*div*div;
                metrics[7]+=squared;
                if(domain_report)metrics[offset+1]+=squared;
                if(tagged)return;
                u[0]-=f.pressure_drop/(2*channel_viscosity)*y*(1-y);
                for(double v:u)metrics[6]+=q.weight*v*v;
            };
            if(tagged)for_each_gradient_point<decltype(tag)>(geometry,evaluate);
            else for_each_volume_point<decltype(tag)>(geometry,evaluate);
        });
        collective::check(comm,MPI_Allreduce(metrics.data(),global.data(),static_cast<int>(size),MPI_DOUBLE,MPI_SUM,comm));
        for(std::size_t d=0;d<result.domains.size();++d) {
            auto& domain=result.domains[d];
            domain.volume=global[8+2*d];
            domain.divergence=std::sqrt(global[8+2*d+1]);
            if(!(domain.volume>0)||!std::isfinite(domain.volume)||!std::isfinite(domain.divergence)||!std::isfinite(domain.flow))
                throw std::runtime_error("Invalid fluid domain diagnostics at node "+std::to_string(domain.minimum));
        }
        result.inlet_flow=global[0]; result.outlet_flow=global[1];
        if(!tagged) result.pressure_drop=global[2]/global[4]-global[3]/global[5];
        result.velocity_error=std::sqrt(global[6]); result.divergence=std::sqrt(global[7]);
    };
    std::vector<double> prescribed(bc.size()),load_scales(f.boundaries.size());
    console::StepTable table(config,clock,mesh.rank);
    while(clock.active(config.stop_after)) {
        if(bdf2&&history.previous_dt>0) clock.next_dt=std::min(clock.next_dt,2*history.previous_dt);
        const int step=clock.step+1; const double dt=clock.dt(),time=clock.time+dt;
        if(progress) progress->begin(step,dt);
        const auto derivative=time_derivative(alpha?TimeScheme::backward_euler:config.time_integration.scheme,dt,history.previous_dt);
        const bool alpha_step=alpha&&alpha_ready;
        const AlphaStep alpha_map(dt,config.time_integration.rho_infinity,false);
        const double af=alpha_step?alpha_map.p.alpha_f:1;
        const double evaluation_time=transient?clock.time+af*dt:0;
        auto effective_previous=bdf2?history.reference(accepted,derivative):std::vector<double>{};
        if(alpha_step) {
            effective_previous=accepted;
            for(std::size_t i=0;i<accepted.size();++i) effective_previous[i]=alpha_map.reference(accepted[i],accepted_rate[i]);
        }
        const auto& previous=bdf2||alpha_step?effective_previous:accepted;
        const double integration_dt=alpha_step?alpha_map.effective_dt():derivative.effective_dt;
        try {
        const double scale=transient ? std::min(evaluation_time/f.ramp_time,1.0) : 1;
        for(std::size_t i=0;i<f.boundaries.size();++i) {
            const auto& b=f.boundaries[i];
            load_scales[i]=b.pressure_time?b.pressure_time->value_at(b.pressure,evaluation_time):
                boundary_scale(b.ramp_time,evaluation_time,transient);
        }
        for(std::size_t i=0;i<bc.size();++i) {
            const auto& c=boundary_plan.constraints[i];
            if(c.flow_index>=0) {
                const auto& b=f.boundaries[c.flow_index];
                prescribed[i]=c.value*((1-af)*flow_scale(b,*b.flow_rate,clock.time)+af*flow_scale(b,*b.flow_rate,time));
                continue;
            }
            prescribed[i]=c.value*((1-af)*boundary_scale(c.ramp_time,clock.time,transient)
                                        +af*boundary_scale(c.ramp_time,time,transient));
        }
        if(rcr) {
            ports.stages=fsi_detail::rcr_stages(f.rcr_outlets,ports.history,alpha_step,alpha_map,derivative,integration_dt,evaluation_time);
            if(f.endpoint_rcr) {
                if(!alpha_step) throw std::runtime_error("Endpoint RCR requires an active generalized-alpha stage");
                ports.measure(comm,accepted);
                for(std::size_t i=0;i<ports.stages.size();++i)
                    ports.stages[i].use_endpoint(f.rcr_outlets[i],ports.history[i].capacitor,ports.flux[i],dt,af);
            }
        }
        collective::local_stage(comm,"Fluid stabilization",[&] {
            cells.visit([&](auto tag,std::size_t e,const auto& nodes,const auto& geometry) {
                using T=decltype(tag);
                auto& p=parameters[e];
                Point velocity{};
                for(auto n:nodes)for(int c=0;c<3;++c)
                    velocity[c]+=accepted[FlowNode::dof(n,c)]*(1.0/T::nodes);
                p.dt=transient?integration_dt:0;
                const double time=transient ? 2*p.density/f.stabilization_time_scale.value_or(integration_dt) : 0;
                const double mu=f.stabilization_tau||f.regular_tet_stabilization ? p.viscosity :
                    fluid_detail::lagged_viscosity<T>(p,geometry,[&](int a,int i){return accepted[FlowNode::dof(nodes[a],i)];});
                const double spatial=volume_inverse_time<T>(geometry,velocity,p.density,mu,p.convection);
                const double tau=f.stabilization_tau?*f.stabilization_tau:1/std::hypot(time,spatial);
                if(!(tau>0)||!std::isfinite(tau))
                    throw std::runtime_error("Fluid stabilization tau must be positive and finite");
                p.tau=tau;
                if(special) {
                    auto& data=fixed[e];
                    data.fluid=parameters[e];
                    if(f.regular_tet_stabilization) {
                        data.fluid.tau=0;
                        data.regular_metric_dt=f.stabilization_time_scale.value_or(dt);
                        data.svfsi_grad_div_dt=f.svfsi_grad_div?dt:0.;
                    }
                    for(int a=0;a<4;++a) for(int c=0;c<4;++c)
                        data.previous_fluid[Tet4Flow::dof(a,c)]=previous[FlowNode::dof(nodes[a],c)];
                }
            });
        });
        using Timer=std::chrono::steady_clock;
        double kernel_seconds=0,insert_seconds=0;
        PetscInt residual_elements=0,jacobian_elements=0;
        int threads_used=1;
        const auto assemble_cells=[&](const std::vector<double>& x,Vec r,Mat j,auto with_tangent,PetscScalar* aij) {
            constexpr bool tangent=decltype(with_tangent)::value;
            std::size_t offset=0;
            const auto gather=[&](auto tag,const auto& nodes,auto& state,auto& old,PetscInt* ids) {
                using Flow=FluidLayout<decltype(tag)>;
                for(int a=0;a<Flow::nodes;++a)for(int c=0;c<Flow::components;++c) {
                    const auto local=Flow::dof(nodes[a],c),i=Flow::dof(a,c);
                    state[i]=x[local];old[i]=previous[local];ids[i]=layout.local_to_global[local];
                }
            };
            const auto evaluate=[&](auto tag,std::size_t e,const auto& geometry,const auto& state,const auto& old) {
                using T=decltype(tag);
                if constexpr(std::is_same_v<T,Tet4Topology>)
                    if(special) return fluid_detail::fixed_ale_flow<tangent>(fixed[e],state);
                return fluid_detail::VolumeKernel<T,tangent>::evaluate(geometry,parameters[e],state,old,{},geometry.rule);
            };
            const auto publish=[&](auto tag,int count,const PetscInt* ids,const double* residual,const double* matrix) {
                using Flow=FluidLayout<decltype(tag)>;
                constexpr int n=Flow::dofs;
                EONSIM_PETSC(VecSetValues(r,count*n,ids,residual,ADD_VALUES));
                if constexpr(tangent) {
                    if(aij_slots) {
                        if(direct.wide.empty())
                            direct.add<Flow>(mesh,aij,direct.narrow.data(),offset,ids,matrix,count);
                        else direct.add<Flow>(mesh,aij,direct.wide.data(),offset,ids,matrix,count);
                    } else if(coo) {
                        std::copy_n(matrix,count*n*n,system.jacobian_coo_values()+offset);
                        offset+=count*n*n;
                    } else if(block_coo) {
                        auto* values=system.jacobian_coo_values();
                        for(int i=0;i<count;++i) blocks.add<Flow>(values,offset,matrix+i*n*n);
                    } else for(int i=0;i<count;++i)
                        EONSIM_PETSC(MatSetValues(j,n,ids+i*n,n,ids+i*n,matrix+i*n*n,ADD_VALUES));
                }
            };
            const auto record=[&](Timer::time_point start,Timer::time_point inserted,int count) {
                kernel_seconds+=std::chrono::duration<double>(inserted-start).count();
                insert_seconds+=std::chrono::duration<double>(Timer::now()-inserted).count();
                if constexpr(tangent) jacobian_elements+=count; else residual_elements+=count;
            };
            if(threads==1) {
                cells.visit([&](auto tag,std::size_t e,const auto& nodes,const auto& geometry) {
                    using T=decltype(tag);
                    using Flow=FluidLayout<T>;
                    typename Flow::template State<double> state,old;
                    typename Flow::template State<PetscInt> ids;
                    gather(tag,nodes,state,old,ids.data());
                    const auto start=measure_elements?Timer::now():Timer::time_point{};
                    const auto element=evaluate(tag,e,geometry,state,old);
                    const auto inserted=measure_elements?Timer::now():Timer::time_point{};
                    const double* matrix=nullptr;
                    if constexpr(tangent) matrix=element.tangent.data();
                    publish(tag,1,ids.data(),element.residual.data(),matrix);
                    if(measure_elements) record(start,inserted,1);
                });
                return;
            }
            cells.visit_batches([&](auto tag,const auto& batch) {
                using T=decltype(tag);
                using Flow=FluidLayout<T>;
                constexpr int n=Flow::dofs;
                constexpr int capacity=tangent?fluid_detail::ThreadTile::matrix_cells:fluid_detail::ThreadTile::residual_cells;
                for(std::size_t begin=0;begin<batch.size();begin+=capacity) {
                    const int count=static_cast<int>(std::min<std::size_t>(batch.size()-begin,capacity));
                    // One wall clock per tile, including gather, worker join
                    // and scratch writes. Do not sum overlapping worker CPU times.
                    const auto start=measure_elements?Timer::now():Timer::time_point{};
                    fluid_detail::evaluate_tile(count,static_cast<int>(threads),threads_used,[&](int i) {
                        const auto& cell=batch[begin+i];
                        typename Flow::template State<double> state,old;
                        gather(tag,cell.nodes,state,old,tile.ids.data()+i*n);
                        const auto element=evaluate(tag,cell.source,cell.geometry,state,old);
                        std::copy_n(element.residual.data(),n,tile.residual.data()+i*n);
                        if constexpr(tangent) std::copy_n(element.tangent.data(),n*n,tile.tangent.data()+i*n*n);
                    });
                    const auto inserted=measure_elements?Timer::now():Timer::time_point{};
                    publish(tag,count,tile.ids.data(),tile.residual.data(),tile.tangent.data());
                    if(measure_elements) record(start,inserted,count);
                }
            });
        };
        const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j) {
            if(rcr) ports.assemble(comm,layout.begin,x,r,j);
            if(j&&aij_slots) direct.update(j,mesh,[&](PetscScalar* values) {
                assemble_cells(x,r,j,std::true_type{},values);
            });
            else if(j) assemble_cells(x,r,j,std::true_type{},nullptr);
            else assemble_cells(x,r,j,std::false_type{},nullptr);
            if(!tagged&&f.traction_outlet)for(const auto& end:ends)if(end.side==1) {
                const auto id=layout.local_to_global[FlowNode::dof(end.node,1)];
                EONSIM_PETSC(VecSetValue(r,id,-scale*end.traction,ADD_VALUES));
            }
            for(const auto& load:boundary_plan.loads) {
                auto residual=load.residual;
                for(double& value:residual) value*=load_scales[load.boundary_index];
                EONSIM_PETSC(VecSetValues(r,load.dofs,load.ids.data(),residual.data(),ADD_VALUES));
            }
        };
        // A new effective derivative or stage map invalidates an adaptive PC
        // even if diagonal drift alone would permit retaining the factor.
        NonlinearAssemblyPhases phases;
        phases.step=step;
        phases.attempt=clock.retries+1;
        if(transient) phases.preconditioner_context={dt,integration_dt,af,
            f.stabilization_time_scale.value_or(f.regular_tet_stabilization?dt:integration_dt)};
        if(progress) progress->stage("nonlinear solve");
        try {
            if(monolithic) {
                result.nonlinear=system.solve(config.solver,accepted,bc,prescribed,assemble,phases);
            } else {
                fluid_detail::PressureCorrection correction(comm,layout,f,depth);
                NonlinearSystem::BlockIteration iteration;
                iteration.advance=[&](Mat j,Vec r,Vec x,const auto&) { return correction.advance(j,r,x); };
                // Shift the entire closed component, not only its fixed node.
                // This also undoes the previous mean normalization before the
                // next incremental predictor. Open components have no gauge.
                const auto align_gauges=[&](auto pressure,bool homogeneous) {
                    const auto domain=[&](std::size_t n){return tagged?domains.node[n]:0;};
                    std::vector<double> offsets(tagged?domains.minimum.size():1);
                    for(std::size_t i=0;i<bc.size();++i) {
                        const auto row=bc[i]-layout.begin;
                        if(row%FlowNode::components!=FlowNode::pressure)continue;
                        const auto n=row/FlowNode::components;
                        offsets[domain(n)]=(homogeneous?0.:prescribed[i])-pressure(n);
                    }
                    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,offsets.data(),offsets.size(),MPI_DOUBLE,MPI_SUM,comm));
                    for(std::size_t n=0;n<mesh.owned_nodes;++n)pressure(n)+=offsets[domain(n)];
                };
                auto initial=accepted;
                if(f.coupling==Coupling::chorin)
                    for(std::size_t n=0;n<mesh.owned_nodes;++n)initial[FlowNode::dof(n,FlowNode::pressure)]=0.;
                align_gauges([&](std::size_t n)->double& {return initial[FlowNode::dof(n,FlowNode::pressure)];},false);
                if(!iterated) {
                    iteration.projected_field="pressure";
                    iteration.project=[&](Mat j,Vec r,Vec x,const auto& predictor) {
                        return correction.project(j,r,x,[&](Mat mass,Vec h,Vec rotation) {
                            fluid_detail::projection_weights(comm,layout,cells,parameters,predictor,bc,mass,h,rotation);
                            if(rotation) {
                                PetscScalar* values;
                                EONSIM_PETSC(VecGetArray(rotation,&values));
                                align_gauges([&](std::size_t n)->double& {return values[n];},true);
                                EONSIM_PETSC(VecRestoreArray(rotation,&values));
                            }
                        });
                    };
                }
                result.nonlinear=system.solve_blocks(config.solver,initial,bc,prescribed,assemble,iteration);
                const auto report=[&](std::ostream& out) {
                    out << std::setprecision(16) << "fluid_coupling method=" << method << " step=" << step
                        << " momentum_solves=" << correction.momentum_solves << " pressure_solves=" << correction.pressure_solves
                        << " anderson_depth=" << depth << " stage_residual=" << result.nonlinear.residual_norm
                        << " unsplit_residual=" << result.nonlinear.unsplit_residual_norm << '\n';
                };
                if(!table.enabled()&&mesh.rank==0) report(std::cout);
                if(progress&&progress->file()) report(*progress->file());
            }
        } catch(const StepRejected&) {
            if(progress) progress->elements(kernel_seconds,insert_seconds);
            throw;
        }
        if(progress) {
            progress->elements(kernel_seconds,insert_seconds);
            progress->stage("observe");
        }
        if(element_report) {
            // Rank-local totals for this completed solve, including final acceptance/reaction callbacks.
            const auto rules=std::apply([](const auto&... t){return (t.size()+...);},tables);
            EONSIM_PETSC(PetscSynchronizedPrintf(comm,
                "fluid_element_report rank=%d step=%d local_cells=%zu residual_elements=%" PetscInt_FMT
                " jacobian_elements=%" PetscInt_FMT " kernel_seconds=%.17g insert_seconds=%.17g"
                " geometry_cached_cells=%zu geometry_rules=%zu geometry_bytes=%zu"
                " matrix_mode=%s matrix_entries=%zu matrix_cache_bytes=%zu matrix_setup_seconds=%.17g"
                " threads_requested=%d threads_used=%d kernel_scope=%s thread_scratch_bytes=%zu\n",
                mesh.rank,step,cells.size(),residual_elements,jacobian_elements,kernel_seconds,insert_seconds,
                cached_cells,rules,budget-remaining,aij_slots?"aij_slots":block_coo?"block_coo":coo?"coo":"values",
                matrix_entries,matrix_cache_bytes,setup_seconds,int(threads),threads_used,threads==1?"cell":"tile",
                tile.ids.size()*sizeof(PetscInt)+(tile.residual.size()+tile.tangent.size())*sizeof(double)));
            EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
        }
        // The momentum solve does not depend on T. Use its converged velocity
        // (including corrected ghosts) and reject both trials on a heat failure.
        fluid_detail::FlowHeat::Trial thermal;
        if(heat) {
            if(progress)progress->stage("temperature");
            thermal=heat->solve(cells,parameters,result.nonlinear.values,config,derivative,alpha_map,alpha_step);
            if(progress)progress->stage("observe");
        }
        if(rcr) ports.accept(comm,result.nonlinear.values,alpha_step,alpha_map);
        if(bdf2) history.commit(accepted,dt);
        if(alpha) {
            auto next_rate=accepted_rate;
            for(std::size_t i=0;i<accepted.size();++i) {
                const double stage=result.nonlinear.values[i];
                next_rate[i]=i%FlowNode::components==FlowNode::pressure?0:
                    (alpha_step?alpha_map.endpoint_rate(accepted[i],accepted_rate[i],stage):(stage-accepted[i])/dt);
                if(alpha_step) result.nonlinear.values[i]=alpha_map.endpoint(accepted[i],stage);
            }
            accepted_rate=std::move(next_rate); alpha_ready=true;
        }
        accepted=result.nonlinear.values;
        if(f.mean_pressure) {
            for(std::size_t d=0;d<shift.size();++d)local_integrals[2*d]=0;
            for(std::size_t n=0;n<moments.size();++n)
                local_integrals[2*domains.node[n]]+=moments[n].weight*accepted[FlowNode::dof(n,FlowNode::pressure)];
            collective::check(comm,MPI_Allreduce(local_integrals.data(),integrals.data(),integrals.size(),MPI_DOUBLE,MPI_SUM,comm));
            for(std::size_t d=0;d<shift.size();++d) if(!domains.open[d]) {
                const double volume=integrals[2*d+1];
                if(!(volume>0)||!std::isfinite(volume)||!std::isfinite(integrals[2*d]/volume))
                    throw std::runtime_error("Invalid pressure mean in fluid domain "+std::to_string(domains.minimum[d]));
                shift[d]=integrals[2*d]/volume;
            }
            for(std::size_t n=0;n<mesh.nodes.size();++n)
                accepted[FlowNode::dof(n,FlowNode::pressure)]-=shift[domains.node[n]];
            // 压力平移也改变受约束动量行的反力：ΔR_ai = mean * ∫ grad(Na)_i。
            // 远程单元贡献先装配到 owner，再同步 ghost，使反力与输出压力基准一致。
            PetscOwner<Vec,VecDestroy> reaction;
            const auto ghosts=layout.local_to_global.size()-layout.owned;
            EONSIM_PETSC(VecCreateGhost(comm,layout.owned,layout.global,ghosts,layout.local_to_global.data()+layout.owned,reaction.put()));
            PetscScalar* values;
            EONSIM_PETSC(VecGetArray(reaction.get(),&values));
            std::copy_n(result.nonlinear.raw_residual.begin(),layout.owned,values);
            EONSIM_PETSC(VecRestoreArray(reaction.get(),&values));
            for(std::size_t n=0;n<moments.size();++n)for(int c=0;c<3;++c) {
                const auto id=layout.local_to_global[FlowNode::dof(n,c)];
                const double delta=af*shift[domains.node[n]]*moments[n].gradient[c];
                EONSIM_PETSC(VecSetValue(reaction.get(),id,delta,ADD_VALUES));
            }
            EONSIM_PETSC(VecAssemblyBegin(reaction.get())); EONSIM_PETSC(VecAssemblyEnd(reaction.get()));
            EONSIM_PETSC(VecGhostUpdateBegin(reaction.get(),INSERT_VALUES,SCATTER_FORWARD)); EONSIM_PETSC(VecGhostUpdateEnd(reaction.get(),INSERT_VALUES,SCATTER_FORWARD));
            Vec local_reaction; const PetscScalar* raw;
            EONSIM_PETSC(VecGhostGetLocalForm(reaction.get(),&local_reaction)); EONSIM_PETSC(VecGetArrayRead(local_reaction,&raw));
            result.nonlinear.raw_residual.assign(raw,raw+layout.local_to_global.size());
            EONSIM_PETSC(VecRestoreArrayRead(local_reaction,&raw)); EONSIM_PETSC(VecGhostRestoreLocalForm(reaction.get(),&local_reaction));
            result.nonlinear.values=accepted;
        }
        if(heat) {
            heat->commit(thermal,config.time_integration.scheme);
            result.heat=thermal.power;
        }
        clock.accept();
        if(bdf2&&clock.at_event()) history.previous_dt=0;
        if(alpha&&clock.at_event()) alpha_ready=false;
        if(!config.checkpoint.empty()&&(step%f.checkpoint_interval==0||!clock.active(config.stop_after))) {
            if(progress) progress->stage("checkpoint");
            Checkpoint saved{step,{{"fluid",accepted}},clock.time,clock.next_dt,clock.correction()};
            if(heat) {
                saved.fields["temperature"]=heat->temperature;
                if(bdf2||alpha)saved.fields["temperature_history"]=heat->history;
            }
            if(bdf2) { saved.fields["time_previous"]=history.previous; saved.fields["time_metadata"]={history.previous_dt}; }
            if(alpha) { saved.fields["time_rate"]=accepted_rate; saved.fields["time_metadata"]={alpha_ready?1.:0.}; }
            if(rcr) saved.fields["rcr_history"]=ports.pack();
            write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
            if(progress) progress->stage("observe");
        }
        if(boundary_history) {
            observe_boundaries();
            if(domain_report) {
                observe_volume();
                if(mesh.rank==0)write_fluid_domain_report(std::cout,result.domains,step,clock.time);
                if(progress&&progress->file())write_fluid_domain_report(*progress->file(),result.domains,step,clock.time);
            }
            if(rcr) {
                ports.measure(comm,accepted);
                if(mesh.rank==0) for(std::size_t i=0;i<ports.history.size();++i) {
                    const auto& o=f.rcr_outlets[i];
                    const double pc=ports.history[i].capacitor;
                    std::cout << std::setprecision(17) << "fluid_rcr_step=" << step << " time=" << clock.time
                        << " tag=" << o.tag << " outward_flow=" << ports.flux[i]
                        << " capacitor_pressure=" << pc << " outlet_pressure="
                        << std::fma(o.proximal_resistance,ports.flux[i],pc) << '\n';
                }
            }
            if(mesh.rank==0) for(const auto& b:result.boundaries)
                std::cout << std::setprecision(17) << "fluid_boundary_step=" << step << " time=" << clock.time
                    << " tag=" << b.tag << " area=" << b.area << " outward_flow=" << b.flow
                    << " mean_pressure=" << b.pressure << '\n';
        }
        if(progress) progress->stage("report");
        if(table.enabled()) {
            const console::Iterations counts{result.nonlinear.iterations,result.nonlinear.linear_iterations,result.nonlinear.residual_norm};
            if(!monolithic&&!iterated)table.row(dt,counts,{{"Unsplit",result.nonlinear.unsplit_residual_norm}});
            else table.row(dt,counts);
        }
        const auto write_step=[&](std::ostream& out) {
            out << std::setprecision(16) << "fluid_step=" << step << " time=" << (transient?time:0)
                << (monolithic?" snes_iterations=":" block_iterations=") << result.nonlinear.iterations << " residual=" << result.nonlinear.residual_norm
                << " time_order=" << (alpha_step?2:derivative.order) << " evaluation_time=" << evaluation_time;
            if(heat) {
                const auto& b=thermal.power;
                out << " heat_iterations=" << thermal.stage.iterations << " heat_true_residual=" << thermal.stage.true_residual
                    << " heat_storage=" << b.storage << " heat_advection=" << b.advection << " heat_source=" << b.source
                    << " heat_natural_in=" << b.natural << " heat_dirichlet_in=" << b.dirichlet
                    << " heat_balance_error=" << b.defect();
            }
            out << '\n';
        };
        if(!table.enabled()&&mesh.rank==0) write_step(std::cout);
        if(progress) {
            if(auto* out=progress->file()) write_step(*out);
            progress->accepted(comm,transient?clock.time:0,result.nonlinear.iterations,
                               result.nonlinear.linear_iterations,result.nonlinear.residual_norm,table.sampled());
        }
        } catch(const StepRejected& error) {
            if(progress) progress->reject(error.what());
            if(!transient) throw;
            clock.reject(error.what());
            if(table.enabled()) table.retry(error.what());
            else if(mesh.rank==0) std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << '\n';
        }
    }
    if(progress) progress->stage("observe");
    result.fields={{"velocity",Space3::dimension,{}},{"pressure",1,{}},{alpha?"stage_momentum_residual":"momentum_residual",Space3::dimension,{}}};
    for(std::size_t n=0;n<mesh.nodes.size();++n) {
        for(int c=0;c<Space3::dimension;++c) {
            result.fields[0].values.push_back(accepted[FlowNode::components*n+c]);
            result.fields[2].values.push_back(result.nonlinear.raw_residual[FlowNode::components*n+c]);
        }
        result.fields[1].values.push_back(accepted[FlowNode::dof(n,FlowNode::pressure)]);
    }
    if(heat)result.fields.push_back({"temperature",1,std::move(heat->temperature)});
    if(tagged&&!boundary_history)observe_boundaries();
    if(!boundary_history||!domain_report)observe_volume();
    return result;
}
} // namespace eonsim
