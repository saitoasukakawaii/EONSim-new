#include "assembly.hpp"
#include "eonsim/volume_view.hpp"
#ifdef EONSIM_HAVE_CUDA
#include "gpu_volume.hpp"
#include <cstdio>
#endif
#include "eonsim/action_lanes.hpp"
#include "../../core/collective_stage.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <exception>
#include <iostream>
#include <cmath>
#ifdef EONSIM_TRACE_JV_ROWS
#include <cstdio>
#include <unordered_set>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace eonsim::fsi_detail {
template<bool Elastic>
void FsiStepAssembly<Elastic>::expand_slot(const std::vector<double>& x,std::vector<double>& full,std::size_t i) const {
    const auto n=i/nc,c=i%nc;
    const double lifting=Layout::is_mesh(c)?
        (Elastic?reference_d[Tet4Vector::components*n+c-Layout::mesh_offset]:
         (c==Layout::mesh_offset?reference_body.position:0)):0;
    full[i]=reduced.slot(i,mesh_dt,lifting).expand(x);
    if(c<3&&inlet_nodes[n]) full[i]=stage_inlet_scale*inlet_values[n][c];
}

template<bool Elastic>
void FsiStepAssembly<Elastic>::expand_into(const std::vector<double>& x,std::vector<double>& full,bool owned_only) const {
    for(std::size_t i=0;i<full.size();++i)
        if(!owned_only||!reduced.needs_ghost(i)) expand_slot(x,full,i);
}

template<bool Elastic>
std::vector<double> FsiStepAssembly<Elastic>::expand(const std::vector<double>& x) const {
    std::vector<double> full(mesh.nodes.size()*nc);
    expand_into(x,full);
    return full;
}

// This shift is spatially constant. Its derivative cancels by partition
// of unity. Wall springs and ALE lifts still consume absolute references.
template<bool Elastic>
Tet4Vector::State<double> FsiStepAssembly<Elastic>::gradient_reference(std::size_t e,
    const Tet4Vector::State<double>& stage,const Tet4Vector::State<double>& absolute) const {
    if constexpr(Elastic) {
        if(maps.alpha_step && (is_split_nhk(cell_law(e))||is_passive_solid(cell_law(e)))) {
            Tet4Vector::State<double> result{};
            const auto nodes=volume_cell(mesh,e).nodes;
            const auto& old=accepted_state;
            for(int c=0;c<3;++c) {
                const auto k0=Tet4Vector::dof(nodes[0],c);
                const auto i0=Layout::dof(nodes[0],Layout::structure_offset+c);
                for(int a=0;a<4;++a) {
                    const auto k=Tet4Vector::dof(nodes[a],c);
                    const auto i=Layout::dof(nodes[a],Layout::structure_offset+c);
                    result[Tet4Vector::dof(a,c)]=maps.solid_map.relative_displacement_reference(
                        old.solid_d[k],old.physical[i],old.solid_acceleration[k],
                        old.solid_d[k0],old.physical[i0],old.solid_acceleration[k0],stage[c]);
                }
            }
            return result;
        }
    }
    return absolute;
}

template<bool Elastic>
void FsiStepAssembly<Elastic>::local_residual(std::size_t e,const std::vector<double>& full,bool tangent,
    FsiCellComponents active,std::vector<double>& r,std::vector<double>& j,const FsiAssemblyEvents& log,
    bool exact_tangent,const FsiStageParameters* parameters,double* batch_target,const VolumeResult* volume,
    bool direct_kernel) const {
    Tet4Ale::State<double> state;
    Tet4Vector::State<double> vs,dn,vn;
    const int nd=active.dofs();
    if(active.nodes!=Tet4Topology::nodes) {
        r.assign(nd,0.);
        if(tangent) {
            if(batch_target)std::fill_n(batch_target,nd*nd,0.);
            else j.assign(nd*nd,0.);
        }
        mapped_local(e,full,active,r.data(),tangent?(batch_target?batch_target:j.data()):nullptr,log,nullptr,parameters,volume);
        return;
    }
    const auto affine=volumes.tet_slot(e);
    const auto nodes=volume_cell(mesh,e).nodes;
    // A single-domain local block is copied in full. Only overlapping
    // fluid/structure storage has untouched cross-blocks that must be zero.
    if((active.count==Tet4Ale::components&&fluid_cell[e])||
       (active.count==Tet4Vector::components&&solid_cell[e])) {
        r.resize(nd); if(tangent&&!batch_target) j.resize(nd*nd);
    } else {
        r.assign(nd,0);
        if(tangent) {
            if(batch_target) std::fill_n(batch_target,nd*nd,0.);
            else j.assign(nd*nd,0);
        }
    }
    auto* jac=batch_target?batch_target:j.data();
    for(int a=0;a<Tet4Topology::nodes;++a) {
        const auto n=nodes[a];
        if(fluid_cell[e]) for(int c=0;c<Tet4Ale::components;++c)
            state[Tet4Ale::dof(a,c)]=full[Layout::dof(n,c)];
        if(solid_cell[e]) for(int c=0;c<Space3::dimension;++c) {
            vs[Tet4Vector::dof(a,c)]=full[Layout::dof(n,Layout::structure_offset+c)];
            dn[Tet4Vector::dof(a,c)]=reference_d[Tet4Vector::dof(n,c)];
            vn[Tet4Vector::dof(a,c)]=reference_physical[Layout::dof(n,Layout::structure_offset+c)];
        }
    }
    if(fluid_cell[e]) {
        std::optional<FsiElementData> modified;
        if(parameters){modified.emplace(data[affine]);modified->inlet_pressure=parameters->applied_pressure;}
        const auto& fluid_data=modified?*modified:data[affine];
        const auto copy_residual=[&](const Tet4Ale::State<double>& fr) {
            if(active.count==Tet4Ale::components) std::copy(fr.begin(),fr.end(),r.begin());
            else for(int i=0;i<Tet4Ale::dofs;++i)
                r[active.index(Tet4Ale::node(i),Tet4Ale::component(i))]=fr[i];
        };
        const auto copy_tangent=[&](const Tet4Ale::Matrix<double>& fj) {
            if(active.count==Tet4Ale::components) std::copy(fj.begin(),fj.end(),jac);
            else for(int i=0;i<Tet4Ale::dofs;++i) for(int k=0;k<Tet4Ale::dofs;++k)
                jac[active.index(Tet4Ale::node(i),Tet4Ale::component(i))*nd+active.index(Tet4Ale::node(k),Tet4Ale::component(k))]=fj[Tet4Ale::matrix(i,k)];
        };
#ifdef EONSIM_HAVE_CUDA
        if(volume) {
            Tet4Ale::State<double> result;
            Tet4Ale::Matrix<double> matrix;
            finish_volume(fluid_data,state,*volume,result,tangent?&matrix:nullptr);
            copy_residual(result);
            if(tangent) copy_tangent(matrix);
        } else
#endif
        if(tangent&&!options.finite_difference) measured(log.fluid_ale_tangent,[&] {
            if(direct_kernel&&!options.direct_vms&&active.count==Tet4Ale::components) {
                copy_residual(fsi_element_into(fluid_data,state,jac,options.reduced_pc&&!exact_tangent));
                return;
            }
            const auto element=options.direct_vms?fsi_element_direct_vms(fluid_data,state):
                options.reduced_pc&&!exact_tangent?fsi_element_reduced_preconditioner(fluid_data,state):fsi_element(fluid_data,state);
            copy_residual(element.residual); copy_tangent(element.tangent);
        });
        else {
            measured(log.fluid_residual,[&] {copy_residual(fsi_element_residual(fluid_data,state));});
            if(tangent) measured(log.fluid_ale_tangent,[&] {copy_tangent(fsi_element_tangent_fd(fluid_data,state));});
        }
    }
    if(solid_cell[e]) measured(tangent?log.solid_tangent:log.solid_residual,[&] {
        auto sr=solid_element(solid_geometry[affine],{cell_young(e,parameters?parameters->young:f.young),cell_poisson(e),cell_density(e,parameters?parameters->solid_density:f.solid_density),solid_dt,cell_law(e),mesh_dt,&f.solid_coefficients},vs,
            gradient_reference(e,vs,dn),vn,tangent);
        if(!f.domains.wall_supports.empty())
            for(std::size_t i=support_offsets[e];i<support_offsets[e+1];++i)
                support_faces[i].face.evaluate(dn,vs,mesh_dt,&sr,tangent);
        if(active.count==Tet4Vector::components) {
            std::copy(sr.residual.begin(),sr.residual.end(),r.begin());
            if(tangent) std::copy(sr.tangent.begin(),sr.tangent.end(),jac);
        } else {
            const auto slot=[&](int i) { return active.index(Tet4Vector::node(i),Layout::structure_offset+Tet4Vector::component(i)); };
            for(int i=0;i<Tet4Vector::dofs;++i) r[slot(i)]=sr.residual[i];
            if(tangent) for(int i=0;i<Tet4Vector::dofs;++i) for(int k=0;k<Tet4Vector::dofs;++k)
                jac[slot(i)*nd+slot(k)]=sr.tangent[Tet4Vector::matrix(i,k)];
        }
    });
}

namespace {
// Runs already preserve contribution order. Specialize once per cell so interior
// elements need no trace check in the loop over contiguous row segments.
template<bool HasTrace,bool Packed=false,bool Simd=false>
void add_tangent_runs(const FsiAssemblyPlan& plan,const FsiCellAssembly& cell,
                      const double* tangent,double* values,double mesh_dt,int owner=0,int team=1) {
    for(std::size_t k=cell.coo_begin;k<cell.coo_end;++k) {
        const auto& run=plan.runs[k];
        const auto* source=tangent+run.source;
        auto* target=values+run.target;
        if constexpr(Simd) {
            // A stripe belongs to one writer for the entire batch. Preserve
            // cell order for duplicate (row,column) slots and trace aliases.
            for(int first=0;first<run.length;) {
                const auto slot=run.target+first;
                const int end=team==1?int(run.length):std::min<int>(run.length,first+64-(slot&63));
                if(team==1||int((slot>>6)%team)==owner) {
                    if(HasTrace&&run.trace) {
#ifdef _OPENMP
#pragma omp simd
#endif
                        for(int i=first;i<end;++i) target[i]+=source[i]*mesh_dt;
                    } else {
#ifdef _OPENMP
#pragma omp simd
#endif
                        for(int i=first;i<end;++i) target[i]+=source[i];
                    }
                }
                first=end;
            }
            continue;
        }
        const auto add=[&](int n) {
            if(HasTrace&&run.trace) {
                for(int i=0;i<n;++i) target[i]+=source[i]*mesh_dt;
            } else {
                for(int i=0;i<n;++i) target[i]+=source[i];
            }
        };
        if constexpr(!Packed) add(run.length);
        else switch(run.length) {
            case 1: add(1); break;
            case 3: add(3); break;
            case 4: add(4); break;
            case 7: add(7); break;
            default: add(run.length);
        }
    }
}
}

template<bool Elastic>
void FsiStepAssembly<Elastic>::assemble_phase(const std::vector<double>& x,Vec r,Mat j,
    const std::vector<std::size_t>* cells,bool owned_phase) {
    if(cells&&!owned_phase) {
        // The paired owned callback already expanded every owned or
        // fixed slot with this trial and time map. Only remote aliases
        // changed when the pending exchange completed; retain the
        // owned entries and visit each halo slot exactly once.
        for(const auto i:halo_slots) expand_slot(x,workspace.assembly_state,i);
    } else expand_into(x,workspace.assembly_state,owned_phase);
    const auto& full=workspace.assembly_state;
    const auto count_cells=cells?cells->size():assembly_plan.cells.size();
    const auto cell_index=[&](std::size_t item) {return cells?(*cells)[item]:item;};
    const bool coo_jacobian=options.coo&&j;
    auto* coo_values=j?system.jacobian_coo_values():nullptr;
    auto* residual_values=system.residual_coo_values();
    const auto writers=assembly_plan.run_scatter?options.writers:0;
    // Tiles already own every destination stripe. Never scatter a batch twice.
    const bool vector_write=writers&&coo_jacobian&&!options.coo_tiles;
    const auto simd_write=[&](const FsiCellAssembly& cell,const double* tangent,int id,int team) {
        if(cell.has_mesh_trace) add_tangent_runs<true,true,true>(assembly_plan,cell,tangent,coo_values,mesh_dt,id,team);
        else add_tangent_runs<false,true,true>(assembly_plan,cell,tangent,coo_values,mesh_dt,id,team);
    };
    const auto pack_tangent=[&](const FsiCellAssembly& cell,const double* tangent) {
        if(vector_write) { simd_write(cell,tangent,0,1); return; }
        if(assembly_plan.run_scatter) {
            if(assembly_plan.packed_cells) {
                if(cell.has_mesh_trace) add_tangent_runs<true,true>(assembly_plan,cell,tangent,coo_values,mesh_dt);
                else add_tangent_runs<false,true>(assembly_plan,cell,tangent,coo_values,mesh_dt);
            } else if(cell.has_mesh_trace) add_tangent_runs<true>(assembly_plan,cell,tangent,coo_values,mesh_dt);
            else add_tangent_runs<false>(assembly_plan,cell,tangent,coo_values,mesh_dt);
            return;
        }
        // Projection weights are independent of the ALE trace mask.
        if(!cell.has_mesh_trace&&!assembly_plan.weighted) {
            for(std::size_t k=cell.coo_begin;k<cell.coo_end;++k)
                coo_values[assembly_plan.value_slots[k]]+=tangent[assembly_plan.tangent_slots[k]];
            return;
        }
        const int nd=cell.active.dofs();
        const auto* trace=assembly_plan.mesh_trace.data()+cell.offset;
        for(std::size_t k=cell.coo_begin;k<cell.coo_end;++k) {
            const auto slot=assembly_plan.tangent_slots[k];
            double value=tangent[slot]*(trace[slot%nd]?mesh_dt:1.);
            if(assembly_plan.weighted)value*=assembly_plan.tangent_weights[k];
            coo_values[assembly_plan.value_slots[k]]+=value;
        }
    };
    const auto pack_residual=[&](const FsiCellAssembly& cell,const double* residual) {
        if(!assembly_plan.weighted) {std::copy_n(residual,cell.active.dofs(),residual_values+cell.offset);return;}
        for(int row=0;row<cell.active.dofs();++row) {
            const auto slot=cell.offset+row;
            for(auto k=assembly_plan.test_offsets[slot];k<assembly_plan.test_offsets[slot+1];++k)
                residual_values[k]=assembly_plan.test_weights[k]*residual[row];
        }
    };
    const auto insert_cell=[&](const FsiCellAssembly& cell,const double* residual,double* tangent) {
        if(options.residual_coo&&(!j||coo_jacobian)) return;
        const int nd=cell.active.dofs();
        if(assembly_plan.weighted) {
            for(int row=0;row<nd;++row)assembly_plan.maps[cell.offset+row].test([&](PetscInt rrow,double rw) {
                if(!options.residual_coo)EONSIM_PETSC(VecSetValue(r,rrow,rw*residual[row],ADD_VALUES));
                if(j&&!coo_jacobian)for(int col=0;col<nd;++col) {
                    if(!fsi_cell_coupling(cell.active.first+row%cell.active.count,cell.active.first+col%cell.active.count,cell_blocks))continue;
                    const double value=rw*tangent[nd*row+col]*(assembly_plan.mesh_trace[cell.offset+col]?mesh_dt:1.);
                    assembly_plan.maps[cell.offset+col].trial([&](PetscInt column,double cw){EONSIM_PETSC(MatSetValue(j,rrow,column,value*cw,ADD_VALUES));});
                }
            });
            return;
        }
        const auto* rows=assembly_plan.rows.data()+cell.offset;
        if(!options.residual_coo) EONSIM_PETSC(VecSetValues(r,nd,rows,residual,ADD_VALUES));
        if(j&&!coo_jacobian) {
            const auto* cols=assembly_plan.columns.data()+cell.offset;
            const auto* trace=assembly_plan.mesh_trace.data()+cell.offset;
            if(!cell.compact_aij&&options.reduced_pc) {
                // Preserve original physical row/column addition order,
                // but never allocate a dropped ALE entry through a dense insertion.
                std::array<PetscInt,FsiCellComponents::max_dofs> retained_columns;
                std::array<double,FsiCellComponents::max_dofs> retained_values;
                for(int row=0;row<nd;++row) {
                    if(rows[row]<0) continue;
                    PetscInt count=0;
                    for(int col=0;col<nd;++col) if(cols[col]>=0&&fsi_cell_coupling(
                        cell.active.first+row%cell.active.count,cell.active.first+col%cell.active.count,cell_blocks)) {
                        retained_columns[count]=cols[col];
                        retained_values[count++]=tangent[nd*row+col]*(trace[col]?mesh_dt:1.);
                    }
                    EONSIM_PETSC(MatSetValues(j,1,rows+row,count,retained_columns.data(),retained_values.data(),ADD_VALUES));
                }
                return;
            }
            if(!cell.compact_aij) {
                // An unusual cross-block alias must retain dense row
                // order; do not sort or pre-sum its repeated entries.
                for(int col=0;col<nd;++col) if(trace[col])
                    for(int row=0;row<nd;++row) tangent[nd*row+col]*=mesh_dt;
                EONSIM_PETSC(MatSetValues(j,nd,rows,nd,cols,tangent,ADD_VALUES));
                return;
            }
            std::array<PetscInt,FsiCellComponents::max_dofs> block_rows,block_columns;
            std::array<int,FsiCellComponents::max_dofs> row_slots,column_slots;
            std::array<double,FsiCellComponents::max_dofs*FsiCellComponents::max_dofs> values;
            const auto active=cell.active;
            const int end=active.first+active.count;
            for(const auto& block:cell_blocks) {
                const int row_begin=std::max(active.first,block.row_first),row_end=std::min(end,block.row_first+block.row_count);
                const int col_begin=std::max(active.first,block.column_first),col_end=std::min(end,block.column_first+block.column_count);
                if(row_begin>=row_end||col_begin>=col_end) continue;
                PetscInt nr=0,nc=0;
                for(int a=0;a<active.nodes;++a) {
                    for(int c=row_begin;c<row_end;++c) {
                        const auto slot=active.index(a,c);
                        if(rows[slot]>=0) {row_slots[nr]=slot; block_rows[nr++]=rows[slot];}
                    }
                    for(int c=col_begin;c<col_end;++c) {
                        const auto slot=active.index(a,c);
                        if(cols[slot]>=0) {column_slots[nc]=slot; block_columns[nc++]=cols[slot];}
                    }
                }
                if(!nr||!nc) continue;
                // Keep duplicate global columns and physical slot order.
                // Only the packed entries receive the current trial-map
                // weight; the full dense tangent is never rewritten.
                for(PetscInt row=0;row<nr;++row) for(PetscInt col=0;col<nc;++col) {
                    const auto slot=column_slots[col];
                    auto value=tangent[nd*row_slots[row]+slot];
                    if(trace[slot]) value*=mesh_dt;
                    values[row*nc+col]=value;
                }
                EONSIM_PETSC(MatSetValues(j,nr,block_rows.data(),nc,block_columns.data(),values.data(),ADD_VALUES));
            }
        }
    };
    if(options.threads==1) {
        const auto assemble_cell=[&](std::size_t e,const FsiAssemblyEvents& events,const VolumeResult* volume) {
            const auto& cell=assembly_plan.cells[e];
            local_residual(e,full,j!=nullptr,cell.active,workspace.element_residual,workspace.element_tangent,
                           events,false,nullptr,nullptr,volume);
            measured(events.insert,[&] {
                if(options.residual_coo) pack_residual(cell,workspace.element_residual.data());
                if(coo_jacobian) pack_tangent(cell,workspace.element_tangent.data());
                insert_cell(cell,workspace.element_residual.data(),workspace.element_tangent.data());
            });
        };
#ifdef EONSIM_HAVE_CUDA
        if(workspace.gpu_volumes&&count_cells) measured(workspace.events.batch,[&] {
            auto& gpu=*workspace.gpu_volumes;
            const auto start=options.gpu.report?MPI_Wtime():0.;
            constexpr auto batch=GpuVolumeBatch::batch_size;
            GpuVolumeCounters totals;
            const auto submit=[&](std::size_t begin,int slot) {
                gpu.begin(slot);
                const auto end=std::min(begin+batch,count_cells);
                for(auto item=begin;item<end;++item) {
                    const auto e=cell_index(item);
                    if(!fluid_cell[e]) continue;
                    const auto nodes=volume_cell(mesh,e).nodes;
                    if(nodes.size()==Tet4Topology::nodes) {
                        Tet4Ale::State<double> state;
                        for(int a=0;a<4;++a)for(int c=0;c<Tet4Ale::components;++c)
                            state[Tet4Ale::dof(a,c)]=full[Layout::dof(nodes[a],c)];
                        gpu.push(slot,data[volumes.tet_slot(e)],state);
                    } else on_mapped_volume(nodes.size(),[&](auto tag) {
                        using T=decltype(tag);
                        typename MappedFlow<T>::State state;
                        for(int a=0;a<T::nodes;++a)
                            std::copy_n(full.data()+nc*nodes[a],7,state.data()+7*a);
                        const auto& flow=std::get<MappedBatch<T>>(volumes.batches).flow;
                        gpu.push(slot,flow[volumes.offsets[e].flow],state);
                    });
                }
                gpu.submit(slot,j!=nullptr,&totals);
            };
            // While the device evaluates the next tile, consume the previous
            // one in the original CPU cell order. Neither ghost exchange nor
            // trial history is accessed by the CUDA streams.
            submit(0,0);
            int slot=0;
            for(std::size_t begin=0;begin<count_cells;begin+=batch,slot=1-slot) {
                const auto end=std::min(begin+batch,count_cells);
                if(end<count_cells) submit(end,1-slot);
                gpu.wait(slot);
                std::size_t affine=0,mapped=0;
                for(auto item=begin;item<end;++item) {
                    const auto e=cell_index(item);
                    if(fluid_cell[e]) {
                        const bool general=assembly_plan.cells[e].active.nodes!=Tet4Topology::nodes;
                        const auto volume=gpu.result(slot,general?mapped++:affine++,general);
                        assemble_cell(e,workspace.unmeasured,&volume);
                    } else assemble_cell(e,workspace.unmeasured,nullptr);
                }
            }
            // Rank-local only. A peer may have rejected this geometry.
            if(options.gpu.report) std::fprintf(stdout,
                "gpu_fsi_volume rank=%d device=%d tangent=%d cells=%zu launches=%zu buffer_bytes=%zu "
                "h2d_bytes=%zu d2h_bytes=%zu mapped_cells=%zu batch_s=%.9g\n",mesh.rank,options.gpu.device,int(j!=nullptr),
                totals.cells,totals.launches,gpu.device_bytes(),totals.upload,totals.download,totals.mapped,MPI_Wtime()-start);
        });
        else
#endif
        for(std::size_t item=0;item<count_cells;++item) assemble_cell(cell_index(item),workspace.events,nullptr);
    } else if(count_cells) measured(workspace.events.batch,[&] {
        std::exception_ptr error;
        int error_severity=0;
        std::size_t error_item=assembly_plan.cells.size();
        bool stop=false;
        // Exercise a completed batch before the fault whenever this
        // verification partition has one. Its COO values or ordinary
        // insertion stash must remain safe to discard/drain on failure.
        // With residual COO each cell owns a distinct interval, so a
        // residual-only pass can use the entire list without staging.
        const auto width=options.coo_tiles?(j?FsiCooTiles::tile:count_cells):batch_size;
        const auto failure_begin=count_cells>width?width:std::size_t(0);
        const auto record_failure=[&](std::size_t item) {
            const auto failure=std::current_exception();
            int severity=2;
            try {std::rethrow_exception(failure);}
            catch(const StepRejected&) {severity=1;}
            catch(...) {}
#ifdef _OPENMP
#pragma omp critical(eonsim_fsi_batch_error)
#endif
            {
                // Fatal errors outrank recoverable trials; equal
                // severities use cell order, independent of scheduling.
                if(severity>error_severity||(severity==error_severity&&item<error_item)) {
                    error=failure; error_severity=severity; error_item=item;
                }
            }
        };
        // One team per callback, with bounded buffers reused by every
        // batch. All threads take the same barriers even after a failure.
#ifdef _OPENMP
#pragma omp parallel num_threads(options.threads)
#endif
        {
#ifdef _OPENMP
#pragma omp master
            {
                if(!workspace.team_reported) {
                    workspace.actual_team=omp_get_num_threads();
                    workspace.team_reported=true;
                }
            }
#endif
            for(std::size_t begin=0;begin<count_cells;begin+=width) {
                const auto count=std::min(width,count_cells-begin);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for(std::ptrdiff_t item=0;item<static_cast<std::ptrdiff_t>(count);++item) {
                    try {
#ifdef _OPENMP
                        const auto worker=omp_get_thread_num();
#else
                        const int worker=0;
#endif
                        auto& [residual,tangent]=workspace.workers[worker];
                        const auto e=cell_index(begin+item); const auto& cell=assembly_plan.cells[e];
                        // Workers own distinct slots. A barrier separates
                        // element ownership from destination ownership.
                        auto* slot=coo_jacobian&&assembly_plan.direct_batch?
                            workspace.batch_tangent.get()+item*workspace.batch_stride*workspace.batch_stride:nullptr;
                        local_residual(e,full,j!=nullptr,cell.active,residual,tangent,workspace.unmeasured,false,nullptr,slot,nullptr,writers>0);
                        if(options.residual_coo) pack_residual(cell,residual.data());
                        else std::copy(residual.begin(),residual.end(),workspace.batch_residual.get()+item*workspace.batch_stride);
                        if(j&&!slot) std::copy(tangent.begin(),tangent.end(),workspace.batch_tangent.get()+item*workspace.batch_stride*workspace.batch_stride);
                        // The last item exercises a non-master worker
                        // when the test partition has at least two cells.
                        if(workspace.verify_worker_failure&&mesh.rank==0&&begin==failure_begin&&
                           item+1==static_cast<std::ptrdiff_t>(count)&&j&&!workspace.batch_failure_injected)
                            workspace.inject_batch_failure(options,begin);
                    } catch(...) { record_failure(begin+item); }
                }
                const bool share_write=vector_write&&writers>1;
                if(share_write) {
#ifdef _OPENMP
                    const int id=omp_get_thread_num(),team=std::min<int>(writers,omp_get_num_threads());
#else
                    const int id=0,team=1;
#endif
                    if(!error&&id<team) for(std::size_t item=0;item<count;++item)
                        simd_write(assembly_plan.cells[cell_index(begin+item)],
                            workspace.batch_tangent.get()+item*workspace.batch_stride*workspace.batch_stride,id,team);
#ifdef _OPENMP
#pragma omp barrier
#endif
                }
                // The omp-for barrier completes all kernel writes. Only
                // thread zero (the MPI main thread) enters PETSc/logging.
                if(options.coo_tiles) {
                    if(!j) break;
                    const auto event=workspace.events.insert;
                    // A failed log begin must not strand peers inside a
                    // worksharing construct. Publish its status first.
#ifdef _OPENMP
#pragma omp master
#endif
                    {
                        try {
                            if(!error&&event>=0) EONSIM_PETSC(PetscLogEventBegin(event,nullptr,nullptr,nullptr,nullptr));
                        } catch(...) { record_failure(begin); }
                    }
#ifdef _OPENMP
#pragma omp barrier
#endif
                    if(error) break;
                    const auto first=begin/FsiCooTiles::tile*workspace.workers.size();
                    const int owners=writers?writers:options.threads;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                    for(int owner=0;owner<owners;++owner)
                        for(int queue=owner;queue<options.threads;queue+=owners)
                            workspace.tiles.scatter(first+queue,workspace.batch_tangent.get(),coo_values,mesh_dt);
#ifdef _OPENMP
#pragma omp master
#endif
                    {
                        try {
                            if(event>=0) EONSIM_PETSC(PetscLogEventEnd(event,nullptr,nullptr,nullptr,nullptr));
                            if(workspace.verify_insert_failure&&mesh.rank==0&&begin==failure_begin&&
                               !workspace.batch_failure_injected) workspace.inject_batch_failure(options,begin);
                        } catch(...) { record_failure(begin); }
                        stop=static_cast<bool>(error);
                    }
#ifdef _OPENMP
#pragma omp barrier
#endif
                    if(stop) break;
                    continue;
                }
#ifdef _OPENMP
#pragma omp master
#endif
                {
                    if(!error) {
                        try {
                            measured(workspace.events.insert,[&] {
                                for(std::size_t item=0;item<count;++item) {
                                    const auto& cell=assembly_plan.cells[cell_index(begin+item)];
                                    auto* tangent=j?workspace.batch_tangent.get()+item*workspace.batch_stride*workspace.batch_stride:nullptr;
                                    if(coo_jacobian&&!share_write) pack_tangent(cell,tangent);
                                    insert_cell(cell,options.residual_coo?nullptr:workspace.batch_residual.get()+item*workspace.batch_stride,tangent);
                                    if(workspace.verify_insert_failure&&mesh.rank==0&&begin==failure_begin&&
                                       item==0&&j&&!workspace.batch_failure_injected)
                                        workspace.inject_batch_failure(options,begin);
                                }
                            });
                        } catch(...) { record_failure(begin); }
                    }
                    stop=static_cast<bool>(error);
                }
#ifdef _OPENMP
#pragma omp barrier
#endif
                // Workers may already report errors in the next batch
                // while a slower thread leaves this barrier. Read only
                // master's decision, never the mutable exception_ptr.
                // Its next write follows the next omp-for barrier.
                if(stop) break;
            }
        }
        // Join precedes the rank-level error collective in Context.
        if(error) {
            if(mesh.rank==0&&workspace.batch_failure_injected&&!workspace.batch_failure_reported) {
                // Publish before collective failure propagation lets another
                // rank write its fatal diagnostic or abort the MPI job.
                std::cout<<"fsi_batch_failure mode="<<options.failure_name<<" thread="<<workspace.batch_failure_thread
                         <<" team="<<workspace.batch_failure_team<<" batch="<<workspace.batch_failure_batch<<'\n'<<std::flush;
                workspace.batch_failure_reported=true;
            }
            std::rethrow_exception(error);
        }
    });
    // Port and body scalars may be ghosts even when their adjacent
    // cells are local; evaluate these exactly once after the exchange.
    if(owned_phase) return;
    std::size_t coo_cursor=assembly_plan.tangent_slots.size(),residual_cursor=assembly_plan.cell_residual_entries;
    const auto add_entry=[&](PetscInt row,PetscInt col,double value) {
        if(coo_jacobian) coo_values[assembly_plan.value_slots[coo_cursor++]]+=value;
        else EONSIM_PETSC(MatSetValue(j,row,col,value,ADD_VALUES));
    };
    const auto add_residual=[&](PetscInt row,double value) {
        if(options.residual_coo) residual_values[residual_cursor++]=value;
        else EONSIM_PETSC(VecSetValue(r,row,value,ADD_VALUES));
    };
    for(std::size_t i=0;i<f.domains.rcr_outlets.size();++i) {
        const auto& port=reduced.outlets[i];
        const auto pressure=x[port.local];
        const bool owns=mesh.rank==mesh.ranks-1;
        outlet_residual_entries(reduced,port,&full,pressure,owns?outlet_stages[i].flow(pressure):0.,add_residual);
        if(j) outlet_jacobian_entries(reduced,port,&full,mesh_dt,pressure,1/outlet_stages[i].total_impedance,owns,add_entry);
    }
    if(!Elastic && mesh.rank==mesh.ranks-1) {
        const double v=x[reduced.body_local];
        const double rbody=rigid_residual({f.mass,f.damping,f.stiffness},reference_body,solid_dt,v,0,mesh_dt);
        add_residual(reduced.body,rbody);
        if(j) add_entry(reduced.body,reduced.body,f.mass/solid_dt+f.damping+mesh_dt*f.stiffness);
    }
#ifndef NDEBUG
    if(coo_jacobian&&coo_cursor!=assembly_plan.value_slots.size()) throw std::logic_error("FSI COO contribution count changed");
    if(options.residual_coo&&residual_cursor!=assembly_plan.residual_entries) throw std::logic_error("FSI residual COO contribution count changed");
#endif
}

template<bool Elastic>
void FsiStepAssembly<Elastic>::prepare_action(const std::vector<double>& x) {
    workspace.action_ready=false;
    // Mapped boundary and solid terms also use the frozen nodal trial.
    auto& frozen=options.partial_assembly&&!mesh.general3d?workspace.assembly_state:workspace.action_state;
    expand_into(x,frozen);
    // Dimensional coefficients and directions are uniform even when E varies.
    const auto material=options.partial_assembly && uses_solid_coefficients(f.solid_law)
        ?std::make_shared<const SolidCoefficients>(f.solid_coefficients):nullptr;
    if(options.partial_assembly) for(std::size_t e=0;e<assembly_plan.cells.size();++e) {
        const auto active=assembly_plan.cells[e].active;
        if(active.nodes!=Tet4Topology::nodes) {
            if(fluid_cell[e])on_mapped_volume(active.nodes,[&](auto tag) {
                using T=decltype(tag);
                const auto slot=volumes.offsets[e].flow;
                const auto& d=std::get<MappedBatch<T>>(volumes.batches).flow[slot];
                typename MappedFlow<T>::State state;
                const auto nodes=volume_cell(mesh,e).nodes;
                for(int a=0;a<T::nodes;++a)std::copy_n(frozen.data()+nc*nodes[a],7,state.data()+7*a);
                if(options.action_simd)prepare_mapped_packets(d,state,workspace.mapped_packets<T>(slot,d.high_order));
                else prepare_mapped_action(d,state,workspace.mapped_points<T>(slot,d.high_order));
            });
            workspace.prepared_action_cells+=fluid_cell[e]+solid_cell[e];
            continue;
        }
        const auto nodes=volume_cell(mesh,e).nodes;
        const auto affine=volumes.tet_slot(e);
        if(fluid_cell[e]) {
            Tet4Ale::State<double> state{};
            for(int a=0;a<4;++a) for(int c=0;c<Tet4Ale::components;++c)
                state[Tet4Ale::dof(a,c)]=frozen[Layout::dof(nodes[a],c)];
            workspace.fluid_action_cache[workspace.fluid_cache_slot[e]]=fsi_prepare_action(data[affine],state);
            ++workspace.prepared_action_cells;
        }
        if(solid_cell[e]) {
            Tet4Vector::State<double> state{},dn{};
            for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
                const auto node=nodes[a];
                state[Tet4Vector::dof(a,c)]=frozen[Layout::dof(node,Layout::structure_offset+c)];
                dn[Tet4Vector::dof(a,c)]=reference_d[Tet4Vector::dof(node,c)];
            }
            workspace.solid_action_cache[workspace.solid_cache_slot[e]]=solid_prepare_action(solid_geometry[affine],
                {cell_young(e,f.young),cell_poisson(e),cell_density(e,f.solid_density),solid_dt,cell_law(e),mesh_dt,material.get()},
                state,gradient_reference(e,state,dn),material);
            ++workspace.prepared_action_cells;
        }
    }
    // Pressures, velocities, trace weights and moving-face gradients belong to
    // this frozen Newton state. Only the direction changes between MatMults.
    std::size_t entry=0;
    for(std::size_t i=0;i<reduced.outlets.size();++i) {
        const auto& port=reduced.outlets[i];
        outlet_jacobian_entries(reduced,port,&frozen,mesh_dt,x[port.local],
            1/outlet_stages[i].total_impedance,mesh.rank==mesh.ranks-1,
            [&](PetscInt,PetscInt,double value) {workspace.port_action.at(entry++).value=value;});
    }
    if(entry!=workspace.port_action.size()) throw std::logic_error("FSI action port topology changed");
    workspace.action_ready=true;
}

template<bool Elastic>
void FsiStepAssembly<Elastic>::action_phase(const std::vector<double>& direction,
    Vec output,const std::vector<std::size_t>* cells,bool owned_phase) {
    if(!workspace.action_ready) throw std::logic_error("FSI action requires a current frozen Newton state");
    const auto expand_direction=[&](std::size_t i) {
        const auto map=reduced.slot(i,mesh_dt);
        workspace.action_direction[i]=map.expand(direction);
        if(i%nc<3&&inlet_nodes[i/nc]) workspace.action_direction[i]=0.;
    };
    if(cells&&!owned_phase) {
        for(const auto i:halo_slots) expand_direction(i);
    } else {
        // The partition plan lists ghost-dependent slots in ascending order,
        // including weighted aliases. Only the topology is time independent.
        std::size_t next=0;
        if(owned_phase) for(const auto halo:halo_slots) {
            for(;next<halo;++next) expand_direction(next);
            next=halo+1;
        }
        for(;next<workspace.action_direction.size();++next) expand_direction(next);
    }
    const auto count=cells?cells->size():assembly_plan.cells.size();
    const auto index=[&](std::size_t i){return cells?(*cells)[i]:i;};
    // Batch consecutive scalar contributions without sorting or pre-summing.
    // PETSc sees identical alias order and handles nonlocal rows. Flush before
    // an owned phase returns, even when no halo cells are present.
    constexpr std::size_t capacity=512;
    std::array<PetscInt,capacity> rows;
    std::array<PetscScalar,capacity> values;
    std::size_t used=0;
#ifdef EONSIM_TRACE_JV_ROWS
    // Structural diagnostics only. Keep hash-table overhead out of timing builds.
    PetscInt first=0,last=0;
    EONSIM_PETSC(VecGetOwnershipRange(output,&first,&last));
    std::unordered_set<PetscInt> distinct;
    std::size_t batches=0,entries=0,remote=0,ignored=0,fanout=0,remote_fanout=0;
#endif
    const auto flush=[&] {
        if(!used) return;
#ifdef EONSIM_TRACE_JV_ROWS
        ++batches;
        entries+=used;
        for(std::size_t i=0;i<used;++i) {
            if(rows[i]<0) { ++ignored; continue; }
            distinct.insert(rows[i]);
            if(rows[i]<first||rows[i]>=last) ++remote;
        }
#endif
        EONSIM_PETSC(VecSetValues(output,static_cast<PetscInt>(used),rows.data(),values.data(),ADD_VALUES));
        used=0;
    };
    const auto append=[&](PetscInt row,double value) {
        if(used==capacity) flush();
        rows[used]=row;
        values[used++]=value;
    };
    constexpr auto lanes=ActionLanes::width;
    const std::size_t width=options.action_simd?lanes:1;
    // Active lanes overwrite directions, results and indices. Only the merged
    // response accumulates contributions and needs resetting per cell.
    std::array<std::array<double,FsiCellComponents::max_dofs>,lanes> responses{};
    std::array<Tet4Ale::State<double>,lanes> fluid_directions{},fluid_responses{};
    std::array<Tet4Vector::State<double>,lanes> solid_directions{},solid_responses{};
    std::array<const FsiElementLinearization*,lanes> fluid_caches{};
    std::array<const SolidElementLinearization*,lanes> solid_caches{};
    std::array<std::size_t,lanes> fluid_items{},solid_items{};
    for(std::size_t begin=0;begin<count;begin+=width) {
        const auto batch_count=std::min(width,count-begin);
        std::size_t nf=0,ns=0;
        for(std::size_t item=0;item<batch_count;++item) {
            const auto e=index(begin+item);
            const auto active=assembly_plan.cells[e].active;
            const auto nodes=volume_cell(mesh,e).nodes;
            std::fill_n(responses[item].begin(),active.dofs(),0.);
            if(active.nodes!=Tet4Topology::nodes) {
                mapped_local(e,workspace.action_state,active,responses[item].data(),nullptr,
                             workspace.unmeasured,&workspace.action_direction);
                if(options.partial_assembly)workspace.cached_action_cells+=fluid_cell[e]+solid_cell[e];
                continue;
            }
            const auto affine=volumes.tet_slot(e);
            if(fluid_cell[e]) {
                fluid_items[nf]=item;
                for(int a=0;a<4;++a) for(int c=0;c<Tet4Ale::components;++c)
                    fluid_directions[nf][Tet4Ale::dof(a,c)]=workspace.action_direction[Layout::dof(nodes[a],c)];
                if(options.partial_assembly) fluid_caches[nf]=&workspace.fluid_action_cache[workspace.fluid_cache_slot[e]];
                else {
                    Tet4Ale::State<double> state{};
                    for(int a=0;a<4;++a) for(int c=0;c<Tet4Ale::components;++c)
                        state[Tet4Ale::dof(a,c)]=workspace.action_state[Layout::dof(nodes[a],c)];
                    fluid_responses[nf]=fsi_element_action(data[affine],state,fluid_directions[nf]);
                }
                ++nf;
            }
            if(solid_cell[e]) {
                solid_items[ns]=item;
                for(int a=0;a<4;++a) for(int c=0;c<3;++c)
                    solid_directions[ns][Tet4Vector::dof(a,c)]=workspace.action_direction[Layout::dof(nodes[a],Layout::structure_offset+c)];
                if(options.partial_assembly) solid_caches[ns]=&workspace.solid_action_cache[workspace.solid_cache_slot[e]];
                else {
                    Tet4Vector::State<double> state{},dn{};
                    for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
                        const auto node=nodes[a];
                        state[Tet4Vector::dof(a,c)]=workspace.action_state[Layout::dof(node,Layout::structure_offset+c)];
                        dn[Tet4Vector::dof(a,c)]=reference_d[Tet4Vector::dof(node,c)];
                    }
                    solid_responses[ns]=solid_element_action(solid_geometry[affine],
                        {cell_young(e,f.young),cell_poisson(e),cell_density(e,f.solid_density),solid_dt,cell_law(e),mesh_dt,&f.solid_coefficients},state,solid_directions[ns],
                        gradient_reference(e,state,dn));
                }
                ++ns;
            }
        }
        if(options.partial_assembly) {
            if(options.action_simd) {
                if(nf && fsi_element_action_batch(fluid_caches.data(),fluid_directions.data(),fluid_responses.data(),nf)) {
                    ++workspace.simd_action_batches;
                    workspace.full_action_batches+=nf==lanes;
                }
                if(ns && solid_element_action_batch(solid_caches.data(),solid_directions.data(),solid_responses.data(),ns)) {
                    ++workspace.simd_action_batches;
                    workspace.full_action_batches+=ns==lanes;
                }
            } else {
                for(std::size_t lane=0;lane<nf;++lane) fluid_responses[lane]=fsi_element_action(*fluid_caches[lane],fluid_directions[lane]);
                for(std::size_t lane=0;lane<ns;++lane) solid_responses[lane]=solid_element_action(*solid_caches[lane],solid_directions[lane]);
            }
            workspace.cached_action_cells+=nf+ns;
        }
        for(std::size_t lane=0;lane<nf;++lane) {
            const auto item=fluid_items[lane],e=index(begin+item);
            const auto& cell=assembly_plan.cells[e];
            for(int i=0;i<Tet4Ale::dofs;++i)
                responses[item][cell.active.index(Tet4Ale::node(i),Tet4Ale::component(i))]+=fluid_responses[lane][i];
        }
        for(std::size_t lane=0;lane<ns;++lane) {
            const auto item=solid_items[lane],e=index(begin+item);
            const auto& cell=assembly_plan.cells[e];
            if(!f.domains.wall_supports.empty()) for(std::size_t k=support_offsets[e];k<support_offsets[e+1];++k) {
                const auto support=support_faces[k].face.action(solid_directions[lane],mesh_dt);
                for(int i=0;i<Tet4Vector::dofs;++i) solid_responses[lane][i]+=support[i];
            }
            for(int i=0;i<Tet4Vector::dofs;++i)
                responses[item][cell.active.index(Tet4Vector::node(i),Layout::structure_offset+Tet4Vector::component(i))]+=solid_responses[lane][i];
        }
        // Ordered PETSc insertion stays on the main thread, after all
        // independent lane arithmetic. No shared nodal scatter in SIMD.
        for(std::size_t item=0;item<batch_count;++item) {
            const auto& cell=assembly_plan.cells[index(begin+item)];
            if(assembly_plan.weighted) {
                for(int row=0;row<cell.active.dofs();++row) {
                    const auto slot=cell.offset+row;
#ifdef EONSIM_TRACE_JV_ROWS
                    const auto start=assembly_plan.test_offsets[slot],stop=assembly_plan.test_offsets[slot+1];
                    if(stop-start>1) {
                        ++fanout;
                        for(auto k=start;k<stop;++k) {
                            const auto id=assembly_plan.test_rows[k];
                            if(id>=0&&(id<first||id>=last)) { ++remote_fanout; break; }
                        }
                    }
#endif
                    for(auto k=assembly_plan.test_offsets[slot];k<assembly_plan.test_offsets[slot+1];++k)
                        append(assembly_plan.test_rows[k],assembly_plan.test_weights[k]*responses[item][row]);
                }
            } else {
                static_assert(FsiCellComponents::max_dofs<=capacity);
                const auto nd=cell.active.dofs();
                if(used+nd>capacity) flush();
                std::copy_n(assembly_plan.rows.data()+cell.offset,nd,rows.data()+used);
                std::copy_n(responses[item].data(),nd,values.data()+used);
                used+=nd;
            }
        }
    }
    // Port scalars/current face geometry may depend on ghosts even if
    // their adjacent volume cells are owned. Contribute exactly once.
    if(!owned_phase) {
        for(const auto& entry:workspace.port_action)
            append(entry.row,entry.value*direction[entry.local_column]);
        if(!Elastic&&mesh.rank==mesh.ranks-1) {
            const double slope=f.mass/solid_dt+f.damping+mesh_dt*f.stiffness;
            append(reduced.body,slope*direction[reduced.body_local]);
        }
    }
    flush();
#ifdef EONSIM_TRACE_JV_ROWS
    const auto slots=!cells?workspace.action_direction.size():
        (owned_phase?workspace.action_direction.size()-halo_slots.size():halo_slots.size());
    std::fprintf(stderr,"jv_rows rank=%d phase=%s cells=%zu slots=%zu batches=%zu entries=%zu "
        "ignored=%zu distinct=%zu remote=%zu fanout_slots=%zu remote_fanout_slots=%zu bytes=%zu\n",
        static_cast<int>(mesh.rank),!cells?"sync":(owned_phase?"owned":"halo"),count,slots,batches,
        entries,ignored,distinct.size(),remote,fanout,remote_fanout,entries*(sizeof(PetscInt)+sizeof(PetscScalar)));
#endif
}

template<bool Elastic>
std::array<double,3> FsiStepAssembly<Elastic>::verify_projected_action(MPI_Comm comm,const std::vector<double>& x,const std::string& field) {
    if(!mesh.reference_projection||!options.matrix_free)throw std::runtime_error("Projected action verification requires reference projection and exact matrix-free mode");
    const auto& l=reduced.algebra;constexpr double epsilon=1e-6;
    std::vector<double> direction(x.size()),plus=x,minus=x;
    // Select owned independent representatives, then refresh their ghost values.
    // A trace direction perturbs structure unknowns and reaches the slave fluid/ALE
    // only through the same weighted trial map used by Newton.
    if(field=="all") {
        for(std::size_t i=0;i<x.size();++i)direction[i]=std::sin(.37*(l.local_to_global[i]+1.));
    } else {
        const bool trace=field=="interface";
        for(const auto row:l.fields.at(trace?"structure":field)) {
            const auto local=row-l.begin;
            if(!trace||l.owned_interface.at(local))direction.at(local)=std::sin(.37*(row+1.));
        }
        const auto ghost_count=static_cast<PetscInt>(x.size())-l.owned;
        PetscOwner<Vec,VecDestroy> v;
        EONSIM_PETSC(VecCreateGhostWithArray(comm,l.owned,l.global,ghost_count,
            ghost_count?l.local_to_global.data()+l.owned:nullptr,direction.data(),v.put()));
        EONSIM_PETSC(VecGhostUpdateBegin(v.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecGhostUpdateEnd(v.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscReal norm=0;
        EONSIM_PETSC(VecNorm(v.get(),NORM_INFINITY,&norm));
        if(norm==0.)return {0.,0.,0.};
    }
    for(std::size_t i=0;i<x.size();++i){plus[i]+=epsilon*direction[i];minus[i]-=epsilon*direction[i];}
    const auto state=expand(x),p=expand(plus),m=expand(minus);
    std::vector<double> physical_direction(state.size());
    for(std::size_t i=0;i<state.size();++i)physical_direction[i]=reduced.slot(i,mesh_dt).expand(direction);
    PetscOwner<Vec,VecDestroy> action,assembled,finite_difference;
    EONSIM_PETSC(VecCreateMPI(comm,l.owned,l.global,action.put()));EONSIM_PETSC(VecDuplicate(action.get(),assembled.put()));EONSIM_PETSC(VecDuplicate(action.get(),finite_difference.put()));
    EONSIM_PETSC(VecSet(action.get(),0.));EONSIM_PETSC(VecSet(assembled.get(),0.));EONSIM_PETSC(VecSet(finite_difference.get(),0.));
    int bad=0,any=0;
    try {
        prepare_action(x);action_phase(direction,action.get(),nullptr,false);
        std::vector<double> r,j,rp,rm,unused;
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            const auto& cell=assembly_plan.cells[e];const auto active=cell.active;const int nd=active.dofs();
            // The reference is the exact Jacobian, including fluid/ALE
            // columns deliberately absent from the reduced preconditioner.
            local_residual(e,state,true,active,r,j,workspace.unmeasured,true);
            local_residual(e,p,false,active,rp,unused,workspace.unmeasured);local_residual(e,m,false,active,rm,unused,workspace.unmeasured);
            for(int row=0;row<nd;++row) {
                double product=0;
                for(int col=0;col<nd;++col)product+=j[nd*row+col]*physical_direction[nc*mesh.cells[e].nodes[col/active.count]+active.first+col%active.count];
                assembly_plan.maps[cell.offset+row].test([&](PetscInt id,double weight) {
                    EONSIM_PETSC(VecSetValue(assembled.get(),id,weight*product,ADD_VALUES));
                    EONSIM_PETSC(VecSetValue(finite_difference.get(),id,weight*(rp[row]-rm[row])/(2*epsilon),ADD_VALUES));
                });
            }
        }
    } catch(const std::exception&){bad=1;}
    collective::check(comm,MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm));
    if(any)throw std::runtime_error("Projected action verification local evaluation failed");
    for(Vec v:{action.get(),assembled.get(),finite_difference.get()}){EONSIM_PETSC(VecAssemblyBegin(v));EONSIM_PETSC(VecAssemblyEnd(v));}
    double norm=0,dense=0,fd=0;EONSIM_PETSC(VecNorm(action.get(),NORM_2,&norm));
    EONSIM_PETSC(VecAXPY(assembled.get(),-1.,action.get()));EONSIM_PETSC(VecNorm(assembled.get(),NORM_2,&dense));
    EONSIM_PETSC(VecAXPY(finite_difference.get(),-1.,action.get()));EONSIM_PETSC(VecNorm(finite_difference.get(),NORM_2,&fd));
    dense/=std::max(norm,1e-30);fd/=std::max(norm,1e-30);
    if(!std::isfinite(norm)||!std::isfinite(dense)||!std::isfinite(fd)||norm<=0||dense>1e-11||fd>5e-7)throw std::runtime_error("Projected global action differs from assembled tangent or central residual difference");
    return {norm,dense,fd};
}

template struct FsiStepAssembly<false>;
template struct FsiStepAssembly<true>;

} // namespace eonsim::fsi_detail
