#include "eonsim/fluid_residual.hpp"
#include "assembly.hpp"
#include "mapped_assembly.hpp"
#include "gpu_volume_data.hpp"

namespace eonsim::fsi_detail {
void FsiVolumeStorage::reserve(const MeshPartition& mesh,const FsiConfig& f) {
    if(!mesh.general3d)return;
    offsets.resize(mesh.cells3.size());
    const bool dual=!f.domains.solid_mesh.empty();
    std::array<std::size_t,9> flow{},solid{};
    for(const auto& c:mesh.cells3) {
        if(!dual||c.physical_tag==f.domains.fluid_region)++flow.at(c.vertices);
        if(f.elastic&&(!dual||c.physical_tag==f.domains.solid_region))++solid.at(c.vertices);
    }
    for(int n:{5,6,8})on_mapped_volume(n,[&](auto tag) {
        auto& batch=std::get<MappedBatch<decltype(tag)>>(batches);
        batch.flow.reserve(flow[n]);batch.solid.reserve(solid[n]);
        if(f.solid_law==SolidLaw::linear)batch.linear.reserve(solid[n]);
    });
}

void FsiVolumeStorage::add(std::size_t e,const MeshPartition& mesh,const FsiConfig& f,bool fluid,bool solid,
    const Space3::Tensor<double>& diffusion,double mean_volume,bool high_order,
    unsigned pressure_faces,unsigned backflow_faces) {
    const auto cell=volume_cell(mesh,e);
    on_mapped_volume(cell.nodes.size(),[&](auto tag) {
        using T=decltype(tag);
        auto& batch=std::get<MappedBatch<T>>(batches);
        offsets[e]={batch.flow.size(),batch.solid.size()};
        std::array<Point,T::nodes> xyz;
        for(int a=0;a<T::nodes;++a)xyz[a]=mesh.nodes[cell.nodes[a]].position;
        if(fluid) {
            batch.flow.emplace_back(xyz,diffusion,mean_volume,f.mesh_diffusion_power.value_or(0.),high_order);
            auto& d=batch.flow.back();
            d.pressure_faces=pressure_faces;
            d.backflow_faces=backflow_faces;
            d.backflow=f.backflow_stabilization;
        }
        if(solid) {
            if(f.domains.solid_mesh.empty()) {
                const auto logical=xyz;
                for(int a=0;a<T::nodes;++a) {
                    xyz[a]=logical[reflected_vertex(T::nodes,a)];
                    xyz[a][0]=1.+f.thickness*(1.-xyz[a][0]);
                }
            }
            batch.solid.emplace_back(xyz);
            if(f.solid_law==SolidLaw::linear) {
                const SolidParameters unit{1.,f.poisson,1.,0.};
                batch.linear.push_back(solid_element<T>(batch.solid.back(),unit,{},{},{},true).tangent);
            }
        }
    });
}

void FsiVolumeStorage::prepare_elasticity(std::size_t e,VolumeView cell,int nc,
        const std::vector<double>& physical,double poisson) {
    on_mapped_volume(cell.nodes.size(),[&](auto tag) {
        using T=decltype(tag);
        auto& d=std::get<MappedBatch<T>>(batches).flow[offsets[e].flow];
        typename MappedFlow<T>::VectorState accepted{};
        for(int a=0;a<T::nodes;++a)for(int k=0;k<3;++k)
            accepted[3*a+k]=physical[nc*cell.nodes[a]+4+k];
        d.prepare_elasticity(accepted,poisson);
    });
}

void FsiVolumeStorage::prepare_step(std::size_t e,const MeshPartition& mesh,const FsiConfig& f,int nc,
        const std::vector<bool>& interface,const std::vector<double>& reference,const std::vector<double>& physical,
        double mesh_dt,double interior_mesh_dt,double integration_dt,double stabilization_dt,
        double dt,double pressure) {
    const auto cell=volume_cell(mesh,e);
    on_mapped_volume(cell.nodes.size(),[&](auto tag) {
        using T=decltype(tag);
        auto& d=std::get<MappedBatch<T>>(batches).flow[offsets[e].flow];
        d.fluid={f.density,f.viscosity,integration_dt,0.,true,f.grad_div_viscosity,f.rheology.variable_ptr()};
        d.metric_dt=f.regular_tet_stabilization?stabilization_dt:0.;
        d.grad_div_dt=f.svfsi_grad_div?dt:0.;
        d.vms=f.residual_vms;
        d.pressure=pressure;
        for(int a=0;a<T::nodes;++a) {
            const auto n=cell.nodes[a];
            d.inverse_mesh_dt[a]=1./(interface[n]?mesh_dt:interior_mesh_dt);
            for(int k=0;k<3;++k) {
                d.old_velocity[a][k]=reference[nc*n+k];
                d.old_mesh[a][k]=reference[nc*n+4+k];
            }
        }
        if(!f.regular_tet_stabilization) {
            if(f.stabilization_tau)d.fluid.tau=*f.stabilization_tau;
            else {
                // Fixed on this attempt. Resolve the thin radial direction
                // with the reference inverse metric, not a cube-root length.
                const auto& G=d.reference.metric;
                double speed=0;
                for(auto n:cell.nodes)for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                    speed+=physical[nc*n+i]*G[i][j]*physical[nc*n+j];
                const double mu=fluid_detail::lagged_ale_viscosity<T>(d.fluid,d.reference.coordinates,cell.nodes,physical,nc);
                const double visc=4.*mu*(G[0][0]+G[1][1]+G[2][2]);
                d.fluid.tau=1./std::sqrt(4.*f.density*f.density*(1./(stabilization_dt*stabilization_dt)
                    +std::max(speed,0.)/T::nodes)+visc*visc);
            }
        }
    });
}

MappedWall::MappedWall(const MeshPartition& mesh,VolumeView cell,int f,const WallSupport& p)
    :stiffness(p.stiffness),damping(p.damping) {
    const auto& top=cell_topology3d(cell.nodes.size());
    count=top.face_vertices[f];nodes=top.face_nodes[f];
    std::array<Point,4> x{};
    for(int a=0;a<count;++a)x[a]=mesh.nodes[cell.nodes[nodes[a]]].position;
    surface_rule(count,x,[&](const SurfaceSample& q) {
        const double area=q.measure();
        for(int a=0;a<count;++a)for(int b=0;b<count;++b) {
            const double m=q.weight*area*q.value[a]*q.value[b];
            for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
                const double projector=p.normal_only?q.area[i]*q.area[j]/(area*area):double(i==j);
                matrix[12*(3*a+i)+3*b+j]+=m*projector;
            }
        }
    });
}
WallSupportBalance MappedWall::apply(const double* d,const double* v,double dt,double* result,double* tangent,
                                    int stride,int offset,int vertices,const double* direction) const {
    WallSupportBalance out;
    for(int a=0;a<count;++a)for(int i=0;i<3;++i) {
        const int row=3*nodes[a]+i,r=stride*nodes[a]+offset+i;
        for(int b=0;b<count;++b)for(int j=0;j<3;++j) {
            const int col=3*nodes[b]+j,c=stride*nodes[b]+offset+j;
            const double m=matrix[12*(3*a+i)+3*b+j];
            const double slope=m*(dt*stiffness+damping);
            if(direction) {result[r]+=slope*direction[col];continue;}
            const double u=d[col]+dt*v[col];
            const double force=m*(stiffness*u+damping*v[col]);
            if(result) {
                result[r]+=force;
                if(tangent)tangent[r*stride*vertices+c]+=slope;
            } else {
                out.spring_energy+=.5*m*stiffness*(d[row]+dt*v[row])*u;
                out.dissipation+=m*damping*v[row]*v[col];
                out.power_on_wall-=v[row]*force;
            }
        }
    }
    return out;
}

template<bool Elastic>
void FsiStepAssembly<Elastic>::mapped_local(std::size_t e,const std::vector<double>& full,FsiCellComponents active,
        double* result,double* tangent,const FsiAssemblyEvents& log,const std::vector<double>* direction,
        const FsiStageParameters* parameters,const VolumeResult* volume) const {
    const auto cell=volume_cell(mesh,e);
    on_mapped_volume(active.nodes,[&](auto tag) {
        using T=decltype(tag);
        const auto& batch=std::get<MappedBatch<T>>(volumes.batches);
        const auto off=volumes.offsets[e];
        if(fluid_cell[e])measured(tangent?log.fluid_ale_tangent:log.fluid_residual,[&] {
            const auto& d=batch.flow[off.flow];
            typename MappedFlow<T>::State state,inc;
            // Interior packet actions already hold all state-dependent factors.
            // Boundary loads still need the current ALE coordinates and velocity.
            const bool need_state=volume||tangent||!direction||!options.action_simd||d.pressure_faces||d.backflow_faces;
            for(int a=0;a<T::nodes;++a) {
                const int n=cell.nodes[a];
                if(need_state)std::copy_n(full.data()+nc*n,7,state.data()+7*a);
                if(direction)std::copy_n(direction->data()+nc*n,7,inc.data()+7*a);
            }
            if(parameters)throw std::runtime_error("Mapped FSI does not support stage parameter observers");
            if(volume)finish_mapped_volume<T>(d,state,active.count,result,tangent,
                                              volume->mapped_residual,volume->mapped_tangent);
            else if(tangent&&options.reduced_pc)
                mapped_flow_preconditioner<T>(d,state,active.count,result,tangent);
            else if(direction&&options.action_simd) {
                apply_mapped_packets(d,state,active.count,result,inc,workspace.mapped_packets<T>(off.flow,d.high_order));
                workspace.mapped_action_packets+=MappedActionPacket<T>::count(d.high_order);
            } else if(direction&&options.partial_assembly)
                apply_mapped_action(d,state,active.count,result,inc,workspace.mapped_points<T>(off.flow,d.high_order));
            else mapped_flow_element<T>(d,state,active.count,result,options.finite_difference?nullptr:tangent,direction?&inc:nullptr);
            if(tangent&&options.finite_difference)mapped_flow_difference<T>(d,state,active.count,tangent);
        });
        if constexpr(Elastic)if(solid_cell[e])measured(tangent?log.solid_tangent:log.solid_residual,[&] {
            const bool mirror=f.domains.solid_mesh.empty();
            const auto local=[&](int a){return mirror?reflected_vertex(T::nodes,a):a;};
            const auto index=[&](int i){return active.index(local(i/3),Layout::structure_offset+i%3);};
            const auto& g=batch.solid[off.solid];
            const SolidParameters p{cell_young(e,parameters?parameters->young:f.young),cell_poisson(e),
                cell_density(e,parameters?parameters->solid_density:f.solid_density),solid_dt,cell_law(e),mesh_dt,&f.solid_coefficients};
            using Vector=solid_detail::State<T>;
            Vector vs{},vn{},dn{},inc{};
            constexpr int size=3*T::nodes;
            for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i) {
                const int n=cell.nodes[local(a)],slot=Layout::dof(n,Layout::structure_offset+i);
                vs[3*a+i]=full[slot];
                dn[3*a+i]=reference_d[3*n+i];
                vn[3*a+i]=reference_physical[slot];
                if(direction)inc[3*a+i]=(*direction)[slot];
            }
            // The cached unit stiffness uses the global Poisson ratio and exists only for a linear default.
            if(p.law==SolidLaw::linear&&f.solid_law==SolidLaw::linear&&p.poisson==f.poisson) {
                const auto& stiffness=batch.linear[off.solid];
                const double chain=p.young*mesh_dt,mass_scale=p.density/solid_dt;
                Vector u{};
                for(int i=0;i<size;++i)u[i]=direction?mesh_dt*inc[i]:dn[i]+mesh_dt*vs[i];
                for(int i=0;i<size;++i) {
                    double r=0;
                    for(int j=0;j<size;++j)r+=stiffness[i*size+j]*u[j];
                    const int row=index(i);
                    result[row]+=p.young*r;
                    if(tangent)for(int j=0;j<size;++j)
                        tangent[row*active.dofs()+index(j)]+=chain*stiffness[i*size+j];
                    for(int b=0;b<T::nodes;++b) {
                        const int j=3*b+i%3;
                        const double mass=mass_scale*g.mass(i/3,b);
                        result[row]+=mass*(direction?inc[j]:vs[j]-vn[j]);
                        if(tangent)tangent[row*active.dofs()+index(j)]+=mass;
                    }
                }
            } else {
                auto reference=dn;
                if(maps.alpha_step&&(is_split_nhk(p.law)||is_passive_solid(p.law))) {
                    const auto& old=accepted_state;
                    for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i) {
                        const int n=cell.nodes[local(a)],n0=cell.nodes[local(0)];
                        reference[3*a+i]=maps.solid_map.relative_displacement_reference(
                            old.solid_d[3*n+i],old.physical[nc*n+7+i],old.solid_acceleration[3*n+i],
                            old.solid_d[3*n0+i],old.physical[nc*n0+7+i],old.solid_acceleration[3*n0+i],vs[i]);
                    }
                }
                if(direction) {
                    const auto action=solid_element_action<T>(g,p,vs,inc,reference);
                    for(int i=0;i<size;++i)result[index(i)]+=action[i];
                } else if(tangent) {
                    const auto sr=solid_detail::evaluate<T,true>(g,p,vs,reference,vn);
                    for(int i=0;i<size;++i) {
                        result[index(i)]+=sr.residual[i];
                        for(int j=0;j<size;++j)tangent[index(i)*active.dofs()+index(j)]+=sr.tangent[i*size+j];
                    }
                } else {
                    const auto sr=solid_detail::evaluate<T,false>(g,p,vs,reference,vn);
                    for(int i=0;i<size;++i)result[index(i)]+=sr.residual[i];
                }
            }
            if(!f.domains.wall_supports.empty())
                for(auto i=support_offsets[e];i<support_offsets[e+1];++i)
                    support_faces[i].mapped->apply(dn.data(),vs.data(),mesh_dt,result,tangent,active.count,
                        Layout::structure_offset-active.first,T::nodes,direction?inc.data():nullptr);
            for(int i=0;i<size;++i)if(!std::isfinite(result[index(i)]))throw StepRejected("Nonfinite mapped FSI solid residual");
        });
    });
}
template void FsiStepAssembly<true>::mapped_local(std::size_t,const std::vector<double>&,FsiCellComponents,
    double*,double*,const FsiAssemblyEvents&,const std::vector<double>*,const FsiStageParameters*,const VolumeResult*) const;
template void FsiStepAssembly<false>::mapped_local(std::size_t,const std::vector<double>&,FsiCellComponents,
    double*,double*,const FsiAssemblyEvents&,const std::vector<double>*,const FsiStageParameters*,const VolumeResult*) const;
} // namespace eonsim::fsi_detail
