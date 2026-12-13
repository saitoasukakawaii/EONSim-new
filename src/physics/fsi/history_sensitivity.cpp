#include "assembly.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::fsi_detail {
namespace {
using Stage=FsiStepAssembly<true>;
using Layout=Stage::Layout;
using V=PetscOwner<Vec,VecDestroy>;
using M=PetscOwner<Mat,MatDestroy>;
using Stencil=std::vector<std::pair<PetscInt,double>>;
constexpr int width=38,disp=10,fluid_rate=13,mesh_velocity=16,mesh_acceleration=19,solid_acceleration=22,older=25,older_d=35;
void add(Stencil& a,const Stencil& b,double factor=1){
    if(factor!=0)for(const auto& [i,w]:b)if(w!=0)a.emplace_back(i,factor*w);
}
Stencil scale(Stencil a,double factor){for(auto& t:a)t.second*=factor;return a;}
struct Map {
    const Stage& a;
    const FsiHistoryInputs& in;
    PetscInt node(std::size_t n,int c)const{return static_cast<PetscInt>(width*a.mesh.algebra_ids[n]+c);}
    PetscInt port(std::size_t i,int c)const{return static_cast<PetscInt>(width*a.mesh.global_nodes+3*i+c);}
    Stencil one(std::size_t n,int c)const{return {{node(n,c),1}};}
    Stencil previous(std::size_t n,int c,int old)const{
        double w=in.derivative.older_weight;Stencil out{{node(n,c),1+w}};if(w!=0)out.emplace_back(node(n,old),-w);return out;
    }
    Stencil disp_reference(std::size_t n,int d,int v,int acc,const AlphaStep& m)const{
        return {{node(n,d),1},{node(n,v),m.h*(m.p.alpha_f-m.p.beta/m.p.gamma)},
            {node(n,acc),m.p.alpha_f*m.h*m.h*(.5-m.p.beta/m.p.gamma)}};
    }
    Stencil refd(std::size_t n,int c)const{
        return a.maps.alpha_step?disp_reference(n,disp+c,Layout::structure_offset+c,solid_acceleration+c,a.maps.solid_map):
            previous(n,disp+c,older_d+c);
    }
    Stencil refphys(std::size_t n,int c)const{
        if(!a.maps.alpha_step)return previous(n,c,older+c);
        if(c==Layout::pressure)return one(n,c);
        if(c>=Layout::mesh_offset&&c<Layout::structure_offset){
            int k=c-Layout::mesh_offset;
            return disp_reference(n,c,mesh_velocity+k,mesh_acceleration+k,
                a.reduced.interface_nodes[n]?a.maps.solid_map:a.maps.interior_mesh_map);
        }
        const bool solid=c>=Layout::structure_offset;
        const auto& m=solid?a.maps.solid_map:a.maps.fluid_map;
        return {{node(n,c),1},{node(n,solid?solid_acceleration+c-Layout::structure_offset:fluid_rate+c),
            m.p.alpha_f*m.h*(1-m.p.gamma/m.p.alpha_m)}};
    }
    Stencil q(std::size_t n,int c)const{
        Stencil out;if(c<3&&a.inlet_nodes[n])return out;
        a.reduced.slot(Layout::dof(n,c),a.mesh_dt).trial([&](PetscInt i,double w){out.emplace_back(i,w);});return out;
    }
    Stencil hist(std::size_t n,int c)const{
        return a.reduced.is_mesh_trace(Layout::dof(n,c))?refd(n,c-Layout::mesh_offset):Stencil{};
    }
};
struct Pair {Stencil q,h;};
Pair times(Pair p,double f){p.q=scale(std::move(p.q),f);p.h=scale(std::move(p.h),f);return p;}
void add(Pair& p,const Pair& q,double f=1){add(p.q,q.q,f);add(p.h,q.h,f);}
void put(Mat m,PetscInt row,const Stencil& s,double factor=1){
    if(factor==0)return;for(const auto& [i,w]:s)if(w!=0)EONSIM_PETSC(MatSetValue(m,row,i,factor*w,ADD_VALUES));
}
void create(MPI_Comm comm,Vec rows,Vec cols,M& m){
    PetscInt nr,nc,R,C;EONSIM_PETSC(VecGetLocalSize(rows,&nr));EONSIM_PETSC(VecGetLocalSize(cols,&nc));EONSIM_PETSC(VecGetSize(rows,&R));EONSIM_PETSC(VecGetSize(cols,&C));
    EONSIM_PETSC(MatCreateAIJ(comm,nr,nc,R,C,std::min<PetscInt>(64,nc),nullptr,std::min<PetscInt>(64,C-nc),nullptr,m.put()));
    EONSIM_PETSC(MatSetOption(m.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));EONSIM_PETSC(MatSetOption(m.get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_TRUE));
}
void finish(Mat m){EONSIM_PETSC(MatAssemblyBegin(m,MAT_FINAL_ASSEMBLY));EONSIM_PETSC(MatAssemblyEnd(m,MAT_FINAL_ASSEMBLY));}
void pack_history(const Stage& a,const FsiHistoryInputs& in,bool after,Vec v){
    const auto& s=a.accepted_state;const auto& t=in.trial;
    const auto& phys=after?in.endpoint_physical:s.physical;
    const auto& d=after?t.next_solid:s.solid_d;
    const auto& fr=after?t.next_fluid_rate:s.fluid_rate;
    const auto& mv=after?t.next_mesh_velocity:s.mesh_velocity;
    const auto& ma=after?t.next_mesh_acceleration:s.mesh_acceleration;
    const auto& sa=after?t.next_solid_acceleration:s.solid_acceleration;
    const auto& op=after?s.physical:s.physical_history.previous;
    const auto& od=after?s.solid_d:s.displacement_history.previous;
    const auto& ports=after?in.endpoint_outlets:s.outlet_state;
    PetscScalar* x=nullptr;EONSIM_PETSC(VecGetArray(v,&x));
    for(std::size_t n=0;n<a.mesh.owned_nodes;++n){
        auto* dst=x+width*n;std::fill_n(dst,width,0.);
        for(int c=0;c<10;++c)dst[c]=phys[Layout::dof(n,c)];
        for(int c=0;c<3;++c){auto k=Tet4Vector::dof(n,c);dst[disp+c]=d[k];
            if(t.alpha){dst[fluid_rate+c]=fr[k];dst[mesh_velocity+c]=mv[k];dst[mesh_acceleration+c]=ma[k];dst[solid_acceleration+c]=sa[k];}
            if(t.bdf2)dst[older_d+c]=od[k];}
        if(t.bdf2)for(int c=0;c<10;++c)dst[older+c]=op[Layout::dof(n,c)];
    }
    if(a.mesh.rank==a.mesh.ranks-1){
        auto* dst=x+width*a.mesh.owned_nodes;for(const auto& p:ports){*dst++=p.capacitor;*dst++=p.previous;*dst++=p.rate;}
    }
    EONSIM_PETSC(VecRestoreArray(v,&x));
}
struct PortDerivatives {double q[5]{},pc[5]{},rate[5]{};};
// columns Rp,Rd,C, reference, stage outlet pressure. Same eliminated
// capacitor equation as native RcrStage, with stable rate representation.
PortDerivatives port_partials(const RcrOutlet& p,double ref,double pb,double dt,double evaluation_time){
    long double rp=p.proximal_resistance,rd=p.distal_resistance,c=p.compliance,h=dt,pd=p.distal_pressure_at(evaluation_time);
    long double den=rd*c+h,a=h/den,zc=rd*a,z=rp+zc,offset=(1-a)*ref+a*pd,q=(pb-offset)/z,rate=(pd-ref+rd*q)/den;
    PortDerivatives out;
    for(int j=0;j<5;++j){
        long double drp=j==0,drd=j==1,dc=j==2,dref=j==3,dp=j==4;
        long double dd=c*drd+rd*dc,da=-a*dd/den,dzc=a*drd+rd*da,doff=(1-a)*dref+(pd-ref)*da;
        long double dq=(dp-doff-q*(drp+dzc))/z;
        out.q[j]=dq;out.pc[j]=doff+dzc*q+zc*dq;out.rate[j]=(-dref+drd*q+rd*dq-rate*dd)/den;
    }return out;
}
}
void observe_history_linearization(MPI_Comm comm,const Stage& a,const std::vector<double>& x,
        const FsiHistoryInputs& in,FsiStageLinearizationView view,const FsiStageObserver& observer){
    const Map map{a,in};
    const auto& l=a.reduced.algebra;const auto& f=a.f;const auto& old=a.accepted_state;
    const auto np=f.domains.rcr_outlets.size();const PetscInt extra=static_cast<PetscInt>(3*np);
    const bool owns=a.mesh.rank==a.mesh.ranks-1;
    V before,after,parameters;
    const PetscInt local=static_cast<PetscInt>(width*a.mesh.owned_nodes)+(owns?extra:0),global=static_cast<PetscInt>(width*a.mesh.global_nodes)+extra;
    EONSIM_PETSC(VecCreateMPI(comm,local,global,before.put()));EONSIM_PETSC(VecDuplicate(before.get(),after.put()));
    EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,3+extra,parameters.put()));
    M B,P,C,D,Q;create(comm,view.stage,before.get(),B);create(comm,view.stage,parameters.get(),P);
    create(comm,before.get(),view.stage,C);create(comm,before.get(),before.get(),D);create(comm,before.get(),parameters.get(),Q);
    std::vector<std::string> names;
    collective::local_stage(comm,"FSI exact history/endpoint assembly",[&]{
        names={"young","solid_density","pressure"};
        for(const auto& outlet:f.domains.rcr_outlets)for(const char* key:{"Rp","Rd","C"})names.push_back(std::string("rcr_")+std::to_string(outlet.tag)+"_"+key);
        pack_history(a,in,false,before.get());pack_history(a,in,true,after.get());
        for(int p=0;p<3;++p){const PetscScalar* v=nullptr;EONSIM_PETSC(VecGetArrayRead(view.parameter_columns[p],&v));
            for(PetscInt i=0;i<l.owned;++i)if(v[i]!=0)EONSIM_PETSC(MatSetValue(P.get(),l.begin+i,p,v[i],ADD_VALUES));EONSIM_PETSC(VecRestoreArrayRead(view.parameter_columns[p],&v));}
        const auto full=a.expand(x);std::vector<double> r,j;
        for(std::size_t e=0;e<a.mesh.cells.size();++e){
            const auto& nodes=a.mesh.cells[e].nodes;const auto active=a.assembly_plan.cells[e].active;int nd=active.dofs();
            a.local_residual(e,full,true,active,r,j,a.workspace.unmeasured,true);
            std::vector<Stencil> rows(nd);
            // History-dependent affine lifting of the stage unknown.
            for(int row=0;row<nd;++row)for(int col=0;col<nd;++col)
                add(rows[row],map.hist(nodes[col/active.count],active.first+col%active.count),j[nd*row+col]);
            if(a.fluid_cell[e]){
                Tet4Ale::State<double> u{};for(int i=0;i<4;++i)for(int c=0;c<7;++c)u[Tet4Ale::dof(i,c)]=full[Layout::dof(nodes[i],c)];
                auto partial=fsi_element_history(a.data[e],u);
                const double cell_h=std::cbrt(Tet4Topology::jacobian_scale*a.data[e].reference_geometry.volume);
                const double coeff=-4*std::pow(a.data[e].fluid.tau,3)*f.density*f.density* Tet4Topology::mean_weight/(cell_h*cell_h);
                for(int i=0;i<Tet4Ale::dofs;++i){
                    auto& row=rows[active.index(Tet4Ale::node(i),Tet4Ale::component(i))];
                    for(int k=0;k<4;++k)for(int c=0;c<3;++c){
                        int grid=Layout::mesh_offset+c;
                        add(row,map.refphys(nodes[k],c),partial.reference[Tet4Ale::matrix(i,Tet4Ale::dof(k,c))]);
                        add(row,map.refphys(nodes[k],grid),partial.reference[Tet4Ale::matrix(i,Tet4Ale::dof(k,grid))]);
                        add(row,map.one(nodes[k],grid),partial.accepted_mesh[Tet4Ale::matrix(i,Tet4Ale::dof(k,grid))]);
                        if(!f.regular_tet_stabilization&&!f.stabilization_tau)
                            add(row,map.one(nodes[k],c),partial.tau[i]*coeff*old.physical[Layout::dof(nodes[k],c)]);
                    }
                }
            }
            if(a.solid_cell[e]){
                Tet4Vector::State<double> vs{},dn{},vn{};
                for(int i=0;i<4;++i)for(int c=0;c<3;++c){auto k=Tet4Vector::dof(i,c),n=nodes[i];
                    vs[k]=full[Layout::dof(n,Layout::structure_offset+c)];dn[k]=a.reference_d[Tet4Vector::dof(n,c)];vn[k]=a.reference_physical[Layout::dof(n,Layout::structure_offset+c)];}
                const auto& g=a.solid_geometry[e];auto s=solid_element(g,{f.young,f.poisson,f.solid_density,a.solid_dt,f.solid_law,a.mesh_dt},vs,a.gradient_reference(e,vs,dn),vn,true);
                for(int i=0;i<12;++i)for(int k=0;k<12;++k){
                    double mass=i%3==k%3?f.solid_density*g.volume*Tet4Topology::mass_weight(i/3,k/3)/a.solid_dt:0;
                    auto& row=rows[active.index(i/3,Layout::structure_offset+i%3)];
                    add(row,map.refd(nodes[k/3],k%3),(s.tangent[Tet4Vector::matrix(i,k)]-mass)/a.mesh_dt);
                    add(row,map.refphys(nodes[k/3],Layout::structure_offset+k%3),-mass);
                }
                if(!a.support_offsets.empty())for(std::size_t k=a.support_offsets.at(e);k<a.support_offsets.at(e+1);++k){
                    const auto& face=a.support_faces[k].face;
                    for(int i=0;i<3;++i)for(int j=0;j<3;++j)for(int c=0;c<3;++c)for(int d=0;d<3;++d){
                        double v=face.geometry.area*Tri3Topology::mass_weight(i,j)*face.stiffness*face.geometry.normal[c]*face.geometry.normal[d];
                        add(rows[active.index(face.nodes[i],Layout::structure_offset+c)],map.refd(nodes[face.nodes[j]],d),v);
                    }
                }
            }
            for(int row=0;row<nd;++row)a.reduced.slot(Layout::dof(nodes[row/active.count],active.first+row%active.count),a.mesh_dt)
                .test([&](PetscInt id,double w){put(B.get(),id,rows[row],w);});
        }
        auto publish=[&](PetscInt row,const Pair& v){put(C.get(),row,v.q);put(D.get(),row,v.h);};
        const bool alpha=a.maps.alpha_step;const double af=alpha?a.maps.fluid_map.p.alpha_f:1.;
        for(std::size_t n=0;n<a.mesh.owned_nodes;++n){
            auto stage=[&](int c){return Pair{map.q(n,c),map.hist(n,c)};};
            auto accepted=[&](int c){return Pair{{},map.one(n,c)};};
            auto rate=[&](const Pair& v,int old_v,int old_rate,const AlphaStep& m){
                const double k=alpha?1/(m.p.alpha_f*m.p.gamma*m.h):1/m.h;
                auto out=times(v,k);add(out,accepted(old_v),-k);
                if(alpha)add(out,accepted(old_rate),-(1-m.p.gamma)/m.p.gamma);return out;
            };
            for(int c=0;c<10;++c){auto out=times(stage(c),1/af);if(alpha)add(out,accepted(c),1-1/af);publish(map.node(n,c),out);}
            for(int c=0;c<3;++c){
                auto d=times(stage(Layout::structure_offset+c),a.mesh_dt/af);
                add(d.h,map.refd(n,c),1/af);if(alpha)add(d,accepted(disp+c),1-1/af);publish(map.node(n,disp+c),d);
                if(in.trial.alpha){
                    publish(map.node(n,fluid_rate+c),rate(stage(c),c,fluid_rate+c,a.maps.fluid_map));
                    publish(map.node(n,solid_acceleration+c),rate(stage(Layout::structure_offset+c),Layout::structure_offset+c,solid_acceleration+c,a.maps.solid_map));
                    const bool interface=a.reduced.interface_nodes[n];
                    auto w=interface?stage(Layout::structure_offset+c):times(stage(Layout::mesh_offset+c),1/a.maps.interior_mesh_dt);
                    if(!interface)add(w.h,map.refphys(n,Layout::mesh_offset+c),-1/a.maps.interior_mesh_dt);
                    const auto& gm=interface?a.maps.solid_map:a.maps.interior_mesh_map;
                    auto v=times(w,alpha?1/gm.p.alpha_f:1.);
                    if(alpha)add(v,accepted(mesh_velocity+c),1-1/gm.p.alpha_f);
                    publish(map.node(n,mesh_velocity+c),v);publish(map.node(n,mesh_acceleration+c),rate(w,mesh_velocity+c,mesh_acceleration+c,gm));
                }
                if(in.trial.bdf2)publish(map.node(n,older_d+c),accepted(disp+c));
            }
            if(in.trial.bdf2)for(int c=0;c<10;++c)publish(map.node(n,older+c),accepted(c));
        }
        for(std::size_t i=0;i<np;++i){
            const auto& port=a.reduced.outlets[i];const auto& outlet=f.domains.rcr_outlets[i];const auto& s=old.outlet_state[i];const double pb=x.at(port.local);
            Stencil ref{{map.port(i,0),1+in.derivative.older_weight}};
            if(in.derivative.older_weight)ref.emplace_back(map.port(i,1),-in.derivative.older_weight);
            if(alpha){const auto& m=a.maps.fluid_map;ref={{map.port(i,0),1},{map.port(i,2),m.p.alpha_f*m.h*(1-m.p.gamma/m.p.alpha_m)}};}
            double reference=alpha?a.maps.fluid_map.reference(s.capacitor,s.rate):in.derivative.reference(s.capacitor,s.previous);
            const double eff=alpha?a.maps.fluid_map.effective_dt():in.derivative.effective_dt;
            const auto d=port_partials(outlet,reference,pb,eff,view.evaluation_time);
            if(owns){
                put(B.get(),port.pressure,ref,d.q[3]);
                for(int k=0;k<3;++k)put(P.get(),port.pressure,{{static_cast<PetscInt>(3+3*i+k),1}},d.q[k]);
                const auto& m=a.maps.fluid_map;double rf=alpha?1/m.p.alpha_m:1.,cf=alpha?m.h*m.p.gamma*rf:1.;
                Pair rate{{{port.pressure,rf*d.rate[4]}},scale(ref,rf*d.rate[3])};
                if(alpha)add(rate.h,{{map.port(i,2),1}},1-rf);
                Pair cap{{{port.pressure,alpha?cf*d.rate[4]:d.pc[4]}},scale(ref,alpha?cf*d.rate[3]:d.pc[3])};
                if(alpha){add(cap.h,{{map.port(i,0),1}});add(cap.h,{{map.port(i,2),1}},m.h*(1-m.p.gamma*rf));}
                publish(map.port(i,0),cap);publish(map.port(i,1),Pair{{},{{map.port(i,0),1}}});publish(map.port(i,2),rate);
                for(int k=0;k<3;++k){Stencil col{{static_cast<PetscInt>(3+3*i+k),1}};
                    put(Q.get(),map.port(i,0),col,alpha?cf*d.rate[k]:d.pc[k]);put(Q.get(),map.port(i,2),col,rf*d.rate[k]);}
            }
            // Moving outlet area at fixed reduced state may depend on the
            // history-dependent ALE interface lifting. Add that chain too.
            for(const auto& face:port.moving_faces){
                const int axis=port.normal_axis;auto geometry=face.geometry(full,Layout::components,axis);double sum=0;
                for(int n:face.nodes)sum+=full[Layout::dof(n,axis)];
                for(int k=0;k<3;++k)for(int c=0;c<2;++c){
                    auto h=map.hist(face.nodes[k],Layout::mesh_offset+(axis+c+1)%3);
                    put(B.get(),port.pressure,h,-sum*geometry.gradient[k][c]);
                    for(int n:face.nodes){auto row=a.reduced.global[Layout::dof(n,axis)];
                        if(row>=0)put(B.get(),row,h,pb*geometry.gradient[k][c]);}
                }
            }
        }
    });
    for(Mat m:{B.get(),P.get(),C.get(),D.get(),Q.get()})finish(m);
    const FsiHistoryLinearizationView history{before.get(),after.get(),B.get(),P.get(),C.get(),D.get(),Q.get(),std::move(names),
        in.derivative.order,a.maps.alpha_step};
    view.history=&history;observer(view);
}
}
