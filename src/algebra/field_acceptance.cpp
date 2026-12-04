#include "field_acceptance.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace eonsim::nonlinear_detail {
bool accepted(const FieldResidual& f)
{
    return std::isfinite(f.rms)&&std::isfinite(f.limit)&&std::isfinite(f.constraint_max)&&
        f.rms<=f.limit&&f.constraint_max<=f.tolerance.constraint_tolerance;
}
namespace {
// LAPACK-style scaled sum of squares plus the independent constraint maximum.
// Every reduction item is exactly three doubles; no global maximum pass is
// required and neither very small nor very large finite residuals are squared.
void merge_field_norms(void* input,void* output,int* count,MPI_Datatype*)
{
    const auto* in=static_cast<const double*>(input);
    auto* out=static_cast<double*>(output);
    for(int i=0;i<*count;++i) {
        const auto k=3*i;
        const double a=in[k],b=out[k];
        if(!std::isfinite(a)||!std::isfinite(b)) {
            out[k]=std::numeric_limits<double>::infinity(); out[k+1]=1.;
        } else if(a>b) {
            const double ratio=b/a;
            out[k]=a; out[k+1]=in[k+1]+out[k+1]*ratio*ratio;
        } else if(b>0) {
            const double ratio=a/b;
            out[k+1]+=in[k+1]*ratio*ratio;
        }
        out[k+2]=std::max(in[k+2],out[k+2]);
    }
}
} // namespace

FieldAcceptance::FieldAcceptance(MPI_Comm communicator,const AlgebraLayout& l,const SolverConfig& config,
                    const std::vector<PetscInt>& bc):comm(communicator) {
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_fused_reductions",&fused_reductions,nullptr));
        if(!config.fields.empty()) {
            for(const auto& f:config.fields) if(!l.fields.count(f.first))
                throw std::runtime_error("Unknown solver field for this layout: "+f.first);
            for(const auto& f:l.fields) if(!config.fields.count(f.first))
                throw std::runtime_error("Missing solver field: "+f.first);
        }
        std::vector<bool> fixed(l.owned,false),seen(l.owned,false);
        int invalid=l.fields.empty(),any_invalid=0;
        for(auto id:bc) {
            if(id<l.begin||id>=l.begin+l.owned) { invalid=1; continue; }
            if(fixed[id-l.begin]) invalid=1;
            fixed[id-l.begin]=true;
        }
        for(const auto& f:l.fields) {
            FieldResidual entry; entry.name=f.first;
            if(config.fields.empty()) {
                entry.tolerance.absolute_tolerance=entry.tolerance.constraint_tolerance=config.absolute_tolerance;
                entry.tolerance.relative_tolerance=config.relative_tolerance;
            } else entry.tolerance=config.fields.at(f.first);
            values.push_back(entry); equations.emplace_back(); constraints.emplace_back();
            for(auto id:f.second) {
                if(id<l.begin||id>=l.begin+l.owned) { invalid=1; continue; }
                const auto row=id-l.begin;
                if(seen[row]) invalid=1;
                seen[row]=true;
                (fixed[row]?constraints.back():equations.back()).push_back(row);
            }
        }
        for(bool present:seen) if(!present) invalid=1;
        const int local_policy[]{invalid,int(fused_reductions),int(!fused_reductions)};
        int global_policy[3]{};
        MPI_Allreduce(local_policy,global_policy,3,MPI_INT,MPI_MAX,comm);
        any_invalid=global_policy[0];
        if(global_policy[1]&&global_policy[2])
            throw std::runtime_error("Nonlinear fused reduction policy must agree on every rank");
        if(any_invalid) throw std::runtime_error("Nonlinear fields must partition owned rows and constraints must be unique/owned");
        std::vector<PetscInt> local(2*values.size()),global(local.size());
        for(std::size_t i=0;i<values.size();++i) {
            local[2*i]=equations[i].size(); local[2*i+1]=constraints[i].size();
        }
        MPI_Allreduce(local.data(),global.data(),static_cast<int>(global.size()),MPIU_INT,MPI_SUM,comm);
        for(std::size_t i=0;i<values.size();++i) {
            values[i].equation_rows=global[2*i]; values[i].constraint_rows=global[2*i+1];
            has_constraints=has_constraints||global[2*i+1]>0;
        }
        squares.resize(values.size()); sums.resize(values.size());
        peaks.resize(2*values.size()); maxima.resize(2*values.size());
        if(fused_reductions) {
            local_norms.resize(3*values.size()); global_norms.resize(3*values.size());
            if(MPI_Type_contiguous(3,MPI_DOUBLE,&norm_type)!=MPI_SUCCESS||
               MPI_Type_commit(&norm_type)!=MPI_SUCCESS||
               MPI_Op_create(merge_field_norms,1,&norm_operation)!=MPI_SUCCESS)
                throw std::runtime_error("Cannot create nonlinear field norm reduction");
        }
    }

FieldAcceptance::~FieldAcceptance() {
        if(norm_operation!=MPI_OP_NULL) MPI_Op_free(&norm_operation);
        if(norm_type!=MPI_DATATYPE_NULL) MPI_Type_free(&norm_type);
    }

void FieldAcceptance::measure(Vec r,bool initial) {
        const PetscScalar* a;
        EONSIM_PETSC(VecGetArrayRead(r,&a));
        if(fused_reductions) {
            std::fill(local_norms.begin(),local_norms.end(),0.);
            for(std::size_t i=0;i<values.size();++i) {
                auto* norm=local_norms.data()+3*i;
                for(auto row:equations[i]) {
                    const double v=std::abs(a[row]/values[i].tolerance.residual_scale);
                    if(!std::isfinite(v)) {norm[0]=std::numeric_limits<double>::infinity();norm[1]=1.;}
                    else if(v>norm[0]) {
                        const double ratio=norm[0]/v;
                        norm[1]=1.+norm[1]*ratio*ratio; norm[0]=v;
                    } else if(norm[0]>0&&std::isfinite(norm[0])) {
                        const double ratio=v/norm[0]; norm[1]+=ratio*ratio;
                    }
                }
                for(auto row:constraints[i]) {
                    const double v=std::abs(a[row]/values[i].tolerance.constraint_scale);
                    norm[2]=std::isfinite(v)?std::max(norm[2],v):std::numeric_limits<double>::infinity();
                }
            }
            EONSIM_PETSC(VecRestoreArrayRead(r,&a));
            if(MPI_Allreduce(local_norms.data(),global_norms.data(),static_cast<int>(values.size()),
                             norm_type,norm_operation,comm)!=MPI_SUCCESS)
                throw std::runtime_error("Nonlinear field norm reduction failed");
            ++reduction_calls;
            for(std::size_t i=0;i<values.size();++i) {
                maxima[2*i]=global_norms[3*i]; maxima[2*i+1]=global_norms[3*i+2];
                sums[i]=global_norms[3*i+1];
            }
        } else {
        std::fill(squares.begin(),squares.end(),0.);
        std::fill(peaks.begin(),peaks.end(),0.);
        for(std::size_t i=0;i<values.size();++i) {
            const auto& t=values[i].tolerance;
            for(auto row:equations[i]) {
                const double v=std::abs(a[row]/t.residual_scale);
                peaks[2*i]=std::isfinite(v)?std::max(peaks[2*i],v):std::numeric_limits<double>::infinity();
            }
            for(auto row:constraints[i]) {
                const double v=std::abs(a[row]/t.constraint_scale);
                peaks[2*i+1]=std::isfinite(v)?std::max(peaks[2*i+1],v):std::numeric_limits<double>::infinity();
            }
        }
        MPI_Allreduce(peaks.data(),maxima.data(),static_cast<int>(maxima.size()),MPI_DOUBLE,MPI_MAX,comm);
        // 先归一化再平方，避免极小/极大残量的平方下溢/上溢改变接受结论。
        for(std::size_t i=0;i<values.size();++i) if(maxima[2*i]>0&&std::isfinite(maxima[2*i]))
            for(auto row:equations[i]) {
                const double v=(a[row]/values[i].tolerance.residual_scale)/maxima[2*i];
                squares[i]+=v*v;
            }
        EONSIM_PETSC(VecRestoreArrayRead(r,&a));
        // 各字段合并规约；物理方程用 RMS，约束用最大误差，避免局部违约被大量零行稀释。
        MPI_Allreduce(squares.data(),sums.data(),static_cast<int>(sums.size()),MPI_DOUBLE,MPI_SUM,comm);
        reduction_calls+=2;
        }
        for(std::size_t i=0;i<values.size();++i) {
            auto& f=values[i];
            f.rms=std::isfinite(maxima[2*i])?(f.equation_rows?maxima[2*i]*std::sqrt(sums[i]/f.equation_rows):0):maxima[2*i];
            f.constraint_max=maxima[2*i+1];
            if(initial) {
                f.initial_rms=f.rms;
                f.limit=f.tolerance.absolute_tolerance+f.tolerance.relative_tolerance*f.initial_rms;
                if(!std::isfinite(f.initial_rms)||!std::isfinite(f.limit))
                    throw StepRejected("Nonfinite initial field residual or limit: "+f.name);
            }
        }
    }

bool FieldAcceptance::passes() const { return std::all_of(values.begin(),values.end(),accepted); }

void FieldAcceptance::report() const {
        int rank; MPI_Comm_rank(comm,&rank);
        if(rank) return;
        std::ostringstream out; out<<std::setprecision(16);
        for(const auto& f:values) out<<"field_residual name="<<f.name<<" equation_rows="<<f.equation_rows
            <<" constraint_rows="<<f.constraint_rows<<" residual_scale="<<f.tolerance.residual_scale
            <<" initial_rms="<<f.initial_rms<<" rms="<<f.rms<<" limit="<<f.limit
            <<" constraint_scale="<<f.tolerance.constraint_scale<<" constraint_max="<<f.constraint_max
            <<" constraint_limit="<<f.tolerance.constraint_tolerance<<" accepted="<<accepted(f)<<'\n';
        std::cout<<out.str();
    }

} // namespace eonsim::nonlinear_detail
