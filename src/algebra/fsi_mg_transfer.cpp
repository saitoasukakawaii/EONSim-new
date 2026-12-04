#include "eonsim/monolithic_fsi_mg.hpp"
#include "fsi_mg_transfer.hpp"
#include "fsi_profile.hpp"
#include "eonsim/fsi_level_smoother.hpp"
#include "eonsim/native_float_sparse.hpp"
#include "eonsim/distributed_mg_layout.hpp"
#include <petscblaslapack.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <tuple>


namespace eonsim::fsi_mg_detail {
bool is_pressure(const DofKey& key) {
    return key.quantity==DofQuantity::pressure&&key.kind!=DofEntity::boundary;
}
long double dot(const std::vector<double>& x,const std::vector<double>& y) {
    long double result=0;
    for(std::size_t i=0;i<x.size();++i) result+=static_cast<long double>(x[i])*y[i];
    return result;
}
bool append_basis(std::vector<double> candidate,std::vector<std::vector<double>>& basis) {
    const auto initial=std::sqrt(dot(candidate,candidate));
    if(initial==0) return false;
    for(int pass=0;pass<2;++pass) for(const auto& q:basis) {
        const auto product=dot(q,candidate);
        for(std::size_t i=0;i<candidate.size();++i) candidate[i]-=static_cast<double>(product*q[i]);
    }
    const auto length=std::sqrt(dot(candidate,candidate));
    if(!std::isfinite(length)||!std::isfinite(initial)) throw std::runtime_error("Nonfinite monolithic near-mode QR");
    if(length<=256*std::numeric_limits<double>::epsilon()*std::max(1.L,initial)) return false;
    for(auto& value:candidate) value=static_cast<double>(value/length);
    basis.push_back(std::move(candidate)); return true;
}
LevelData fine_data(MPI_Comm comm,Mat matrix,const std::vector<DofKey>& semantics,
    const std::vector<std::array<double,3>>& coordinates,const std::vector<unsigned char>& trace,bool enrich) {
    PetscInt begin=0,end=0,n=0,m=0,cbegin=0,cend=0;
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    EONSIM_PETSC(MatGetOwnershipRangeColumn(matrix,&cbegin,&cend));
    EONSIM_PETSC(MatGetSize(matrix,&n,&m));
    check(comm,n==m&&begin==cbegin&&end==cend&&end-begin==static_cast<PetscInt>(semantics.size())&&
        trace.size()==semantics.size()&&(coordinates.empty()||coordinates.size()==semantics.size()),
        "matrix ownership/shape and full field metadata do not agree");
    LevelData result; result.semantics=semantics; result.trace=trace;
    result.candidates.resize(semantics.size()); result.active.resize(semantics.size());
    double local_sum[4]{},global_sum[4]{};
    bool valid=true;
    if(!coordinates.empty()) for(std::size_t row=0;row<semantics.size();++row)
        if(semantics[row].kind==DofEntity::vertex) {
            for(int c=0;c<3;++c) { valid=valid&&std::isfinite(coordinates[row][c]); local_sum[c]+=coordinates[row][c]; }
            local_sum[3]+=1;
        }
    MPI_Allreduce(local_sum,global_sum,4,MPI_DOUBLE,MPI_SUM,comm);
    std::array<double,3> center{};
    if(global_sum[3]>0) for(int c=0;c<3;++c) center[c]=global_sum[c]/global_sum[3];
    double local_scale=0,scale=1;
    if(!coordinates.empty()) for(std::size_t row=0;row<semantics.size();++row)
        if(semantics[row].kind==DofEntity::vertex)
            for(int c=0;c<3;++c) local_scale=std::max(local_scale,std::abs(coordinates[row][c]-center[c]));
    MPI_Allreduce(&local_scale,&scale,1,MPI_DOUBLE,MPI_MAX,comm);
    if(scale==0) scale=1;
    using Node=std::tuple<std::int64_t,DofEntity,std::uint16_t,std::uint16_t>;
    std::map<Node,PetscInt> blocks;
    for(PetscInt local=0;local<end-begin;++local) {
        const auto row=begin+local; const auto& key=semantics[local];
        PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
        bool identity=true,diagonal=false;
        for(PetscInt j=0;j<count;++j) {
            valid=valid&&std::isfinite(values[j]);
            if(columns[j]==row) { diagonal=true; identity=identity&&values[j]==1.; }
            else identity=identity&&values[j]==0.;
        }
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
        result.active[local]=!(identity&&diagonal);
        if(!result.active[local]) continue;
        valid=valid&&(key.component<3||key.quantity==DofQuantity::scalar_value);
        auto& modes=result.candidates[local];
        int vector_offset=-1,rotation_offset=-1;
        if(key.kind==DofEntity::body) modes[10]=1;
        else if(key.kind==DofEntity::boundary) modes[11]=1;
        else if(key.quantity==DofQuantity::pressure) modes[9]=1;
        else if(key.quantity==DofQuantity::velocity&&key.domain==DofDomain::fluid) { vector_offset=0; rotation_offset=13; }
        else if(key.quantity==DofQuantity::velocity&&key.domain==DofDomain::solid) { vector_offset=3; rotation_offset=16; }
        else if(key.domain==DofDomain::mesh&&key.quantity==DofQuantity::displacement) { vector_offset=6; rotation_offset=19; }
        else if(key.quantity==DofQuantity::scalar_value) modes[12]=1;
        else valid=false;
        if(vector_offset>=0&&key.component<3) {
            modes[vector_offset+key.component]=1;
            if(!coordinates.empty()&&key.kind==DofEntity::vertex&&key.mode==0&&key.space==1) {
                std::array<double,3> x{};
                for(int c=0;c<3;++c) x[c]=(coordinates[local][c]-center[c])/scale;
                const double rotations[3][3]={{0,-x[2],x[1]},{x[2],0,-x[0]},{-x[1],x[0],0}};
                for(int axis=0;axis<3;++axis) modes[rotation_offset+axis]=rotations[axis][key.component];
            }
        }
        if(enrich) {
            std::array<double,3> x{};
            if(!coordinates.empty()) for(int c=0;c<3;++c) x[c]=(coordinates[local][c]-center[c])/scale;
            if(key.quantity==DofQuantity::pressure) {
                for(int c=0;c<3;++c) modes[22+c]=x[c];
                if(trace[local]) modes[31]=1.;
            }
            if(key.quantity==DofQuantity::velocity&&key.domain==DofDomain::fluid&&key.component<3&&
               key.kind==DofEntity::vertex&&key.mode==0&&key.space==1) {
                // In normalized reference coordinates, div(x/3)=1 and
                // div(e_i*x_i^2/2)=x_i. Pair constant/affine pressure with
                // smooth velocity divergence modes; translations/rotations
                // alone have zero divergence. Dirichlet rows stay excluded.
                modes[32]=x[key.component]/3.;
                modes[33+key.component]=.5*x[key.component]*x[key.component];
            }
            if(trace[local]&&vector_offset>=0&&key.component<3) {
                modes[25+key.component]=1.;
                const double rotations[3][3]={{0,-x[2],x[1]},{x[2],0,-x[0]},{-x[1],x[0],0}};
                for(int axis=0;axis<3;++axis) modes[28+axis]=rotations[axis][key.component];
            }
        }
        const Node node{key.entity,key.kind,key.mode,key.space};
        auto found=blocks.find(node);
        if(found==blocks.end()) {
            const auto id=static_cast<PetscInt>(result.blocks.size());
            found=blocks.emplace(node,id).first; result.blocks.push_back({});
        }
        result.blocks[found->second].push_back(local);
    }
    check(comm,valid,"nonfinite matrix/coordinates or unsupported field semantics");
    return result;
}

// Aggregate-local spectral enrichment uses the complete mixed principal block
// (including pressure and off-diagonal physical couplings), row-scaled before
// forming its positive normal energy. It is a local low-energy proxy, not a
// global eigenvalue computation or a claimed inf-sup certificate.
PetscInt spectral_enrichment(Mat matrix,PetscInt begin,const std::vector<PetscInt>& rows,
    PetscInt maximum,double threshold,std::vector<std::vector<double>>& basis) {
    const auto n=static_cast<PetscInt>(rows.size());
    if(maximum==0||n<2||basis.size()>=rows.size()) return 0;
    std::map<PetscInt,PetscInt> positions;
    for(PetscInt i=0;i<n;++i) positions.emplace(begin+rows[i],i);
    std::vector<double> block(static_cast<std::size_t>(n)*n,0.);
    for(PetscInt i=0;i<n;++i) {
        PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,begin+rows[i],&count,&columns,&values));
        double scale=0; for(PetscInt j=0;j<count;++j) scale=std::max(scale,std::abs(values[j]));
        if(scale>0) for(PetscInt j=0;j<count;++j) {
            auto found=positions.find(columns[j]);
            if(found!=positions.end()) block[i*n+found->second]=values[j]/scale;
        }
        EONSIM_PETSC(MatRestoreRow(matrix,begin+rows[i],&count,&columns,&values));
    }
    std::vector<double> normal(static_cast<std::size_t>(n)*n,0.);
    for(PetscInt i=0;i<n;++i) for(PetscInt j=i;j<n;++j) {
        long double product=0;
        for(PetscInt k=0;k<n;++k) product+=static_cast<long double>(block[k*n+i])*block[k*n+j];
        normal[i+j*n]=normal[j+i*n]=static_cast<double>(product);
    }
    PetscBLASInt size=0,info=0,lwork=0;
    EONSIM_PETSC(PetscBLASIntCast(n,&size));
    EONSIM_PETSC(PetscBLASIntCast(std::max<PetscInt>(1,3*n-1),&lwork));
    std::vector<double> values(n),work(lwork);
    LAPACKsyev_("V","U",&size,normal.data(),&size,values.data(),work.data(),&lwork,&info);
    if(info!=0) throw std::runtime_error("Monolithic spectral local eigensolve failed");
    PetscInt added=0;
    const auto cutoff=threshold*std::max(0.,values.back());
    for(PetscInt j=0;j<n&&added<maximum&&basis.size()+1<rows.size();++j) {
        if(!std::isfinite(values[j])) throw std::runtime_error("Nonfinite monolithic local eigenvalue");
        if(values[j]>cutoff) break;
        std::vector<double> candidate(n);
        for(PetscInt i=0;i<n;++i) candidate[i]=normal[i+j*n];
        if(append_basis(std::move(candidate),basis)) ++added;
    }
    return added;
}

// Typed enrichment never introduces pressure values in a primal column.
// The full coupled Galerkin operator still includes both offdiagonal blocks.
PetscInt saddle_spectral_enrichment(Mat matrix,PetscInt begin,const std::vector<PetscInt>& rows,
    const LevelData& fine,PetscInt maximum,double threshold,std::vector<std::vector<double>>& basis) {
    std::vector<PetscInt> primal,positions;
    for(std::size_t i=0;i<rows.size();++i) if(!is_pressure(fine.semantics[rows[i]])) {
        primal.push_back(rows[i]);positions.push_back(static_cast<PetscInt>(i));
    }
    std::vector<std::vector<double>> restricted;
    for(const auto& q:basis) {
        std::vector<double> v;for(auto i:positions) v.push_back(q[i]);append_basis(std::move(v),restricted);
    }
    const auto previous=restricted.size();
    spectral_enrichment(matrix,begin,primal,maximum,threshold,restricted);
    for(std::size_t k=previous;k<restricted.size();++k) {
        std::vector<double> q(rows.size(),0.);
        for(std::size_t j=0;j<positions.size();++j) q[positions[j]]=restricted[k][j];
        basis.push_back(std::move(q));
    }
    return static_cast<PetscInt>(restricted.size()-previous);
}

double paired_minimum_singular(const std::vector<double>& matrix,std::size_t n) {
    if(n==1) return std::abs(matrix[0]);
    if(n!=2) return 0.;
    long double scale=0.;for(const auto value:matrix) scale=std::max(scale,std::abs(static_cast<long double>(value)));
    if(!(scale>0&&std::isfinite(scale))) return 0.;
    const long double a=matrix[0]/scale,b=matrix[1]/scale,c=matrix[2]/scale,d=matrix[3]/scale;
    const auto squared=a*a+b*b+c*c+d*d,determinant=a*d-b*c;
    const auto largest=std::sqrt(.5L*(squared+std::sqrt(std::max(0.L,squared*squared-4*determinant*determinant))));
    return largest>0?static_cast<double>(scale*std::abs(determinant)/largest):0.;
}

PressurePair pressure_enrichment(Mat matrix,PetscInt begin,const std::vector<PetscInt>& rows,
    const LevelData& fine,const std::vector<double>& test_weights,PetscInt maximum,
    std::vector<std::vector<double>>& basis,bool saddle_point=false) {
    PressurePair pair;
    if(maximum==0||basis.size()+1>=rows.size()) return pair;
    std::vector<PetscInt> pressure,velocity,pressure_position(rows.size(),-1);
    std::map<PetscInt,PetscInt> velocity_position;
    for(std::size_t i=0;i<rows.size();++i) {
        const auto& key=fine.semantics[rows[i]];
        if(saddle_point?is_pressure(key):(key.domain==DofDomain::fluid&&key.quantity==DofQuantity::pressure)) {
            pressure_position[i]=static_cast<PetscInt>(pressure.size());pressure.push_back(static_cast<PetscInt>(i));
        } else if((saddle_point&&!is_pressure(key))||(key.domain==DofDomain::fluid&&key.quantity==DofQuantity::velocity)) {
            velocity_position.emplace(begin+rows[i],static_cast<PetscInt>(velocity.size()));
            velocity.push_back(static_cast<PetscInt>(i));
        }
    }
    if(pressure.empty()||velocity.empty()) return pair;
    for(std::size_t column=0;column<basis.size();++column) {
        bool pure=true,nonzero=false;
        for(std::size_t i=0;i<rows.size();++i) if(basis[column][i]!=0.) {
            pure=pure&&pressure_position[i]>=0;nonzero=true;
        }
        if(pure&&nonzero) pair.pressure_columns.push_back(static_cast<PetscInt>(column));
    }
    if(pair.pressure_columns.empty()) return PressurePair{};
    const auto nv=velocity.size(),np=pressure.size(),m=pair.pressure_columns.size();
    std::vector<double> divergence(np*nv,0.);
    std::vector<long double> energy(nv,0.);
    double coupling_scale=0.;
    for(std::size_t i=0;i<rows.size();++i) {
        if(pressure_position[i]<0&&velocity_position.count(begin+rows[i])==0) continue;
        PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,begin+rows[i],&count,&columns,&values));
        bool finite=true;
        for(PetscInt j=0;j<count;++j) {
            const auto found=velocity_position.find(columns[j]);if(found==velocity_position.end()) continue;
            // The restriction is P^T W, hence the physical coarse form is
            // P^T (W A_s) P. Use that very form, not an unweighted surrogate B.
            const auto value=values[j]*test_weights[rows[i]];
            finite=finite&&std::isfinite(value);
            if(pressure_position[i]>=0) {
                divergence[static_cast<std::size_t>(pressure_position[i])*nv+found->second]=value;
                coupling_scale=std::max(coupling_scale,std::abs(value));
            } else energy[found->second]+=std::abs(static_cast<long double>(value));
        }
        EONSIM_PETSC(MatRestoreRow(matrix,begin+rows[i],&count,&columns,&values));
        if(!finite) throw std::runtime_error("Nonfinite weighted pressure/velocity coupling");
    }
    if(!(coupling_scale>0)) return PressurePair{};
    const auto smallest=*std::min_element(energy.begin(),energy.end());
    // H_jj=sum_i |(W A_s)_ij| over aggregate velocity rows is a positive
    // diagonal velocity-energy proxy. A missing/zero velocity block cannot
    // certify a pair and simply retains the existing spectral allocation.
    if(!(smallest>0&&std::isfinite(smallest))) return PressurePair{};
    std::vector<double> inverse_root(nv);
    for(std::size_t j=0;j<nv;++j) {
        inverse_root[j]=static_cast<double>(std::sqrt(smallest/energy[j]));
        if(!(inverse_root[j]>0&&std::isfinite(inverse_root[j]))) return PressurePair{};
    }
    for(auto& value:divergence) value/=coupling_scale;
    // D=constant*H^-1. QR of sqrt(D)*V gives the bounded constrained solve
    // s=sqrt(D)(I-Q Q^T)sqrt(D) B^T q, so V^T s=0 and q^T B s>=0.
    // V contains every existing basis column restricted to fluid velocity;
    // even coherent interface columns therefore retain their original span.
    std::vector<std::vector<double>> constraints,velocity_basis;
    for(const auto& column:basis) {
        std::vector<double> candidate(nv),unweighted(nv);
        for(std::size_t j=0;j<nv;++j) {
            unweighted[j]=column[velocity[j]];candidate[j]=inverse_root[j]*unweighted[j];
        }
        append_basis(std::move(candidate),constraints);
        append_basis(std::move(unweighted),velocity_basis);
    }
    if(constraints.size()>=nv||velocity_basis.size()>=nv) return PressurePair{};
    std::vector<std::vector<double>> gradients(m,std::vector<double>(nv)),responses(m,std::vector<double>(nv));
    for(std::size_t column=0;column<m;++column) {
        for(std::size_t j=0;j<nv;++j) {
            long double value=0.;
            for(std::size_t i=0;i<np;++i)
                value+=static_cast<long double>(basis[pair.pressure_columns[column]][pressure[i]])*divergence[i*nv+j];
            gradients[column][j]=static_cast<double>(value);
            responses[column][j]=inverse_root[j]*gradients[column][j];
        }
        for(int pass=0;pass<2;++pass) for(const auto& q:constraints) {
            const auto product=dot(q,responses[column]);
            for(std::size_t j=0;j<nv;++j) responses[column][j]-=static_cast<double>(product*q[j]);
        }
        for(std::size_t j=0;j<nv;++j) responses[column][j]*=inverse_root[j];
    }
    // Select at most two pressure combinations with the largest missing
    // velocity-response energy. This tiny eigensolve replaces spectral slots;
    // it never increases the aggregate basis budget or introduces an inner KSP.
    std::vector<double> coupling(m*m,0.),eigenvalues(m),work(std::max<std::size_t>(1,3*m-1));
    for(std::size_t i=0;i<m;++i) for(std::size_t j=i;j<m;++j)
        coupling[i+j*m]=coupling[j+i*m]=static_cast<double>(.5L*(dot(gradients[i],responses[j])+dot(gradients[j],responses[i])));
    PetscBLASInt dimension=0,lwork=0,info=0;
    EONSIM_PETSC(PetscBLASIntCast(static_cast<PetscInt>(m),&dimension));
    EONSIM_PETSC(PetscBLASIntCast(static_cast<PetscInt>(work.size()),&lwork));
    LAPACKsyev_("V","U",&dimension,coupling.data(),&dimension,eigenvalues.data(),work.data(),&lwork,&info);
    if(info!=0) throw std::runtime_error("Pressure response Gram eigensolve failed");
    for(const auto value:eigenvalues)
        if(!std::isfinite(value)) throw std::runtime_error("Nonfinite pressure response energy");
    const auto largest=std::max(0.,eigenvalues.back());
    const double cutoff=256*std::numeric_limits<double>::epsilon()*rows.size()*largest;
    for(std::size_t index=m;index-->0&&pair.velocity_columns.size()<static_cast<std::size_t>(std::min<PetscInt>(2,maximum))&&
        basis.size()+1<rows.size();) {
        if(!(eigenvalues[index]>cutoff)) break;
        std::vector<double> candidate(nv,0.),combination(m);
        for(std::size_t k=0;k<m;++k) {
            combination[k]=coupling[k+index*m];
            for(std::size_t j=0;j<nv;++j) candidate[j]+=combination[k]*responses[k][j];
        }
        const auto column=static_cast<PetscInt>(basis.size());
        // Reproject roundoff only inside the velocity subspace. Full mixed
        // QR would introduce tiny structure/ALE entries from coherent trace
        // candidates, invalidating a B-only pairing oracle in disparate units.
        if(append_basis(std::move(candidate),velocity_basis)) {
            std::vector<double> full(rows.size(),0.);
            for(std::size_t j=0;j<nv;++j) full[velocity[j]]=velocity_basis.back()[j];
            basis.push_back(std::move(full));
            pair.velocity_columns.push_back(column);pair.pressure_combinations.push_back(std::move(combination));
        }
    }
    pair.coupling_scale=coupling_scale;
    while(!pair.velocity_columns.empty()) {
        const auto count=pair.velocity_columns.size();
        pair.expected_coupling.assign(count*count,0.);pair.row_norms.assign(count,0.);
        std::vector<double> normalized(count*count);
        for(std::size_t i=0;i<count;++i) {
            std::vector<double> gradient(nv,0.);
            for(std::size_t k=0;k<m;++k) for(std::size_t j=0;j<nv;++j)
                gradient[j]+=pair.pressure_combinations[i][k]*gradients[k][j];
            pair.row_norms[i]=static_cast<double>(std::sqrt(dot(gradient,gradient)));
            for(std::size_t j=0;j<count;++j) {
                long double value=0.;for(std::size_t k=0;k<nv;++k)
                    value+=static_cast<long double>(gradient[k])*basis[pair.velocity_columns[j]][velocity[k]];
                pair.expected_coupling[i*count+j]=static_cast<double>(value);
                normalized[i*count+j]=pair.row_norms[i]>0?static_cast<double>(value)/pair.row_norms[i]:0.;
            }
        }
        pair.minimum_singular=paired_minimum_singular(normalized,count);
        if(std::isfinite(pair.minimum_singular)&&pair.minimum_singular>256*std::numeric_limits<double>::epsilon()*rows.size())
            return pair;
        // A numerically dependent selected pair is not an inf-sup certificate.
        // Release its slot back to the existing local spectral enrichment.
        basis.pop_back();pair.velocity_columns.pop_back();pair.pressure_combinations.pop_back();
    }
    return PressurePair{};
}

// Both modes include off-rank primal support. Strict QR may fill the pressure
// space. The compressed mode keeps physical candidates and adds leading left
// singular vectors of the remaining local divergence image.
PetscInt enrich_pressure_image(Mat divergence,PetscInt begin,const std::vector<PetscInt>& rows,
    const LevelData& fine,std::vector<std::vector<double>>& basis,PetscInt budget,bool& saturated) {
    std::vector<PetscInt> pressure;
    for(std::size_t i=0;i<rows.size();++i) if(is_pressure(fine.semantics[rows[i]])) pressure.push_back(static_cast<PetscInt>(i));
    if(pressure.empty()) return 0;
    std::vector<std::vector<double>> pressure_basis;
    for(const auto& q:basis) {
        std::vector<double> p;for(auto i:pressure) p.push_back(q[i]);append_basis(std::move(p),pressure_basis);
    }
    const auto initial=pressure_basis.size();
    const auto limit=pressure.size()/2;
    if(budget&&initial>=limit) {
        saturated=initial==pressure.size();
        return 0;
    }
    std::map<PetscInt,std::vector<double>> images;
    for(std::size_t i=0;i<pressure.size();++i) {
        PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(divergence,begin+rows[pressure[i]],&count,&columns,&values));
        for(PetscInt j=0;j<count;++j) if(values[j]!=0.) {
            auto& image=images[columns[j]];if(image.empty()) image.assign(pressure.size(),0.);image[i]=values[j];
        }
        EONSIM_PETSC(MatRestoreRow(divergence,begin+rows[pressure[i]],&count,&columns,&values));
    }
    if(budget) {
        const auto n=pressure.size();
        double scale=0.;
        for(const auto& item:images) for(double value:item.second) scale=std::max(scale,std::abs(value));
        if(scale>0.) {
            std::vector<double> gram(n*n,0.);
            for(auto& item:images) {
                auto& column=item.second;
                for(auto& value:column) value/=scale;
                for(const auto& mode:pressure_basis) {
                    const auto coefficient=dot(column,mode);
                    for(std::size_t i=0;i<n;++i) column[i]-=static_cast<double>(coefficient*mode[i]);
                }
                for(std::size_t j=0;j<n;++j) for(std::size_t i=0;i<=j;++i)
                    gram[i+j*n]+=column[i]*column[j];
            }
            PetscBLASInt dimension=0,lwork=0,info=0;
            EONSIM_PETSC(PetscBLASIntCast(static_cast<PetscInt>(n),&dimension));
            EONSIM_PETSC(PetscBLASIntCast(3*static_cast<PetscInt>(n)-1,&lwork));
            std::vector<double> eigenvalues(n),work(lwork);
            LAPACKsyev_("V","U",&dimension,gram.data(),&dimension,eigenvalues.data(),work.data(),&lwork,&info);
            if(info!=0||!std::isfinite(eigenvalues.back()))
                throw std::runtime_error("Compressed pressure image eigensolve failed");
            const auto target=std::min(limit,initial+static_cast<std::size_t>(budget));
            const auto tolerance=256*std::numeric_limits<double>::epsilon()*eigenvalues.back();
            for(std::size_t j=n;j>0&&pressure_basis.size()<target;--j) {
                if(eigenvalues[j-1]<=std::max(0.,tolerance)) break;
                append_basis(std::vector<double>(gram.begin()+(j-1)*n,gram.begin()+j*n),pressure_basis);
            }
        }
    } else {
        for(auto& item:images) {
            double magnitude=0.;for(auto x:item.second) magnitude=std::max(magnitude,std::abs(x));
            if(magnitude>0) {for(auto& x:item.second) x/=magnitude;append_basis(std::move(item.second),pressure_basis);}
            if(pressure_basis.size()==pressure.size()) break;
        }
    }
    for(std::size_t k=initial;k<pressure_basis.size();++k) {
        std::vector<double> full(rows.size(),0.);
        for(std::size_t i=0;i<pressure.size();++i) full[pressure[i]]=pressure_basis[k][i];
        basis.push_back(std::move(full));
    }
    saturated=pressure_basis.size()==pressure.size();
    return static_cast<PetscInt>(pressure_basis.size()-initial);
}

struct Column { std::vector<PetscInt> rows; std::vector<double> values; };
Candidate candidate_scales(MPI_Comm comm,const LevelData& data) {
    Candidate local{},global{};
    for(const auto& row:data.candidates) for(std::size_t c=0;c<candidate_count;++c)
        local[c]=std::max(local[c],std::abs(row[c]));
    EONSIM_PETSC(MPI_Allreduce(local.data(),global.data(),static_cast<int>(candidate_count),MPI_DOUBLE,MPI_MAX,comm));
    for(auto& value:global) if(value==0) value=1.;
    return global;
}
void minimize_divergence_preserving_energy(MPI_Comm comm,Mat matrix,const LevelData& fine,Transfer& transfer,
    PetscInt steps,Vec physical_test_weights);
double pressure_projection_defect(Mat image,const Transfer& transfer);
Transfer local_tentative_transfer(MPI_Comm comm,Mat matrix,const LevelData& fine,const Options& o,Vec physical_test_weights) {
    PetscInt begin=0,end=0,global=0;
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    EONSIM_PETSC(MatGetSize(matrix,&global,nullptr));
    const auto mode_scale=candidate_scales(comm,fine);
    std::vector<double> test_weights;
    if(o.pressure_supremizers) test_weights.assign(end-begin,1.);
    if(o.pressure_supremizers&&physical_test_weights) {
        const PetscScalar* weights=nullptr;EONSIM_PETSC(VecGetArrayRead(physical_test_weights,&weights));
        for(PetscInt i=0;i<end-begin;++i) test_weights[i]=weights[i];
        EONSIM_PETSC(VecRestoreArrayRead(physical_test_weights,&weights));
    }
    PetscOwner<Mat,MatDestroy> compatible_divergence;
    if(o.divergence_commuting||o.pressure_image_modes) {
        PetscOwner<Vec,VecDestroy> pressure_mask,primal_mask;
        EONSIM_PETSC(MatCreateVecs(matrix,primal_mask.put(),pressure_mask.put()));
        PetscScalar *p=nullptr,*u=nullptr;
        EONSIM_PETSC(VecGetArray(pressure_mask.get(),&p));EONSIM_PETSC(VecGetArray(primal_mask.get(),&u));
        for(PetscInt i=0;i<end-begin;++i) {
            p[i]=fine.active[i]&&is_pressure(fine.semantics[i])?1.:0.;
            u[i]=fine.active[i]&&!is_pressure(fine.semantics[i])?1.:0.;
        }
        EONSIM_PETSC(VecRestoreArray(primal_mask.get(),&u));EONSIM_PETSC(VecRestoreArray(pressure_mask.get(),&p));
        if(physical_test_weights) EONSIM_PETSC(VecPointwiseMult(pressure_mask.get(),physical_test_weights,pressure_mask.get()));
        EONSIM_PETSC(MatDuplicate(matrix,MAT_COPY_VALUES,compatible_divergence.put()));
        EONSIM_PETSC(MatDiagonalScale(compatible_divergence.get(),pressure_mask.get(),primal_mask.get()));
    }
    std::vector<PetscInt> row_block(end-begin,-1);
    for(PetscInt block=0;block<static_cast<PetscInt>(fine.blocks.size());++block)
        for(auto row:fine.blocks[block]) row_block[row]=block;
    std::vector<std::vector<PetscInt>> neighbors(fine.blocks.size());
    for(PetscInt row=0;row<end-begin;++row) if(row_block[row]>=0) {
        PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,begin+row,&count,&columns,&values));
        for(PetscInt j=0;j<count;++j) if(columns[j]>=begin&&columns[j]<end) {
            const auto adjacent=row_block[columns[j]-begin];
            if(adjacent>=0&&adjacent!=row_block[row]) {
                neighbors[row_block[row]].push_back(adjacent);
                neighbors[adjacent].push_back(row_block[row]);
            }
        }
        EONSIM_PETSC(MatRestoreRow(matrix,begin+row,&count,&columns,&values));
    }
    for(std::size_t block=0;block<neighbors.size();++block) {
        auto& adjacent=neighbors[block];
        std::sort(adjacent.begin(),adjacent.end());
        adjacent.erase(std::unique(adjacent.begin(),adjacent.end()),adjacent.end());
        if(!fine.origin_rank.empty()) std::stable_sort(adjacent.begin(),adjacent.end(),[&](PetscInt a,PetscInt b){
            const int origin=fine.origin_rank[fine.blocks[block].front()];
            const bool remote_a=fine.origin_rank[fine.blocks[a].front()]!=origin;
            const bool remote_b=fine.origin_rank[fine.blocks[b].front()]!=origin;
            return remote_a&&!remote_b;
        });
    }
    Transfer result; result.stats.rows=global; result.anchors.resize(end-begin,0);
    std::vector<unsigned char> assigned(fine.blocks.size(),0);
    std::vector<Column> columns;
    std::vector<std::pair<PetscInt,PetscInt>> coarse_blocks;
    long double local_error=0,local_norm=0;
    PetscInt spectral=0,supremizers=0,cross_rank=0,closure=0,saturated_pressure=0; bool valid=true; std::string local_error_message;
    std::vector<PetscInt> seed_order(fine.blocks.size());
    std::iota(seed_order.begin(),seed_order.end(),0);
    if(!fine.origin_rank.empty()) {
        std::vector<unsigned char> cut(fine.blocks.size(),0);
        for(std::size_t block=0;block<fine.blocks.size();++block) for(auto neighbor:neighbors[block])
            cut[block]=cut[block]||(fine.origin_rank[fine.blocks[block].front()]!=fine.origin_rank[fine.blocks[neighbor].front()]);
        std::stable_sort(seed_order.begin(),seed_order.end(),[&](PetscInt a,PetscInt b){return cut[a]>cut[b];});
    }
    try {
        for(auto seed:seed_order) if(!assigned[seed]) {
            std::vector<PetscInt> aggregate{seed}; assigned[seed]=1;
            std::size_t row_count=fine.blocks[seed].size();
            const bool protected_scalar=fine.semantics[fine.blocks[seed].front()].kind!=DofEntity::vertex;
            for(std::size_t cursor=0;!protected_scalar&&cursor<aggregate.size()&&
                aggregate.size()<static_cast<std::size_t>(o.aggregate_nodes);++cursor)
                for(auto adjacent:neighbors[aggregate[cursor]]) if(!assigned[adjacent]&&
                    fine.semantics[fine.blocks[adjacent].front()].kind==DofEntity::vertex&&
                    row_count+fine.blocks[adjacent].size()<=static_cast<std::size_t>(o.aggregate_rows)) {
                    assigned[adjacent]=1; aggregate.push_back(adjacent); row_count+=fine.blocks[adjacent].size();
                    if(aggregate.size()==static_cast<std::size_t>(o.aggregate_nodes)) break;
                }
            if(row_count>static_cast<std::size_t>(o.aggregate_rows))
                throw std::runtime_error("one semantic block exceeds monolithic_mg_aggregate_rows");
            std::vector<PetscInt> rows;
            for(auto block:aggregate) rows.insert(rows.end(),fine.blocks[block].begin(),fine.blocks[block].end());
            std::sort(rows.begin(),rows.end());
            std::vector<std::vector<double>> basis;
            for(std::size_t component=0;component<candidate_count;++component) {
                std::vector<double> candidate(rows.size());
                for(std::size_t i=0;i<rows.size();++i) candidate[i]=fine.candidates[rows[i]][component]/mode_scale[component];
                if(o.saddle_point) {
                    for(int field=0;field<2;++field) {
                        auto separated=candidate;
                        for(std::size_t i=0;i<rows.size();++i)
                            if(is_pressure(fine.semantics[rows[i]])!=(field==1)) separated[i]=0.;
                        append_basis(std::move(separated),basis);
                    }
                } else append_basis(std::move(candidate),basis);
            }
            if(o.divergence_commuting||o.pressure_image_modes) {
                bool saturated=false;
                closure+=enrich_pressure_image(compatible_divergence.get(),begin,rows,fine,basis,o.pressure_image_modes,saturated);
                if(saturated) ++saturated_pressure;
            }
            auto pair=o.pressure_supremizers?
                pressure_enrichment(matrix,begin,rows,fine,test_weights,o.spectral_modes,basis,o.saddle_point):PressurePair{};
            const auto paired_modes=static_cast<PetscInt>(pair.velocity_columns.size());
            supremizers+=paired_modes;
            spectral+=o.saddle_point?
                saddle_spectral_enrichment(matrix,begin,rows,fine,o.spectral_modes-paired_modes,o.spectral_tolerance,basis):
                spectral_enrichment(matrix,begin,rows,o.spectral_modes-paired_modes,o.spectral_tolerance,basis);
            std::vector<unsigned char> fixed(basis.size(),0);
            if(paired_modes) {
                for(const auto column:pair.pressure_columns) fixed[column]=1;
                for(const auto column:pair.velocity_columns) fixed[column]=1;
            }
            // Fixed, rank-revealing anchor rows protect every coarse column,
            // including spectral columns orthogonal to physical candidates.
            // Without these anchors, unconstrained energy descent could shrink
            // such an enrichment column to zero and make P^T J P singular.
            std::vector<std::vector<double>> anchor_basis;
            std::vector<unsigned char> anchored(rows.size(),0);
            for(std::size_t k=0;k<basis.size();++k) {
                std::size_t pivot=rows.size(); long double largest=-1;
                std::vector<double> pivot_candidate;
                for(std::size_t i=0;i<rows.size();++i) if(!anchored[i]) {
                    std::vector<double> candidate(basis.size());
                    for(std::size_t j=0;j<basis.size();++j) candidate[j]=basis[j][i];
                    for(int pass=0;pass<2;++pass) for(const auto& q:anchor_basis) {
                        const auto product=dot(q,candidate);
                        for(std::size_t j=0;j<candidate.size();++j) candidate[j]-=static_cast<double>(product*q[j]);
                    }
                    const auto squared=dot(candidate,candidate);
                    if(squared>largest) { largest=squared; pivot=i; pivot_candidate=std::move(candidate); }
                }
                if(pivot==rows.size()||!append_basis(std::move(pivot_candidate),anchor_basis))
                    throw std::runtime_error("Unable to anchor an independent monolithic coarse column");
                anchored[pivot]=1; result.anchors[rows[pivot]]=1;
            }
            const auto first=static_cast<PetscInt>(columns.size());
            bool trace=false; for(auto row:rows) trace=trace||fine.trace[row];
            for(std::size_t basis_index=0;basis_index<basis.size();++basis_index) {
                const auto& basis_column=basis[basis_index];
                Candidate propagated{}; Column column;
                for(std::size_t component=0;component<candidate_count;++component) {
                    long double value=0;
                    for(std::size_t i=0;i<rows.size();++i)
                        value+=static_cast<long double>(basis_column[i])*fine.candidates[rows[i]][component];
                    propagated[component]=static_cast<double>(value);
                }
                for(std::size_t i=0;i<rows.size();++i) if(basis_column[i]!=0.) {
                    column.rows.push_back(rows[i]); column.values.push_back(basis_column[i]);
                }
                columns.push_back(std::move(column)); result.coarse.candidates.push_back(propagated);
                bool pressure_column=false,primal_column=false;
                if(o.saddle_point) for(std::size_t i=0;i<rows.size();++i) if(basis_column[i]!=0.) {
                    pressure_column=pressure_column||is_pressure(fine.semantics[rows[i]]);
                    primal_column=primal_column||!is_pressure(fine.semantics[rows[i]]);
                }
                if(o.saddle_point&&pressure_column&&primal_column)
                    throw std::runtime_error("Saddle-point interpolation mixed primal and pressure entries");
                result.fixed_columns.push_back(fixed[basis_index]|(pressure_column?2:0));
                result.coarse.trace.push_back(trace); result.coarse.active.push_back(1);
            }
            if(paired_modes) {
                for(auto& column:pair.pressure_columns) column+=first;
                for(auto& column:pair.velocity_columns) column+=first;
                result.pressure_pairs.push_back(std::move(pair));
            }
            const auto last=static_cast<PetscInt>(columns.size());
            if(last>first) {
                coarse_blocks.emplace_back(first,last);
                result.aggregate_columns.emplace_back(first,last);
                result.aggregate_rows.push_back(rows);
                if(!fine.origin_rank.empty()) {
                    const auto origin=fine.origin_rank[rows.front()];
                    if(std::any_of(rows.begin(),rows.end(),[&](PetscInt row){return fine.origin_rank[row]!=origin;})) ++cross_rank;
                }
            }
            for(std::size_t i=0;i<rows.size();++i) for(std::size_t component=0;component<candidate_count;++component) {
                long double reconstructed=0;
                for(std::size_t k=0;k<basis.size();++k)
                    reconstructed+=static_cast<long double>(basis[k][i])*result.coarse.candidates[first+k][component];
                const long double expected=fine.candidates[rows[i]][component];
                local_error+=(reconstructed-expected)*(reconstructed-expected); local_norm+=expected*expected;
            }
        }
    } catch(const std::exception& e) { valid=false; local_error_message=e.what(); }
    check(comm,valid,"aggregate basis construction failed"+(local_error_message.empty()?std::string{}:": "+local_error_message));
    const auto local=static_cast<PetscInt>(columns.size());
    PetscInt coarse_begin=0;
    int rank=0; MPI_Comm_rank(comm,&rank);
    MPI_Exscan(&local,&coarse_begin,1,MPIU_INT,MPI_SUM,comm);
    PetscInt pressure_count=0,coarse_pressure_count=0;
    for(std::size_t i=0;i<fine.semantics.size();++i) if(fine.active[i]&&is_pressure(fine.semantics[i])) ++pressure_count;
    for(const auto tag:result.fixed_columns) if(tag&2) ++coarse_pressure_count;
    const PetscInt local_counts[]={local,spectral,cross_rank,closure,saturated_pressure,pressure_count,coarse_pressure_count};
    PetscInt totals[7]{};
    EONSIM_PETSC(MPI_Allreduce(local_counts,totals,7,MPIU_INT,MPI_SUM,comm));
    result.stats.coarse_rows=totals[0];
    result.stats.spectral_modes=totals[1];
    result.stats.distributed_aggregates=totals[2];
    result.stats.compatible_pressure_modes=totals[3];
    result.stats.saturated_pressure_aggregates=totals[4];
    result.stats.pressure_rows=totals[5];
    result.stats.coarse_pressure_rows=totals[6];
    if(o.pressure_supremizers) {
        MPI_Allreduce(&supremizers,&result.stats.pressure_supremizer_modes,1,MPIU_INT,MPI_SUM,comm);
        const auto paired_aggregates=static_cast<PetscInt>(result.pressure_pairs.size());
        MPI_Allreduce(&paired_aggregates,&result.stats.pressure_paired_aggregates,1,MPIU_INT,MPI_SUM,comm);
    }
    if(rank==0) coarse_begin=0;
    for(auto& pair:result.pressure_pairs) {
        for(auto& column:pair.pressure_columns) column+=coarse_begin;
        for(auto& column:pair.velocity_columns) column+=coarse_begin;
    }
    long double audit[2]{local_error,local_norm},sum[2]{};
    MPI_Allreduce(audit,sum,2,MPI_LONG_DOUBLE,MPI_SUM,comm);
    result.stats.reproduction_error=static_cast<double>(std::sqrt(sum[0]/std::max(1.L,sum[1])));
    check(comm,std::isfinite(result.stats.reproduction_error)&&result.stats.reproduction_error<=1e-10,
        "tentative transfer lost physical candidate modes");
    if(result.stats.coarse_rows==0||result.stats.coarse_rows>=global) return result;
    std::vector<PetscInt> nonzeros(end-begin,0);
    for(const auto& column:columns) for(auto row:column.rows) ++nonzeros[row];
    EONSIM_PETSC(MatCreateAIJ(comm,end-begin,local,global,result.stats.coarse_rows,
        0,nonzeros.data(),0,nullptr,result.matrix.put()));
    EONSIM_PETSC(MatSetOption(result.matrix.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    for(PetscInt column=0;column<local;++column)
        for(std::size_t i=0;i<columns[column].rows.size();++i)
            EONSIM_PETSC(MatSetValue(result.matrix.get(),begin+columns[column].rows[i],coarse_begin+column,
                columns[column].values[i],INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(result.matrix.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(result.matrix.get(),MAT_FINAL_ASSEMBLY));
    result.coarse.semantics.resize(local);
    for(const auto& block:coarse_blocks) {
        std::vector<PetscInt> indices;
        for(PetscInt i=block.first;i<block.second;++i) {
            DofKey key; key.entity=coarse_begin+block.first; key.domain=DofDomain::scalar;
            key.quantity=DofQuantity::scalar_value; key.kind=DofEntity::vertex;
            if(o.saddle_point&&(result.fixed_columns[i]&2)) {key.domain=DofDomain::fluid;key.quantity=DofQuantity::pressure;}
            key.component=static_cast<std::uint16_t>(i-block.first); key.space=0;
            result.coarse.semantics[i]=key; indices.push_back(i);
        }
        result.coarse.blocks.push_back(std::move(indices));
    }
    if(o.divergence_preserving) {
        minimize_divergence_preserving_energy(comm,matrix,fine,result,o.energy_steps,physical_test_weights);
        result.energy_completed=true;
        if(o.divergence_commuting) check(comm,std::isfinite(result.stats.divergence_commuting_defect)&&
            result.stats.divergence_commuting_defect<=1e-10,"compatible pressure closure failed the commuting relation");
    }
    if(o.pressure_image_modes) {
        PetscOwner<Mat,MatDestroy> image;
        EONSIM_PETSC(MatMatMult(compatible_divergence.get(),result.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,image.put()));
        result.stats.divergence_commuting_defect=pressure_projection_defect(image.get(),result);
        check(comm,std::isfinite(result.stats.divergence_commuting_defect)&&
              result.stats.divergence_commuting_defect<=1.+1e-10,
              "compressed pressure projection exceeds the divergence image norm");
    }
    return result;
}

// Gather only candidate rows touched by this rank's transfer stencil. This is
// setup-only halo data, not a replicated global coarse field or matrix.
std::vector<Candidate> gather_candidates(Mat transfer,const LevelData& coarse,
    const std::vector<PetscInt>& columns,const std::vector<unsigned char>& fixed_columns,
    std::vector<unsigned char>* fixed_halo) {
    PetscOwner<Vec,VecDestroy> global,local;
    EONSIM_PETSC(MatCreateVecs(transfer,global.put(),nullptr));
    EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,static_cast<PetscInt>(columns.size()),local.put()));
    PetscOwner<IS,ISDestroy> source;
    EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,static_cast<PetscInt>(columns.size()),columns.data(),PETSC_COPY_VALUES,source.put()));
    PetscOwner<VecScatter,VecScatterDestroy> scatter;
    EONSIM_PETSC(VecScatterCreate(global.get(),source.get(),local.get(),nullptr,scatter.put()));
    std::vector<Candidate> values(columns.size());
    for(std::size_t component=0;component<candidate_count;++component) {
        PetscScalar* owned=nullptr;
        EONSIM_PETSC(VecGetArray(global.get(),&owned));
        for(std::size_t i=0;i<coarse.candidates.size();++i) owned[i]=coarse.candidates[i][component];
        EONSIM_PETSC(VecRestoreArray(global.get(),&owned));
        EONSIM_PETSC(VecScatterBegin(scatter.get(),global.get(),local.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecScatterEnd(scatter.get(),global.get(),local.get(),INSERT_VALUES,SCATTER_FORWARD));
        const PetscScalar* gathered=nullptr; EONSIM_PETSC(VecGetArrayRead(local.get(),&gathered));
        for(std::size_t i=0;i<columns.size();++i) values[i][component]=gathered[i];
        EONSIM_PETSC(VecRestoreArrayRead(local.get(),&gathered));
    }
    if(fixed_halo) {
        PetscScalar* owned=nullptr;EONSIM_PETSC(VecGetArray(global.get(),&owned));
        for(std::size_t i=0;i<fixed_columns.size();++i) owned[i]=fixed_columns[i];
        EONSIM_PETSC(VecRestoreArray(global.get(),&owned));
        EONSIM_PETSC(VecScatterBegin(scatter.get(),global.get(),local.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecScatterEnd(scatter.get(),global.get(),local.get(),INSERT_VALUES,SCATTER_FORWARD));
        const PetscScalar* gathered=nullptr;EONSIM_PETSC(VecGetArrayRead(local.get(),&gathered));
        fixed_halo->resize(columns.size());
        for(std::size_t i=0;i<columns.size();++i) (*fixed_halo)[i]=static_cast<unsigned char>(gathered[i]);
        EONSIM_PETSC(VecRestoreArrayRead(local.get(),&gathered));
    }
    return values;
}
double frobenius_product(MPI_Comm comm,Mat a,Mat b) {
    PetscInt begin=0,end=0; EONSIM_PETSC(MatGetOwnershipRange(a,&begin,&end));
    long double local=0,global=0;
    for(PetscInt row=begin;row<end;++row) {
        PetscInt na=0,nb=0; const PetscInt *ca=nullptr,*cb=nullptr; const PetscScalar *va=nullptr,*vb=nullptr;
        EONSIM_PETSC(MatGetRow(a,row,&na,&ca,&va)); EONSIM_PETSC(MatGetRow(b,row,&nb,&cb,&vb));
        PetscInt i=0,j=0;
        while(i<na&&j<nb) {
            if(ca[i]==cb[j]) { local+=static_cast<long double>(va[i])*vb[j]; ++i; ++j; }
            else if(ca[i]<cb[j]) ++i; else ++j;
        }
        EONSIM_PETSC(MatRestoreRow(b,row,&nb,&cb,&vb)); EONSIM_PETSC(MatRestoreRow(a,row,&na,&ca,&va));
    }
    MPI_Allreduce(&local,&global,1,MPI_LONG_DOUBLE,MPI_SUM,comm); return static_cast<double>(global);
}
PetscOwner<Mat,MatDestroy> row_scaled_operator(MPI_Comm comm,Mat matrix) {
    PetscOwner<Mat,MatDestroy> scaled;
    EONSIM_PETSC(MatDuplicate(matrix,MAT_COPY_VALUES,scaled.put()));
    PetscOwner<Vec,VecDestroy> inverse;
    EONSIM_PETSC(MatCreateVecs(matrix,nullptr,inverse.put()));
    PetscInt begin=0,end=0; EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    PetscScalar* entries=nullptr; EONSIM_PETSC(VecGetArray(inverse.get(),&entries));
    bool valid=true;
    for(PetscInt row=begin;row<end;++row) {
        PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
        double largest=0; for(PetscInt j=0;j<count;++j) largest=std::max(largest,std::abs(values[j]));
        entries[row-begin]=largest>0?1./largest:1.;
        valid=valid&&std::isfinite(entries[row-begin]);
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
    }
    EONSIM_PETSC(VecRestoreArray(inverse.get(),&entries));
    check(comm,valid,"row scaling is outside representable precision");
    EONSIM_PETSC(MatDiagonalScale(scaled.get(),inverse.get(),nullptr)); return scaled;
}

void minimize_transfer_energy(MPI_Comm comm,Mat matrix,const LevelData& fine,Transfer& transfer,PetscInt steps,bool saddle_point) {
    const auto mode_scale=candidate_scales(comm,transfer.coarse);
    auto scaled=row_scaled_operator(comm,matrix);
    PetscOwner<Mat,MatDestroy> action;
    EONSIM_PETSC(MatMatMult(scaled.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,action.put()));
    PetscReal norm=0; EONSIM_PETSC(MatNorm(action.get(),NORM_FROBENIUS,&norm));
    transfer.stats.energy_before=norm*norm; transfer.stats.energy_after=norm*norm;
    PetscInt begin=0,end=0,global=0,coarse_global=0,coarse_local=0;
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    EONSIM_PETSC(MatGetSize(transfer.matrix.get(),&global,&coarse_global));
    EONSIM_PETSC(MatGetLocalSize(transfer.matrix.get(),nullptr,&coarse_local));
    for(PetscInt iteration=0;iteration<steps;++iteration) {
        PetscOwner<Mat,MatDestroy> gradient;
        EONSIM_PETSC(MatTransposeMatMult(scaled.get(),action.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,gradient.put()));
        std::vector<std::map<PetscInt,double>> rows(end-begin);
        std::set<PetscInt> union_columns;
        for(PetscInt row=begin;row<end;++row) if(fine.active[row-begin]&&!transfer.anchors[row-begin]) {
            PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(gradient.get(),row,&count,&columns,&values));
            for(PetscInt j=0;j<count;++j) rows[row-begin][columns[j]]=-values[j];
            EONSIM_PETSC(MatRestoreRow(gradient.get(),row,&count,&columns,&values));
            EONSIM_PETSC(MatGetRow(transfer.matrix.get(),row,&count,&columns,&values));
            for(PetscInt j=0;j<count;++j) rows[row-begin].emplace(columns[j],0.);
            EONSIM_PETSC(MatRestoreRow(transfer.matrix.get(),row,&count,&columns,&values));
            for(const auto& entry:rows[row-begin]) union_columns.insert(entry.first);
        }
        const std::vector<PetscInt> columns(union_columns.begin(),union_columns.end());
        std::vector<unsigned char> fixed_halo;
        const bool paired=transfer.stats.pressure_supremizer_modes>0||saddle_point;
        const auto halo=gather_candidates(transfer.matrix.get(),transfer.coarse,columns,transfer.fixed_columns,
                                         paired?&fixed_halo:nullptr);
        std::map<PetscInt,std::size_t> positions;
        for(std::size_t i=0;i<columns.size();++i) positions.emplace(columns[i],i);
        bool valid=true;
        for(PetscInt local=0;local<end-begin;++local) {
            auto& row=rows[local];
            // Fixed whole columns preserve the selected actual discrete
            // pressure/velocity pairing. Include remote columns in the halo:
            // energy stencils cross ownership even though aggregates do not.
            if(paired) {
                for(auto entry=row.begin();entry!=row.end();) {
                    if((fixed_halo[positions.at(entry->first)]&1)||
                       (saddle_point&&bool(fixed_halo[positions.at(entry->first)]&2)!=is_pressure(fine.semantics[local])))
                        entry=row.erase(entry);
                    else ++entry;
                }
            }
            std::vector<std::vector<double>> constraints;
            for(std::size_t component=0;component<candidate_count;++component) {
                std::vector<double> column; column.reserve(row.size());
                for(const auto& entry:row) column.push_back(halo[positions.at(entry.first)][component]/mode_scale[component]);
                try { append_basis(std::move(column),constraints); } catch(...) { valid=false; }
            }
            std::vector<double> direction; direction.reserve(row.size());
            for(const auto& entry:row) direction.push_back(entry.second);
            const auto unprojected_norm=std::sqrt(dot(direction,direction));
            // Orthogonal projection makes each row satisfy dP*N_coarse=0.
            for(int pass=0;pass<2;++pass) for(const auto& q:constraints) {
                const auto product=dot(q,direction);
                for(std::size_t j=0;j<direction.size();++j) direction[j]-=static_cast<double>(product*q[j]);
            }
            // Enriched candidate constraints may span the entire row stencil.
            // Its mathematical projected gradient is then zero; otherwise an
            // exact line search can amplify roundoff/its tiny curvature into
            // a finite violation of P*Nc=Nf. Remove only projection noise
            // relative to the input gradient, never a physical candidate or
            // a residual/acceptance tolerance.
            if(std::sqrt(dot(direction,direction))<=1024*std::numeric_limits<double>::epsilon()*unprojected_norm)
                std::fill(direction.begin(),direction.end(),0.);
            std::size_t j=0; for(auto& entry:row) { entry.second=direction[j++]; valid=valid&&std::isfinite(entry.second); }
        }
        check(comm,valid,"nonfinite constrained energy descent");
        PetscOwner<Mat,MatDestroy> direction;
        PetscInt coarse_begin=0,coarse_end=0;
        EONSIM_PETSC(MatGetOwnershipRangeColumn(transfer.matrix.get(),&coarse_begin,&coarse_end));
        std::vector<PetscInt> diagonal(rows.size(),0),offdiagonal(rows.size(),0);
        for(std::size_t row=0;row<rows.size();++row) for(const auto& entry:rows[row])
            ++(entry.first>=coarse_begin&&entry.first<coarse_end?diagonal[row]:offdiagonal[row]);
        EONSIM_PETSC(MatCreateAIJ(comm,end-begin,coarse_local,global,coarse_global,
            0,diagonal.data(),0,offdiagonal.data(),direction.put()));
        for(PetscInt row=0;row<end-begin;++row) for(const auto& entry:rows[row])
            EONSIM_PETSC(MatSetValue(direction.get(),begin+row,entry.first,entry.second,INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(direction.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(direction.get(),MAT_FINAL_ASSEMBLY));
        PetscOwner<Mat,MatDestroy> direction_action;
        EONSIM_PETSC(MatMatMult(scaled.get(),direction.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,direction_action.put()));
        const auto derivative=frobenius_product(comm,action.get(),direction_action.get());
        EONSIM_PETSC(MatNorm(direction_action.get(),NORM_FROBENIUS,&norm));
        const auto curvature=norm*norm;
        check(comm,std::isfinite(derivative)&&std::isfinite(curvature),"nonfinite prolongation energy");
        if(derivative>=0||curvature<=std::numeric_limits<double>::min()) break;
        const double alpha=-derivative/curvature;
        check(comm,std::isfinite(alpha)&&alpha>0,"invalid constrained energy step");
        EONSIM_PETSC(MatSetOption(transfer.matrix.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
        EONSIM_PETSC(MatAXPY(transfer.matrix.get(),alpha,direction.get(),DIFFERENT_NONZERO_PATTERN));
        EONSIM_PETSC(MatSetOption(transfer.matrix.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
        action=PetscOwner<Mat,MatDestroy>{};
        EONSIM_PETSC(MatMatMult(scaled.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,action.put()));
        EONSIM_PETSC(MatNorm(action.get(),NORM_FROBENIUS,&norm));
        transfer.stats.energy_after=norm*norm;
        check(comm,transfer.stats.energy_after<=transfer.stats.energy_before*(1.+1e-11),
            "energy-minimizing prolongation increased its positive normal energy");
    }
    PetscOwner<Vec,VecDestroy> coarse,fine_value,expected;
    EONSIM_PETSC(MatCreateVecs(transfer.matrix.get(),coarse.put(),fine_value.put()));
    EONSIM_PETSC(VecDuplicate(fine_value.get(),expected.put()));
    long double error=0,reference=0;
    for(std::size_t component=0;component<candidate_count;++component) {
        PetscScalar* data=nullptr; EONSIM_PETSC(VecGetArray(coarse.get(),&data));
        for(std::size_t i=0;i<transfer.coarse.candidates.size();++i) data[i]=transfer.coarse.candidates[i][component];
        EONSIM_PETSC(VecRestoreArray(coarse.get(),&data));
        EONSIM_PETSC(MatMult(transfer.matrix.get(),coarse.get(),fine_value.get()));
        const PetscScalar* actual=nullptr; EONSIM_PETSC(VecGetArrayRead(fine_value.get(),&actual));
        for(std::size_t i=0;i<fine.candidates.size();++i) {
            const long double target=fine.candidates[i][component],difference=actual[i]-target;
            error+=difference*difference; reference+=target*target;
        }
        EONSIM_PETSC(VecRestoreArrayRead(fine_value.get(),&actual));
    }
    long double local[2]{error,reference},sum[2]{};
    MPI_Allreduce(local,sum,2,MPI_LONG_DOUBLE,MPI_SUM,comm);
    transfer.stats.reproduction_error=static_cast<double>(std::sqrt(sum[0]/std::max(1.L,sum[1])));
    check(comm,std::isfinite(transfer.stats.reproduction_error)&&transfer.stats.reproduction_error<=1e-9,
        "energy smoothing lost the physical candidate span");
    // A coarse unknown is a trace unknown when ANY nonzero transfer entry
    // touches the true fine trace. Absolute values prevent cancellation.
    EONSIM_PETSC(VecSet(coarse.get(),0));
    for(PetscInt row=begin;row<end;++row) if(fine.trace[row-begin]) {
        PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(transfer.matrix.get(),row,&count,&columns,&values));
        for(PetscInt j=0;j<count;++j) if(values[j]!=0.)
            EONSIM_PETSC(VecSetValue(coarse.get(),columns[j],std::abs(values[j]),ADD_VALUES));
        EONSIM_PETSC(MatRestoreRow(transfer.matrix.get(),row,&count,&columns,&values));
    }
    EONSIM_PETSC(VecAssemblyBegin(coarse.get())); EONSIM_PETSC(VecAssemblyEnd(coarse.get()));
    const PetscScalar* traces=nullptr; EONSIM_PETSC(VecGetArrayRead(coarse.get(),&traces));
    for(std::size_t i=0;i<transfer.coarse.trace.size();++i) transfer.coarse.trace[i]=traces[i]>0.;
    EONSIM_PETSC(VecRestoreArrayRead(coarse.get(),&traces));
}

// Constrain the *change* of every primal transfer column to ker(B). B contains
// all active pressure equations and all active nonpressure columns, including
// structural/ALE couplings. Transposing B exposes every pressure equation
// incident to an aggregate, including equations owned by another MPI rank.
// Pressure interpolation is fixed. Thus B P_v and the coarse pressure/primal
// pairing survive energy minimization. A commuting diagram additionally needs
// the separate compatible pressure-image closure and its caller's audit gate.
void minimize_divergence_preserving_energy(MPI_Comm comm,Mat matrix,const LevelData& fine,Transfer& transfer,
    PetscInt steps,Vec physical_test_weights) {
    PetscInt begin=0,end=0,n=0,nc=0,cbegin=0,cend=0;
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    EONSIM_PETSC(MatGetSize(transfer.matrix.get(),&n,&nc));
    EONSIM_PETSC(MatGetOwnershipRangeColumn(transfer.matrix.get(),&cbegin,&cend));
    PetscOwner<Vec,VecDestroy> pressure,primal;
    EONSIM_PETSC(MatCreateVecs(matrix,primal.put(),pressure.put()));
    PetscScalar *pv=nullptr,*uv=nullptr;
    EONSIM_PETSC(VecGetArray(pressure.get(),&pv));EONSIM_PETSC(VecGetArray(primal.get(),&uv));
    for(PetscInt i=0;i<end-begin;++i) {
        pv[i]=fine.active[i]&&is_pressure(fine.semantics[i])?1.:0.;
        uv[i]=fine.active[i]&&!is_pressure(fine.semantics[i])?1.:0.;
    }
    EONSIM_PETSC(VecRestoreArray(primal.get(),&uv));EONSIM_PETSC(VecRestoreArray(pressure.get(),&pv));
    if(physical_test_weights) EONSIM_PETSC(VecPointwiseMult(pressure.get(),physical_test_weights,pressure.get()));
    PetscOwner<Mat,MatDestroy> divergence,transpose,initial,before;
    EONSIM_PETSC(MatDuplicate(matrix,MAT_COPY_VALUES,divergence.put()));
    EONSIM_PETSC(MatDiagonalScale(divergence.get(),pressure.get(),primal.get()));
    EONSIM_PETSC(MatTranspose(divergence.get(),MAT_INITIAL_MATRIX,transpose.put()));
    EONSIM_PETSC(MatDuplicate(transfer.matrix.get(),MAT_COPY_VALUES,initial.put()));
    EONSIM_PETSC(MatMatMult(divergence.get(),initial.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,before.put()));
    auto scaled=row_scaled_operator(comm,matrix);
    PetscOwner<Mat,MatDestroy> action;
    EONSIM_PETSC(MatMatMult(scaled.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,action.put()));
    PetscReal norm=0.;EONSIM_PETSC(MatNorm(action.get(),NORM_FROBENIUS,&norm));
    transfer.stats.energy_before=transfer.stats.energy_after=norm*norm;
    struct ConstraintBlock {
        std::vector<PetscInt> rows,columns;
        std::vector<std::vector<double>> left,right;
    };
    std::vector<ConstraintBlock> blocks;
    PetscInt constraints=0,nullity=0;
    const auto scales=candidate_scales(comm,transfer.coarse);
    bool valid=true;std::string error;
    try {
        for(std::size_t a=0;a<transfer.aggregate_rows.size();++a) {
            ConstraintBlock block;
            for(auto row:transfer.aggregate_rows[a])
                if(!is_pressure(fine.semantics[row])&&!transfer.anchors[row]) block.rows.push_back(row);
            for(PetscInt column=transfer.aggregate_columns[a].first;column<transfer.aggregate_columns[a].second;++column)
                if((transfer.fixed_columns[column]&3)==0) block.columns.push_back(column);
            if(block.rows.empty()||block.columns.empty()) continue;
            std::map<PetscInt,std::vector<double>> incidence;
            for(std::size_t i=0;i<block.rows.size();++i) {
                PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
                EONSIM_PETSC(MatGetRow(transpose.get(),begin+block.rows[i],&count,&columns,&values));
                for(PetscInt j=0;j<count;++j) if(values[j]!=0.) {
                    auto& constraint=incidence[columns[j]];
                    if(constraint.empty()) constraint.assign(block.rows.size(),0.);
                    constraint[i]=values[j];
                }
                EONSIM_PETSC(MatRestoreRow(transpose.get(),begin+block.rows[i],&count,&columns,&values));
            }
            for(auto& entry:incidence) {
                double magnitude=0.;for(auto x:entry.second) magnitude=std::max(magnitude,std::abs(x));
                if(magnitude>0) {for(auto& x:entry.second) x/=magnitude;append_basis(std::move(entry.second),block.left);}
            }
            for(std::size_t k=0;k<candidate_count;++k) {
                std::vector<double> constraint;
                for(auto column:block.columns) constraint.push_back(transfer.coarse.candidates[column][k]/scales[k]);
                append_basis(std::move(constraint),block.right);
            }
            constraints+=static_cast<PetscInt>(block.left.size());
            nullity+=static_cast<PetscInt>(block.rows.size()-block.left.size());
            blocks.push_back(std::move(block));
        }
    } catch(const std::exception& e) {valid=false;error=e.what();}
    check(comm,valid,"divergence constraint QR failed: "+error);
    MPI_Allreduce(&constraints,&transfer.stats.divergence_constraints,1,MPIU_INT,MPI_SUM,comm);
    MPI_Allreduce(&nullity,&transfer.stats.divergence_nullity,1,MPIU_INT,MPI_SUM,comm);
    for(PetscInt iteration=0;iteration<steps;++iteration) {
        PetscOwner<Mat,MatDestroy> gradient,direction,direction_action;
        EONSIM_PETSC(MatTransposeMatMult(scaled.get(),action.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,gradient.put()));
        std::vector<PetscInt> nnz(end-begin,0);
        for(const auto& block:blocks) for(auto row:block.rows) nnz[row]=static_cast<PetscInt>(block.columns.size());
        EONSIM_PETSC(MatCreateAIJ(comm,end-begin,cend-cbegin,n,nc,0,nnz.data(),0,nullptr,direction.put()));
        for(const auto& block:blocks) {
            const auto nr=block.rows.size(),nk=block.columns.size();
            if(block.left.size()>=nr||block.right.size()>=nk) continue;
            std::vector<double> dense(nr*nk,0.);
            for(std::size_t i=0;i<nr;++i) {
                PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
                EONSIM_PETSC(MatGetRow(gradient.get(),begin+block.rows[i],&count,&columns,&values));
                for(std::size_t j=0;j<nk&&count>0;++j) {
                    const auto found=std::lower_bound(columns,columns+count,cbegin+block.columns[j]);
                    if(found!=columns+count&&*found==cbegin+block.columns[j]) dense[i*nk+j]=-values[found-columns];
                }
                EONSIM_PETSC(MatRestoreRow(gradient.get(),begin+block.rows[i],&count,&columns,&values));
            }
            const long double original_norm=std::sqrt(dot(dense,dense));
            // Orthogonal left and right projections commute. Two QR passes
            // retain accuracy for disparate physical field scales.
            for(int pass=0;pass<2;++pass) {
                for(const auto& q:block.left) for(std::size_t j=0;j<nk;++j) {
                    long double d=0.;for(std::size_t i=0;i<nr;++i) d+=q[i]*static_cast<long double>(dense[i*nk+j]);
                    for(std::size_t i=0;i<nr;++i) dense[i*nk+j]-=static_cast<double>(d*q[i]);
                }
                for(const auto& q:block.right) for(std::size_t i=0;i<nr;++i) {
                    long double d=0.;for(std::size_t j=0;j<nk;++j) d+=q[j]*static_cast<long double>(dense[i*nk+j]);
                    for(std::size_t j=0;j<nk;++j) dense[i*nk+j]-=static_cast<double>(d*q[j]);
                }
            }
            if(std::sqrt(dot(dense,dense))<=1024.*std::numeric_limits<double>::epsilon()*original_norm)
                std::fill(dense.begin(),dense.end(),0.);
            for(std::size_t i=0;i<nr;++i) for(std::size_t j=0;j<nk;++j)
                EONSIM_PETSC(MatSetValue(direction.get(),begin+block.rows[i],cbegin+block.columns[j],dense[i*nk+j],INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(direction.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(direction.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatMatMult(scaled.get(),direction.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,direction_action.put()));
        const double derivative=frobenius_product(comm,action.get(),direction_action.get());
        EONSIM_PETSC(MatNorm(direction_action.get(),NORM_FROBENIUS,&norm));
        const double curvature=norm*norm;
        check(comm,std::isfinite(derivative)&&std::isfinite(curvature),"nonfinite divergence-constrained energy");
        if(derivative>=0||curvature<=std::numeric_limits<double>::min()) break;
        const double alpha=-derivative/curvature;
        check(comm,std::isfinite(alpha)&&alpha>0,"invalid divergence-constrained energy step");
        EONSIM_PETSC(MatSetOption(transfer.matrix.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
        EONSIM_PETSC(MatAXPY(transfer.matrix.get(),alpha,direction.get(),DIFFERENT_NONZERO_PATTERN));
        EONSIM_PETSC(MatSetOption(transfer.matrix.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
        action=PetscOwner<Mat,MatDestroy>{};
        EONSIM_PETSC(MatMatMult(scaled.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,action.put()));
        EONSIM_PETSC(MatNorm(action.get(),NORM_FROBENIUS,&norm));
        transfer.stats.energy_after=norm*norm;++transfer.stats.divergence_updates;
        check(comm,transfer.stats.energy_after<=transfer.stats.energy_before*(1.+1e-10),
              "divergence-constrained interpolation increased energy");
    }
    PetscOwner<Mat,MatDestroy> after,change,delta;
    EONSIM_PETSC(MatMatMult(divergence.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,after.put()));
    EONSIM_PETSC(MatDuplicate(after.get(),MAT_COPY_VALUES,change.put()));
    EONSIM_PETSC(MatAXPY(change.get(),-1.,before.get(),DIFFERENT_NONZERO_PATTERN));
    PetscReal defect=0.,bnorm=0.,pnorm=0.;
    EONSIM_PETSC(MatNorm(change.get(),NORM_FROBENIUS,&defect));
    EONSIM_PETSC(MatNorm(divergence.get(),NORM_FROBENIUS,&bnorm));
    EONSIM_PETSC(MatNorm(initial.get(),NORM_FROBENIUS,&pnorm));
    transfer.stats.divergence_change=defect/std::max(1e-300,bnorm*pnorm);
    check(comm,std::isfinite(transfer.stats.divergence_change)&&transfer.stats.divergence_change<=1e-10,
          "interpolation energy change violated discrete divergence preservation");
    EONSIM_PETSC(MatDuplicate(transfer.matrix.get(),MAT_COPY_VALUES,delta.put()));
    EONSIM_PETSC(MatAXPY(delta.get(),-1.,initial.get(),DIFFERENT_NONZERO_PATTERN));
    EONSIM_PETSC(MatNorm(delta.get(),NORM_FROBENIUS,&norm));transfer.stats.divergence_update_norm=norm;
    transfer.stats.divergence_commuting_defect=pressure_projection_defect(after.get(),transfer);
    const double before_energy=transfer.stats.energy_before,after_energy=transfer.stats.energy_after;
    minimize_transfer_energy(comm,matrix,fine,transfer,0,true); // independent candidate-span audit
    transfer.stats.energy_before=before_energy;transfer.stats.energy_after=after_energy;
}

double pressure_projection_defect(Mat image,const Transfer& transfer) {
    // Pressure columns are a disjoint orthonormal basis. Measure the part of
    // B Pv outside their span independently of the coarse Galerkin identity.
    PetscInt cbegin=0,cend=0;
    EONSIM_PETSC(MatGetOwnershipRangeColumn(transfer.matrix.get(),&cbegin,&cend));
    PetscOwner<Mat,MatDestroy> pp,restricted,projected;
    PetscOwner<Vec,VecDestroy> coarse_mask;
    EONSIM_PETSC(MatCreateVecs(transfer.matrix.get(),coarse_mask.put(),nullptr));
    PetscScalar* mask=nullptr;EONSIM_PETSC(VecGetArray(coarse_mask.get(),&mask));
    for(PetscInt i=0;i<cend-cbegin;++i) mask[i]=(transfer.fixed_columns[i]&2)?1.:0.;
    EONSIM_PETSC(VecRestoreArray(coarse_mask.get(),&mask));
    EONSIM_PETSC(MatDuplicate(transfer.matrix.get(),MAT_COPY_VALUES,pp.put()));
    EONSIM_PETSC(MatDiagonalScale(pp.get(),nullptr,coarse_mask.get()));
    EONSIM_PETSC(MatTransposeMatMult(pp.get(),image,MAT_INITIAL_MATRIX,PETSC_DEFAULT,restricted.put()));
    EONSIM_PETSC(MatMatMult(pp.get(),restricted.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,projected.put()));
    EONSIM_PETSC(MatAXPY(projected.get(),-1.,image,DIFFERENT_NONZERO_PATTERN));
    PetscReal image_norm=0.,norm=0.;
    EONSIM_PETSC(MatNorm(image,NORM_FROBENIUS,&image_norm));
    EONSIM_PETSC(MatNorm(projected.get(),NORM_FROBENIUS,&norm));
    return image_norm==0.&&norm==0.?0.:norm/image_norm;
}

Transfer tentative_transfer(MPI_Comm comm,Mat matrix,const LevelData& fine,const Options& o,Vec physical_test_weights) {
    if(!o.distributed_aggregation) return local_tentative_transfer(comm,matrix,fine,o,physical_test_weights);
    auto moved=redistribute_mg_layout(comm,matrix,fine.semantics,fine.candidates,fine.trace,fine.active);
    LevelData local;
    local.semantics=std::move(moved.semantics);local.candidates=std::move(moved.candidates);
    local.trace=std::move(moved.trace);local.active=std::move(moved.active);local.origin_rank=std::move(moved.origin_rank);
    using Node=std::tuple<std::int64_t,DofEntity,std::uint16_t,std::uint16_t>;
    std::map<Node,PetscInt> blocks;
    for(PetscInt row=0;row<static_cast<PetscInt>(local.semantics.size());++row) if(local.active[row]) {
        const auto& key=local.semantics[row];const Node node{key.entity,key.kind,key.mode,key.space};
        auto inserted=blocks.emplace(node,static_cast<PetscInt>(local.blocks.size()));
        if(inserted.second) local.blocks.push_back({});
        local.blocks[inserted.first->second].push_back(row);
    }
    PetscOwner<Vec,VecDestroy> weights;
    if(physical_test_weights) {
        EONSIM_PETSC(MatCreateVecs(moved.permutation.get(),weights.put(),nullptr));
        EONSIM_PETSC(MatMultTranspose(moved.permutation.get(),physical_test_weights,weights.get()));
    }
    auto result=local_tentative_transfer(comm,moved.matrix.get(),local,o,weights.get());
    result.stats.migrated_rows=moved.moved_rows;
    if(!result.matrix.get()) return result;
    if(!result.energy_completed) {
        minimize_transfer_energy(comm,moved.matrix.get(),local,result,o.energy_steps,o.saddle_point);
        result.energy_completed=true;
    }
    PetscOwner<Mat,MatDestroy> physical;
    EONSIM_PETSC(MatMatMult(moved.permutation.get(),result.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,physical.put()));
    // MatProduct retains operands; numeric refresh uses the resulting physical
    // transfer, so release this setup-only migration and tentative factor.
    EONSIM_PETSC(MatProductClear(physical.get()));
    result.matrix=std::move(physical);
    std::vector<unsigned char>().swap(result.anchors);
    std::vector<std::vector<PetscInt>>().swap(result.aggregate_rows);
    std::vector<std::pair<PetscInt,PetscInt>>().swap(result.aggregate_columns);
    return result;
}

void audit_pressure_pairs(MPI_Comm comm,Mat coarse,Transfer& transfer) {
    if(transfer.stats.pressure_supremizer_modes==0) return;
    double local_change=0.,local_minimum=std::numeric_limits<double>::infinity();
    bool valid=true;
    try {
        for(const auto& pair:transfer.pressure_pairs) {
            const auto count=pair.velocity_columns.size(),pressures=pair.pressure_columns.size();
            std::vector<PetscScalar> entries(pressures*count);
            EONSIM_PETSC(MatGetValues(coarse,static_cast<PetscInt>(pressures),pair.pressure_columns.data(),
                static_cast<PetscInt>(count),pair.velocity_columns.data(),entries.data()));
            std::vector<double> normalized(count*count);
            long double difference=0.,reference=0.;
            for(std::size_t i=0;i<count;++i) for(std::size_t j=0;j<count;++j) {
                long double value=0.;
                for(std::size_t k=0;k<pressures;++k)
                    value+=static_cast<long double>(pair.pressure_combinations[i][k])*entries[k*count+j]/pair.coupling_scale;
                const auto expected=pair.expected_coupling[i*count+j];
                difference+=(value-expected)*(value-expected);reference+=static_cast<long double>(expected)*expected;
                normalized[i*count+j]=static_cast<double>(value/pair.row_norms[i]);
                valid=valid&&std::isfinite(value)&&std::isfinite(normalized[i*count+j]);
            }
            valid=valid&&reference>0;
            const auto change=reference>0?static_cast<double>(std::sqrt(difference/reference)):std::numeric_limits<double>::infinity();
            const auto minimum=paired_minimum_singular(normalized,count);
            valid=valid&&std::isfinite(change)&&change<=1e-10&&std::isfinite(minimum)&&minimum>0;
            local_change=std::max(local_change,change);local_minimum=std::min(local_minimum,minimum);
        }
    } catch(const std::exception&) {valid=false;}
    check(comm,valid,"energy transfer changed a selected discrete pressure/velocity coarse pair");
    EONSIM_PETSC(MPI_Allreduce(&local_change,&transfer.stats.pressure_pair_relative_change,1,MPI_DOUBLE,MPI_MAX,comm));
    EONSIM_PETSC(MPI_Allreduce(&local_minimum,&transfer.stats.pressure_pair_min_singular,1,MPI_DOUBLE,MPI_MIN,comm));
}


} // namespace eonsim::fsi_mg_detail
