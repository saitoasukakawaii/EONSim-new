#include "coarse_space.hpp"
#include "../fsi_mg_options.hpp"
#include <petscblaslapack.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>

namespace eonsim::fsi_mg_detail {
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

namespace {
// Minimize ||B z|| for z orthogonal to the retained aggregate candidates.
// Store only Householder reflectors. B is row-major, so LAPACK sees B^T
// and the trailing rows of Q^T B^T are (B Q_perp)^T.
PetscInt complement_enrichment(std::vector<double>& block,PetscInt rows,PetscInt maximum,
    double threshold,std::vector<std::vector<double>>& basis) {
    PetscBLASInt n=0,k=0,info=0;
    EONSIM_PETSC(PetscBLASIntCast(rows,&n));
    EONSIM_PETSC(PetscBLASIntCast(static_cast<PetscInt>(basis.size()),&k));
    const PetscBLASInt free=n-k;
    if(free<=1) return 0; // Keep the same one-row coarsening margin.
    const PetscBLASInt lwork=std::max(n,3*free-1);
    std::vector<double> qr(static_cast<std::size_t>(n)*k),tau(k),work(lwork);
    for(PetscBLASInt j=0;j<k;++j) std::copy(basis[j].begin(),basis[j].end(),qr.data()+j*n);
    if(k>0) {
        LAPACKgeqrf_(&n,&k,qr.data(),&n,tau.data(),work.data(),&lwork,&info);
        if(info) throw std::runtime_error("Aggregate candidate QR failed");
        LAPACKormqr_("L","T",&n,&n,&k,qr.data(),&n,tau.data(),block.data(),&n,work.data(),&lwork,&info);
        if(info) throw std::runtime_error("Aggregate spectral projection failed");
    }
    const double one=1.,zero=0.;
    std::vector<double> normal(static_cast<std::size_t>(free)*free),values(free);
    BLASsyrk_("U","N",&free,&n,&one,block.data()+k,&n,&zero,normal.data(),&free);
    LAPACKsyev_("V","U",&free,normal.data(),&free,values.data(),work.data(),&lwork,&info);
    if(info||!std::all_of(values.begin(),values.end(),[](double v){return std::isfinite(v);}))
        throw std::runtime_error("Aggregate complementary eigensolve failed");
    const auto cutoff=threshold*std::max(0.,values.back());
    PetscBLASInt selected=0;
    while(selected<maximum&&selected+1<free&&values[selected]<=cutoff) ++selected;
    if(!selected) return 0;
    std::vector<double> modes(static_cast<std::size_t>(n)*selected,0.);
    for(PetscBLASInt j=0;j<selected;++j)
        std::copy_n(normal.data()+j*free,free,modes.data()+j*n+k);
    if(k>0) {
        LAPACKormqr_("L","N",&n,&selected,&k,qr.data(),&n,tau.data(),modes.data(),&n,work.data(),&lwork,&info);
        if(info) throw std::runtime_error("Aggregate spectral back transformation failed");
    }
    for(PetscBLASInt j=0;j<selected;++j)
        basis.emplace_back(modes.begin()+j*n,modes.begin()+(j+1)*n);
    return selected;
}
} // namespace

// Aggregate-local spectral enrichment uses the complete mixed principal block
// (including pressure and off-diagonal physical couplings), row-scaled before
// forming its positive normal energy. It is a local low-energy proxy, not a
// global eigenvalue computation or a claimed inf-sup certificate.
PetscInt spectral_enrichment(Mat matrix,PetscInt begin,const std::vector<PetscInt>& rows,
    PetscInt maximum,double threshold,std::vector<std::vector<double>>& basis,bool complement) {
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
    if(complement) return complement_enrichment(block,n,maximum,threshold,basis);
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
    const LevelData& fine,PetscInt maximum,double threshold,std::vector<std::vector<double>>& basis,bool complement) {
    std::vector<PetscInt> primal,positions;
    for(std::size_t i=0;i<rows.size();++i) if(!is_pressure(fine.semantics[rows[i]])) {
        primal.push_back(rows[i]);positions.push_back(static_cast<PetscInt>(i));
    }
    std::vector<std::vector<double>> restricted;
    for(const auto& q:basis) {
        std::vector<double> v;for(auto i:positions) v.push_back(q[i]);append_basis(std::move(v),restricted);
    }
    const auto previous=restricted.size();
    spectral_enrichment(matrix,begin,primal,maximum,threshold,restricted,complement);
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
    std::vector<std::vector<double>>& basis,bool saddle_point) {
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

Candidate candidate_scales(MPI_Comm comm,const LevelData& data) {
    Candidate local{},global{};
    for(const auto& row:data.candidates) for(std::size_t c=0;c<candidate_count;++c)
        local[c]=std::max(local[c],std::abs(row[c]));
    EONSIM_PETSC(MPI_Allreduce(local.data(),global.data(),static_cast<int>(candidate_count),MPI_DOUBLE,MPI_MAX,comm));
    for(auto& value:global) if(value==0) value=1.;
    return global;
}
} // namespace eonsim::fsi_mg_detail
