#pragma once
#include "pc_internal.hpp"
#include <petscblaslapack.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace eonsim::pc_detail {
// X contains the supplied response snapshots, with their original weights.
// Its singular values measure only the sampled space. They describe the
// restricted operator when the corresponding input columns are orthonormal.
// Right singular vectors combine paired load and response columns identically.
class TraceSpectrum {
public:
    static constexpr int capacity=12;
    using Coordinates=std::array<double,capacity>;
    struct Selection {
        std::vector<int> modes;
        double captured=0.;
        bool weighted=false;
    };
private:
    std::vector<std::vector<double>> samples;
    std::vector<double> vectors,values;
    PetscInt begin=0,global=0;
    bool compatible=true;
    int retained=0;

public:
    void clear() {
        samples.clear();
        vectors.clear();
        values.clear();
        retained=0;
        compatible=true;
    }
    void add(Vec x) {
        PetscInt first,last,total;
        EONSIM_PETSC(VecGetOwnershipRange(x,&first,&last));
        EONSIM_PETSC(VecGetSize(x,&total));
        if(samples.empty()) { begin=first; global=total; }
        else compatible=compatible&&first==begin&&total==global&&
                        last-first==static_cast<PetscInt>(samples.front().size());
        if(samples.size()==capacity) { compatible=false; return; }
        auto& column=samples.emplace_back(static_cast<std::size_t>(last-first));
        const PetscScalar* data=nullptr;
        EONSIM_PETSC(VecGetArrayRead(x,&data));
        if(!column.empty()) std::copy_n(data,column.size(),column.begin());
        EONSIM_PETSC(VecRestoreArrayRead(x,&data));
        vectors.clear();
        values.clear();
        retained=0;
    }

    // Numerical rank of X from the small Gram matrix. Do not use the
    // unresolved nullspace for a coarse correction.
    int rank() const { return retained; }
    double sigma(int index) const { return values.at(index); }
    std::vector<double> mode(int index) const {
        const int n=static_cast<int>(values.size());
        if(index<0||index>=n) throw std::out_of_range("trace spectrum mode unavailable");
        const auto first=vectors.begin()+(n-1-index)*n;
        return {first,first+n};
    }

    // X = C T is the pressure defect on orthonormal training loads U.
    // For measured, unit length interface loads L, history stores U^T L.
    // Left singular vectors of X are orthogonal, so the squared response
    // energies sigma_i^2 ||w_i^T U^T L||^2 add exactly on those loads.
    // Sorting these contributions picks the best subset of this POD frame,
    // not necessarily a prefix of the unweighted singular values.
    Selection select(int cap,double target,const std::vector<Coordinates>& history) const {
        Selection result;
        if(!retained||cap<=0) return result;
        if(!std::isfinite(target)||target<0.||target>1.)
            throw std::runtime_error("invalid trace energy fraction");
        std::array<double,capacity> energy{};
        std::array<int,capacity> order{};
        const int n=static_cast<int>(values.size());
        double total=0.;
        for(int i=0;i<retained;++i) {
            order[i]=i;
            const double s=values[i]/values.front();
            double weight=0.;
            const auto w=vectors.data()+(n-1-i)*n;
            if(target>0.) for(const auto& load:history) {
                double dot=0.;
                for(int j=0;j<n;++j) dot+=w[j]*load[j];
                weight+=dot*dot;
            }
            energy[i]=s*s*weight;
            total+=energy[i];
        }
        if(!std::isfinite(total)) throw std::runtime_error("nonfinite weighted trace energy");
        if(total>0.) {
            result.weighted=true;
            std::stable_sort(order.begin(),order.begin()+retained,
                             [&](int i,int j){return energy[i]>energy[j];});
        } else {
            // Bootstrap, no observable pressure error, or fixed-rank mode.
            for(int i=0;i<retained;++i) {
                const double s=values[i]/values.front();
                energy[i]=s*s;
                total+=energy[i];
            }
        }
        double kept=0.;
        for(int i=0;i<std::min(retained,cap);++i) {
            if(target>0.&&energy[order[i]]==0.) break;
            result.modes.push_back(order[i]);
            kept+=energy[order[i]];
            if(target>0.&&target<1.&&kept>=target*total) break;
        }
        result.captured=std::min(kept/total,1.);
        return result;
    }

    // A null label computes the same POD basis without logging diagnostics.
    void report(MPI_Comm comm,PetscInt generation,const char* label) {
        const int n=static_cast<int>(samples.size());
        double scale=0.;
        for(const auto& column:samples) for(const auto x:column)
            scale=std::isfinite(x)?std::max(scale,std::abs(x)):std::numeric_limits<double>::infinity();
        double bounds[]={double(n),-double(n),compatible?scale:-1.,compatible?0.:1.};
        if(MPI_Allreduce(MPI_IN_PLACE,bounds,4,MPI_DOUBLE,MPI_MAX,comm)!=MPI_SUCCESS)
            throw std::runtime_error("trace snapshot reduction failed");
        if(bounds[0]!=-bounds[1]||bounds[3]||!std::isfinite(bounds[2]))
            throw std::runtime_error("trace snapshots require up to 12 finite columns with matching ownership");
        if(!n) return;
        scale=bounds[2];
        // Common scaling preserves relative amplitudes, including snapshots
        // whose unscaled squared norms would underflow or overflow.
        vectors.assign(n*n,0.);
        if(scale>0.) {
            std::array<double,capacity> row{};
            for(std::size_t i=0;i<samples.front().size();++i) {
                for(int j=0;j<n;++j) row[j]=samples[j][i]/scale;
                for(int j=0;j<n;++j) for(int k=0;k<=j;++k) vectors[k+n*j]+=row[k]*row[j];
            }
        }
        if(MPI_Allreduce(MPI_IN_PLACE,vectors.data(),n*n,MPI_DOUBLE,MPI_SUM,comm)!=MPI_SUCCESS)
            throw std::runtime_error("trace Gram reduction failed");
        // Broadcast a single frame even for repeated singular values. Ranks
        // must not disagree about signs or rotations inside a degenerate space.
        int owner=0;
        if(MPI_Comm_rank(comm,&owner)!=MPI_SUCCESS) throw std::runtime_error("trace spectrum rank failed");
        std::array<double,capacity> lambda{};
        if(!owner) {
            PetscBLASInt dim=n,work_size=3*n,info=0;
            std::array<double,3*capacity> work{};
            LAPACKsyev_("V","U",&dim,vectors.data(),&dim,lambda.data(),work.data(),&work_size,&info);
            if(info) lambda[0]=std::numeric_limits<double>::quiet_NaN();
        }
        if(MPI_Bcast(lambda.data(),n,MPI_DOUBLE,0,comm)!=MPI_SUCCESS||
           MPI_Bcast(vectors.data(),n*n,MPI_DOUBLE,0,comm)!=MPI_SUCCESS)
            throw std::runtime_error("trace spectrum broadcast failed");
        const auto finite=[](double x){return std::isfinite(x);};
        const double cutoff=256*std::numeric_limits<double>::epsilon()*lambda[n-1];
        if(!std::all_of(lambda.begin(),lambda.begin()+n,finite)||lambda[0]<-cutoff||
           !std::all_of(vectors.begin(),vectors.end(),finite))
            throw std::runtime_error("invalid trace snapshot eigensystem");
        // LAPACK orders eigenvalues from small to large. Sum tails in that
        // order to avoid cancellation when the first few modes dominate.
        std::array<double,capacity+1> prefix{};
        retained=0;
        values.resize(n);
        for(int j=0;j<n;++j) {
            if(lambda[j]<=cutoff) lambda[j]=0.;
            else ++retained;
            prefix[j+1]=prefix[j]+lambda[j];
            values[n-1-j]=scale*std::sqrt(lambda[j]);
        }
        if(!std::isfinite(values.front())) throw std::runtime_error("trace singular value overflow");
        if(!label) return;
        const double total=prefix[n];
        for(int j=n-1;j>=0;--j) {
            const double tail=total>0.?prefix[j]/total:0.;
            EONSIM_PETSC(PetscPrintf(comm,"trace_spectrum generation=%" PetscInt_FMT
                " label=%s columns=%d index=%d sigma=%.12g energy=%.12g cumulative=%.12g tail=%.12g\n",
                generation,label,n,n-j,values[n-1-j],total>0.?lambda[j]/total:0.,
                total>0.?1.-tail:0.,std::sqrt(tail)));
        }
    }
};
} // namespace eonsim::pc_detail
