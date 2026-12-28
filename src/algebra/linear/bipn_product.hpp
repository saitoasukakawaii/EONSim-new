#pragma once
#include "nest_product.hpp"
#include <array>
#include <vector>

namespace eonsim::nonlinear_detail {
// W[g] = A Pi[g] z. Pi partitions the input columns only. Every off-rank
// unknown is imported once, even if several equation blocks depend on it.
// The output vectors always use the original reduced equation ordering.
class BipnProduct {
    // AIJ: on graph changes classify each entry by its column owner. Keep a
    // gather permutation from PETSc to the existing row-SIMD format. An exact
    // Jacobian publication refreshes the coefficients, including stored zeros.
    struct Part {
        OuterSpMV::Block block;
        std::vector<PetscInt> gather;

        void build(const std::vector<PetscInt>& ia,const std::vector<PetscInt>& ja,
                   const std::vector<PetscInt>& source,std::size_t cols) {
            block={};
            const auto rows=static_cast<PetscInt>(ia.size()-1);
            if(cols<=65536) block.build(rows,ia.data(),ja.data(),block.narrow,false,false);
            else block.build(rows,ia.data(),ja.data(),block.wide,false,false);
            gather.resize(source.size());
            for(const auto& p:block.panels) {
                const auto lanes=std::abs(int(p.width));
                for(PetscInt j=0;j<p.n;++j)
                    for(int k=0;k<lanes;++k)
                        gather[p.offset+j*lanes+k]=source[p.offset+k*p.n+j];
            }
        }
    };

    struct Side {
        std::array<Part,3> part;
        PetscObjectId identity=0;
        PetscObjectState pattern=0;

        void update(Mat a,const std::vector<int>& labels,int n,bool changed) {
            PetscObjectId id;
            PetscObjectState state;
            EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(a),&id));
            EONSIM_PETSC(MatGetNonzeroState(a,&state));
            if(changed||!identity||id!=identity||state!=pattern) {
                identity=0;
                const PetscInt *ia=nullptr,*ja=nullptr;
                PetscInt rows=0;
                PetscBool available=PETSC_FALSE;
                EONSIM_PETSC(MatGetRowIJ(a,0,PETSC_FALSE,PETSC_FALSE,&rows,&ia,&ja,&available));
                if(!available) throw std::runtime_error("BIPN requires CPU AIJ row access");
                try {
                    std::array<std::vector<PetscInt>,3> start,col,source;
                    for(int g=0;g<n;++g) start[g].resize(rows+1);
                    for(PetscInt i=0;i<rows;++i) {
                        for(PetscInt j=ia[i];j<ia[i+1];++j) {
                            const auto g=labels.at(ja[j]);
                            source[g].push_back(j);
                            col[g].push_back(ja[j]);
                        }
                        for(int g=0;g<n;++g) start[g][i+1]=static_cast<PetscInt>(col[g].size());
                    }
                    for(int g=0;g<n;++g)
                        part[g].build(start[g],col[g],source[g],labels.size());
                } catch(...) {
                    (void)MatRestoreRowIJ(a,0,PETSC_FALSE,PETSC_FALSE,&rows,&ia,&ja,&available);
                    throw;
                }
                EONSIM_PETSC(MatRestoreRowIJ(a,0,PETSC_FALSE,PETSC_FALSE,&rows,&ia,&ja,&available));
                identity=id;
                pattern=state;
            }
            const PetscScalar* src=nullptr;
            EONSIM_PETSC(MatSeqAIJGetArrayRead(a,&src));
            for(int g=0;g<n;++g) {
                const auto& order=part[g].gather;
                auto* dst=part[g].block.values.data();
                for(std::size_t j=0;j<order.size();++j) dst[j]=src[order[j]];
            }
            EONSIM_PETSC(MatSeqAIJRestoreArrayRead(a,&src));
        }
    };

    // M5 uses (fluid velocity, pressure including RCR ports, structure, ALE).
    static int group(int column,int n) noexcept {
        return column==1?1:(n==3&&column>=2?2:0);
    }
    static bool mapped(Mat a,const NestProduct& op,int n,const std::vector<int>& labels) {
        if(op.order.size()!=labels.size()) return false;
        std::size_t index=0;
        for(int j=0;j<4;++j) {
            Mat leaf=nullptr;
            PetscInt nc;
            EONSIM_PETSC(MatNestGetSubMat(a,j,j,&leaf));
            EONSIM_PETSC(MatGetLocalSize(leaf,nullptr,&nc));
            for(PetscInt i=0;i<nc;++i,++index) {
                if(index>=op.order.size()) return false;
                const auto physical=static_cast<std::size_t>(op.order[index]);
                if(physical>=labels.size()||labels[physical]!=group(j,n)) return false;
            }
        }
        return index==op.order.size();
    }

    struct Plan {
        enum class Route { unknown,fallback,nest,aij };
        Route route=Route::unknown;
        PetscObjectId graph=0;
        PetscOwner<PetscSF,PetscSFDestroy> halo;
        std::vector<PetscInt> ghost;
        std::vector<int> labels,far_labels;
        std::vector<PetscScalar> remote;
        Side local,far;

        void prepare(Mat a,Vec z,Vec* w,int n,const std::vector<int>& groups,NestProduct* op) {
            const auto obj=reinterpret_cast<PetscObject>(a);
            const auto comm=PetscObjectComm(obj);
            PetscBool seq=PETSC_FALSE,mpi=PETSC_FALSE,assembled=PETSC_FALSE;
            EONSIM_PETSC(PetscObjectTypeCompare(obj,MATSEQAIJ,&seq));
            EONSIM_PETSC(PetscObjectTypeCompare(obj,MATMPIAIJ,&mpi));
            EONSIM_PETSC(MatAssembled(a,&assembled));
            PetscInt r0=0,r1=0,c0=0,c1=0;
            bool ok=assembled&&(seq||mpi||op);
            if(ok) {
                EONSIM_PETSC(MatGetOwnershipRange(a,&r0,&r1));
                EONSIM_PETSC(MatGetOwnershipRangeColumn(a,&c0,&c1));
                const auto matches=[&](Vec v) {
                    PetscInt lo,hi;
                    PetscBool host=PETSC_FALSE;
                    EONSIM_PETSC(VecGetOwnershipRange(v,&lo,&hi));
                    const auto vec=reinterpret_cast<PetscObject>(v);
                    EONSIM_PETSC(PetscObjectTypeCompare(vec,VECMPI,&host));
                    if(!host) EONSIM_PETSC(PetscObjectTypeCompare(vec,VECSEQ,&host));
                    return host&&lo==r0&&hi==r1;
                };
                ok=r0==c0&&r1==c1&&groups.size()==static_cast<std::size_t>(r1-r0)&&matches(z);
                for(int g=0;g<n&&ok;++g) {
                    ok=w[g]!=z&&matches(w[g]);
                    for(int k=0;k<g;++k) ok=ok&&w[g]!=w[k];
                }
                if(ok&&op) ok=mapped(a,*op,n,groups);
                if(ok&&!op) for(int g:groups) if(g<0||g>=n) { ok=false; break; }
            }
            PetscObjectId id=0;
            EONSIM_PETSC(PetscObjectGetId(obj,&id));
            Mat diag=a,off=nullptr;
            const PetscInt* columns=nullptr;
            PetscInt count=0;
            if(ok&&mpi) {
                EONSIM_PETSC(MatMPIAIJGetSeqAIJ(a,&diag,&off,&columns));
                EONSIM_PETSC(MatGetLocalSize(off,nullptr,&count));
                ok=!count||columns;
            }
            // A different ghost order or a changed owner label on just one
            // rank must trigger a collective rebuild, including send-only ranks.
            const bool changed=!op&&(id!=graph||groups!=labels||
                (mpi&&(!halo.get()||ghost.size()!=static_cast<std::size_t>(count)||
                      (count&&columns&&!std::equal(ghost.begin(),ghost.end(),columns)))));
            const int request=!ok?1:changed?2:0;
            int decision=0;
            collective::check(comm,MPI_Allreduce(&request,&decision,1,MPI_INT,MPI_BOR,comm));
            if(decision&1) { route=Route::fallback; return; }
            if(op) { route=Route::nest; return; }
            if(decision&2) {
                graph=0;
                collective::local_stage(comm,"BIPN column grouping",[&] {
                    labels=groups;
                    ghost.resize(count);
                    far_labels.resize(count);
                    remote.resize(count);
                    if(count) std::copy_n(columns,count,ghost.data());
                });
                halo={};
                if(mpi) {
                    PetscLayout layout=nullptr;
                    EONSIM_PETSC(MatGetLayouts(a,nullptr,&layout));
                    EONSIM_PETSC(PetscSFCreate(comm,halo.put()));
                    EONSIM_PETSC(PetscSFSetGraphLayout(halo.get(),layout,count,nullptr,PETSC_COPY_VALUES,columns));
                    EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPI_INT,labels.data(),far_labels.data(),MPI_REPLACE));
                    EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPI_INT,labels.data(),far_labels.data(),MPI_REPLACE));
                }
            }
            collective::local_stage(comm,"BIPN values",[&] {
                local.update(diag,labels,n,decision&2);
                if(mpi) far.update(off,far_labels,n,decision&2);
            });
            graph=id;
            route=Route::aij;
        }

        void multiply(const PetscScalar* src,PetscScalar** dst,int n,std::size_t rows) {
            if(halo.get()) EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPIU_SCALAR,src,remote.data(),MPI_REPLACE));
            for(int g=0;g<n;++g) {
                if(rows) std::fill_n(dst[g],rows,0.);
                local.part[g].block.multiply<false>(src,dst[g]);
            }
            if(!halo.get()) return;
            EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPIU_SCALAR,src,remote.data(),MPI_REPLACE));
            for(int g=0;g<n;++g) far.part[g].block.multiply<true>(remote.data(),dst[g]);
        }
    };
    std::array<Plan,2> plans;

    static void multiply_nest(NestProduct& op,const PetscScalar* src,PetscScalar** dst,int n) {
        // The native MatNest publication invalidates both panel types. Keep
        // them coherent with normal Arnoldi and H4 products sharing this graph.
        const auto start=MPI_Wtime();
        if(!op.current) {
            for(auto& panel:op.panels) panel.refresh();
            for(int k=0;k<2;++k) op.streams[k].refresh(op.panels.data()+16*k);
            op.current=true;
            ++op.refreshes;
            op.refresh_seconds+=MPI_Wtime()-start;
        }
        // A failed local read must still let peers complete this halo.
        // No PETSc matrix access occurs between begin and end.
        NestProduct::ReadViews views;
        const auto read_error=op.borrow?views.acquire(op.panels.data()):PETSC_SUCCESS;
        if(!read_error) op.classify(views);
        auto multiply=[&](int side,const PetscScalar* in) {
            auto output=[&](int column) { return dst[group(column,n)]; };
            if(op.blocks[side].compact_bytes())
                op.blocks[side].grouped(in,output,views.data+16*side);
            else for(int k=16*side;k<16*(side+1);++k)
                views.add(op.panels.data(),k,in,output(k%4));
        };
        const bool fixed=op.accel&8;
        if(fixed) op.fixed.start(src);
        else EONSIM_PETSC(PetscSFBcastBegin(op.halo.get(),MPIU_SCALAR,src,op.ghost.data(),MPI_REPLACE));
        for(int g=0;g<n;++g) if(!op.order.empty()) std::fill_n(dst[g],op.order.size(),0.);
        if(!read_error) multiply(0,src);
        const auto wait=MPI_Wtime();
        if(fixed) op.fixed.finish();
        else EONSIM_PETSC(PetscSFBcastEnd(op.halo.get(),MPIU_SCALAR,src,op.ghost.data(),MPI_REPLACE));
        op.wait_seconds+=MPI_Wtime()-wait;
        if(read_error) check_petsc(read_error,"MatSeqAIJGetArrayRead (BIPN)");
        const auto* far=fixed?op.fixed.recv.data():op.ghost.data();
        multiply(1,far);
        if(op.borrow) EONSIM_PETSC(views.release());
        ++op.exchanges;
        ++op.single;
        op.single_seconds+=MPI_Wtime()-start;
    }

public:
    // A, each partition, and vector layouts stay fixed inside one linear
    // solve. Call begin_solve again after every tangent publication. Only the
    // AIJ graph and its storage are reused, never borrowed PETSc CSR arrays.
    void begin_solve() noexcept {
        for(auto& p:plans) p.route=Plan::Route::unknown;
    }
    bool apply(Mat a,Vec z,Vec* w,int n,const std::vector<int>& groups) {
        if(n!=2&&n!=3) return false;
        auto& p=plans[n-2];
        auto* op=NestProduct::find(a);
        if(p.route==Plan::Route::unknown) p.prepare(a,z,w,n,groups,op);
        if(p.route==Plan::Route::fallback) return false;
        const PetscScalar* src=nullptr;
        PetscScalar* dst[3]{};
        EONSIM_PETSC(VecGetArrayRead(z,&src));
        int acquired=0;
        try {
            while(acquired<n) {
                EONSIM_PETSC(VecGetArrayWrite(w[acquired],dst+acquired));
                ++acquired;
            }
            if(p.route==Plan::Route::nest) multiply_nest(*op,src,dst,n);
            else p.multiply(src,dst,n,groups.size());
        } catch(...) {
            while(acquired) { --acquired; (void)VecRestoreArrayWrite(w[acquired],dst+acquired); }
            (void)VecRestoreArrayRead(z,&src);
            throw;
        }
        for(int g=0;g<n;++g) EONSIM_PETSC(VecRestoreArrayWrite(w[g],dst+g));
        EONSIM_PETSC(VecRestoreArrayRead(z,&src));
        return true;
    }
};
}
