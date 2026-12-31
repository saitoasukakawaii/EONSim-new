#pragma once
#include "fsi_native_coo.hpp"
#include "../linear/nest_product.hpp"
#include <memory>
#include <algorithm>
#include <cmath>
#include <stdexcept>

// Modes 1/2 extract from AIJ, 3/4 assemble leaves from producer COO slots.
// Mode 5 has no root AIJ. A and P are separate four-field MATNEST objects.
// The compact trace PC can borrow lower couplings without assuming symmetry.
namespace eonsim::nonlinear_detail {
struct FsiNest {
    using Matrix=PetscOwner<Mat,MatDestroy>;
    using Vector=PetscOwner<Vec,VecDestroy>;
    struct Level {
        PetscOwner<IS,ISDestroy> index[4];
        IS sets[4]{};
        Matrix blocks[16],matrix;
        int n=0;
        void init(Mat parent,const PcBlock& plan,int count,bool compact=false) {
            const auto comm=PetscObjectComm((PetscObject)parent);
            PetscInt lo=plan.begin,hi=lo+static_cast<PetscInt>(plan.root_rows.size());
            if(!compact) EONSIM_PETSC(MatGetOwnershipRange(parent,&lo,&hi));
            n=count;
            std::vector<PetscInt> cover;
            for(int i=0;i<n;++i) {
                const auto& ids=plan.children.at(i).parent_rows;
                cover.insert(cover.end(),ids.begin(),ids.end());
                EONSIM_PETSC(ISCreateGeneral(comm,ids.size(),ids.data(),PETSC_COPY_VALUES,index[i].put()));
                sets[i]=index[i].get();
            }
            std::sort(cover.begin(),cover.end());
            int bad=cover.size()!=std::size_t(hi-lo);
            for(auto id:cover) bad|=id!=lo++;
            if(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||bad)
                throw std::runtime_error("FSI MatNest requires exact disjoint local coverage");
        }
        void extract(Mat parent,bool graph) {
            for(int k=0;k<n*n;++k) {
                if(graph) blocks[k]=Matrix{};
                EONSIM_PETSC(MatCreateSubMatrix(parent,sets[k/n],sets[k%n],
                    graph?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX,blocks[k].put()));
            }
        }
        MatInfo aggregate{};
        void publish(bool graph,Mat fluid=nullptr,const MatInfo* fluid_info=nullptr) {
            if(graph) {
                aggregate={};
                Mat parts[16]{};
                for(int k=0;k<n*n;++k) parts[k]=blocks[k].get();
                if(fluid) parts[0]=fluid;
                if(!matrix.get()) {
                    EONSIM_PETSC(MatCreateNest(PetscObjectComm((PetscObject)parts[0]),n,sets,n,sets,parts,matrix.put()));
                    EONSIM_PETSC(MatNestSetVecType(matrix.get(),VECSTANDARD));
                } else EONSIM_PETSC(MatNestSetSubMats(matrix.get(),n,sets,n,sets,parts));
                for(int k=0;k<n*n;++k) {
                    Mat block=nullptr;
                    EONSIM_PETSC(MatNestGetSubMat(matrix.get(),k/n,k%n,&block));
                    if(block!=parts[k]) throw std::runtime_error("MatNest child identity mismatch");
                    MatInfo info{};
                    PetscInt m,l;
                    EONSIM_PETSC(MatGetSize(block,&m,&l));
                    if(!k&&fluid_info) info=*fluid_info;
                    else EONSIM_PETSC(MatGetInfo(blocks[k].get(),MAT_GLOBAL_SUM,&info));
                    aggregate.nz_used+=info.nz_used;
                    aggregate.nz_allocated+=info.nz_allocated;
                    EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)block),
                        "nest_block fields=%d row=%d col=%d m=%d n=%d nnz=%.0f payload_estimate_bytes=%.0f\n",
                        n,k/n,k%n,int(m),int(l),info.nz_used,info.nz_allocated*(sizeof(PetscInt)+sizeof(PetscScalar))));
                }
            }
            EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        }
    } top,fluid,frozen;
    Mat source=nullptr;
    std::unique_ptr<NativeFsiCoo> native;
    PetscBool report=PETSC_FALSE;
    bool aij_current=true;
    bool from_coo() const { return mode==3||mode==4; }
    bool exact_nest() const { return mode==2||mode==4||mode==5; }
    PetscInt mode=0;
    PetscBool check=PETSC_FALSE;
    PetscObjectState pattern=0;
    int updates=0;
    bool startup=false;
    Mat root() const { return top.matrix.get(); }
    Mat a() const { return exact_nest()?root():source; }
    Mat p() const { return mode==5?frozen.matrix.get():exact_nest()?source:root(); }

    static double verify(Mat original,Mat candidate) {
        Vector x,y,z;
        EONSIM_PETSC(MatCreateVecs(original,x.put(),y.put()));
        EONSIM_PETSC(VecDuplicate(y.get(),z.put()));
        PetscInt lo,hi;
        PetscScalar* v;
        EONSIM_PETSC(VecGetOwnershipRange(x.get(),&lo,&hi));
        EONSIM_PETSC(VecGetArrayWrite(x.get(),&v));
        for(auto i=lo;i<hi;++i) v[i-lo]=std::sin(713.+double(i)*1.618033989);
        EONSIM_PETSC(VecRestoreArrayWrite(x.get(),&v));
        double worst=0;
        for(int op=0;op<3;++op) {
            auto action=[&](Mat mat,Vec out) {
                if(op==0) EONSIM_PETSC(MatMult(mat,x.get(),out));
                else if(op==1) EONSIM_PETSC(MatMultAdd(mat,x.get(),x.get(),out));
                else EONSIM_PETSC(MatGetDiagonal(mat,out));
            };
            action(original,y.get()); action(candidate,z.get());
            PetscReal ref,diff;
            EONSIM_PETSC(VecNorm(y.get(),NORM_2,&ref));
            EONSIM_PETSC(VecAXPY(z.get(),-1.,y.get()));
            EONSIM_PETSC(VecNorm(z.get(),NORM_2,&diff));
            if(!std::isfinite(diff)||!std::isfinite(ref)||diff>std::max(1e-13,1e-11*ref))
                throw std::runtime_error("Converted MatNest action disagrees with constrained AIJ");
            worst=std::max(worst,diff/std::max(.01,double(ref)));
        }
        return worst;
    }

    // M5 exposes all directed couplings separately. The two nested
    // matrices share the numbering, never their numeric leaf storage.
    void init_split(Mat layout,const PcBlock& plan,const std::vector<PetscInt>& rows,
                    const std::vector<PetscInt>& cols,std::vector<PetscScalar>& values,
                    const std::vector<PetscInt>& constraints,std::vector<std::uint32_t>& permutation) {
        if(!plan.nodal_trace||plan.children.size()!=3||plan.children[0].children.size()!=2)
            throw std::runtime_error("M5 requires the four physical nodal_trace fields");
        const auto& f=plan.children[0];
        const PcBlock* fields[]={&f.children[0],&f.children[1],&plan.children[1],&plan.children[2]};
        const auto comm=PetscObjectComm((PetscObject)layout);
        top.n=frozen.n=4;
        for(int i=0;i<4;++i) {
            const auto& ids=fields[i]->root_rows;
            EONSIM_PETSC(ISCreateGeneral(comm,ids.size(),ids.data(),PETSC_COPY_VALUES,top.index[i].put()));
            top.sets[i]=frozen.sets[i]=top.index[i].get();
        }
        native=std::make_unique<NativeFsiCoo>();
        native->report=report;
        native->init(layout,plan,rows,cols,values,constraints,top.blocks,nullptr,&permutation);
        native->direct=values.data();
        for(int k=0;k<16;++k)
            EONSIM_PETSC(MatDuplicate(top.blocks[k].get(),MAT_DO_NOT_COPY_VALUES,frozen.blocks[k].put()));
        top.publish(true);
        frozen.publish(true);
        source=root();
        aij_current=false;
        const std::vector<PetscInt>* maps[4];
        for(int i=0;i<4;++i) maps[i]=&fields[i]->root_rows;
        NestProduct::attach(root(),maps);
    }
    void publish_split() {
        native->next();
        for(int k=0;k<16;++k) native->publish(k);
        top.publish(false);
        ++updates;
        auto* product=NestProduct::find(root());
        product->invalidate();
        if(product->after_publish) product->after_publish(*product);
        if(check||updates==1) {
            const double validation_start=MPI_Wtime();
            Vector x[6],y[6],ref[6];
            PetscReal scales[6]{};
            Vec in[6],out[6];
            const bool all=product->accel&1;
            if(updates==1) EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)root()),
                "nest_kernels flags=%d local_simd=%d remote_simd=%d history_max=%d persistent=%d\n",
                int(product->accel),int(product->streams[0].active),int(product->streams[1].active),
                all?6:4,int(bool(product->accel&8))));
            if(updates==1&&product->block_requested) {
                for(int side=0;side<2;++side) {
                    const auto& b=product->blocks[side];
                    EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)root()),
                        "nest_block_spmv rank=0 side=%s active=%d nnz=%llu shared_nnz=%llu groups4=%llu groups3=%llu shifted=%llu triples=%llu\n",
                        side?"remote":"local",int(b.active()),static_cast<unsigned long long>(b.nnz),
                        static_cast<unsigned long long>(b.shared_nnz),static_cast<unsigned long long>(b.groups4),
                        static_cast<unsigned long long>(b.groups3),static_cast<unsigned long long>(b.shifted),
                        static_cast<unsigned long long>(b.triples)));
                }
            }
            // The same inputs occur in several widths. Form each independent
            // MatNest reference once for this exact matrix generation.
            for(int w=0;w<(all?6:4);++w) {
                EONSIM_PETSC(MatCreateVecs(root(),x[w].put(),ref[w].put()));
                EONSIM_PETSC(VecDuplicate(ref[w].get(),y[w].put()));
                in[w]=x[w].get(); out[w]=y[w].get();
                PetscInt lo,hi;
                PetscScalar* v;
                EONSIM_PETSC(VecGetOwnershipRange(in[w],&lo,&hi));
                EONSIM_PETSC(VecGetArrayWrite(in[w],&v));
                for(auto i=lo;i<hi;++i) v[i-lo]=std::sin((w+1.)*(i+1.31));
                EONSIM_PETSC(VecRestoreArrayWrite(in[w],&v));
                EONSIM_PETSC(MatMult(root(),in[w],ref[w].get()));
                EONSIM_PETSC(VecNorm(ref[w].get(),NORM_2,&scales[w]));
            }
            double worst=0;
            auto compare=[&](int w) {
                const auto scale=scales[w];
                PetscReal diff;
                EONSIM_PETSC(VecAYPX(out[w],-1.,ref[w].get()));
                EONSIM_PETSC(VecNorm(out[w],NORM_2,&diff));
                if(!std::isfinite(diff)||!std::isfinite(scale)||diff>std::max(1e-13,1e-11*scale))
                    throw std::runtime_error("M5 fused product differs from MatNest");
                worst=std::max(worst,diff/std::max(.01,double(scale)));
            };
            const auto old_single=product->single_seconds,old_batch=product->batch_seconds;
            const auto old_wait=product->wait_seconds;
            const auto old_traffic=product->traffic;
            const auto old_packets=product->simd_packets,old_pairs=product->h4_pairs;
            product->apply<1>(in,out);
            compare(0);
            const double single_error=worst;
            worst=0;
            product->apply<4>(in,out);
            for(int w=0;w<4;++w) compare(w);
            if(all) {
                product->apply<1>(in,out,true); compare(0);
                product->apply<2>(in,out); for(int w=0;w<2;++w) compare(w);
                product->apply<3>(in,out); for(int w=0;w<3;++w) compare(w);
                product->apply<5>(in,out); for(int w=0;w<5;++w) compare(w);
                product->apply<6>(in,out); for(int w=0;w<6;++w) compare(w);
                product->batch-=5;
                product->exchanges-=5;
            }
            product->single_seconds=old_single;
            product->batch_seconds=old_batch;
            product->wait_seconds=old_wait;
            product->traffic=old_traffic;
            product->simd_packets=old_packets;
            product->h4_pairs=old_pairs;
            --product->single;
            --product->batch;
            product->exchanges-=2;
            if(report) {
                double elapsed=MPI_Wtime()-validation_start;
                collective::check(PetscObjectComm((PetscObject)root()),MPI_Allreduce(MPI_IN_PLACE,&elapsed,1,
                    MPI_DOUBLE,MPI_MAX,PetscObjectComm((PetscObject)root())));
                EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)root()),
                    "nest_validation update=%d references=%d comparisons=%d seconds_max=%.12g\n",
                    updates,all?6:4,all?22:5,elapsed));
            }
            EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)root()),
                "nest_update mode=5 update=%d graph=%d check=%.12g conversion=0 direct=1 leaves=16 spmv_error=%.12g spmm_error=%.12g graph_seconds=%.12g\n",
                updates,int(updates==1),std::max(single_error,worst),single_error,worst,updates==1?native->graph_seconds:0.));
        }
    }
    void publish_native(bool full) {
        native->next();
        if(!full&&mode==3) return; // Selective refresh will request just the needed leaves.
        for(int k=0;k<12;++k) native->publish(k);
        const bool first=!updates;
        fluid.publish(first);
        top.publish(first,fluid.matrix.get(),&fluid.aggregate);
        if(mode==3&&first)
            EONSIM_PETSC(PetscObjectCompose((PetscObject)root(),"EONSimSplitAIJ",(PetscObject)source));
        ++updates;
        if(first||check) {
            if(!aij_current) throw std::runtime_error("Native MatNest verification requires the current AIJ");
            const auto error=verify(source,root());
            EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)source),
                "nest_update mode=%d update=%d graph=%d graph_seconds=%.12g check=%.12g conversion=0 local_plan_bytes=%llu\n",
                int(mode),updates,int(first),first?native->graph_seconds:0.,error,
                static_cast<unsigned long long>(native->bytes)));
        }
    }
    void record(bool full) const {
        if(!native||!report) return;
        if(mode==5) {
            auto* product=NestProduct::find(root());
            EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)root()),
                "nest_product spmv=%llu spmm=%llu halos=%llu spmv_lanes=%d simd_packets=%llu h4_pairs=%llu\n",
                static_cast<unsigned long long>(product->single),static_cast<unsigned long long>(product->batch),
                static_cast<unsigned long long>(product->exchanges),product->spmv_lanes,
                static_cast<unsigned long long>(product->simd_packets),static_cast<unsigned long long>(product->h4_pairs)));
        }
        EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)source),
            "nest_coo mode=%d correction=%llu parent=%d root_aij=%d mask=%u gather_seconds=%.12g insert_seconds=%.12g\n",
            int(mode),static_cast<unsigned long long>(native->version),int(full),int(aij_current),
            native->mask,native->gather_seconds,native->insert_seconds));
    }
    void refresh(bool pc_refresh,bool same_startup=false) {
        if(startup&&same_startup) { startup=false; return; }
        startup=false;
        if(native) { publish_native(pc_refresh); return; }
        if(mode==1&&!pc_refresh) return;
        const auto begin=MPI_Wtime();
        auto comm=PetscObjectComm((PetscObject)source);
        PetscObjectState current;
        EONSIM_PETSC(MatGetNonzeroState(source,&current));
        int graph=!updates||current!=pattern;
        if(MPI_Allreduce(MPI_IN_PLACE,&graph,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
            throw std::runtime_error("MatNest pattern vote failed");
        pattern=current;
        top.extract(source,graph);
        if(!updates) fluid.init(top.blocks[0].get(),*fluid_plan,2);
        fluid.extract(top.blocks[0].get(),graph);
        const auto extracted=MPI_Wtime();
        fluid.publish(graph);
        top.publish(graph,fluid.matrix.get());
        if(mode==1&&graph) EONSIM_PETSC(PetscObjectCompose((PetscObject)root(),"EONSimSplitAIJ",(PetscObject)source));
        const auto published=MPI_Wtime();
        const double error=(check||graph)?std::max(verify(source,root()),verify(top.blocks[0].get(),fluid.matrix.get())):-1;
        ++updates;
        EONSIM_PETSC(PetscPrintf(comm,
            "nest_update mode=%d update=%d graph=%d extract_seconds=%.10g publish_seconds=%.10g check=%.12g conversion=1\n",
            int(mode),updates,graph,extracted-begin,published-extracted,error));
    }
    const PcBlock* fluid_plan=nullptr; // owned by the same retained workspace
    void bind(Mat j,const PcBlock& plan) {
        if(plan.children.size()!=3||plan.children[0].name!="fluid"||plan.children[1].name!="solid"||
           plan.children[2].name!="mesh"||plan.children[0].children.size()!=2)
            throw std::runtime_error("FSI MatNest needs the physical three-way trace plan");
        source=j;
        top.init(j,plan,3);
        fluid_plan=&plan.children[0];
    }
    void init_native(Mat j,const PcBlock& plan,const std::vector<PetscInt>& rows,
                     const std::vector<PetscInt>& cols,const std::vector<PetscScalar>& values,
                     const std::vector<PetscInt>& constraints) {
        bind(j,plan);
        fluid.init(j,*fluid_plan,2,true);
        native=std::make_unique<NativeFsiCoo>();
        native->report=report;
        native->init(j,plan,rows,cols,values,constraints,top.blocks,fluid.blocks);
        publish_native(true);
        startup=true;
    }
    void init(Mat j,const PcBlock& plan) {
        bind(j,plan);
        refresh(true);
        startup=true;
    }
};
}
