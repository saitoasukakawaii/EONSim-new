#pragma once
// Included inside eonsim::pc_detail. Pair two MPIAIJ products whose inputs
// are available together. Only the ghost exchange is shared. Each product
// uses its original SeqAIJ diagonal MatMult followed by off-diagonal
// MatMultAdd, so no component or field reductions are reassociated.
struct CouplingHalo {
    using Vector=PetscOwner<Vec,VecDestroy>;
    struct Part {
        Mat matrix=nullptr,diag=nullptr,off=nullptr;
        PetscObjectState graph=0;
        Vector input,output,ghost;
        std::vector<PetscInt> receive;

        PetscErrorCode local(Vec x,Vec y) const {
            PetscCall(VecGetLocalVectorRead(x,input.get()));
            auto error=VecGetLocalVector(y,output.get());
            if(!error) {
                error=MatMult(diag,input.get(),output.get());
                const auto restore=VecRestoreLocalVector(y,output.get());
                if(!error) error=restore;
            }
            const auto restore=VecRestoreLocalVectorRead(x,input.get());
            return error?error:restore;
        }
        PetscErrorCode remote(Vec y,const PetscScalar* data) const {
            if(receive.empty()) return PETSC_SUCCESS;
            PetscScalar* v;
            PetscCall(VecGetArrayWrite(ghost.get(),&v));
            for(std::size_t i=0;i<receive.size();++i) v[i]=data[receive[i]];
            PetscCall(VecRestoreArrayWrite(ghost.get(),&v));
            PetscCall(VecGetLocalVector(y,output.get()));
            const auto error=MatMultAdd(off,ghost.get(),output.get(),output.get());
            const auto restore=VecRestoreLocalVector(y,output.get());
            return error?error:restore;
        }
    } part[2];
    nonlinear_detail::FixedExchange exchange;
    bool shared=false;

    void build(MPI_Comm comm,Mat first,Mat second,bool same_input) {
        shared=same_input;
        std::vector<PetscSFNode> nodes;
        collective::local_stage(comm,"M5 paired coupling halo",[&] {
            std::map<std::pair<int,PetscInt>,PetscInt> unique;
            for(int k=0;k<2;++k) {
                auto& p=part[k];
                p.matrix=k?second:first;
                const PetscInt* global;
                PetscLayout layout;
                PetscInt n;
                EONSIM_PETSC(MatGetNonzeroState(p.matrix,&p.graph));
                EONSIM_PETSC(MatMPIAIJGetSeqAIJ(p.matrix,&p.diag,&p.off,&global));
                EONSIM_PETSC(MatGetLayouts(p.matrix,nullptr,&layout));
                EONSIM_PETSC(MatGetLocalSize(p.off,nullptr,&n));
                EONSIM_PETSC(MatCreateVecs(p.diag,p.input.put(),p.output.put()));
                EONSIM_PETSC(MatCreateVecs(p.off,p.ghost.put(),nullptr));
                p.receive.resize(n);
                for(PetscInt j=0;j<n;++j) {
                    PetscSFNode node;
                    EONSIM_PETSC(PetscLayoutFindOwnerIndex(layout,global[j],&node.rank,&node.index));
                    // The low bit selects the source array. The two pressure
                    // products share a single tag and thus a single copy.
                    if(node.index>std::numeric_limits<PetscInt>::max()/2)
                        throw std::runtime_error("coupling halo local index overflow");
                    node.index=2*node.index+(shared?0:k);
                    const auto entry=unique.emplace(std::make_pair(node.rank,node.index),nodes.size());
                    if(entry.second) nodes.push_back(node);
                    p.receive[j]=entry.first->second;
                }
            }
        });
        const auto perm=exchange.build(comm,nodes);
        for(auto& p:part) for(auto& j:p.receive) j=perm[j];
    }

    // Numeric updates of P and the trace product are independent. Rebind
    // their actual sequential blocks after publication without copying values.
    void refresh(MPI_Comm comm,Mat first,Mat second) {
        bool valid=true;
        for(int k=0;k<2;++k) {
            auto& p=part[k];
            Mat a=k?second:first;
            PetscObjectState state;
            EONSIM_PETSC(MatGetNonzeroState(a,&state));
            valid=valid&&a==p.matrix&&state==p.graph;
            EONSIM_PETSC(MatMPIAIJGetSeqAIJ(a,&p.diag,&p.off,nullptr));
        }
        common_check(comm,valid,"M5 coupling halo graph changed");
    }

    PetscErrorCode pack(Vec x0,Vec x1) {
        const PetscScalar* x[2]{};
        PetscCall(VecGetArrayRead(x0,&x[0]));
        if(!shared) {
            const auto error=VecGetArrayRead(x1,&x[1]);
            if(error) { (void)VecRestoreArrayRead(x0,&x[0]); return error; }
        }
        for(std::size_t i=0;i<exchange.source.size();++i) {
            const auto id=exchange.source[i];
            exchange.send[i]=x[id&1][id/2];
        }
        const auto unbind=shared?PETSC_SUCCESS:VecRestoreArrayRead(x1,&x[1]);
        PetscCall(VecRestoreArrayRead(x0,&x[0]));
        return unbind;
    }

    PetscErrorCode apply(Vec x0,Vec x1,Vec y0,Vec y1) {
        // A local PETSc error must not strand a peer's persistent receive.
        auto error=pack(x0,x1);
        try {
            exchange.start_packed();
            if(!error) error=part[0].local(x0,y0);
            if(!error) error=part[1].local(x1,y1);
            exchange.finish();
        } catch(...) {return PETSC_ERR_MPI;}
        PetscCall(error);
        PetscCall(part[0].remote(y0,exchange.recv.data()));
        PetscCall(part[1].remote(y1,exchange.recv.data()));
        return PETSC_SUCCESS;
    }

    void verify() {
        Vector x[2],y[2],reference[2];
        for(int k=0;k<2;++k) {
            EONSIM_PETSC(MatCreateVecs(part[k].matrix,k&&shared?nullptr:x[k].put(),y[k].put()));
            EONSIM_PETSC(VecDuplicate(y[k].get(),reference[k].put()));
            if(k&&shared) continue;
            PetscInt lo,hi;
            PetscScalar* v;
            EONSIM_PETSC(VecGetOwnershipRange(x[k].get(),&lo,&hi));
            EONSIM_PETSC(VecGetArrayWrite(x[k].get(),&v));
            for(auto j=lo;j<hi;++j) v[j-lo]=std::sin((j+.71)*(k+1.));
            EONSIM_PETSC(VecRestoreArrayWrite(x[k].get(),&v));
        }
        EONSIM_PETSC(apply(x[0].get(),x[shared?0:1].get(),y[0].get(),y[1].get()));
        for(int k=0;k<2;++k) {
            EONSIM_PETSC(MatMult(part[k].matrix,x[shared?0:k].get(),reference[k].get()));
            PetscBool equal;
            EONSIM_PETSC(VecEqual(y[k].get(),reference[k].get(),&equal));
            if(!equal) throw std::runtime_error("M5 paired coupling product differs from PETSc MatMult");
        }
    }
};
