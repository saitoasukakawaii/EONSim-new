#pragma once
// Included in pc_detail. The physical order and ghost identities come from A,
// while values used in the triangular sweep belong exclusively to P.
struct LowerRow {
    using Product=nonlinear_detail::NestProduct;
    nonlinear_detail::FixedExchange exchange;
    Product::Panel panels[6];
    bool borrow=false;
    int row=0;
    void build(MPI_Comm comm,int i,Product& graph,Mat* retained) {
        row=i;
        borrow=graph.borrow;
        const PetscSFNode* ghosts=nullptr;
        PetscInt n;
        EONSIM_PETSC(PetscSFGetGraph(graph.halo.get(),nullptr,&n,nullptr,&ghosts));
        std::vector<PetscInt> map(n,-1);
        std::vector<PetscSFNode> remote;
        int size;
        collective::check(comm,MPI_Comm_size(comm,&size));
        for(int j=0;j<i;++j) {
            const int k=4*i+j;
            Mat local=retained[k],off=nullptr;
            if(size>1) EONSIM_PETSC(MatMPIAIJGetSeqAIJ(retained[k],&local,&off,nullptr));
            for(int side=0;side<2;++side) {
                auto& panel=panels[j+side*3];
                panel=graph.panels[k+side*16];
                if(!panel.seq) continue;
                panel.seq=side?off:local;
                if(side) for(auto& c:panel.col) {
                    if(map[c]<0) { map[c]=remote.size(); remote.push_back(ghosts[c]); }
                    c=map[c];
                }
                panel.refresh();
            }
        }
        // Discovery is by leaf, then by CSR entry. Receives are grouped
        // by owner, even when the parent graph is already owner-sorted.
        const auto received=exchange.build(comm,remote);
        for(int j=0;j<i;++j)
            for(auto& c:panels[j+3].col) c=received[c];
    }
    void refresh(unsigned changed) {
        for(int j=0;j<row;++j) if(changed&(1u<<(4*row+j))) {
            panels[j].refresh();
            panels[j+3].refresh();
        }
    }
    PetscErrorCode subtract(const PetscScalar* x,PetscScalar* y,const std::vector<PetscInt>& ids,Vec rhs) {
        // Bind the retained P leaves, not the live tangent. Finish the same
        // exchange on every rank even if one local read failed.
        Product::ReadViews views;
        const auto read_error=borrow?views.acquire<6>(panels):PETSC_SUCCESS;
        try {
            exchange.start(x);
            for(auto i:ids) y[i]=0.;
            if(!read_error) for(int j=0;j<row;++j) views.add(panels,j,x,y);
            exchange.finish();
        } catch(...) { return PETSC_ERR_MPI; }
        PetscCall(read_error);
        for(int j=0;j<row;++j) views.add(panels,j+3,exchange.recv.data(),y);
        if(borrow) PetscCall(views.release());
        PetscScalar* v;
        PetscCall(VecGetArray(rhs,&v));
        for(std::size_t j=0;j<ids.size();++j) v[j]-=y[ids[j]];
        PetscCall(VecRestoreArray(rhs,&v));
        return PETSC_SUCCESS;
    }
};

// Reuse the union halo for all due drift probes. Compute ||A-P||_F,
// ||A||_F, (A-P)v and Av together. Local and remote row contributions
// must be combined *before* squaring, including empty and interface rows.
struct SplitProbes {
    using Product=nonlinear_detail::NestProduct;
    unsigned ready=0;
    std::vector<PetscScalar> load,action,delta;
    double result[17][4]{};
    void prepare(Product& graph,unsigned due,Mat* retained,Mat inverse,bool use_load) {
        ready=0;
        if(!due) return;
        const bool fixed=graph.accel&8;
        const auto sf=graph.halo.get();
        const auto comm=PetscObjectComm((PetscObject)sf);
        if(use_load) {
            if(fixed) { graph.fixed.start(load.data()); graph.fixed.finish(); }
            else {
                EONSIM_PETSC(PetscSFBcastBegin(sf,MPIU_SCALAR,load.data(),graph.ghost.data(),MPI_REPLACE));
                EONSIM_PETSC(PetscSFBcastEnd(sf,MPIU_SCALAR,load.data(),graph.ghost.data(),MPI_REPLACE));
            }
        }
        const auto* far=fixed?graph.fixed.recv.data():graph.ghost.data();
        int size;
        collective::check(comm,MPI_Comm_size(comm,&size));
        for(int k=0;k<=16;++k) if(due&(1u<<k)) {
            auto* m=result[k];
            std::fill_n(m,4,0.);
            const int leaf=k%16;
            Mat old=k==16?inverse:retained[k],local=old,off=nullptr;
            if(size>1) EONSIM_PETSC(MatMPIAIJGetSeqAIJ(old,&local,&off,nullptr));
            for(int side=0;side<2;++side) {
                const auto& panel=graph.panels[leaf+16*side];
                if(!panel.seq) continue;
                Mat previous=side?off:local;
                const PetscScalar *a,*b;
                EONSIM_PETSC(MatSeqAIJGetArrayRead(panel.seq,&a));
                EONSIM_PETSC(MatSeqAIJGetArrayRead(previous,&b));
                const auto* v=side?far:load.data();
                for(std::size_t j=0;j<panel.row.size();++j) {
                    double av=0,dv=0;
                    for(auto q=panel.start[j];q<panel.start[j+1];++q) {
                        const double d=a[q]-b[q];
                        m[0]+=d*d; m[1]+=a[q]*a[q];
                        if(use_load) {
                            const double x=v[panel.col[q]];
                            av+=a[q]*x; dv+=d*x;
                        }
                    }
                    if(use_load) { action[panel.row[j]]+=av; delta[panel.row[j]]+=dv; }
                }
                EONSIM_PETSC(MatSeqAIJRestoreArrayRead(previous,&b));
                EONSIM_PETSC(MatSeqAIJRestoreArrayRead(panel.seq,&a));
            }
            if(use_load) for(int side=0;side<2;++side)
                for(auto r:graph.panels[leaf+16*side].row) {
                    m[2]+=delta[r]*delta[r]; m[3]+=action[r]*action[r];
                    delta[r]=action[r]=0.;
                }
            ready|=1u<<k;
        }
    }
};
