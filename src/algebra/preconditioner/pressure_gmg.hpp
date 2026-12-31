#pragma once
// Included inside eonsim::pc_detail. Geometry comes from the *reference*
// pressure vertices, so these transfers survive ALE motion and Schur refresh.
namespace pressure_gmg {
using Matrix=PetscOwner<Mat,MatDestroy>;
using Point=std::array<double,3>;
using Halo=PetscOwner<PetscSF,PetscSFDestroy>;

// Each entry in links addresses a global row at the current level. The first
// and last planes have a self link on the outside. A level retains both end
// planes, including when the final axial interval is shorter than its peers.
struct Columns {
    PetscInt intervals=0;
    std::vector<PetscInt> plane,links;
};

template<class T>
inline void fetch(PetscSF sf,MPI_Datatype type,const std::vector<T>& local,std::vector<T>& remote) {
    EONSIM_PETSC(PetscSFBcastBegin(sf,type,local.data(),remote.data(),MPI_REPLACE));
    EONSIM_PETSC(PetscSFBcastEnd(sf,type,local.data(),remote.data(),MPI_REPLACE));
}

// Find adjacent vertices on the same extrusion line in the original J_pp
// sparsity. The Schur PC may have been sparsified or widened independently.
// Only the off-process columns in J_pp need a coordinate exchange.
inline Columns discover(MPI_Comm comm,Mat graph,const PcBlock& fluid,int axis) {
    const auto& x=fluid.trace_pressure_coordinates;
    const auto& vertex=fluid.trace_pressure_vertex;
    const auto& pressure=fluid.child("pressure");
    PetscInt begin,end,left,right,rows,cols;
    EONSIM_PETSC(MatGetOwnershipRange(graph,&begin,&end));
    EONSIM_PETSC(MatGetOwnershipRangeColumn(graph,&left,&right));
    EONSIM_PETSC(MatGetSize(graph,&rows,&cols));
    PetscBool seq=PETSC_FALSE,mpi=PETSC_FALSE;
    const auto obj=reinterpret_cast<PetscObject>(graph);
    EONSIM_PETSC(PetscObjectTypeCompare(obj,MATSEQAIJ,&seq));
    EONSIM_PETSC(PetscObjectTypeCompare(obj,MATMPIAIJ,&mpi));
    const PetscInt n=end-begin;
    bool valid=(seq||mpi)&&rows==cols&&rows==pressure.global&&rows>0&&
        begin==left&&end==right&&begin==pressure.begin&&pressure.root_rows.size()==x.size()&&
        x.size()==static_cast<std::size_t>(n)&&vertex.size()==x.size()&&
        n<=std::numeric_limits<PetscInt>::max()/2;
    double limits[2]={-std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()};
    if(valid) for(PetscInt i=0;i<n;++i) {
        valid=valid&&vertex[i]&&std::all_of(x[i].begin(),x[i].end(),[](double v){return std::isfinite(v);});
        limits[0]=std::max(limits[0],-x[i][axis]);
        limits[1]=std::max(limits[1],x[i][axis]);
    }
    common_check(comm,valid,"pressure GMG requires an AIJ pressure block and finite Q1 vertex coordinates for every pressure row");
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,limits,2,MPI_DOUBLE,MPI_MAX,comm));
    const double lo=-limits[0],length=limits[1]-lo;
    constexpr double eps=256.*std::numeric_limits<double>::epsilon();
    const double tol=eps*std::max(std::abs(lo),std::abs(limits[1]));
    PetscInt width=0;
    for(const auto& p:x) width+=p[axis]-lo<=tol;
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&width,1,MPIU_INT,MPI_SUM,comm));
    common_check(comm,width>0&&rows%width==0&&rows/width>=3&&std::isfinite(length)&&length>0.,
        "pressure GMG needs a complete extrusion with at least three axial planes");
    Columns result;
    result.intervals=rows/width-1;
    const double dx=length/result.intervals;
    common_check(comm,dx>4.*tol,"pressure GMG cannot resolve the axial spacing");

    Mat diagonal=graph,off=nullptr;
    const PetscInt* ghosts=nullptr;
    PetscInt ng=0;
    if(mpi) {
        EONSIM_PETSC(MatMPIAIJGetSeqAIJ(graph,&diagonal,&off,&ghosts));
        EONSIM_PETSC(MatGetLocalSize(off,nullptr,&ng));
    }
    std::vector<Point> remote;
    std::vector<double> send,recv;
    collective::local_stage(comm,"pressure GMG column storage",[&] {
        result.plane.resize(n);
        result.links.assign(2*n,-1);
        remote.resize(ng);
        send.resize(n);
        recv.resize(ng);
    });
    if(mpi) {
        PetscLayout layout=nullptr;
        EONSIM_PETSC(MatGetLayouts(graph,&layout,nullptr));
        Halo sf;
        EONSIM_PETSC(PetscSFCreate(comm,sf.put()));
        EONSIM_PETSC(PetscSFSetGraphLayout(sf.get(),layout,ng,nullptr,PETSC_COPY_VALUES,ghosts));
        for(int d=0;d<3;++d) {
            for(PetscInt i=0;i<n;++i) send[i]=x[i][d];
            fetch(sf.get(),MPI_DOUBLE,send,recv);
            for(PetscInt i=0;i<ng;++i) remote[i][d]=recv[i];
        }
    }
    const int y=(axis+1)%3,z=(axis+2)%3;
    collective::local_stage(comm,"pressure GMG column search",[&] {
        for(PetscInt i=0;i<n;++i) {
            const auto& p=x[i];
            const auto k=static_cast<PetscInt>(std::round((p[axis]-lo)/dx));
            result.plane[i]=k;
            valid=valid&&k>=0&&k<=result.intervals&&std::abs((p[axis]-lo)-k*dx)<=tol;
            if(k==0) result.links[2*i]=begin+i;
            if(k==result.intervals) result.links[2*i+1]=begin+i;
            for(Mat part:{diagonal,off}) if(part) {
                PetscInt count;
                const PetscInt* columns=nullptr;
                EONSIM_PETSC(MatGetRow(part,i,&count,&columns,nullptr));
                for(PetscInt j=0;j<count;++j) {
                    const auto c=columns[j];
                    const auto& q=part==off?remote[c]:x[c];
                    const double delta=q[axis]-p[axis];
                    if(std::abs(std::abs(delta)-dx)>2.*tol||
                       std::abs(q[y]-p[y])>eps*std::max(length,std::abs(p[y]))||
                       std::abs(q[z]-p[z])>eps*std::max(length,std::abs(p[z]))) continue;
                    auto& link=result.links[2*i+(delta>0.)];
                    valid=valid&&link<0;
                    link=part==off?ghosts[c]:begin+c;
                }
                EONSIM_PETSC(MatRestoreRow(part,i,&count,&columns,nullptr));
            }
            valid=valid&&result.links[2*i]>=0&&result.links[2*i+1]>=0;
        }
    });
    common_check(comm,valid,"pressure GMG requires unique neighboring vertices on straight, equally spaced extrusion lines");
    return result;
}

// Semi-coarsen in the axial direction. Transversely this is the identity.
// Coarse IDs belong to the rank owning the retained fine vertex, irrespective
// of the input permutation and of where a partition cuts an extrusion line.
inline Matrix coarsen(MPI_Comm comm,PetscLayout fine,Columns& grid,PetscInt stride,bool more) {
    const auto n=static_cast<PetscInt>(grid.plane.size());
    PetscInt m=0;
    auto keep=[&](PetscInt k){return k==grid.intervals||(k/stride)%2==0;};
    for(auto k:grid.plane) m+=keep(k);
    Matrix transfer;
    EONSIM_PETSC(MatCreateAIJ(comm,n,m,PETSC_DETERMINE,PETSC_DETERMINE,
        std::min<PetscInt>(m,2),nullptr,2,nullptr,transfer.put()));
    PetscInt start,base;
    EONSIM_PETSC(MatGetOwnershipRange(transfer.get(),&start,nullptr));
    EONSIM_PETSC(MatGetOwnershipRangeColumn(transfer.get(),&base,nullptr));
    Columns next;
    next.intervals=grid.intervals;
    std::vector<PetscInt> id,adjacent,skip;
    collective::local_stage(comm,"pressure GMG transfer storage",[&] {
        id.assign(n,-1);
        adjacent.resize(2*n);
        if(more) {
            next.plane.reserve(m);
            next.links.resize(2*m);
            skip.resize(2*n);
        }
        for(PetscInt i=0;i<n;++i) if(keep(grid.plane[i])) id[i]=base++;
    });
    Halo sf;
    EONSIM_PETSC(PetscSFCreate(comm,sf.put()));
    EONSIM_PETSC(PetscSFSetGraphLayout(sf.get(),fine,2*n,nullptr,PETSC_COPY_VALUES,grid.links.data()));
    fetch(sf.get(),MPIU_INT,id,adjacent);
    collective::local_stage(comm,"pressure GMG axial interpolation",[&] {
        for(PetscInt i=0;i<n;++i) {
            const auto k=grid.plane[i];
            if(id[i]>=0) {
                EONSIM_PETSC(MatSetValue(transfer.get(),start+i,id[i],1.,INSERT_VALUES));
                if(more) next.plane.push_back(k);
            } else {
                const auto row=start+i;
                const auto* cols=adjacent.data()+2*i;
                if(cols[0]<0||cols[1]<0) throw std::runtime_error("missing bracketing planes");
                const double right=double(stride)/(stride+std::min(stride,grid.intervals-k));
                const PetscScalar weights[]={1.-right,right};
                EONSIM_PETSC(MatSetValues(transfer.get(),1,&row,2,cols,weights,INSERT_VALUES));
            }
        }
    });
    EONSIM_PETSC(MatAssemblyBegin(transfer.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(transfer.get(),MAT_FINAL_ASSEMBLY));
    if(more) {
        // Jump across a removed vertex by fetching its next link. This needs
        // no temporary Galerkin graph and works across two rank boundaries.
        bool valid=true;
        for(int d=0;d<2;++d) {
            for(PetscInt i=0;i<n;++i) id[i]=adjacent[2*i+d];
            fetch(sf.get(),MPIU_INT,id,skip);
            PetscInt j=0;
            for(PetscInt i=0;i<n;++i) if(keep(grid.plane[i])) {
                const auto k=2*i+d;
                const auto link=adjacent[k]<0?skip[k]:adjacent[k];
                valid=valid&&link>=0;
                next.links[2*j+d]=link;
                ++j;
            }
        }
        common_check(comm,valid,"pressure GMG could not connect retained planes");
        grid=std::move(next);
    }
    return transfer;
}

inline bool configure(MPI_Comm comm,KSP solver,Mat graph,const PcBlock& fluid,bool report) {
    PetscInt levels=0,axis=0;
    const auto err=PetscOptionsGetInt(nullptr,nullptr,"-eon_pressure_gmg_levels",&levels,nullptr);
    const auto axis_err=PetscOptionsGetInt(nullptr,nullptr,"-eon_pressure_gmg_axis",&axis,nullptr);
    const bool valid=!err&&!axis_err&&(levels==0||levels>=2)&&axis>=0&&axis<=2;
    PetscInt vote[4]={valid?levels:-1,valid?-levels:0,valid?axis:-1,valid?-axis:0};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,vote,4,MPIU_INT,MPI_MIN,comm));
    if(vote[0]<0||vote[0]!=-vote[1]||vote[2]!=-vote[3])
        throw std::runtime_error("pressure GMG needs identical -eon_pressure_gmg_levels (0 or >=2) and -eon_pressure_gmg_axis (0, 1 or 2)");
    if(!levels) return false;
    auto grid=discover(comm,graph,fluid,static_cast<int>(axis));
    PetscInt intervals=grid.intervals;
    for(PetscInt l=1;l<levels;++l) {
        if(intervals<2) throw std::runtime_error("pressure GMG requested more levels than axial intervals allow");
        intervals=intervals/2+intervals%2;
    }
    PC pc;
    EONSIM_PETSC(KSPSetType(solver,KSPPREONLY));
    EONSIM_PETSC(KSPGetPC(solver,&pc));
    EONSIM_PETSC(PCSetType(pc,PCMG));
    EONSIM_PETSC(PCMGSetLevels(pc,levels,nullptr));
    EONSIM_PETSC(PCMGSetType(pc,PC_MG_MULTIPLICATIVE));
    // PCMG refreshes P^T S P from the current Schur approximation S whenever
    // SplitSweep rebuilds this leaf. The exact coupled operator is untouched.
    EONSIM_PETSC(PCMGSetGalerkin(pc,PC_MG_GALERKIN_BOTH));
    PetscLayout fine=nullptr;
    EONSIM_PETSC(MatGetLayouts(graph,&fine,nullptr));
    PetscInt stride=1,coarse_rows=0;
    for(PetscInt l=levels-1;l>0;--l) {
        auto transfer=coarsen(comm,fine,grid,stride,l>1);
        EONSIM_PETSC(PCMGSetInterpolation(pc,l,transfer.get()));
        EONSIM_PETSC(MatGetLayouts(transfer.get(),nullptr,&fine));
        EONSIM_PETSC(MatGetSize(transfer.get(),nullptr,&coarse_rows));
        if(l>1) stride*=2;
        KSP smoother;
        PC relax;
        EONSIM_PETSC(PCMGGetSmoother(pc,l,&smoother));
        EONSIM_PETSC(KSPGetPC(smoother,&relax));
        EONSIM_PETSC(KSPSetType(smoother,KSPRICHARDSON));
        EONSIM_PETSC(KSPSetNormType(smoother,KSP_NORM_NONE));
        EONSIM_PETSC(KSPSetTolerances(smoother,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT,1));
        EONSIM_PETSC(KSPRichardsonSetScale(smoother,2./3.));
        EONSIM_PETSC(PCSetType(relax,PCJACOBI));
        EONSIM_PETSC(KSPSetFromOptions(smoother));
    }
    // The existing pressure options (including the BoomerAMG preset) now
    // configure the coarse solve. Reading them on solver would erase PCMG.
    KSP coarse;
    PC coarse_pc;
    const char* prefix=nullptr;
    EONSIM_PETSC(KSPGetOptionsPrefix(solver,&prefix));
    EONSIM_PETSC(PCMGGetCoarseSolve(pc,&coarse));
    EONSIM_PETSC(KSPSetOptionsPrefix(coarse,prefix));
    EONSIM_PETSC(KSPSetType(coarse,KSPPREONLY));
    EONSIM_PETSC(KSPGetPC(coarse,&coarse_pc));
    EONSIM_PETSC(PCSetType(coarse_pc,PCGAMG));
    EONSIM_PETSC(KSPSetFromOptions(coarse));
    if(report) EONSIM_PETSC(PetscPrintf(comm,
        "pressure_gmg levels=%" PetscInt_FMT " axis=%" PetscInt_FMT " fine_rows=%" PetscInt_FMT
        " coarse_rows=%" PetscInt_FMT " axial_intervals=%" PetscInt_FMT "\n",
        levels,axis,fluid.child("pressure").global,coarse_rows,grid.intervals));
    return true;
}
} // namespace pressure_gmg
