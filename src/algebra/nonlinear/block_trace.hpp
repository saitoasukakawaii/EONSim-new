#pragma once
#include <petscsnes.h>
#include "eonsim/nonlinear_system.hpp"
#include <array>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <vector>

namespace eonsim::nonlinear_detail {
// Diagnostic only. PETSc's flat log suppresses recursively active events, notably
// FS_0 when the second velocity solve shares the first KSP. Keep a rank-local
// stack of selected events. Self time excludes only those selected descendants.
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_LOG)
class BlockTrace {
    using Clock=std::chrono::steady_clock;
    enum Event { solve,apply,setup,lower,upper,field0,schur,count,
                 spmv=count,dot,update,norm,scale,reduce,limit };
    struct Frame {
        Clock::time_point start;
        double children=0;
        PetscObject object=nullptr;
        int event=-1,slot=-1;
        bool lower_seen=false;
        double reductions=0;
    };
    struct Stat {
        char prefix[160]{};
        const char* role=nullptr;
        PetscObjectId id=0;
        long long calls=0,iterations=0;
        double inclusive=0,self=0;
    };
    struct State {
        std::array<Frame,96> stack{};
        std::array<Stat,256> stats{};
        PetscLogEvent events[count]{};
        std::vector<int> event_map;
        std::array<double,limit-count> seconds{};
        std::array<long long,limit-count> calls{};
        PetscObject root=nullptr;
        int attempt=0,depth=0,used=0,rank=0,ordinal=0;
        bool invalid=false,empty=false;
        void enable_outer() {
            const auto bind=[&](PetscLogEvent id,int kind) {
                if(id<0) throw std::runtime_error("Missing PETSc outer trace event");
                if(static_cast<std::size_t>(id)>=event_map.size()) event_map.resize(id+1,-1);
                event_map[id]=kind;
            };
            for(int i=0;i<count;++i) bind(events[i],i);
            // Resolve names once. A PC can itself issue many MatMult and Vec
            // operations per outer iteration, and none should start timers.
            const struct { const char* name; Event kind; } native[]={
                {"MatMult",spmv},{"MatMultAdd",spmv},{"VecMDot",dot},{"VecDot",dot},
                {"VecMTDot",dot},{"VecTDot",dot},{"VecDotNorm2",dot},
                {"VecMAXPY",update},{"VecAXPY",update},{"VecAYPX",update},{"VecWAXPY",update},
                {"VecNorm",norm},{"VecScale",scale}
            };
            for(const auto& op:native) {
                PetscLogEvent id;
                EONSIM_PETSC(PetscLogEventGetId(op.name,&id));
                bind(id,op.kind);
            }
            // Registration by name is idempotent. The custom solver can
            // initialize its events lazily after this handler has started.
            const char* custom[]={"EonOuterSpMV","EonOuterDot","EonOuterUpdate",
                                 "EonOuterNorm","EonOuterScale","EonOuterReduce"};
            for(int i=0;i<limit-count;++i) {
                PetscLogEvent id;
                EONSIM_PETSC(PetscLogEventRegister(custom[i],KSP_CLASSID,&id));
                bind(id,count+i);
            }
        }
        int lookup(PetscLogEvent event) const {
            if(!event_map.empty()) {
                if(static_cast<std::size_t>(event)>=event_map.size()) return -1;
                const int kind=event_map[event];
                if(kind>=count&&(!depth||(depth>1&&stack[depth-1].event<count))) return -1;
                return kind;
            }
            for(int i=0;i<count;++i) if(events[i]==event) return i;
            return -1;
        }
        const char* role(int event,const char* prefix) const {
            if(event==apply) return "PCApply";
            if(event==setup) return "PCSetUp";
            if(event!=solve) return nullptr;
            if(std::strcmp(prefix,"fieldsplit_fluid_fieldsplit_pressure_upper_")==0) return "velocity_upper";
            if(std::strcmp(prefix,"fieldsplit_fluid_fieldsplit_pressure_inner_")==0) return "velocity_inner";
            if(std::strcmp(prefix,"fieldsplit_fluid_fieldsplit_velocity_")==0) {
                for(int i=depth-1;i>=0;--i) {
                    switch(stack[i].event) {
                    case lower:return "velocity_main";
                    case schur:return "velocity_inner";
                    case upper:return "velocity_upper";
                    case field0:
                        for(int j=i-1;j>=0;--j) if(stack[j].event==apply)
                            return stack[j].lower_seen?"velocity_upper":"velocity_first";
                        return "velocity_shared";
                    case solve:break;
                    default:break;
                    }
                }
            }
            return "KSPSolve";
        }
        int index(PetscObject obj,int event) {
            const char* prefix=nullptr;
            PetscObjectId id=0;
            if(PetscObjectGetOptionsPrefix(obj,&prefix)||PetscObjectGetId(obj,&id)) return -1;
            if(!prefix) prefix="";
            const char* name=role(event,prefix);
            for(int i=0;i<used;++i)
                if(stats[i].id==id&&stats[i].role==name) return i;
            if(used==static_cast<int>(stats.size())||std::strlen(prefix)>=sizeof(stats[0].prefix)) return -1;
            auto& s=stats[used];
            s=Stat{};
            s.id=id; s.role=name;
            std::strcpy(s.prefix,prefix);
            return used++;
        }
        void report() const {
            for(int i=0;i<used;++i) {
                const auto& s=stats[i];
                std::fprintf(stderr,"block_trace rank=%d attempt=%d correction=%d object=%llu prefix=%s role=%s calls=%lld its=%lld inclusive=%.12g self=%.12g\n",
                    rank,attempt,ordinal,static_cast<unsigned long long>(s.id),*s.prefix?s.prefix:"-",s.role,
                    s.calls,s.iterations,s.inclusive,s.self);
            }
            if(!event_map.empty())
                std::fprintf(stderr,"outer_trace rank=%d attempt=%d correction=%d spmv=%.12g dot=%.12g update=%.12g norm=%.12g scale=%.12g reduce=%.12g "
                             "spmv_calls=%lld dot_calls=%lld update_calls=%lld norm_calls=%lld scale_calls=%lld reduce_calls=%lld\n",
                             rank,attempt,ordinal,seconds[0],seconds[1],seconds[2],seconds[3],seconds[4],seconds[5],
                             calls[0],calls[1],calls[2],calls[3],calls[4],calls[5]);
        }
    };
    inline static thread_local State* active=nullptr;
    inline static thread_local int sequence=0;
    std::unique_ptr<State> state;
    PetscLogHandler handler=nullptr;
    static PetscErrorCode begin(PetscLogEvent e,int,PetscObject obj,PetscObject,PetscObject,PetscObject) {
        auto* s=active;
        if(!s||s->invalid) return 0;
        const int event=s->lookup(e);
        if(event<0) return 0;
        if(!s->depth) {
            if(event!=solve||obj!=s->root) return 0;
            ++s->ordinal;
            s->used=0;
            s->seconds.fill(0);
            s->calls.fill(0);
        }
        if(s->depth==static_cast<int>(s->stack.size())) { s->invalid=true; return 0; }
        if(event==lower) {
            for(int i=s->depth-1;i>=0;--i) if(s->stack[i].event==apply) {
                s->stack[i].lower_seen=true;
                break;
            }
        }
        int slot=-1;
        if(event<=setup) {
            if(!obj||(slot=s->index(obj,event))<0) { s->invalid=true; return 0; }
        }
        s->stack[s->depth++]={Clock::now(),0.,obj,event,slot};
        return 0;
    }
    static PetscErrorCode end(PetscLogEvent e,int,PetscObject obj,PetscObject,PetscObject,PetscObject) {
        auto* s=active;
        if(!s||s->invalid||!s->depth) return 0;
        const int event=s->lookup(e);
        if(event<0) return 0;
        const auto& f=s->stack[--s->depth];
        if(f.event!=event||f.object!=obj) { s->invalid=true; return 0; }
        double charge=f.children;
        // Keep block self times intact. An outer kernel owns any nested
        // native events. Only an explicitly timed MPI reduction is removed
        // from its parent. Native VecMDot and VecNorm include communication.
        if(event>=count&&(s->depth==1||(event==reduce&&s->stack[1].event!=reduce))) {
            const auto elapsed=std::chrono::duration<double>(Clock::now()-f.start).count();
            const auto exclusive=elapsed-f.children-f.reductions;
            s->seconds[event-count]+=exclusive;
            ++s->calls[event-count];
            if(s->depth>1) s->stack[1].reductions+=exclusive;
        }
        if(f.slot>=0) {
            charge=std::chrono::duration<double>(Clock::now()-f.start).count();
            auto& a=s->stats[f.slot];
            ++a.calls;
            a.inclusive+=charge;
            a.self+=charge-f.children;
            if(event==solve) {
                PetscInt its=0;
                if(KSPGetIterationNumber(reinterpret_cast<KSP>(obj),&its)) { s->invalid=true; return 0; }
                a.iterations+=its;
            }
        }
        if(s->depth) s->stack[s->depth-1].children+=charge;
        else s->report();
        return 0;
    }
public:
    explicit BlockTrace(KSP ksp,bool outer) {
        if(active) throw std::runtime_error("Nested BlockTrace");
        state=std::make_unique<State>();
        state->attempt=++sequence;
        state->root=reinterpret_cast<PetscObject>(ksp);
        MPI_Comm_rank(PetscObjectComm(state->root),&state->rank);
        const char* names[]={"KSPSolve","PCApply","PCSetUp","KSPSolve_FS_Low",
                             "KSPSolve_FS_Up","KSPSolve_FS_0","KSPSolve_FS_Schu"};
        for(int i=0;i<count;++i) {
            EONSIM_PETSC(PetscLogEventGetId(names[i],&state->events[i]));
            if(state->events[i]<0) throw std::runtime_error("Missing PETSc BlockTrace event");
        }
        if(outer) state->enable_outer();
        EONSIM_PETSC(PetscLogHandlerCreateLegacy(PETSC_COMM_SELF,begin,end,nullptr,nullptr,&handler));
        const auto start_error=PetscLogHandlerStart(handler);
        if(start_error) { (void)PetscLogHandlerDestroy(&handler); EONSIM_PETSC(start_error); }
        active=state.get();
    }
    void finish(SNES snes,PetscErrorCode error) {
        if(state->ordinal||error) return;
        PetscInt linear=-1,nonlinear=-1;
        SNESConvergedReason reason=SNES_CONVERGED_ITERATING;
        if(!SNESGetLinearSolveIterations(snes,&linear)&&!SNESGetIterationNumber(snes,&nonlinear)&&
           !SNESGetConvergedReason(snes,&reason)&&!linear&&!nonlinear&&reason>0) {
            state->empty=true;
            std::fprintf(stderr,"block_trace_stationary rank=%d attempt=%d reason=%d\n",
                         state->rank,state->attempt,static_cast<int>(reason));
        }
    }
    ~BlockTrace() {
        active=nullptr;
        const auto stop=PetscLogHandlerStop(handler);
        const auto destroy=PetscLogHandlerDestroy(&handler);
        if(stop||destroy||state->invalid||state->depth||(!state->ordinal&&!state->empty))
            std::fprintf(stderr,"block_trace_invalid rank=%d correction=%d\n",state->rank,state->ordinal);
    }
};
#endif

inline PetscErrorCode traced_solve(SNES snes,KSP ksp,Vec x) {
    PetscBool enabled=PETSC_FALSE,outer=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_block_trace",&enabled,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_outer_trace",&outer,nullptr));
    if(outer&&!enabled) throw std::runtime_error("-pc_outer_trace requires -pc_block_trace");
    if(!enabled) return SNESSolve(snes,nullptr,x);
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_LOG)
    BlockTrace profile(ksp,outer);
    const auto status=SNESSolve(snes,nullptr,x);
    profile.finish(snes,status);
    return status;
#else
    (void)ksp;
    throw std::runtime_error("Block trace requires PETSc 3.23+ with logging");
#endif
}
} // namespace eonsim::nonlinear_detail
