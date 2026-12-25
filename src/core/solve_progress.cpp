#include "eonsim/solve_progress.hpp"
#include "eonsim/linear_system.hpp"
#include "collective_stage.hpp"
#include <petscksp.h>
#include <petsclog.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <thread>
#include <vector>

namespace eonsim {
namespace {
using Clock=std::chrono::steady_clock;
using Instant=Clock::time_point;
double seconds(Instant from,Instant to) { return std::chrono::duration<double>(to-from).count(); }

// Inclusive measurements. The linear hooks enclose PC setup in many solvers.
// Never compute the time of one stage as a difference of maxima across ranks.
enum Metric { wall, prepare, nonlinear_wall, assembly, callback, jacobian, residual,
              ghost, finalize_assembly, constraints, linear, pc_setup, ksp_solve,
              observe, checkpoint, output, rejected, kernel, insertion, element_batch,
              input, setup, step_work, count };
constexpr std::array<const char*,count> names{
    "wall","prepare","nonlinear","assembly","callback","jacobian","residual_assembly",
    "ghost","assembly_finalize","constraint","linear","pc_setup","ksp_solve",
    "observe","checkpoint","output","rejected","kernel","insert","element_batch",
    "input","setup","step_work"};
using Times=std::array<double,count>;

void fields(std::ostream& out,const Times& values,int size=count) {
    for(int i=0;i<size;++i) out<<' '<<names[i]<<"_seconds="<<values[i];
    out<<'\n';
}

double event_seconds(PetscLogEvent event) {
    PetscEventPerfInfo info{};
    EONSIM_PETSC(PetscLogEventGetPerfInfo(0,event,&info));
    return info.time;
}

// The watcher reads only atomics and writes stderr. The MPI thread owns all
// timers, solver objects, output files, reductions and PETSc calls.
struct Heartbeat {
    const char* iteration_label="SNES";
    std::atomic<const char*> phase{"setup"};
    std::atomic<int> step{0};
    std::atomic<long long> iteration{-1};
    std::atomic<double> norm{0};
    Instant origin=Clock::now(),last=origin;
    double interval=0;
    std::mutex mutex;
    std::condition_variable wake;
    bool stopped=false;
    std::thread worker;

    void report() noexcept {
        const auto now=Clock::now();
        if(seconds(last,now)<interval) return;
        last=now;
        const auto it=iteration.load();
        if(it<0) std::fprintf(stderr,"[Progress] %.3f s | step %d | %s\n",
                              seconds(origin,now),step.load(),phase.load());
        else std::fprintf(stderr,"[Progress] %.3f s | step %d | %s | %s %lld | residual %.4e\n",
                          seconds(origin,now),step.load(),phase.load(),iteration_label,it,norm.load());
        std::fflush(stderr);
    }
    void start(MPI_Comm comm,double period) {
        if(period<=0) return;
        interval=period;
        int level=0;
        collective::check(comm,MPI_Query_thread(&level));
        if(level<MPI_THREAD_FUNNELED) return; // Report at phase/iteration boundaries.
        worker=std::thread([this] {
            std::unique_lock<std::mutex> lock(mutex);
            while(!wake.wait_for(lock,std::chrono::duration<double>(interval),[this]{return stopped;}))
                report();
        });
    }
    void poll() noexcept { if(interval>0&&!worker.joinable()) report(); }
    void stop() {
        if(!worker.joinable()) return;
        { std::lock_guard<std::mutex> lock(mutex); stopped=true; }
        wake.notify_one();
        worker.join();
    }
    ~Heartbeat() { stop(); }
};
}

struct SolveProgress::Impl {
    ProgressOptions options;
    int rank=0,ranks=1,step=0,steps=0,retries=0,attempt=0,pass=0;
    double dt=0,initial=0,previous=0;
    bool measured=false,has_norm=false;
    Instant step_start{},attempt_start{},since{},setup_start{};
    Metric active=count;
    Times current{},total{};
    PetscLogEvent pc=-1,ksp=-1;
    double pc_start=0,ksp_start=0;
    Heartbeat beat;
    struct CloseFile { void operator()(FILE* file) const { std::fclose(file); } };
    std::unique_ptr<FILE,CloseFile> stream;
    std::ostringstream pending;

    void flush() {
        if(!stream) return;
        const auto text=pending.str();
        if(!pending.good()||std::fwrite(text.data(),1,text.size(),stream.get())!=text.size()||
           std::fflush(stream.get())||std::ferror(stream.get()))
            throw std::runtime_error("Cannot write -log_file "+options.path);
        pending.str({});
    }
    void change(Metric next,Instant now) noexcept {
        if(active!=count) current[active]+=seconds(since,now);
        active=next;
        since=now;
    }
    void snapshot() {
        current[pc_setup]=event_seconds(pc)-pc_start;
        current[ksp_solve]=event_seconds(ksp)-ksp_start;
    }
};

SolveProgress::SolveProgress(MPI_Comm comm,ProgressOptions options,const char* model)
    :state_(std::make_unique<Impl>()) {
    auto& s=*state_;
    s.options=std::move(options);
    collective::check(comm,MPI_Comm_rank(comm,&s.rank));
    collective::check(comm,MPI_Comm_size(comm,&s.ranks));
    s.measured=s.options.phases||!s.options.path.empty();
    if(s.measured) {
        // Use PETSc's own setup event. Forcing KSPSetUp here changes lazy
        // preconditioner reuse and even factors unused matrices at zero residual.
#if PETSC_VERSION_GE(3,20,0)
        PetscLogHandler handler=nullptr;
        EONSIM_PETSC(PetscLogGetDefaultHandler(&handler));
        if(!handler) EONSIM_PETSC(PetscLogDefaultBegin());
#else
        PetscBool logging=PETSC_FALSE;
        EONSIM_PETSC(PetscLogIsActive(&logging));
        if(!logging) EONSIM_PETSC(PetscLogDefaultBegin());
#endif
        EONSIM_PETSC(KSPInitializePackage());
        EONSIM_PETSC(PCInitializePackage());
        EONSIM_PETSC(PetscLogEventGetId("PCSetUp",&s.pc));
        EONSIM_PETSC(PetscLogEventGetId("KSPSolve",&s.ksp));
        if(s.pc<0||s.ksp<0) throw std::runtime_error("Phase logging requires PETSc event logging");
    }
    collective::local_stage(comm,"Solver log",[&] {
        if(s.rank!=0) return;
        if(!s.options.path.empty()) {
            s.stream.reset(std::fopen(s.options.path.c_str(),"wx"));
            if(!s.stream) throw std::runtime_error("Cannot create -log_file (use a new file): "+s.options.path);
            s.pending<<std::setprecision(17)<<"run model="<<model<<" ranks="<<s.ranks<<'\n';
            s.flush();
        }
        if(s.options.block_iterations) s.beat.iteration_label="Block";
        s.beat.start(comm,s.options.heartbeat);
    });
}

SolveProgress::~SolveProgress()=default;
bool SolveProgress::profiling() const noexcept { return state_->measured; }
bool SolveProgress::physics() const noexcept { return state_->options.physics; }
std::ostream* SolveProgress::file() noexcept { return state_->stream?&state_->pending:nullptr; }

void SolveProgress::input_complete(double elapsed) noexcept {
    state_->total[input]=elapsed;
    state_->setup_start=Clock::now();
}

void SolveProgress::stage(const char* name) noexcept {
    auto& s=*state_;
    if(s.beat.interval>0) { s.beat.phase=name; s.beat.poll(); }
    if(!s.measured) return;
    const std::string_view label(name);
    const Metric next=label=="prepare"?prepare:label=="observe"?observe:
                      label=="checkpoint"?checkpoint:label=="output"?output:count;
    if(next!=s.active) s.change(next,Clock::now());
}

void SolveProgress::begin(int step,double dt) {
    auto& s=*state_;
    s.step=step;
    s.dt=dt;
    s.has_norm=false;
    ++s.attempt;
    s.beat.iteration=-1;
    s.beat.step=step;
    s.attempt_start=Clock::now();
    if(s.attempt==1) {
        s.step_start=s.attempt_start;
        if(!s.steps&&s.setup_start!=Instant{}) s.total[setup]=seconds(s.setup_start,s.step_start);
        if(s.measured) { s.pc_start=event_seconds(s.pc); s.ksp_start=event_seconds(s.ksp); }
    }
    stage("prepare");
}

void SolveProgress::iteration(long long it,double norm) noexcept {
    auto& s=*state_;
    if(s.rank!=0) return;
    s.beat.norm=norm;
    s.beat.iteration=it;
    s.beat.poll();
    if(!s.has_norm) { s.initial=norm; s.previous=norm; s.has_norm=true; s.pass=1; }
    else if(it==0) ++s.pass; // A PC rebuild can restart SNES within one attempt.
    const double ratio=s.initial>0?norm/s.initial:(norm==0?0:1);
    const bool grew=norm>s.previous;
    s.previous=norm;
    if(!s.options.convergence&&!s.stream) return;
    // Keep the PETSc callback non-throwing. The owning solve checks I/O.
    try {
        const auto record=[&](std::ostream& out) {
            out<<(s.options.block_iterations?"block_progress":"snes_progress")
               <<" step="<<s.step<<" attempt="<<s.attempt<<" pass="<<s.pass<<" iteration="<<it
               <<" norm="<<norm<<" relative="<<ratio<<" increased="<<int(grew)<<'\n';
        };
        if(s.stream) record(s.pending);
        if(s.options.convergence) {
            std::ostringstream line;
            line<<std::setprecision(17);
            if(s.options.table)
                line<<"  "<<s.beat.iteration_label<<"  |  Step "<<s.step<<"  |  Pass "<<s.pass<<"  |  Iter "<<it<<"  |  Norm "<<std::scientific
                    <<std::setprecision(4)<<norm<<"  |  Relative "<<ratio<<(grew?"  |  Increased":"")<<'\n';
            else record(line);
            std::cout<<line.str()<<std::flush;
        }
    } catch(...) { s.pending.setstate(std::ios::badbit); }
}

void SolveProgress::nonlinear(double duration,double assembled,double callbacks,double ghosts,
                              double finalized,double constrained,double linear_time,
                              double tangent,double values) noexcept {
    auto& a=state_->current;
    a[nonlinear_wall]+=duration;
    a[assembly]+=assembled;
    a[callback]+=callbacks;
    a[ghost]+=ghosts;
    a[finalize_assembly]+=finalized;
    a[constraints]+=constrained;
    a[linear]+=linear_time;
    a[jacobian]+=tangent;
    a[residual]+=values;
}

void SolveProgress::elements(double kernels,double insert,double batch) noexcept {
    state_->current[kernel]+=kernels;
    state_->current[insertion]+=insert;
    state_->current[element_batch]+=batch;
}

void SolveProgress::reject(std::string_view reason) {
    auto& s=*state_;
    stage("rejected");
    ++s.retries;
    const double elapsed=seconds(s.attempt_start,Clock::now());
    s.current[rejected]+=elapsed;
    if(s.stream) {
        s.pending<<"step_rejected step="<<s.step<<" attempt="<<s.attempt<<" dt="<<s.dt
                 <<" seconds="<<elapsed<<" reason="<<std::quoted(std::string(reason))<<'\n';
        s.flush();
    }
}

void SolveProgress::accepted(MPI_Comm comm,double time,long long iterations,long long ksp,
                             double norm,bool sampled) {
    auto& s=*state_;
    stage("accepted");
    ++s.steps;
    if(s.measured) {
        s.current[wall]=seconds(s.step_start,Clock::now());
        s.snapshot();
        for(int i=0;i<count;++i) s.total[i]+=s.current[i];
        // No reduction on hidden rows unless a complete archive is requested.
        if(!s.options.path.empty()||(s.options.phases&&sampled)) {
            Times maxima=s.current;
            if(s.ranks>1) collective::check(comm,MPI_Reduce(s.current.data(),maxima.data(),
                                                             count,MPI_DOUBLE,MPI_MAX,0,comm));
            if(s.rank==0) {
                const auto write=[&](std::ostream& out) {
                    out<<std::setprecision(17)<<"phase_step step="<<s.step<<" time="<<time
                       <<" dt="<<s.dt<<" attempts="<<s.attempt
                       <<(s.options.block_iterations?" block_iterations=":" snes=")<<iterations<<" ksp="<<ksp
                       <<" residual="<<norm<<" aggregation=max_rank";
                    if(s.has_norm) out<<" initial_norm="<<s.initial<<" last_norm="<<s.previous;
                    fields(out,maxima,input);
                };
                if(s.stream) write(s.pending);
                if(s.options.phases&&sampled) {
                    std::ostringstream line;
                    if(s.options.table) {
                        line<<std::fixed<<std::setprecision(3)<<"  ms    |  Assemble "<<maxima[assembly]*1000
                            <<"  |  PC setup "<<maxima[pc_setup]*1000<<"  |  Linear "<<maxima[linear]*1000
                            <<"  |  Step "<<maxima[wall]*1000;
                        if(s.has_norm&&s.initial>0)
                            line<<"  |  "<<s.beat.iteration_label<<" final/initial "<<std::scientific<<s.previous/s.initial;
                        line<<'\n';
                    } else write(line);
                    std::cout<<line.str()<<std::flush;
                }
            }
        }
        s.current={};
    }
    s.attempt=0;
    s.flush();
}

void SolveProgress::finish(MPI_Comm comm,double elapsed) {
    auto& s=*state_;
    s.beat.stop();
    s.change(count,Clock::now());
    if(!s.pending.good()) throw std::runtime_error("Cannot format solver progress");
    if(!s.measured) return;
    s.total[step_work]=s.total[wall];
    s.total[wall]=elapsed;
    s.total[output]+=s.current[output];
    s.total[observe]+=s.current[observe];
    // One fixed-size record per rank, once per run. The maximum of local
    // totals need not equal the sum of per-step maxima.
    std::vector<Times> ranks;
    if(s.rank==0) ranks.resize(s.ranks);
    collective::check(comm,MPI_Gather(s.total.data(),count,MPI_DOUBLE,ranks.data(),count,MPI_DOUBLE,0,comm));
    if(s.rank!=0) return;
    Times maxima{},average{},minimum=ranks.front();
    std::array<int,count> slow{};
    for(int r=0;r<s.ranks;++r) for(int i=0;i<count;++i) {
        const double t=ranks[r][i];
        if(t>maxima[i]) { maxima[i]=t; slow[i]=r; }
        minimum[i]=std::min(t,minimum[i]);
        average[i]+=t/s.ranks;
    }
    const auto write=[&](std::ostream& out) {
        out<<std::setprecision(17)<<"phase_total steps="<<s.steps<<" rejected="<<s.retries
           <<" ranks="<<s.ranks<<" aggregation=max_rank";
        fields(out,maxima);
        for(int r=0;r<s.ranks;++r) {
            out<<"phase_rank rank="<<r;
            fields(out,ranks[r]);
        }
    };
    if(s.stream) write(s.pending);
    if(s.options.phases) {
        std::ostringstream line;
        if(!s.options.table) write(line);
        else {
            line<<"\nProfile |  "<<s.steps<<" accepted  |  "<<s.retries<<" rejected  |  MPI ranks "
                <<s.ranks<<"  |  overlapping timers\n";
            if(s.ranks==1) line<<"Phase                  Seconds   % of run\n"
                               <<"-----------------------------------------\n";
            else line<<"Phase                   Min (s)   Mean (s)     Max (s)   Max rank\n"
                     <<"-----------------------------------------------------------------\n";
            const auto row=[&](const char* label,Metric i) {
                line<<std::left<<std::setw(19)<<label<<std::right<<std::fixed<<std::setprecision(6);
                if(s.ranks==1)
                    line<<std::setw(11)<<maxima[i]<<std::setprecision(1)
                        <<std::setw(10)<<(elapsed>0?100*maxima[i]/elapsed:0)<<"%\n";
                else
                    line<<std::setw(11)<<minimum[i]<<' '<<std::setw(11)<<average[i]<<' '<<std::setw(11)<<maxima[i]
                        <<std::setw(11)<<slow[i]<<'\n';
            };
            row("Input / mesh",input);
            row("Initial setup",setup);
            row("Time steps",step_work);
            row("  Preparation",prepare);
            row("Nonlinear",nonlinear_wall);
            row("  Assembly",assembly);
            row("    Jacobian",jacobian);
            row("    Residual only",residual);
            row("    Callbacks",callback);
            row("    Ghost",ghost);
            row("    Finalize",finalize_assembly);
            row("    Constraints",constraints);
            if(maxima[element_batch]>0) row("  Thread batch",element_batch);
            else row("  Element kernel",kernel);
            row("  Element insert",insertion);
            row("  Linear (hooks)",linear);
            row("  PC setup",pc_setup);
            row("  KSP solve",ksp_solve);
            row("Observe / commit",observe);
            row("Checkpoint",checkpoint);
            row("Output",output);
            if(s.retries) row("Rejected attempts",rejected);
            row("Run",wall);
            line<<"Element times include final checks. PC and KSP events may overlap Linear.\n";
        }
        std::cout<<line.str();
    }
    s.flush();
}

void SolveProgress::close(bool success,std::string_view error) {
    auto& s=*state_;
    s.beat.stop();
    if(!s.stream) return;
    if(!error.empty()) {
        std::string message(error);
        std::replace(message.begin(),message.end(),'\n',' ');
        s.pending<<"error step="<<s.step<<" message="<<std::quoted(message)<<'\n';
    }
    s.pending<<(success?"status=success\n":"status=failed\n");
    s.flush();
    if(std::fclose(s.stream.release())) throw std::runtime_error("Cannot close -log_file "+s.options.path);
}
} // namespace eonsim
