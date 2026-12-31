#include "eonsim/vem_flow3d_mpi.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <type_traits>

namespace eonsim::flow3d {
namespace {
using Vec=std::vector<double>;
using Ids=std::vector<int>;
constexpr int limit=std::numeric_limits<int>::max();

void check(int status) {
    if(status!=MPI_SUCCESS) throw std::runtime_error("VEM flow MPI communication failed");
}

// Branch on a collective result, including when a single rank owns bad input.
void require(MPI_Comm comm,bool ok,const char* message) {
    int local=!ok, any=0;
    check(MPI_Allreduce(&local,&any,1,MPI_INT,MPI_MAX,comm));
    if(any) throw std::runtime_error(message);
}

struct Layout {
    MPI_Comm comm;
    int n, ranks, first, size, base, extra;

    Layout(MPI_Comm c,int count):comm(c),n(count) {
        int rank,max_n=0;
        check(MPI_Comm_rank(c,&rank));
        check(MPI_Comm_size(c,&ranks));
        check(MPI_Allreduce(&n,&max_n,1,MPI_INT,MPI_MAX,c));
        require(c,n>=0&&n==max_n,"Inconsistent VEM flow dimension");
        base=n/ranks;
        extra=n%ranks;
        first=rank*base+std::min(rank,extra);
        size=base+(rank<extra);
    }
    bool valid(int i) const { return i>=0&&i<n; }
    bool local(int i) const { return i>=first&&i<first+size; }
    int owner(int i) const {
        // For n < ranks all valid IDs take the first branch.
        const auto split=extra*(static_cast<long long>(base)+1);
        return i<split ? i/(base+1) : extra+(i-static_cast<int>(split))/base;
    }
};

struct Counts {
    Ids count, offset;
    int total=0;
    explicit Counts(int size):count(size),offset(size) {}
    void finish(MPI_Comm comm) {
        const long long n=std::accumulate(count.begin(),count.end(),0LL);
        require(comm,n<=limit,"MPI displacement exceeds int range");
        total=static_cast<int>(n);
        for(std::size_t i=1;i<count.size();++i) offset[i]=offset[i-1]+count[i-1];
    }
    Counts reverse(MPI_Comm comm) {
        finish(comm);
        Counts out(static_cast<int>(count.size()));
        check(MPI_Alltoall(count.data(),1,MPI_INT,out.count.data(),1,MPI_INT,comm));
        out.finish(comm);
        return out;
    }
};

// Send contributions only to the equation owner. Counts for records are
// in bytes. All ranks run the same executable and use the same record ABI.
template<class T>
std::vector<T> redistribute(const Layout& l,const std::vector<T>& terms) {
    static_assert(std::is_trivially_copyable_v<T>);
    require(l.comm,terms.size()<=limit/sizeof(T),"Oversized MPI contribution buffer");
    Counts send(l.ranks);
    for(const auto& t:terms) send.count[l.owner(t.row)]+=sizeof(T);
    const auto recv=send.reverse(l.comm);
    auto pos=send.offset;
    std::vector<T> sorted(terms.size()),in(recv.total/sizeof(T));
    for(const auto& t:terms) {
        auto& at=pos[l.owner(t.row)];
        sorted[at/sizeof(T)]=t;
        at+=sizeof(T);
    }
    check(MPI_Alltoallv(sorted.data(),send.count.data(),send.offset.data(),MPI_BYTE,
                        in.data(),recv.count.data(),recv.offset.data(),MPI_BYTE,l.comm));
    return in;
}

Vec assemble(const Layout& l,const std::vector<Term>& rhs) {
    require(l.comm,std::all_of(rhs.begin(),rhs.end(),[&](const Term& t) {
        return l.valid(t.row)&&std::isfinite(t.value);
    }),"Invalid VEM flow RHS");
    Vec b(l.size);
    for(const auto& t:redistribute(l,rhs)) b[t.row-l.first]+=t.value;
    return b;
}

// The sorted unique non-local IDs are already grouped by contiguous owner.
// Exchange IDs once. The return path sends only the requested vector entries.
struct Halo {
    const Layout& l;
    Ids remote,export_index;
    Counts need,give;

    Halo(const Layout& layout,Ids ids):l(layout),remote(std::move(ids)),need(l.ranks),give(l.ranks) {
        remote.erase(std::remove_if(remote.begin(),remote.end(),[&](int i){return l.local(i);}),remote.end());
        std::sort(remote.begin(),remote.end());
        remote.erase(std::unique(remote.begin(),remote.end()),remote.end());
        for(int i:remote) ++need.count[l.owner(i)];
        give=need.reverse(l.comm);
        export_index.resize(give.total);
        check(MPI_Alltoallv(remote.data(),need.count.data(),need.offset.data(),MPI_INT,
                            export_index.data(),give.count.data(),give.offset.data(),MPI_INT,l.comm));
        for(auto& i:export_index) i-=l.first;
    }
    int slot(int id) const {
        return l.local(id) ? id-l.first :
            l.size+static_cast<int>(std::lower_bound(remote.begin(),remote.end(),id)-remote.begin());
    }
    Vec extend(const Vec& x) const {
        Vec send(give.total),out=x;
        for(int i=0;i<give.total;++i) send[i]=x[export_index[i]];
        out.resize(l.size+need.total);
        check(MPI_Alltoallv(send.data(),give.count.data(),give.offset.data(),MPI_DOUBLE,
                            out.empty()?nullptr:out.data()+l.size,need.count.data(),need.offset.data(),
                            MPI_DOUBLE,l.comm));
        return out;
    }
};

// Compute the gather map once. A repeated element ID costs one halo entry
// but still appears at each requested position in the callback and result.
struct Requests {
    Halo halo;
    Ids slots;
    Requests(const Layout& l,const Ids& ids):halo(l,ids) {
        slots.reserve(ids.size());
        for(int id:ids) slots.push_back(halo.slot(id));
    }
    Vec gather(const Vec& owned) const {
        const Vec values=halo.extend(owned);
        Vec result;
        result.reserve(slots.size());
        for(int i:slots) result.push_back(values[i]);
        return result;
    }
};

void validate(const Layout& l,const Ids& requested,double tolerance) {
    double common=0;
    check(MPI_Allreduce(&tolerance,&common,1,MPI_DOUBLE,MPI_MAX,l.comm));
    require(l.comm,tolerance>0&&std::isfinite(tolerance)&&tolerance==common&&
        std::all_of(requested.begin(),requested.end(),[&](int i){return l.valid(i);}),
        "Invalid VEM solve tolerance or requested ID");
}

struct Csr {
    Ids offset,col;
    Vec value;
};

Csr assemble_matrix(const Layout& l,const std::vector<Entry>& input) {
    require(l.comm,std::all_of(input.begin(),input.end(),[&](const Entry& t) {
        return l.valid(t.row)&&l.valid(t.col)&&std::isfinite(t.value);
    }),"Invalid VEM flow matrix");
    auto a=redistribute(l,input);
    std::sort(a.begin(),a.end(),[](const Entry& x,const Entry& y){
        return std::tie(x.row,x.col)<std::tie(y.row,y.col);
    });
    Csr A;
    A.offset.push_back(0);
    std::size_t k=0;
    bool ok=true;
    for(int i=0;i<l.size;++i) {
        while(k<a.size()&&a[k].row==i+l.first) {
            int j=a[k].col;
            long double sum=0;
            do { sum+=a[k++].value; } while(k<a.size()&&a[k].row==i+l.first&&a[k].col==j);
            if(sum==0) continue;
            A.col.push_back(j);
            A.value.push_back(static_cast<double>(sum));
            ok=ok&&std::isfinite(A.value.back());
        }
        ok=ok&&A.offset.back()<static_cast<int>(A.col.size());
        A.offset.push_back(static_cast<int>(A.col.size()));
    }
    require(l.comm,ok,"Empty or non-finite VEM flow row");
    return A;
}

Vec multiply(const Csr& A,const Halo& halo,const Vec& x) {
    const auto y=halo.extend(x);
    Vec out(x.size());
    for(std::size_t i=0;i<x.size();++i) {
        long double sum=0;
        for(int k=A.offset[i];k<A.offset[i+1];++k)
            sum+=static_cast<long double>(A.value[k])*y[A.col[k]];
        out[i]=static_cast<double>(sum);
    }
    return out;
}

// Symmetric Ruiz equilibration D A D never divides by pressure diagonals.
// Pressure scaling follows the already scaled coupling to velocity columns.
Vec equilibrate(const Csr& A,const Halo& halo) {
    Vec d(halo.l.size,1);
    for(int step=0;step<8;++step) {
        const auto scale=halo.extend(d);
        bool ok=true;
        for(std::size_t i=0;i<d.size();++i) {
            double peak=0;
            for(int k=A.offset[i];k<A.offset[i+1];++k)
                peak=std::max(peak,std::abs(A.value[k])*scale[A.col[k]]);
            d[i]=std::sqrt(d[i])/std::sqrt(peak);
            ok=ok&&d[i]>0&&std::isfinite(d[i]);
        }
        require(halo.l.comm,ok,"Failed VEM flow equilibration");
    }
    return d;
}

double norm(MPI_Comm comm,const Vec& x) {
    double local=0,scale=0;
    for(double a:x) local=std::isfinite(a)?std::max(local,std::abs(a)):std::numeric_limits<double>::infinity();
    check(MPI_Allreduce(&local,&scale,1,MPI_DOUBLE,MPI_MAX,comm));
    if(scale==0) return 0;
    if(!std::isfinite(scale)) throw std::runtime_error("Non-finite VEM flow vector");
    double sum=0,total=0;
    for(double a:x) sum+=(a/scale)*(a/scale);
    check(MPI_Allreduce(&sum,&total,1,MPI_DOUBLE,MPI_SUM,comm));
    const double result=scale*std::sqrt(total);
    if(!std::isfinite(result)) throw std::runtime_error("Non-finite VEM flow norm");
    return result;
}

void scale_by(Vec& v,const Vec& d) {
    for(std::size_t i=0;i<v.size();++i) v[i]*=d[i];
}

void axpy(Vec& v,double a,const Vec& u) {
    for(std::size_t i=0;i<v.size();++i) v[i]+=a*u[i];
}

void rotate(double c,double s,double& a,double& b) {
    const double t=c*a+s*b;
    b=c*b-s*a;
    a=t;
}

// Restarted GMRES on D A D with reorthogonalized classical Gram-Schmidt.
// Only small arrays of inner products are reduced. x and r are kept in
// physical units. Check the original residual after every restart.
template<class Product,class Scaling>
Vec gmres(const Layout& l,const Vec& b,double tolerance,Update& report,
          const Product& apply,const Scaling& scaling) {
    const int restart=std::min(120,l.n);
    Vec x(l.size),r=b;
    report.residual=norm(l.comm,r);
    if(report.residual<=tolerance) return x;
    const auto& d=scaling();
    while(report.residual>tolerance) {
        if(report.iterations>=30*restart) throw std::runtime_error("VEM GMRES failed true residual check");
        scale_by(r,d);
        const double beta=norm(l.comm,r);
        if(beta==0) throw std::runtime_error("Underflow in VEM GMRES");
        const double target=beta*(tolerance/report.residual);
        for(double& v:r) v/=beta;
        std::vector<Vec> q,H;
        q.push_back(std::move(r));
        Vec cs(restart),sn(restart),g(restart+1);
        g[0]=beta;
        for(int j=0;j<restart;++j) {
            ++report.iterations;
            Vec z=q[j];
            scale_by(z,d);
            Vec w=apply(z);
            scale_by(w,d);
            H.emplace_back(j+2);
            auto& h=H.back();
            Vec dots(j+1),global(j+1);
            for(int pass=0;pass<2;++pass) {
                for(int i=0;i<=j;++i)
                    dots[i]=std::inner_product(w.begin(),w.end(),q[i].begin(),0.);
                check(MPI_Allreduce(dots.data(),global.data(),j+1,MPI_DOUBLE,MPI_SUM,l.comm));
                for(int i=0;i<=j;++i) {
                    h[i]+=global[i];
                    axpy(w,-global[i],q[i]);
                }
            }
            const double tail=h[j+1]=norm(l.comm,w);
            for(int i=0;i<j;++i) rotate(cs[i],sn[i],h[i],h[i+1]);
            const double diagonal=std::hypot(h[j],tail);
            if(!(diagonal>0)||!std::isfinite(diagonal)) throw std::runtime_error("VEM GMRES breakdown");
            cs[j]=h[j]/diagonal;
            sn[j]=tail/diagonal;
            h[j]=diagonal;
            rotate(cs[j],sn[j],g[j],g[j+1]);
            if(tail==0||std::abs(g[j+1])<=target||j+1==restart) break;
            for(double& a:w) a/=tail;
            q.push_back(std::move(w));
        }
        Vec dx(l.size);
        for(int j=static_cast<int>(H.size())-1;j>=0;--j) {
            g[j]/=H[j][j];
            for(int i=0;i<j;++i) g[i]-=H[j][i]*g[j];
            axpy(dx,g[j],q[j]);
        }
        scale_by(dx,d);
        axpy(x,1,dx);
        r=b;
        axpy(r,-1,apply(x));
        report.residual=norm(l.comm,r);
    }
    return x;
}
} // namespace

Update distributed_solve(MPI_Comm comm,int n,const std::vector<Entry>& matrix,
                         const std::vector<Term>& rhs,const std::vector<int>& requested,
                         double tolerance) {
    const Layout l(comm,n);
    validate(l,requested,tolerance);
    auto A=assemble_matrix(l,matrix);
    const auto b=assemble(l,rhs);
    const Halo halo(l,A.col);
    for(int& j:A.col) j=halo.slot(j);
    Update report{};
    const auto x=gmres(l,b,tolerance,report,[&](const Vec& v){return multiply(A,halo,v);},
                       [&]{return equilibrate(A,halo);});
    report.values=Requests(l,requested).gather(x);
    return report;
}

Update matrix_free_solve(MPI_Comm comm,int n,const Action& action,
                         const std::vector<Term>& rhs,const std::vector<int>& requested,
                         const std::vector<Term>& scale,double tolerance) {
    const Layout l(comm,n);
    validate(l,requested,tolerance);
    require(comm,bool(action),"Missing VEM matrix-free action");
    const auto b=assemble(l,rhs);
    int scaled=!scale.empty();
    check(MPI_Allreduce(MPI_IN_PLACE,&scaled,1,MPI_INT,MPI_MAX,comm));
    Vec d(l.size,1.);
    if(scaled) {
        require(comm,std::all_of(scale.begin(),scale.end(),[](const Term& t){return t.value>0;}),
                "Nonpositive VEM matrix-free scale contribution");
        d=assemble(l,scale);
        require(comm,std::all_of(d.begin(),d.end(),[](double a){return a>0&&std::isfinite(a);}),
                "Missing or non-finite VEM matrix-free row scale");
        for(double& a:d) a=1/std::sqrt(a);
    }
    const Requests support(l,requested);
    const auto product=[&](const Vec& owned) {
        const auto input=support.gather(owned);
        std::vector<Term> terms;
        bool ok=true;
        try { terms=action(input); }
        catch(...) { ok=false; }
        // No rank may start the row exchange if a peer failed locally.
        require(comm,ok,"VEM matrix-free action failed");
        return assemble(l,terms);
    };
    Update report{};
    const auto x=gmres(l,b,tolerance,report,product,[&]() -> const Vec& {return d;});
    report.values=support.gather(x);
    return report;
}

double assembled_norm(MPI_Comm comm,int n,const std::vector<Term>& rhs) {
    const Layout l(comm,n);
    return norm(comm,assemble(l,rhs));
}
} // namespace eonsim::flow3d
