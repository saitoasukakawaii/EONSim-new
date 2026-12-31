#include "eonsim/nurbs_fsi.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim::iga;
using Vector=std::vector<double>;
using Index=std::size_t;
void check(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}

Patch linear(bool solid) {
    Patch p;
    p.degree={1,1,1};
    p.knots[0]={0.,0.,.3,1.,1.};
    p.knots[1]=p.knots[2]={0.,0.,1.,1.};
    for(int k=0;k<2;++k) for(double y:{0.,1.}) for(double x:{0.,.3,1.}) {
        p.control.push_back({x,y,double(k+solid)});
        p.weights.push_back(1.+.02*x*y);
    }
    return p;
}

void identity() {
    const FsiPatch patch(linear(false),linear(true));
    for(double dt:{-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
        try { patch.greville_transfer(dt); } catch(const std::invalid_argument&) { continue; }
        throw std::runtime_error("Invalid Greville time step accepted");
    }
    const auto c=patch.greville_transfer();
    check(c.values.size()==patch.size() && c.graph.columns.size()==patch.size() &&
          c.graph.offsets.size()==patch.size()+1 && c.graph.offsets.back()==patch.size(),
          "Q1 identity extent");
    for(Index i=0;i<patch.size();++i)
        check(c.graph.offsets[i]==i && c.graph.columns[i]==i && c.values[i]==1.,"Q1 identity");
}

// Repeated and nonuniform axial knots, with one cubic interior site on a simple
// knot. Preserve a true quarter circle at z=0 and on the conforming trace.
// Elsewhere perturb weights jointly across all three axes.
Patch curved(bool solid) {
    Patch p;
    const int degree=solid?2:3;
    p.degree={2,3,degree};
    p.knots[0]={0.,0.,0.,1.,1.,1.};
    p.knots[1]={0.,0.,0.,0.,.25,.25,.25,.5,.75,1.,1.,1.,1.};
    p.knots[2].assign(degree+1,0.);
    p.knots[2].insert(p.knots[2].end(),degree+1,1.);
    for(int k=0;k<=degree;++k) for(Index j=0;j<9;++j) {
        const double r=solid?2.+.2*k:1.+k/3.;
        const auto& t=p.knots[1];
        const double z=(t[j+1]+t[j+2]+t[j+3])/3;
        p.control.insert(p.control.end(),{{r,0,z},{r,r,z},{0,r,z}});
        for(int i=0;i<3;++i) {
            double w=(solid?4.:1.)*(i==1?std::sqrt(.5):1.);
            if(j && k!=(solid?0:degree)) w*=1.+.01*std::sin(i+.3*j+.8*k);
            p.weights.push_back(w);
        }
    }
    return p;
}

// Dense reference, starting with interval indicators on the entire knot axis.
Vector basis(const Vector& t,int p,Index row) {
    double x=0;
    for(int j=1;j<=p;++j) x+=t[row+j];
    x/=p;
    Vector b(t.size()-1);
    for(Index k=0;k<b.size();++k) b[k]=(t[k]<=x && x<t[k+1]);
    if(x==t.back()) b[t.size()-p-2]=1.;
    for(int d=1;d<=p;++d) {
        Vector next(b.size()-1);
        for(Index k=0;k<next.size();++k) {
            if(t[k+d]>t[k]) next[k]+=(x-t[k])*b[k]/(t[k+d]-t[k]);
            if(t[k+d+1]>t[k+1]) next[k]+=(t[k+d+1]-x)*b[k+1]/(t[k+d+1]-t[k+1]);
        }
        b.swap(next);
    }
    return b;
}

Vector dense(const Patch& p,Index site) {
    const auto n=p.shape();
    const auto u=basis(p.knots[0],p.degree[0],site%n[0]);
    const auto v=basis(p.knots[1],p.degree[1],site/n[0]%n[1]);
    const auto w=basis(p.knots[2],p.degree[2],site/(n[0]*n[1]));
    Vector row=p.weights;
    double den=0.;
    for(Index b=0;b<row.size();++b) {
        row[b]*=u[b%n[0]]*v[b/n[0]%n[1]]*w[b/(n[0]*n[1])];
        den+=row[b];
    }
    for(auto& y:row) y/=den;
    return row;
}

double verify(double dt) {
    auto f=curved(false),s=curved(true);
    const FsiPatch patch(f,s);
    const auto c=patch.greville_transfer(dt);
    const auto& g=c.graph;
    const Index nt=27,nf=f.control.size(),inner=nf-nt,mesh=4*nf,bulk=mesh+3*inner;
    check(g.offsets.size()==patch.size()+1 && !g.offsets.front() &&
          g.offsets.back()==g.columns.size() && g.columns.size()==c.values.size(),
          "Inconsistent transfer extent");
    double worst=0.;
    for(Index row=0;row<patch.size();++row) {
        Vector ref(patch.size());
        if(row<mesh) {
            const auto b=dense(f,row/4);
            for(Index a=0;a<nf;++a) ref[4*a+row%4]=b[a];
        } else if(row<bulk) {
            const auto b=dense(f,(row-mesh)/3);
            for(Index a=0;a<inner;++a) ref[mesh+3*a+(row-mesh)%3]=b[a];
            for(Index a=inner;a<nf;++a) ref[4*a+(row-mesh)%3]=dt*b[a];
        } else {
            const auto b=dense(s,nt+(row-bulk)/3);
            for(Index a=0;a<b.size();++a)
                ref[(a<nt?4*(inner+a):bulk+3*(a-nt))+(row-bulk)%3]=b[a];
        }
        Index q=g.offsets[row];
        double sum=0.,shared=0.;
        for(Index j=0;j<ref.size();++j) if(ref[j]>0.) {
            check(q<g.offsets[row+1] && g.columns.at(q)==j && c.values.at(q)>0.,
                  "Incorrect or unsorted Greville support");
            const double err=std::abs(ref[j]-c.values[q]);
            check(err<8.e-15,"Incorrect rational Greville coefficient");
            worst=std::max(worst,err);
            sum+=c.values[q];
            if(j<mesh) shared+=c.values[q];
            ++q;
        }
        check(q==g.offsets[row+1],"Spurious Greville column");
        if(row<mesh || row>=bulk) check(std::abs(sum-1.)<1.e-14,"Partition of unity");
        else if(dt>0.)
            check(std::abs(dt*(sum-shared)+shared-dt)<1.e-14,"Inconsistent rigid translation");
        if(row==mesh+3*(2*nt+1))
            check(std::abs(sum-(19.+8.*dt)/27.)<1.e-14,"Incorrect mesh restriction or lift");
        if(row==bulk+3) check(std::abs(shared-.25)<1.e-14,"Missing shared solid trace");
    }
    // The same map must survive changes of homogeneous scale and knot origin.
    for(auto* p:{&f,&s}) {
        for(auto& w:p->weights) w*=p==&s?.5:2.;
        for(auto& t:p->knots) for(auto& knot:t) knot+=1.e9;
    }
    const auto other=FsiPatch(f,s).greville_transfer(dt);
    check(g.offsets==other.graph.offsets && g.columns==other.graph.columns && c.values==other.values,
          "Transfer depends on homogeneous scale or knot origin");
    return worst;
}
} // namespace

int main() {
    identity();
    const auto error=std::max(verify(0.),verify(.073));
    std::cout<<"Greville transfer max absolute coefficient error="<<error<<'\n';
}
