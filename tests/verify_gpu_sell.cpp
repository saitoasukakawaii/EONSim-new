// No CUDA runtime is needed for the layout/refresh contract.
#include "gpu_sell_layout.hpp"
#include <iostream>

namespace {
using eonsim::gpu::SellLayout;
using eonsim::gpu::SellColumns;
void require(bool ok,const char* why) {
    if(!ok) throw std::runtime_error(why);
}
void verify(int n,int height,int sigma) {
    std::vector<int> ia(1,0);
    for(int r=0;r<n;++r) {
        const int width=r%7==0?0:r%13==1?103:(r*5)%17+1;
        ia.push_back(ia.back()+width);
    }
    SellLayout plan(n,ia.data(),height,sigma);
    require(plan.rows()==n&&plan.offset.size()==std::size_t((n+height-1)/height)+1,"SELL dimensions");
    require(plan.offset[0]==0&&plan.slots()>=ia.back()&&plan.slots()%height==0,"SELL capacity");
    const auto col=plan.pack(-1,[](int j) { return (j*11+7)%113; });
    const SellColumns encoded(plan,col);
    require(encoded.wide.size()+encoded.narrow.size()==col.size(),"SELL column count");
    require(encoded.narrow.size()*sizeof(std::uint16_t)+encoded.wide.size()*sizeof(int)+
            encoded.ranges.size()*sizeof(eonsim::gpu::SellRange)<=col.size()*sizeof(int),"Column expansion");
    std::vector<int> visits(n);
    for(int i=0;i<n;++i) {
        const int r=plan.order[i];
        require(r>=0&&r<n&&visits[r]++==0&&r/sigma==i/sigma,"SELL permutation");
        if(i%sigma!=0) {
            const int prev=plan.order[i-1];
            const int a=ia[prev+1]-ia[prev],b=ia[r+1]-ia[r];
            require(a>b||(a==b&&prev<r),"Unstable sigma sort");
        }
    }
    for(int shift:{0,29}) {
        const auto val=plan.pack(0.,[&](int j) { return double((j*37+shift)%97-41); });
        std::vector<double> x(113),y(n),expected(n);
        for(int j=0;j<113;++j) x[j]=double(11*j-1);
        for(int r=0;r<n;++r)
            for(int j=ia[r];j<ia[r+1];++j)
                expected[r]+=x[(j*11+7)%113]*double((j*37+shift)%97-41);
        for(int slice=0;slice<(n+height-1)/height;++slice) {
            int width=0;
            for(int lane=0;lane<height;++lane) {
                const int i=slice*height+lane;
                const int r=i<n?plan.order[i]:-1;
                const int count=r<0?0:ia[r+1]-ia[r];
                width=std::max(width,count);
                int j=0;
                for(int slot=plan.offset[slice]+lane;slot<plan.offset[slice+1];slot+=height,++j) {
                    if(j>=count) require(col[slot]==-1&&val[slot]==0.,"SELL padding");
                    else {
                        require(col[slot]==((ia[r]+j)*11+7)%113,"SELL column mapping");
                        if(encoded.ranges.empty()) require(encoded.wide.at(slot)==col[slot],"Plain column");
                        else {
                            const auto q=encoded.ranges.at(slice);
                            const auto addr=q.first+(slot-plan.offset[slice]);
                            const int value=q.base<0?encoded.wide.at(addr):q.base+encoded.narrow.at(addr);
                            require(value==col[slot],"Encoded column");
                        }
                        y[r]+=val[slot]*x[col[slot]];
                    }
                }
            }
            require(plan.offset[slice+1]-plan.offset[slice]==width*height,"Nonminimal slice width");
        }
        require(y==expected,"SELL product or value refresh");
    }
}
void verify_ranges() {
    // Unsorted column indices, exact u16 limit, first unrepresentable offset,
    // empty middle slice, high positive base and padding in the final slice.
    const int ia[]={0,8,16,16,16,24,32,40};
    SellLayout plan(7,ia,2,1);
    auto mixed=plan.pack(-1,[](int j) {
        const int k=j%16;
        if(j<16) return k==0?65535:0;
        if(j<32) return k==2?65541:5;
        return INT_MAX-1-(k==0?65535:k);
    });
    const SellColumns columns(plan,mixed);
    require(columns.ranges.size()==4&&columns.narrow.size()==32&&columns.wide.size()==16,"Mixed storage");
    require(columns.ranges[0].base==0&&columns.ranges[2].base==-1&&columns.ranges[3].base==INT_MAX-65536,
            "Column span boundary");
    for(int s=0;s<4;++s) {
        const auto range=columns.ranges[s];
        for(int i=plan.offset[s];i<plan.offset[s+1];++i) if(mixed[i]>=0) {
            int k=range.first+(i-plan.offset[s]);
            const int value=range.base<0?columns.wide.at(k):range.base+columns.narrow.at(k);
            require(value==mixed[i],"Mixed column recovery");
        }
    }
    const auto far=plan.pack(-1,[](int j) { return j%2?100000:0; });
    const SellColumns plain(plan,far);
    require(plain.ranges.empty()&&plain.narrow.empty()&&plain.wide==far,"Wide-only layout");
    try { SellColumns invalid(plan,{}); }
    catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("Column size mismatch accepted");
}
void reject(long long a,long long b,int height,int sigma) {
    const long long rows[]={a,b};
    try { SellLayout plan(1,rows,height,sigma); }
    catch(const std::logic_error&) { return; }
    throw std::runtime_error("Invalid or overflowing SELL graph accepted");
}
}

int main() {
    try {
        int tests=0;
        for(int n:{0,1,3,33,65,257,513})
            for(int c:{1,4,7,16,32,64,256})
                for(int sigma:{1,2,11,32,129,256,INT_MAX}) {
                    verify(n,c,sigma);
                    ++tests;
                }
        reject(1,2,32,256);
        reject(0,-1,32,256);
        reject(0,1,0,1);
        reject(0,1,257,1);
        reject(0,1,32,0);
        reject(0,INT_MAX/32+1,32,1);
        reject(0,1LL+INT_MAX,1,1);
        verify_ranges();
        std::cout<<"sell_layout cases="<<tests<<" refreshes=2 invalid=8 mixed_indices=ok\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
