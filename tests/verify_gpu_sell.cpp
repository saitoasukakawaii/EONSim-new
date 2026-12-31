// No CUDA runtime is needed for the layout/refresh contract.
#include "gpu_sell_layout.hpp"
#include <iostream>

namespace {
using eonsim::gpu::SellLayout;
using eonsim::gpu::SellColumns;
void require(bool ok,const char* why) {
    if(!ok) throw std::runtime_error(why);
}
std::size_t index_bytes(const SellColumns& col) {
    return col.wide.size()*sizeof(int)+col.narrow.size()*sizeof(std::uint16_t)+
           col.ranges.size()*sizeof(eonsim::gpu::SellRange)+
           col.groups.size()*sizeof(eonsim::gpu::SellGroup)+col.lane.size();
}
int decode(const SellLayout& plan,const SellColumns& col,int packed,int k) {
    const int c=plan.height,s=packed/c;
    if(!col.groups.empty()) {
        const auto d=col.groups.at(s);
        const int id=col.lane.at(packed);
        require(id<d.pitch&&d.pitch<=c&&d.offset==plan.offset[s],"Shared SELL addressing");
        const int j=d.first+k*d.pitch+id;
        return d.base<0?col.wide.at(j):d.base+col.narrow.at(j);
    }
    const int offset=k*c+packed%c;
    if(col.ranges.empty()) return col.wide.at(plan.offset[s]+offset);
    const auto q=col.ranges.at(s);
    return q.base<0?col.wide.at(q.first+offset):q.base+col.narrow.at(q.first+offset);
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
    const SellColumns automatic(plan,col,true);
    require(encoded.wide.size()+encoded.narrow.size()==col.size(),"SELL column count");
    require(index_bytes(automatic)<=index_bytes(encoded)&&index_bytes(encoded)<=col.size()*sizeof(int),
            "Column expansion");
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
                        require(decode(plan,encoded,i,j)==col[slot]&&decode(plan,automatic,i,j)==col[slot],
                                "Encoded column");
                        y[r]+=val[slot]*x[decode(plan,automatic,i,j)];
                    }
                }
            }
            require(plan.offset[slice+1]-plan.offset[slice]==width*height,"Nonminimal slice width");
        }
        require(y==expected,"SELL product or value refresh");
    }
}
void verify_groups(int c,int sigma) {
    // Same endpoints and lengths, distinct interior indices in the first
    // slice (all 256 lane IDs at C=256). Repeat across wide, empty and
    // partial slices with an independent numeric update on every row.
    const int n=4*c+3;
    std::vector<int> ia(1,0),columns;
    for(int r=0;r<n;++r) {
        if(r/c!=2&&!(r/c==3&&r%5==0)) {
            const int key=r<c?r:(r%c)/8;
            const int base=r/c==3?INT_MAX-65536:0;
            columns.push_back(base);
            for(int k=1;k<12;++k) columns.push_back(base+256*k+key);
            columns.push_back(base+(r/c==1?65536:65535));
        }
        ia.push_back(static_cast<int>(columns.size()));
    }
    const SellLayout plan(n,ia.data(),c,sigma);
    const auto col=plan.pack(-1,[&](int j) { return columns.at(j); });
    const SellColumns grouped(plan,col,true),plain(plan,col);
    require(grouped.groups.size()==5&&grouped.ranges.empty()&&grouped.lane.size()==std::size_t(n)&&
            index_bytes(grouped)<index_bytes(plain),"Expected shared columns");
    require(grouped.groups[0].base==0&&grouped.lane[c-1]==c-1&&grouped.groups[1].base<0&&
            grouped.groups[2].pitch==0&&grouped.groups[3].base==INT_MAX-65536,"Wrong group boundaries");
    for(int shift:{0,13}) {
        const auto values=plan.pack(0.,[&](int j) { return double((j+shift)%101-50); });
        for(int i=0;i<n;++i) {
            const int r=plan.order[i];
            for(int k=0;k<plan.length(r);++k) {
                const int j=ia[r]+k;
                require(decode(plan,grouped,i,k)==columns[j],"Falsely merged columns");
                require(values.at(grouped.groups[i/c].offset+i%c+k*c)==double((j+shift)%101-50),
                        "Aliased numeric coefficients");
            }
        }
    }
    const SellLayout unique(c,ia.data(),c,sigma);
    const auto one=unique.pack(-1,[&](int j) { return columns[j]; });
    const SellColumns fallback(unique,one,true);
    require(fallback.groups.empty()&&fallback.lane.empty()&&!fallback.ranges.empty(),"Expensive grouping accepted");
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
        int grouped=0;
        for(int c:{7,8,16,32,64,256}) for(int sigma:{1,c}) {
            verify_groups(c,sigma);
            ++grouped;
        }
        std::cout<<"sell_layout cases="<<tests<<" refreshes=2 invalid=8 mixed_indices=ok grouped="<<grouped<<"\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
