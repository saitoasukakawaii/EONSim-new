#pragma once
/** @file
 * @brief 两个错位六面体块的分布式碰撞基准，直接生成本地单元和代数图。
 */
#include "eonsim/vem3d.hpp"
#include "../../src/core/collective_stage.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>

namespace eonsim::vem3d {

/// 集体调用。上下块各 nx×ny×nz 个单位立方体，所有进程传入相同的正整数参数。
inline Problem blocks(MPI_Comm comm,int nx,int ny,int nz,int steps) {
    int rank=0,ranks=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    std::array<int,4> args{nx,ny,nz,steps};
    auto root=args;
    collective::check(comm,MPI_Bcast(root.data(),4,MPI_INT,0,comm));
    Problem p;
    collective::local_stage(comm,"VEM3D distributed blocks",[&] {
        if(args!=root||std::min({nx,ny,nz,steps})<1)
            throw std::runtime_error("Invalid or inconsistent VEM3D block dimensions or steps");
        // Mesh indices and three-component local offsets must also fit int.
        constexpr auto limit=std::min<std::int64_t>(std::numeric_limits<int>::max(),
                                                    std::numeric_limits<PetscInt>::max())/3;
        std::int64_t total=2;
        for(int n:{nx,ny,nz}) {
            if(total>limit/(std::int64_t(n)+1))throw std::overflow_error("VEM3D block index overflow");
            total*=n+1;
        }
        auto& o=p.options;
        o.law=SolidLaw::neo_hookean;
        o.young=10000; o.poisson=.25; o.steps=steps; o.dt=.0006;
        o.search_distance=.02;
        o.contact.penalty=40000; o.contact.friction=.25; o.contact.tangential_penalty=20000;

        // Original IDs retain (body,z,y,x) order. For ownership, cut contiguous
        // ranges in (x,y,z,body) order so both blocks share the lateral split.
        // One slave every 2*nz cells keeps candidate counts within one, even
        // when a cut lands inside an (x,y) column or there are more ranks than x.
        const int sx=nx+1,plane=sx*(ny+1),body=plane*(nz+1);
        const int ne=2*nx*ny*nz;
        auto split=[&](int n,int r) { return n/ranks*r+std::min(r,n%ranks); };
        const int start=split(ne,rank),stop=split(ne,rank+1);
        auto vertex=[&](int b,int z,int y,int x) { return b*body+z*plane+y*sx+x; };
        auto coordinates=[&](int v) {
            return std::array<int,4>{v/body,v/plane%(nz+1),v/sx%(ny+1),v%sx};
        };
        auto cell=[&](int q) {
            return std::array<int,4>{q%2,q/2%nz,q/(2*nz)%ny,q/(2*ny*nz)};
        };
        // Each cell owns its lower corner and any additional corners on the
        // terminal x/y/z planes. Count preceding groups analytically so even
        // remote columns have deterministic PETSc indices without a directory.
        auto algebra=[&](int v) {
            const auto [b,k,j,i]=coordinates(v);
            const int x=std::min(i,nx-1),y=std::min(j,ny-1),z=std::min(k,nz-1);
            const int wx=1+(x==nx-1),wy=1+(y==ny-1),wz=1+(z==nz-1);
            const int group=2*(nz+1)*(x*(ny+1)+wx*y)+wx*wy*(2*z+wz*b);
            return group+((k-z)*wy+j-y)*wx+i-x;
        };
        auto prefix=[&](int q) {
            if(q==ne)return 2*body;
            const auto [b,k,j,i]=cell(q);
            return algebra(vertex(b,k,j,i));
        };
        const int first=prefix(start),end=prefix(stop);
        auto owned_nodes=[&](auto emit) {
            for(int q=start;q<stop;++q) {
                const auto [b,k,j,i]=cell(q);
                for(int z=k;z<=k+(k==nz-1);++z)
                    for(int y=j;y<=j+(j==ny-1);++y)
                        for(int x=i;x<=i+(i==nx-1);++x)
                            emit(vertex(b,z,y,x));
            }
        };
        auto slave=[&](int v) {
            return v>=body&&v<body+plane&&v%sx<nx&&v/sx%(ny+1)<ny;
        };
        auto master_face=[&](int v) {
            const int q=v-plane; // matching lower corner on the top of body 0
            return std::array<int,4>{q,q+1,q+sx+1,q+sx};
        };
        auto counts=[&](int v) {
            const auto [b,k,j,i]=coordinates(v);
            int diag=0,off=0;
            auto count=[&](int w) {
                const int row=algebra(w);
                if(first<=row&&row<end)++diag;
                else ++off;
            };
            // Same-block neighbors form a clipped 3×3×3 box. It already
            // contains the full master-face clique; only cross-body edges remain.
            for(int z=std::max(0,k-1);z<=std::min(nz,k+1);++z)
                for(int y=std::max(0,j-1);y<=std::min(ny,j+1);++y)
                    for(int x=std::max(0,i-1);x<=std::min(nx,i+1);++x)
                        count(vertex(b,z,y,x));
            if(slave(v))
                for(int w:master_face(v))count(w);
            if(b==0&&k==nz) {
                // Up to four incident faces, each paired with a different slave.
                for(int y=std::max(0,j-1);y<=std::min(ny-1,j);++y)
                    for(int x=std::max(0,i-1);x<=std::min(nx-1,i);++x)
                        count(vertex(1,0,y,x));
            }
            return std::array<int,2>{diag,off};
        };
        // At most 27 neighbors per node (18+4 on the interface). Check
        // unusually large local AIJ offsets before allocating the mesh.
        constexpr auto max_nnz=std::numeric_limits<PetscInt>::max();
        if(std::int64_t(end-first)*27*9>max_nnz) {
            std::int64_t diagonal=0,off_diagonal=0;
            owned_nodes([&](int v) {
                const auto [d,a]=counts(v);
                diagonal+=9*d;
                off_diagonal+=9*a;
                if(std::max(diagonal,off_diagonal)>max_nnz)
                    throw std::overflow_error("VEM3D local AIJ index overflow");
            });
        }
        auto& m=p.mesh;
        m.ids.reserve(end-first);
        owned_nodes([&](int v){m.ids.push_back(v);});
        std::unordered_map<int,int> ghosts;
        auto local=[&](int v) {
            const int row=algebra(v);
            if(first<=row&&row<end)return row-first;
            auto [it,added]=ghosts.emplace(v,static_cast<int>(m.ids.size()));
            if(added)m.ids.push_back(v);
            return it->second;
        };
        m.cells.reserve(stop-start);
        for(int q=start;q<stop;++q) {
            const auto [b,k,j,i]=cell(q);
            const int a=vertex(b,k,j,i);
            auto& c=m.cells.emplace_back();
            c.id=((b*nz+k)*ny+j)*nx+i;
            c.nodes={local(a),local(a+1),local(a+sx),local(a+sx+1),
                     local(a+plane),local(a+plane+1),local(a+plane+sx),local(a+plane+sx+1)};
            c.faces={{0,2,3,1},{4,5,7,6},{0,1,5,4},{1,3,7,5},{3,2,6,7},{2,0,4,6}};
        }
        m.cell_nodes=static_cast<int>(m.ids.size());
        for(int r=0;r<end-first;++r) {
            const int v=m.ids[r];
            if(!slave(v))continue;
            auto& c=m.contacts.emplace_back();
            c.slave=r;
            auto& face=c.masters.emplace_back();
            face.reserve(4);
            for(int w:master_face(v))face.push_back(local(w));
        }

        auto& l=m.layout;
        l.begin=3*first; l.owned=3*(end-first); l.global=6*body;
        l.diagonal.reserve(l.owned);
        l.off_diagonal.reserve(l.owned);
        for(int r=0;r<end-first;++r) {
            const auto [diag,off]=counts(m.ids[r]);
            l.diagonal.insert(l.diagonal.end(),3,3*diag);
            l.off_diagonal.insert(l.off_diagonal.end(),3,3*off);
        }
        m.nodes.resize(m.ids.size());
        l.local_to_global.reserve(3*m.ids.size());
        for(std::size_t r=0;r<m.ids.size();++r) {
            const int v=m.ids[r];
            const auto [b,k,j,i]=coordinates(v);
            auto& n=m.nodes[r];
            n.x={i+.25*b,j+.39*b,k+(nz+.00005)*b};
            if(b)n.velocity={.10,0.,-.2};
            // Unit density and volume; each incident cell contributes 1/8.
            n.mass=(1+(i>0&&i<nx))*(1+(j>0&&j<ny))*(1+(k>0&&k<nz))/8.;
            n.contact_master=b==0&&k==nz;
            n.contact_area=slave(v);
            const int row=algebra(v);
            for(int c=0;c<3;++c)l.local_to_global.push_back(3*row+c);
        }
        l.fields["displacement"].assign(l.local_to_global.begin(),l.local_to_global.begin()+l.owned);
    });
    return p;
}

} // namespace eonsim::vem3d
