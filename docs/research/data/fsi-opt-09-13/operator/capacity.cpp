// Measure the two outer action-cache vector capacities for a real partition.
// From the repository root in the locked build environment:
// mpicxx -O2 -std=c++17 -Iinclude $(pkg-config --cflags PETSc) docs/research/data/fsi-opt-09-13/operator/capacity.cpp -lhdf5 -o /tmp/eon-cache-capacity
// /tmp/eon-cache-capacity /path/to/official-partition/rank_*.h5
#include "eonsim/fsi_element.hpp"
#include "eonsim/solid_element.hpp"
#include <hdf5.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>

template<class Cell> std::size_t allocated_bytes(std::size_t count, bool exact) {
    std::vector<Cell> cells;
    if(exact) cells.resize(count);
    else for(std::size_t i=0;i<count;++i) cells.emplace_back();
    return cells.capacity()*sizeof(Cell);
}

std::vector<int> cell_tags(const char* path) {
    const hid_t file=H5Fopen(path,H5F_ACC_RDONLY,H5P_DEFAULT);
    const hid_t dataset=H5Dopen2(file,"/cell_tags",H5P_DEFAULT);
    const hid_t space=H5Dget_space(dataset);
    const auto count=H5Sget_simple_extent_npoints(space);
    if(count<1 || H5Sget_simple_extent_ndims(space)!=1)
        throw std::runtime_error("Expected nonempty, one-dimensional cell_tags");
    std::vector<int> tags(static_cast<std::size_t>(count));
    if(H5Dread(dataset,H5T_NATIVE_INT,H5S_ALL,H5S_ALL,H5P_DEFAULT,tags.data())<0)
        throw std::runtime_error("Cannot read partition cell tags");
    H5Sclose(space); H5Dclose(dataset); H5Fclose(file);
    return tags;
}
int main(int argc,char** argv) {
    if(argc<2) throw std::runtime_error("Supply rank_*.h5 from the official pipe partition");
    std::size_t before=0,after=0;
    std::cout<<"partition,fluid_cells,solid_cells,emplace_bytes,resize_bytes\n";
    for(int i=1;i<argc;++i) {
        const auto tags=cell_tags(argv[i]);
        const auto fluid=std::count(tags.begin(),tags.end(),10),solid=std::count(tags.begin(),tags.end(),20);
        if(static_cast<std::size_t>(fluid+solid)!=tags.size()) throw std::runtime_error("Unexpected region tag");
        const auto old=allocated_bytes<eonsim::FsiElementLinearization>(fluid,false)+
                       allocated_bytes<eonsim::SolidElementLinearization>(solid,false);
        const auto exact=allocated_bytes<eonsim::FsiElementLinearization>(fluid,true)+
                         allocated_bytes<eonsim::SolidElementLinearization>(solid,true);
        std::cout<<argv[i]<<','<<fluid<<','<<solid<<','<<old<<','<<exact<<'\n';
        before+=old; after+=exact;
    }
    std::cout<<"previous_bytes="<<before<<" exact_bytes="<<after<<" saved_bytes="<<before-after<<'\n';
}
