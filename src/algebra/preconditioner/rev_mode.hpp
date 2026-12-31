#pragma once
#include "pc_internal.hpp"
#include <string>
namespace eonsim::pc_detail::rev {
enum class Mode { off, weak, early, late, strong, single, left, right, compact, predict, upper, coupled };
inline const char* name(Mode m) {
    constexpr const char* names[]={"off","weak","early","late","strong","single","left","right","compact","predict","upper","coupled"};
    return names[static_cast<int>(m)];
}
inline Mode requested(MPI_Comm comm) {
    char text[32]="off";
    PetscBool set=PETSC_FALSE;
    const auto err=PetscOptionsGetString(nullptr,nullptr,"-pc_rev_mode",text,sizeof(text),&set);
    int local=-1;
    if(!err) for(int i=0;i<=static_cast<int>(Mode::coupled);++i)
        if(!set ? i==0 : std::string(text)==name(static_cast<Mode>(i))) local=i;
    int extrema[2]={local,-local};
    if(MPI_Allreduce(MPI_IN_PLACE,extrema,2,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("REV options reduction failed");
    if(local<0 || extrema[0]!=-extrema[1])
        throw std::runtime_error("Set identical -pc_rev_mode off|weak|early|late|strong|single|left|right|compact|predict|upper|coupled on all ranks");
    return static_cast<Mode>(local);
}
} // namespace eonsim::pc_detail::rev
