#include "eonsim/scalar_space.hpp"
#include "eonsim/field_layout.hpp"
#include <limits>
#include <stdexcept>

namespace eonsim {
AlgebraLayout make_scalar_layout(MPI_Comm comm,const ScalarSpace2D& space) {
    const auto& mesh=space.mesh();
    if(!space.quadratic())
        return make_field_layout(mesh,1,{{"scalar",{0}}},{{DofDomain::scalar,DofQuantity::scalar_value,0,2}});
    const auto& s=*space.p2_space();
    // Preserve the existing P2 rank-count/owner checks and their collective order.
    std::vector<GlobalId> counts(mesh.ranks);const GlobalId owned=s.owned;MPI_Allgather(&owned,1,MPI_INT64_T,counts.data(),1,MPI_INT64_T,comm);
    GlobalId total=0,begin=0;for(int r=0;r<mesh.ranks;++r){if(r==mesh.rank)begin=total;total+=counts[r];}
    if(total!=s.global||begin!=s.begin)throw std::runtime_error("Inconsistent P2 partition counts");
    for(std::size_t i=0;i<s.points.size();++i){GlobalId b=0;for(int r=0;r<s.owners[i];++r)b+=counts[r];if(s.algebra_ids[i]<b||s.algebra_ids[i]>=b+counts[s.owners[i]])throw std::runtime_error("P2 ghost owner mismatch");}
    if(s.global>std::numeric_limits<PetscInt>::max())throw std::runtime_error("P2 exceeds PETSc index range");
    AlgebraLayout layout;layout.global=s.global;layout.owned=s.owned;layout.begin=s.begin;
    for(auto id:s.algebra_ids)layout.local_to_global.push_back(id);
    for(std::size_t i=0;i<s.owned;++i){PetscInt diagonal=0,off=0;for(auto j=s.row_offsets[i];j<s.row_offsets[i+1];++j){auto col=s.row_columns[j];if(col>=s.begin&&col<s.begin+owned)++diagonal;else ++off;}layout.diagonal.push_back(diagonal);layout.off_diagonal.push_back(off);layout.fields["scalar"].push_back(s.algebra_ids[i]);}
    for(std::size_t i=0;i<s.owned;++i)layout.owned_semantics.push_back({s.entity_ids[i],DofDomain::scalar,DofQuantity::scalar_value,s.entities[i][0]==s.entities[i][1]?DofEntity::vertex:DofEntity::edge,0,0,3});
    return layout;
}
} // namespace eonsim
