#include "eonsim/mesh.hpp"
#include "eonsim/scalar_p2_space.hpp"
#include "eonsim/scalar_hex_space.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "eonsim/reference_projection.hpp"
#include "tet4_topology.hpp"
#include "../core/collective_stage.hpp"
#include <chrono>
#include <cmath>
#include <hdf5.h>
#include <metis.h>
#include <algorithm>
#include <fstream>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <type_traits>

namespace eonsim {
namespace {
template<herr_t (*Close)(hid_t)> struct H5Owner {
    hid_t id;
    explicit H5Owner(hid_t value) : id(value) { if (id < 0) throw std::runtime_error("HDF5 operation failed"); }
    ~H5Owner() { Close(id); }
    H5Owner(const H5Owner&) = delete;
};
template<class T> hid_t h5type();
template<> hid_t h5type<double>() { return H5T_NATIVE_DOUBLE; }
template<> hid_t h5type<GlobalId>() { return H5T_NATIVE_INT64; }
template<> hid_t h5type<int>() { return H5T_NATIVE_INT; }
template<> hid_t h5type<std::uint64_t>() { return H5T_NATIVE_UINT64; }
template<class T> void write(hid_t file, const char* name, const std::vector<T>& values) {
    hsize_t count = values.size();
    H5Owner<H5Sclose> space(H5Screate_simple(1, &count, nullptr));
    H5Owner<H5Dclose> data(H5Dcreate2(file, name, h5type<T>(), space.id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
    if (!values.empty() && H5Dwrite(data.id, h5type<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) < 0)
        throw std::runtime_error("HDF5 write failed");
}
template<class T> std::vector<T> read(hid_t file, const char* name) {
    H5Owner<H5Dclose> data(H5Dopen2(file, name, H5P_DEFAULT));
    H5Owner<H5Sclose> space(H5Dget_space(data.id));
    hsize_t count = 0;
    if (H5Sget_simple_extent_ndims(space.id) != 1 || H5Sget_simple_extent_dims(space.id, &count, nullptr) < 0 ||
        count > static_cast<hsize_t>(std::numeric_limits<int>::max())) throw std::runtime_error("Invalid HDF5 dataset extent");
    std::vector<T> values(count);
    if (count && H5Dread(data.id, h5type<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) < 0)
        throw std::runtime_error("HDF5 read failed");
    return values;
}
// Packed native v2 is written collectively by EONMesh. Each solver rank
// reads its own hyperslabs independently: no full mesh gather and no MPI
// collective inside the caller's rank-local input/error synchronization.
class PartitionInput {
    static std::filesystem::path path(const std::filesystem::path& directory,int rank,bool packed) {
        return packed?directory/"partition.h5":directory/("rank_"+std::to_string(rank)+".h5");
    }
    const bool packed_;
    const int rank_,ranks_;
    H5Owner<H5Fclose> file_;
public:
    PartitionInput(const std::filesystem::path& directory,int rank,int ranks)
        :packed_(std::filesystem::exists(directory/"partition.h5")),rank_(rank),ranks_(ranks),
         file_(H5Fopen(path(directory,rank,packed_).string().c_str(),H5F_ACC_RDONLY,H5P_DEFAULT)) {
        if(rank<0||rank>=ranks||ranks<=0)throw std::runtime_error("Invalid partition rank");
        if(packed_) {
            if(std::filesystem::exists(directory/("rank_"+std::to_string(rank)+".h5")))
                throw std::runtime_error("Ambiguous native partition storage");
            const auto schema=read<GlobalId>(file_.id,"schema");
            if(schema!=std::vector<GlobalId>{1,ranks})
                throw std::runtime_error("Packed partition schema or communicator differs");
        }
    }
    bool packed() const noexcept {return packed_;}
    bool has(const char* name) const {
        const auto key=packed_?std::string("data/")+name:std::string(name);
        return H5Lexists(file_.id,key.c_str(),H5P_DEFAULT)>0;
    }
    template<class T> std::vector<T> array(const char* name) const {
        if(!packed_)return read<T>(file_.id,name);
        const auto key=std::string("data/")+name;
        const auto pointer=std::string("offsets/")+name;
        const auto offsets=read<GlobalId>(file_.id,pointer.c_str());
        if(offsets.size()!=static_cast<std::size_t>(ranks_)+1||offsets.front()!=0||
           !std::is_sorted(offsets.begin(),offsets.end()))
            throw std::runtime_error("Invalid packed partition offsets: "+std::string(name));
        H5Owner<H5Dclose> data(H5Dopen2(file_.id,key.c_str(),H5P_DEFAULT));
        H5Owner<H5Sclose> space(H5Dget_space(data.id));
        hsize_t total=0;
        if(H5Sget_simple_extent_ndims(space.id)!=1||H5Sget_simple_extent_dims(space.id,&total,nullptr)<0||
           total!=static_cast<hsize_t>(offsets.back()))
            throw std::runtime_error("Invalid packed partition dataset extent: "+std::string(name));
        H5Owner<H5Tclose> type(H5Dget_type(data.id));
        const auto cls=H5Tget_class(type.id);
        const bool numeric_ok=std::is_same<T,double>::value?
            cls==H5T_FLOAT&&H5Tget_size(type.id)==sizeof(T):
            cls==H5T_INTEGER&&H5Tget_size(type.id)==sizeof(T)&&
                H5Tget_sign(type.id)==(std::is_same<T,std::uint64_t>::value?H5T_SGN_NONE:H5T_SGN_2);
        if(!numeric_ok)throw std::runtime_error("Invalid packed partition dataset type: "+std::string(name));
        const hsize_t start=static_cast<hsize_t>(offsets[rank_]);
        const hsize_t count=static_cast<hsize_t>(offsets[rank_+1]-offsets[rank_]);
        if(count>static_cast<hsize_t>(std::numeric_limits<int>::max()))
            throw std::runtime_error("Packed partition rank slice exceeds index range");
        std::vector<T> result(count);
        if(count) {
            if(H5Sselect_hyperslab(space.id,H5S_SELECT_SET,&start,nullptr,&count,nullptr)<0)
                throw std::runtime_error("Packed partition hyperslab selection failed");
            H5Owner<H5Sclose> memory(H5Screate_simple(1,&count,nullptr));
            if(H5Dread(data.id,h5type<T>(),memory.id,space.id,H5P_DEFAULT,result.data())<0)
                throw std::runtime_error("Packed partition rank read failed");
        }
        return result;
    }
};
std::filesystem::path filename(const std::filesystem::path& directory, int rank) {
    return directory / ("rank_" + std::to_string(rank) + ".h5");
}
// Preparation/I/O records only: kernels retain their fixed local cell types.
struct PartitionCell { GlobalId global_id; std::vector<LocalId> nodes; int physical_tag; };
std::vector<PartitionCell> cells_of(const MeshPartition& mesh) {
    std::vector<PartitionCell> result;
    if(mesh.general3d)for(const auto& c:mesh.cells3)
        result.push_back({c.global_id,{c.nodes.begin(),c.nodes.begin()+c.vertices},c.physical_tag});
    else if(mesh.topological_dimension==2) for(const auto& c:mesh.cells2)
        result.push_back({c.global_id,{c.nodes.begin(),c.nodes.begin()+c.vertices},c.physical_tag});
    else for(const auto& c:mesh.cells) result.push_back({c.global_id,{c.nodes.begin(),c.nodes.end()},c.physical_tag});
    return result;
}
std::vector<PartitionCell> faces_of(const MeshPartition& mesh) {
    std::vector<PartitionCell> result;
    if(mesh.general3d)for(const auto& c:mesh.faces3)
        result.push_back({c.global_id,{c.nodes.begin(),c.nodes.begin()+c.vertices},c.physical_tag});
    else if(mesh.topological_dimension==2) for(const auto& c:mesh.edges)
        result.push_back({c.global_id,{c.nodes.begin(),c.nodes.end()},c.physical_tag});
    else for(const auto& c:mesh.boundary) result.push_back({c.global_id,{c.nodes.begin(),c.nodes.end()},c.physical_tag});
    return result;
}
void append_cell(MeshPartition& mesh,const PartitionCell& c) {
    if(mesh.general3d) {
        Cell3D cell;cell.global_id=c.global_id;cell.physical_tag=c.physical_tag;cell.vertices=c.nodes.size();
        std::copy(c.nodes.begin(),c.nodes.end(),cell.nodes.begin());mesh.cells3.push_back(cell);return;
    }
    std::array<LocalId,4> nodes{}; std::copy(c.nodes.begin(),c.nodes.end(),nodes.begin());
    if(mesh.topological_dimension==2) mesh.cells2.push_back({c.global_id,nodes,c.physical_tag,static_cast<int>(c.nodes.size())});
    else mesh.cells.push_back({c.global_id,nodes,c.physical_tag});
}
void append_face(MeshPartition& mesh,const PartitionCell& c) {
    if(mesh.general3d) {
        BoundaryFace3D face;face.global_id=c.global_id;face.physical_tag=c.physical_tag;face.vertices=c.nodes.size();
        std::copy(c.nodes.begin(),c.nodes.end(),face.nodes.begin());mesh.faces3.push_back(face);
    } else if(mesh.topological_dimension==2) mesh.edges.push_back({c.global_id,{c.nodes[0],c.nodes[1]},c.physical_tag});
    else mesh.boundary.push_back({c.global_id,{c.nodes[0],c.nodes[1],c.nodes[2]},c.physical_tag});
}
// Build one compact node-to-cell incidence array. Traverse incident cells
// row-wise, sorting a reusable scratch row instead of allocating a tree node
// per adjacency. The exported row order stays identical to std::set.
std::vector<std::vector<LocalId>> adjacency(std::size_t node_count,const std::vector<PartitionCell>& cells) {
    std::vector<std::size_t> starts(node_count+1);
    for(const auto& cell:cells) for(const auto node:cell.nodes) ++starts[node+1];
    std::partial_sum(starts.begin(),starts.end(),starts.begin());
    auto cursor=starts;
    std::vector<std::size_t> incident(starts.back());
    for(std::size_t c=0;c<cells.size();++c)
        for(const auto node:cells[c].nodes) incident[cursor[node]++]=c;
    std::vector<std::vector<LocalId>> rows(node_count);
    std::vector<LocalId> scratch;
    for(std::size_t row=0;row<node_count;++row) {
        scratch.clear();
        for(auto k=starts[row];k<starts[row+1];++k) {
            const auto& nodes=cells[incident[k]].nodes;
            scratch.insert(scratch.end(),nodes.begin(),nodes.end());
        }
        std::sort(scratch.begin(),scratch.end());
        rows[row].assign(scratch.begin(),std::unique(scratch.begin(),scratch.end()));
    }
    return rows;
}
std::uint64_t fingerprint(const MeshPartition& mesh,const std::vector<PartitionCell>& cells,
                          const std::vector<PartitionCell>& faces,int ranks,
                          const std::vector<idx_t>* cell_partition=nullptr) {
    std::uint64_t hash = 1469598103934665603ULL;
    const auto append = [&](const void* value, std::size_t n) {
        const auto* data = static_cast<const unsigned char*>(value);
        for (std::size_t i = 0; i < n; ++i) { hash ^= data[i]; hash *= 1099511628211ULL; }
    };
    append(&ranks, sizeof(ranks));
    if(mesh.general3d) {
        constexpr char domain[]="EONSim conforming mixed 3D partition v1";
        append(domain,sizeof(domain));
    }
    if(mesh.topological_dimension==2) append(&mesh.topological_dimension,sizeof(int));
    for (const auto& node : mesh.nodes) { append(&node.global_id, sizeof(node.global_id)); append(node.position.data(), sizeof(Point)); }
    for (const auto& cell : cells) {
        if(mesh.general3d||mesh.topological_dimension==2) {const int n=cell.nodes.size();append(&n,sizeof(n));}
        append(&cell.global_id, sizeof(cell.global_id)); append(cell.nodes.data(), cell.nodes.size()*sizeof(LocalId)); append(&cell.physical_tag, sizeof(int));
    }
    for (const auto& face : faces) {
        if(mesh.general3d) {const int n=face.nodes.size();append(&n,sizeof(n));}
        append(face.nodes.data(), face.nodes.size()*sizeof(LocalId)); append(&face.physical_tag, sizeof(int));
    }
    if(cell_partition) {
        // Preserve the legacy byte stream for unweighted preparation. Weighted
        // layouts need an identity even when their owned row counts coincide.
        constexpr char domain[]="EONSim weighted partition v1";
        append(domain,sizeof(domain));
        for(const auto owner:*cell_partition) {
            const int rank=static_cast<int>(owner);
            append(&rank,sizeof(rank));
        }
    }
    if(mesh.reference_projection) {
        constexpr char domain[]="EONSim reference projection v1";append(domain,sizeof(domain));
        const auto count=static_cast<std::uint64_t>(mesh.trace_projection.size());append(&count,sizeof(count));
        for(const auto& r:mesh.trace_projection) {
            append(&r.slave,sizeof(r.slave));append(r.masters.data(),sizeof(r.masters));append(r.weights.data(),sizeof(r.weights));
        }
    }
    return hash;
}
void save(const MeshPartition& mesh, const std::filesystem::path& path) {
    H5Owner<H5Fclose> file(H5Fcreate(path.string().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    write<GlobalId>(file.id, "meta", {(mesh.general3d||mesh.reference_projection)?4:(mesh.topological_dimension==2?3:2), mesh.rank, mesh.ranks, static_cast<GlobalId>(mesh.owned_nodes), mesh.owned_begin, mesh.global_nodes, mesh.global_cells});
    if(mesh.general3d)write<int>(file.id,"general3d",{1});
    if(mesh.disjoint_volumes)write<int>(file.id,"disjoint_volumes",{1});
    if(mesh.verified_tet4_faces)write<int>(file.id,"verified_tet4_faces",{1});
    write<std::uint64_t>(file.id, "fingerprint", {mesh.fingerprint});
    write<int>(file.id,"topological_dimension",{mesh.topological_dimension});
    if(mesh.reference_projection) {
        write<int>(file.id,"reference_projection",{1});
        std::vector<int> rows;std::vector<double> weights;
        for(const auto& r:mesh.trace_projection) {
            rows.push_back(r.slave);rows.insert(rows.end(),r.masters.begin(),r.masters.end());
            weights.insert(weights.end(),r.weights.begin(),r.weights.end());
        }
        write(file.id,"projection_rows",rows);write(file.id,"projection_weights",weights);
    }
    std::vector<int> name_keys,name_bytes,name_offsets{0};
    for(const auto& entry:mesh.physical_names) {
        name_keys.insert(name_keys.end(),{entry.first.first,entry.first.second});
        for(unsigned char c:entry.second) name_bytes.push_back(c);
        name_offsets.push_back(name_bytes.size());
    }
    write(file.id,"name_keys",name_keys); write(file.id,"name_bytes",name_bytes); write(file.id,"name_offsets",name_offsets);
    std::vector<GlobalId> ids;
    std::vector<double> coordinates;
    for (const auto& node : mesh.nodes) { ids.push_back(node.global_id); coordinates.insert(coordinates.end(), node.position.begin(), node.position.end()); }
    write(file.id, "node_ids", ids); write(file.id, "coordinates", coordinates);
    write(file.id, "algebra_ids", mesh.algebra_ids); write(file.id, "owners", mesh.owners);
    std::vector<int> nodes, tags;
    ids.clear();
    std::vector<int> cell_offsets{0};
    for (const auto& cell : cells_of(mesh)) { ids.push_back(cell.global_id); nodes.insert(nodes.end(), cell.nodes.begin(), cell.nodes.end()); tags.push_back(cell.physical_tag); cell_offsets.push_back(nodes.size()); }
    write(file.id,"cell_offsets",cell_offsets);
    write(file.id, "cell_ids", ids); write(file.id, "cell_nodes", nodes); write(file.id, "cell_tags", tags);
    ids.clear(); nodes.clear(); tags.clear();
    std::vector<int> face_offsets{0};
    for (const auto& face : faces_of(mesh)) { ids.push_back(face.global_id); nodes.insert(nodes.end(), face.nodes.begin(), face.nodes.end()); tags.push_back(face.physical_tag);face_offsets.push_back(nodes.size()); }
    if(mesh.general3d)write(file.id,"face_offsets",face_offsets);
    write(file.id, "face_ids", ids); write(file.id, "face_nodes", nodes); write(file.id, "face_tags", tags);
    std::vector<GlobalId> offsets{0}; tags.clear();
    for (const auto& list : mesh.node_boundary_tags) { tags.insert(tags.end(), list.begin(), list.end()); offsets.push_back(tags.size()); }
    write(file.id, "boundary_offsets", offsets); write(file.id, "boundary_tags", tags);
    offsets={0}; tags.clear();
    for(const auto& list:mesh.node_cell_tags) { tags.insert(tags.end(),list.begin(),list.end()); offsets.push_back(tags.size()); }
    write(file.id,"region_offsets",offsets); write(file.id,"region_tags",tags);
    write(file.id, "row_offsets", mesh.row_offsets); write(file.id, "row_columns", mesh.row_columns);
}
} // namespace

void initialize_serial_partition(MeshPartition& mesh) {
    const auto cells=cells_of(mesh),faces=faces_of(mesh);
    mesh.global_nodes = mesh.nodes.size(); mesh.global_cells = cells.size(); mesh.owned_nodes = mesh.nodes.size();
    mesh.algebra_ids.resize(mesh.nodes.size());
    std::iota(mesh.algebra_ids.begin(), mesh.algebra_ids.end(), GlobalId{0});
    mesh.owners.assign(mesh.nodes.size(), 0);
    mesh.node_boundary_tags.assign(mesh.nodes.size(),{});
    mesh.node_cell_tags.assign(mesh.nodes.size(),{});
    for(const auto& cell:cells) for(auto n:cell.nodes) mesh.node_cell_tags[n].push_back(cell.physical_tag);
    for(auto& tags:mesh.node_cell_tags) { std::sort(tags.begin(),tags.end()); tags.erase(std::unique(tags.begin(),tags.end()),tags.end()); }
    for (const auto& face : faces) for (auto node : face.nodes) mesh.node_boundary_tags[node].push_back(face.physical_tag);
    for (auto& tags : mesh.node_boundary_tags) { std::sort(tags.begin(), tags.end()); tags.erase(std::unique(tags.begin(), tags.end()), tags.end()); }
    mesh.row_offsets = {0}; mesh.row_columns.clear();
    for (const auto& row : adjacency(mesh.nodes.size(),cells)) {
        mesh.row_columns.insert(mesh.row_columns.end(), row.begin(), row.end()); mesh.row_offsets.push_back(mesh.row_columns.size());
    }
    mesh.fingerprint = fingerprint(mesh,cells,faces,1);
}

void prepare_partitions(const MeshPartition& mesh, int ranks, const std::filesystem::path& directory,
                        int scalar_degree, const std::map<int,int>& cell_weights, PartitionReport* report, int trials) {
    using Clock=std::chrono::steady_clock;
    const auto begin=report?Clock::now():Clock::time_point{};
    PartitionReport measured;
    if(trials<1) throw std::runtime_error("Partition trials must be positive");
    measured.trials=ranks>1?trials:1;
    if(scalar_degree<1||scalar_degree>(mesh.general3d?3:2))throw std::runtime_error("Invalid scalar degree for partition topology");
    if(mesh.general3d&&scalar_degree>1)
        for(const auto& cell:mesh.cells3)if(cell.vertices!=8)throw std::runtime_error("High-order scalar partitions require Hex8 geometry");
    if(mesh.reference_projection)validate_reference_projection(mesh,1e-8);
    const auto cells=cells_of(mesh),faces=faces_of(mesh);
    if (ranks < 1 || static_cast<std::size_t>(ranks) > cells.size()) throw std::runtime_error("Invalid partition count");
    const int maximum_vertices=mesh.general3d?8:Tet4Topology::nodes;
    if (cells.size() > static_cast<std::size_t>(std::numeric_limits<idx_t>::max()/maximum_vertices) ||
        mesh.nodes.size() > static_cast<std::size_t>(std::numeric_limits<idx_t>::max())) throw std::runtime_error("Mesh exceeds METIS index range");
    idx_t ne = cells.size(), nn = mesh.nodes.size(), parts = ranks, common = mesh.topological_dimension==2?2:Tet4Topology::face_nodes, objective = 0;
    std::vector<idx_t> weights;
    std::uint64_t total_weighted_cost=cells.size();
    if(!cell_weights.empty()) {
        const auto limit=static_cast<std::uint64_t>(std::numeric_limits<idx_t>::max());
        std::set<int> unused_tags;
        for(const auto& [tag,cost]:cell_weights) {
            if(cost<=0) throw std::runtime_error("Partition cell weights require positive costs");
            if(static_cast<std::uint64_t>(cost)>limit)
                throw std::runtime_error("Partition cell weight exceeds METIS index range");
            unused_tags.insert(tag);
        }
        weights.reserve(cells.size());
        total_weighted_cost=0;
        for(const auto& cell:cells) {
            const auto found=cell_weights.find(cell.physical_tag);
            const auto cost=static_cast<std::uint64_t>(found==cell_weights.end()?1:found->second);
            if(cost>limit-total_weighted_cost)
                throw std::runtime_error("Total partition cell weight exceeds METIS index range");
            total_weighted_cost+=cost;
            weights.push_back(static_cast<idx_t>(cost));
            unused_tags.erase(cell.physical_tag);
        }
        if(!unused_tags.empty())
            throw std::runtime_error("Partition cell weights reference unknown physical tag: "+std::to_string(*unused_tags.begin()));
    }
    if(report) {
        measured.weighted=!cell_weights.empty();
        measured.total_weighted_cost=total_weighted_cost;
        measured.metis_index_max=static_cast<std::uint64_t>(std::numeric_limits<idx_t>::max());
        measured.ranks.reserve(ranks);
    }
    std::vector<idx_t> cell_part(ne, 0);
    // Seed zero is the original METIS call. Keep only the best candidate
    // and one work vector. No additional METIS call is made by default.
    const auto choose_layout=[&](auto&& partition) {
        std::vector<idx_t> alternative(trials>1?cells.size():0);
        std::vector<std::uint64_t> loads(ranks);
        for(int seed=0;seed<trials;++seed) {
            auto& candidate=seed==0?cell_part:alternative;
            const auto start=report?Clock::now():Clock::time_point{};
            partition(seed,candidate.data());
            if(report) measured.metis_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
            if(trials==1&&!report) return;
            std::fill(loads.begin(),loads.end(),0);
            for(std::size_t c=0;c<candidate.size();++c) {
                if(candidate[c]<0||candidate[c]>=ranks) throw std::runtime_error("Invalid METIS rank");
                loads[candidate[c]]+=weights.empty()?1:weights[c];
            }
            const auto peak=*std::max_element(loads.begin(),loads.end());
            const auto cut=static_cast<std::uint64_t>(objective);
            if(seed==0) measured.seed_zero_peak=peak;
            if(seed==0||peak<measured.peak_weight||(peak==measured.peak_weight&&cut<measured.edge_cut)) {
                if(seed!=0) cell_part.swap(alternative);
                measured.selected_seed=seed;
                measured.peak_weight=peak;
                measured.edge_cut=cut;
            }
        }
    };
    if(ranks==1) measured.peak_weight=measured.seed_zero_peak=total_weighted_cost;
    if(ranks>1&&mesh.general3d) {
        // Use actual complete facets. A shared set of three vertices does not
        // define the dual graph of a mixed Hex/Prism mesh.
        std::map<std::vector<LocalId>,std::vector<idx_t>> incident;
        for(idx_t c=0;c<ne;++c) {
            const auto& topology=cell_topology3d(cells[c].nodes.size());
            for(int f=0;f<topology.faces;++f) {
                std::vector<LocalId> key;
                for(int a=0;a<topology.face_vertices[f];++a)key.push_back(cells[c].nodes[topology.face_nodes[f][a]]);
                std::sort(key.begin(),key.end());incident[key].push_back(c);
            }
        }
        std::vector<std::set<idx_t>> adjacent(ne);
        for(const auto& face:incident) {
            if(face.second.size()>2)throw std::runtime_error("Non-manifold 3D partition face");
            if(face.second.size()==2) {
                adjacent[face.second[0]].insert(face.second[1]);adjacent[face.second[1]].insert(face.second[0]);
            }
        }
        std::vector<idx_t> offsets{0},columns;
        for(const auto& row:adjacent) {
            if(row.size()>static_cast<std::size_t>(std::numeric_limits<idx_t>::max())-columns.size())
                throw std::runtime_error("3D partition graph exceeds METIS index range");
            columns.insert(columns.end(),row.begin(),row.end());offsets.push_back(columns.size());
        }
        choose_layout([&](int seed,idx_t* output) {
            idx_t constraints=1,options[METIS_NOPTIONS];
            METIS_SetDefaultOptions(options); options[METIS_OPTION_SEED]=seed;
            if(METIS_PartGraphKway(&ne,&constraints,offsets.data(),columns.data(),weights.empty()?nullptr:weights.data(),
                                   nullptr,nullptr,&parts,nullptr,nullptr,options,&objective,output)!=METIS_OK)
                throw std::runtime_error("METIS_PartGraphKway failed for mixed 3D mesh");
        });
    } else if (ranks > 1) {
        std::vector<idx_t> pointer(ne+1), connectivity, node_part(nn);
        connectivity.reserve(cells.size()*Tet4Topology::nodes);
        for (idx_t i = 0; i < ne; ++i) {
            connectivity.insert(connectivity.end(), cells[i].nodes.begin(), cells[i].nodes.end()); pointer[i+1] = connectivity.size();
        }
        choose_layout([&](int seed,idx_t* output) {
            idx_t options[METIS_NOPTIONS];
            METIS_SetDefaultOptions(options); options[METIS_OPTION_SEED]=seed;
            if(METIS_PartMeshDual(&ne,&nn,pointer.data(),connectivity.data(),
                                  weights.empty()?nullptr:weights.data(),nullptr,&common,
                                  &parts,nullptr,options,&objective,output,node_part.data())!=METIS_OK)
                throw std::runtime_error("METIS_PartMeshDual failed");
        });
    }
    std::vector<int> owners(nn, ranks);
    std::vector<std::vector<idx_t>> cells_by_rank(ranks);
    for (idx_t c = 0; c < ne; ++c) {
        const int rank=cell_part[c];
        cells_by_rank[rank].push_back(c);
        for (auto node : cells[c].nodes) owners[node] = std::min(owners[node], rank);
    }
    std::vector<GlobalId> algebra(nn), begins(ranks+1, 0);
    // Stable owner buckets retain the old rank-major, input-node-major IDs
    // without scanning the complete node list once per destination rank.
    for (const auto owner : owners) if (owner<ranks) ++begins[owner+1];
    std::partial_sum(begins.begin(),begins.end(),begins.begin());
    auto next=begins;
    for (idx_t n = 0; n < nn; ++n) if (owners[n]<ranks) algebra[n]=next[owners[n]]++;
    const auto rows = adjacency(mesh.nodes.size(),cells);
    std::vector<std::vector<std::size_t>> faces_by_rank(ranks);
    {
        std::map<std::vector<LocalId>,int> face_owner;
        // Only exported faces need owners. Preserve cell traversal order for
        // tagged internal faces that have two incident cells.
        for(const auto& face:faces) {
            auto key=face.nodes;
            std::sort(key.begin(),key.end());
            face_owner.emplace(std::move(key),-1);
        }
        const auto assign_owner=[&](std::vector<LocalId>& key,int rank) {
            std::sort(key.begin(),key.end());
            const auto found=face_owner.find(key);
            if(found!=face_owner.end()) found->second=rank;
        };
        for(idx_t c=0;c<ne;++c) {
            if(mesh.general3d) {
                const auto& topology=cell_topology3d(cells[c].nodes.size());
                for(int f=0;f<topology.faces;++f) {
                    std::vector<LocalId> key;
                    for(int a=0;a<topology.face_vertices[f];++a)key.push_back(cells[c].nodes[topology.face_nodes[f][a]]);
                    assign_owner(key,cell_part[c]);
                }
            } else if(mesh.topological_dimension==2) {
                for(std::size_t i=0;i<cells[c].nodes.size();++i) {
                    std::vector<LocalId> key{cells[c].nodes[i],cells[c].nodes[(i+1)%cells[c].nodes.size()]};
                    assign_owner(key,cell_part[c]);
                }
            } else for(int omit=0;omit<4;++omit) {
                std::vector<LocalId> key;
                for(int a=0;a<4;++a) if(a!=omit)key.push_back(cells[c].nodes[a]);
                assign_owner(key,cell_part[c]);
            }
        }
        for (std::size_t f = 0; f < faces.size(); ++f) {
            auto key=faces[f].nodes; std::sort(key.begin(),key.end());
            const int owner=face_owner.at(key);
            if(owner<0) throw std::runtime_error("Boundary face has no incident partition cell");
            faces_by_rank[owner].push_back(f);
        }
    }
    const auto mesh_fingerprint=fingerprint(mesh,cells,faces,ranks,cell_weights.empty()&&measured.selected_seed==0?nullptr:&cell_part);
    std::vector<int> field_cell_owners;
    if(scalar_degree>1) field_cell_owners.assign(cell_part.begin(),cell_part.end());
    const auto directory_begin=report?Clock::now():Clock::time_point{};
    std::filesystem::create_directories(directory);
    // Remove an old completion marker before replacing any partition files.
    std::filesystem::remove(directory / "manifest.yaml");
    if(report) measured.write_seconds+=std::chrono::duration<double>(Clock::now()-directory_begin).count();
    for (int rank = 0; rank < ranks; ++rank) {
        MeshPartition local;local.general3d=mesh.general3d; local.topological_dimension=mesh.topological_dimension; local.physical_names=mesh.physical_names;
        local.disjoint_volumes=mesh.disjoint_volumes;
        local.verified_tet4_faces=mesh.verified_tet4_faces;
        local.rank = rank; local.ranks = ranks; local.global_nodes = nn; local.global_cells = ne;
        local.owned_begin = begins[rank]; local.owned_nodes = begins[rank+1]-begins[rank]; local.fingerprint = mesh_fingerprint;
        // Buckets keep input cell/face order. Sorting only the rank's vertex
        // references reproduces the former set order with contiguous storage.
        std::vector<LocalId> needed;
        needed.reserve(cells_by_rank[rank].size()*maximum_vertices);
        for (const auto c : cells_by_rank[rank]) needed.insert(needed.end(),cells[c].nodes.begin(),cells[c].nodes.end());
        if(mesh.reference_projection) {
            const std::set<LocalId> physical(needed.begin(),needed.end());
            for(const auto& r:mesh.trace_projection)if(physical.count(r.slave))
                needed.insert(needed.end(),r.masters.begin(),r.masters.end());
        }
        std::sort(needed.begin(),needed.end());
        needed.erase(std::unique(needed.begin(),needed.end()),needed.end());
        std::vector<LocalId> order;
        order.reserve(needed.size());
        for (auto n : needed) if (owners[n] == rank) order.push_back(n);
        for (auto n : needed) if (owners[n] != rank) order.push_back(n);
        std::unordered_map<LocalId,LocalId> lookup;
        lookup.reserve(order.size());
        for (auto n : order) {
            lookup[n] = local.nodes.size(); local.nodes.push_back(mesh.nodes[n]);
            local.algebra_ids.push_back(algebra[n]); local.owners.push_back(owners[n]); local.node_boundary_tags.push_back(mesh.node_boundary_tags[n]); local.node_cell_tags.push_back(mesh.node_cell_tags[n]);
        }
        local.reference_projection=mesh.reference_projection;
        for(const auto& r:mesh.trace_projection)if(lookup.count(r.slave)) {
            TraceProjectionRow row=r;row.slave=lookup.at(r.slave);
            for(auto& m:row.masters)m=lookup.at(m);
            local.trace_projection.push_back(row);
        }
        for (const auto c : cells_by_rank[rank]) {
            auto cell = cells[c]; for (auto& node : cell.nodes) node = lookup.at(node); append_cell(local,cell);
        }
        for (const auto f : faces_by_rank[rank]) {
            auto face=faces[f]; for (auto& node : face.nodes) node = lookup.at(node); append_face(local,face);
        }
        local.row_offsets = {0};
        std::vector<GlobalId> columns;
        for (std::size_t i = 0; i < local.owned_nodes; ++i) {
            columns.clear();
            for (auto n : rows[order[i]]) columns.push_back(algebra[n]);
            std::sort(columns.begin(), columns.end());
            local.row_columns.insert(local.row_columns.end(), columns.begin(), columns.end()); local.row_offsets.push_back(local.row_columns.size());
        }
        if(report) {
            PartitionRankReport load;
            load.rank=rank; load.cells=cells_by_rank[rank].size(); load.nodes=local.nodes.size();
            load.owned_nodes=local.owned_nodes; load.ghost_nodes=local.nodes.size()-local.owned_nodes;
            load.faces=faces_by_rank[rank].size();
            for(const auto c:cells_by_rank[rank]) {
                ++load.cells_by_tag[cells[c].physical_tag];
                load.weighted_cost+=weights.empty()?1:static_cast<std::uint64_t>(weights[c]);
            }
            measured.ranks.push_back(std::move(load));
        }
        const auto write_begin=report?Clock::now():Clock::time_point{};
        save(local, filename(directory, rank));
        if(report) measured.write_seconds+=std::chrono::duration<double>(Clock::now()-write_begin).count();
        if(mesh.general3d&&scalar_degree>1) {
            const auto space=prepare_scalar_hex_space(mesh,field_cell_owners,local,scalar_degree);
            const auto field_write_begin=report?Clock::now():Clock::time_point{};
            save_scalar_hex_space(directory,local,space);
            if(report) measured.write_seconds+=std::chrono::duration<double>(Clock::now()-field_write_begin).count();
        } else if(scalar_degree==2) {
            const auto space=prepare_scalar_p2_space(mesh,field_cell_owners,local);
            const auto p2_write_begin=report?Clock::now():Clock::time_point{};
            save_scalar_p2_space(directory,local,space);
            if(report) measured.write_seconds+=std::chrono::duration<double>(Clock::now()-p2_write_begin).count();
        }
    }
    const auto marker_begin=report?Clock::now():Clock::time_point{};
    std::ofstream marker(directory / "manifest.yaml");
    marker << "version: 1\nranks: " << ranks << "\nglobal_nodes: " << nn << "\nglobal_cells: " << ne << '\n';
    marker.close(); if (!marker) throw std::runtime_error("Cannot write partition manifest");
    if(report) {
        const auto end=Clock::now();
        measured.write_seconds+=std::chrono::duration<double>(end-marker_begin).count();
        measured.total_seconds=std::chrono::duration<double>(end-begin).count();
        measured.layout_seconds=std::max(0.,measured.total_seconds-measured.metis_seconds-measured.write_seconds);
        *report=std::move(measured);
    }
}

MeshPartition read_partition(const std::filesystem::path& directory, int rank, int ranks) {
    if (!std::filesystem::exists(directory / "manifest.yaml")) throw std::runtime_error("Incomplete partition directory: no manifest");
    PartitionInput input(directory,rank,ranks);
    const auto meta = input.array<GlobalId>("meta");
    if (meta.size() != 7 || (meta[0] != 2&&meta[0]!=3&&meta[0]!=4) || meta[1] != rank || meta[2] != ranks || meta[3] < 0 || meta[4] < 0 || meta[5] < 1 || meta[6] < 1)
        throw std::runtime_error("Partition metadata does not match this MPI job");
    if(input.packed()&&(meta[0]!=2||input.has("general3d")||input.has("reference_projection")))
        throw std::runtime_error("Packed partition supports conforming native Tet4 version 2 only");
    MeshPartition mesh;
    mesh.rank = rank; mesh.ranks = ranks; mesh.owned_nodes = meta[3]; mesh.owned_begin = meta[4]; mesh.global_nodes = meta[5]; mesh.global_cells = meta[6];
    if(input.has("topological_dimension")) {
        const auto dim=input.array<int>("topological_dimension");
        if(dim.size()!=1||(dim[0]!=2&&dim[0]!=3)) throw std::runtime_error("Invalid topology dimension");
        mesh.topological_dimension=dim[0];
    }
    if(input.packed()&&mesh.topological_dimension!=3)throw std::runtime_error("Packed partition requires 3D Tet4");
    if((meta[0]==3)!=(mesh.topological_dimension==2))throw std::runtime_error("Partition version/topology mismatch");
    if(input.has("general3d")) {
        const auto flag=input.array<int>("general3d");
        if(meta[0]!=4||flag.size()!=1||flag[0]!=1||mesh.topological_dimension!=3)
            throw std::runtime_error("Invalid general 3D partition metadata");
        mesh.general3d=true;
    }
    if(input.has("disjoint_volumes")) {
        if(!mesh.general3d||input.array<int>("disjoint_volumes")!=std::vector<int>{1})
            throw std::runtime_error("Invalid disjoint volume partition metadata");
        mesh.disjoint_volumes=true;
    }
    if(input.has("verified_tet4_faces")) {
        if(mesh.general3d||mesh.topological_dimension!=3||input.array<int>("verified_tet4_faces")!=std::vector<int>{1})
            throw std::runtime_error("Invalid Tet4 face verification metadata");
        mesh.verified_tet4_faces=true;
    }
    if(input.has("name_keys")) {
        const auto keys=input.array<int>("name_keys"),bytes=input.array<int>("name_bytes"),offsets=input.array<int>("name_offsets");
        if(keys.size()%2||offsets.size()!=keys.size()/2+1||offsets.front()!=0||offsets.back()!=static_cast<int>(bytes.size())||!std::is_sorted(offsets.begin(),offsets.end())) throw std::runtime_error("Invalid physical names");
        for(std::size_t i=0;i<keys.size()/2;++i) {
            std::string name; for(int k=offsets[i];k<offsets[i+1];++k) { if(bytes[k]<0||bytes[k]>255)throw std::runtime_error("Invalid name bytes"); name+=static_cast<char>(bytes[k]); }
            if(keys[2*i]<0||keys[2*i]>3||keys[2*i+1]<=0||name.empty()||!mesh.physical_names.emplace(std::make_pair(keys[2*i],keys[2*i+1]),name).second) throw std::runtime_error("Invalid physical name key");
        }
    }
    const auto hash = input.array<std::uint64_t>("fingerprint");
    if (hash.size() != 1) throw std::runtime_error("Invalid partition fingerprint");
    mesh.fingerprint = hash[0];
    auto ids = input.array<GlobalId>("node_ids");
    const auto coordinates = input.array<double>("coordinates");
    mesh.algebra_ids = input.array<GlobalId>("algebra_ids"); mesh.owners = input.array<int>("owners");
    if (coordinates.size() != Space3::dimension*ids.size() || mesh.algebra_ids.size() != ids.size() || mesh.owners.size() != ids.size() || mesh.owned_nodes > ids.size())
        throw std::runtime_error("Inconsistent partition node arrays");
    for (std::size_t i = 0; i < ids.size(); ++i) {
        if (mesh.algebra_ids[i] < 0 || mesh.algebra_ids[i] >= mesh.global_nodes || mesh.owners[i] < 0 || mesh.owners[i] >= ranks ||
            (i < mesh.owned_nodes && (mesh.owners[i] != rank || mesh.algebra_ids[i] != mesh.owned_begin+static_cast<GlobalId>(i))) ||
            (i >= mesh.owned_nodes && mesh.owners[i] == rank)) throw std::runtime_error("Invalid owned/ghost numbering");
        Point point{};
        std::copy_n(coordinates.begin()+Space3::dimension*i, point.size(), point.begin());
        mesh.nodes.push_back({ids[i], point});
    }
    if(input.has("reference_projection")) {
        const auto flag=input.array<int>("reference_projection");
        if(meta[0]!=4||flag!=std::vector<int>{1})throw std::runtime_error("Invalid reference projection flag/version");
        mesh.reference_projection=true;
        const auto rows=input.array<int>("projection_rows");const auto weights=input.array<double>("projection_weights");
        if(rows.size()%4||weights.size()!=3*(rows.size()/4))throw std::runtime_error("Invalid reference projection arrays");
        for(std::size_t i=0;i<rows.size()/4;++i)
            mesh.trace_projection.push_back({rows[4*i],{rows[4*i+1],rows[4*i+2],rows[4*i+3]},
                {weights[3*i],weights[3*i+1],weights[3*i+2]}});
        validate_reference_projection(mesh,1e-8);
    }
    ids = input.array<GlobalId>("cell_ids"); auto nodes = input.array<int>("cell_nodes"); auto tags = input.array<int>("cell_tags");
    const auto check_nodes = [&] { for (int n : nodes) if (n < 0 || static_cast<std::size_t>(n) >= mesh.nodes.size()) throw std::runtime_error("Invalid local connectivity"); };
    std::vector<int> cell_offsets;
    if(input.has("cell_offsets")) cell_offsets=input.array<int>("cell_offsets");
    else { for(std::size_t i=0;i<=ids.size();++i)cell_offsets.push_back(4*i); }
    if(cell_offsets.size()!=ids.size()+1||cell_offsets.front()!=0||cell_offsets.back()!=static_cast<int>(nodes.size())||!std::is_sorted(cell_offsets.begin(),cell_offsets.end())||tags.size()!=ids.size()) throw std::runtime_error("Invalid cell arrays");
    check_nodes();
    for(std::size_t i=0;i<ids.size();++i) {
        const int n=cell_offsets[i+1]-cell_offsets[i];
        if((mesh.general3d&&n!=4&&n!=5&&n!=6&&n!=8)||(!mesh.general3d&&mesh.topological_dimension==3&&n!=4)||(mesh.topological_dimension==2&&n!=3&&n!=4)) throw std::runtime_error("Invalid partition cell topology");
        append_cell(mesh,{ids[i],{nodes.begin()+cell_offsets[i],nodes.begin()+cell_offsets[i+1]},tags[i]});
    }
    ids=input.array<GlobalId>("face_ids"); nodes=input.array<int>("face_nodes"); tags=input.array<int>("face_tags");
    if(mesh.general3d) {
        const auto face_offsets=input.array<int>("face_offsets");
        if(face_offsets.size()!=ids.size()+1||face_offsets.front()!=0||face_offsets.back()!=static_cast<int>(nodes.size())||
           !std::is_sorted(face_offsets.begin(),face_offsets.end())||tags.size()!=ids.size())
            throw std::runtime_error("Invalid general 3D boundary arrays");
        check_nodes();
        for(std::size_t i=0;i<ids.size();++i) {
            const int n=face_offsets[i+1]-face_offsets[i];
            if(n!=3&&n!=4)throw std::runtime_error("Invalid general 3D boundary topology");
            append_face(mesh,{ids[i],{nodes.begin()+face_offsets[i],nodes.begin()+face_offsets[i+1]},tags[i]});
        }
    } else {
        const int arity=mesh.topological_dimension==2?2:3;
        if(nodes.size()!=arity*ids.size()||tags.size()!=ids.size()) throw std::runtime_error("Invalid boundary arrays");
        check_nodes();
        for(std::size_t i=0;i<ids.size();++i) append_face(mesh,{ids[i],{nodes.begin()+arity*i,nodes.begin()+arity*(i+1)},tags[i]});
    }
    const auto offsets = input.array<GlobalId>("boundary_offsets"); tags = input.array<int>("boundary_tags");
    const auto valid_csr = [](const std::vector<GlobalId>& ptr, std::size_t rows, std::size_t entries) {
        return ptr.size() == rows+1 && ptr.front() == 0 && ptr.back() == static_cast<GlobalId>(entries) && std::is_sorted(ptr.begin(),ptr.end());
    };
    if (!valid_csr(offsets, mesh.nodes.size(), tags.size())) throw std::runtime_error("Invalid boundary tag offsets");
    for (std::size_t i = 0; i < mesh.nodes.size(); ++i) mesh.node_boundary_tags.emplace_back(tags.begin()+offsets[i], tags.begin()+offsets[i+1]);
    const auto region_offsets=input.array<GlobalId>("region_offsets"); const auto region_tags=input.array<int>("region_tags");
    if(!valid_csr(region_offsets,mesh.nodes.size(),region_tags.size())) throw std::runtime_error("Invalid node region CSR");
    for(std::size_t i=0;i<mesh.nodes.size();++i) mesh.node_cell_tags.emplace_back(region_tags.begin()+region_offsets[i],region_tags.begin()+region_offsets[i+1]);
    mesh.row_offsets = input.array<GlobalId>("row_offsets"); mesh.row_columns = input.array<GlobalId>("row_columns");
    if (!valid_csr(mesh.row_offsets, mesh.owned_nodes, mesh.row_columns.size())) throw std::runtime_error("Invalid adjacency offsets");
    for (auto col : mesh.row_columns) if (col < 0 || col >= mesh.global_nodes) throw std::runtime_error("Invalid adjacency column");
    return mesh;
}

void validate_fluid_tet4_partition(MPI_Comm comm,const MeshPartition& mesh) {
    int ranks=0;
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    if(ranks==1) {
        if(!mesh.verified_tet4_faces)validate_tet4_faces(mesh.cells,mesh.nodes.size(),nullptr,true);
        return;
    }
    // New partitions carry the global import check, independent of the
    // physics used to prepare them. Older and packed files need a fallback.
    const int verified=mesh.verified_tet4_faces;
    int all_verified=0;
    collective::check(comm,MPI_Allreduce(&verified,&all_verified,1,MPI_INT,MPI_MIN,comm));
    if(all_verified)return;

    // A rank's local cells can legitimately meet only at a vertex because
    // the intervening cells belong to a peer. Complete each owned star by
    // sending just the interface cells, once per remote vertex owner.
    std::vector<int> counts,offsets,recv_counts,recv_offsets;
    std::vector<GlobalId> sent,received;
    constexpr auto limit=std::numeric_limits<int>::max();
    collective::local_stage(comm,"Tet4 interface cells",[&] {
        counts.resize(ranks);offsets.resize(ranks);
        recv_counts.resize(ranks);recv_offsets.resize(ranks);
        std::vector<std::vector<GlobalId>> buckets(ranks);
        for(const auto& cell:mesh.cells) {
            Tet4Topology::Nodal<int> owners{};
            for(int i=0;i<Tet4Topology::nodes;++i)owners[i]=mesh.owners.at(cell.nodes[i]);
            std::sort(owners.begin(),owners.end());
            const auto end=std::unique(owners.begin(),owners.end());
            for(auto it=owners.begin();it!=end;++it)if(*it!=mesh.rank)
                for(auto n:cell.nodes)buckets.at(*it).push_back(mesh.algebra_ids.at(n));
        }
        for(int r=0;r<ranks;++r) {
            if(buckets[r].size()>limit-sent.size())throw std::runtime_error("Tet4 interface exceeds MPI count range");
            offsets[r]=static_cast<int>(sent.size());
            counts[r]=static_cast<int>(buckets[r].size());
            sent.insert(sent.end(),buckets[r].begin(),buckets[r].end());
        }
    });
    collective::check(comm,MPI_Alltoall(counts.data(),1,MPI_INT,recv_counts.data(),1,MPI_INT,comm));
    collective::local_stage(comm,"Tet4 interface sizes",[&] {
        int total=0;
        for(int r=0;r<ranks;++r) {
            if(recv_counts[r]>limit-total)throw std::runtime_error("Tet4 interface exceeds MPI count range");
            recv_offsets[r]=total;
            total+=recv_counts[r];
        }
        received.resize(total);
    });
    collective::check(comm,MPI_Alltoallv(sent.data(),counts.data(),offsets.data(),MPI_INT64_T,
        received.data(),recv_counts.data(),recv_offsets.data(),MPI_INT64_T,comm));
    collective::local_stage(comm,"Tet4 fluid topology",[&] {
        std::unordered_map<GlobalId,LocalId> nodes;
        for(std::size_t i=0;i<mesh.algebra_ids.size();++i)nodes.emplace(mesh.algebra_ids[i],static_cast<LocalId>(i));
        auto cells=mesh.cells;
        for(std::size_t i=0;i<received.size();) {
            Tet4 cell{};
            for(auto& node:cell.nodes) {
                if(nodes.size()>=std::numeric_limits<LocalId>::max())throw std::runtime_error("Tet4 interface exceeds local index range");
                node=nodes.emplace(received[i++],static_cast<LocalId>(nodes.size())).first->second;
            }
            cells.push_back(cell);
        }
        validate_tet4_faces(cells,mesh.owned_nodes,nullptr,true);
    });
}

void save_scalar_p2_space(const std::filesystem::path& directory,const MeshPartition& mesh,const ScalarP2Space& space) {
    H5Owner<H5Fclose> file(H5Fopen(filename(directory,mesh.rank).string().c_str(),H5F_ACC_RDWR,H5P_DEFAULT));
    H5Owner<H5Gclose> group(H5Gcreate2(file.id,"scalar_p2",H5P_DEFAULT,H5P_DEFAULT,H5P_DEFAULT));
    const auto g=group.id;
    write<GlobalId>(g,"meta",{1,space.global,space.begin,static_cast<GlobalId>(space.owned)});
    write<std::uint64_t>(g,"mesh_fingerprint",{mesh.fingerprint});
    std::vector<GlobalId> keys,offsets{0};std::vector<double> xyz;std::vector<int> tags,cells,boundaries;
    for(const auto& k:space.entities)keys.insert(keys.end(),k.begin(),k.end());
    for(const auto& x:space.points)xyz.insert(xyz.end(),x.begin(),x.end());
    for(const auto& t:space.boundary_tags){tags.insert(tags.end(),t.begin(),t.end());offsets.push_back(tags.size());}
    for(const auto& c:space.cells)cells.insert(cells.end(),c.begin(),c.end());
    for(const auto& b:space.boundaries)boundaries.insert(boundaries.end(),b.begin(),b.end());
    write(g,"entity_ids",space.entity_ids);write(g,"entities",keys);write(g,"points",xyz);write(g,"owners",space.owners);write(g,"algebra",space.algebra_ids);
    write(g,"tag_offsets",offsets);write(g,"tags",tags);write(g,"cells",cells);write(g,"boundaries",boundaries);
    write(g,"row_offsets",space.row_offsets);write(g,"row_columns",space.row_columns);
}
ScalarP2Space read_scalar_p2_space(const std::filesystem::path& directory,const MeshPartition& mesh) {
    H5Owner<H5Fclose> file(H5Fopen(filename(directory,mesh.rank).string().c_str(),H5F_ACC_RDONLY,H5P_DEFAULT));
    if(H5Lexists(file.id,"scalar_p2",H5P_DEFAULT)<=0)throw std::runtime_error("Missing P2 space: prepare partitions with scalar2d.degree=2");
    H5Owner<H5Gclose> group(H5Gopen2(file.id,"scalar_p2",H5P_DEFAULT));const auto g=group.id;
    const auto meta=read<GlobalId>(g,"meta");const auto hash=read<std::uint64_t>(g,"mesh_fingerprint");
    if(meta.size()!=4||meta[0]!=1||meta[1]<1||meta[2]<0||meta[3]<0||meta[2]>meta[1]||meta[3]>meta[1]-meta[2]||hash.size()!=1||hash[0]!=mesh.fingerprint)
        throw std::runtime_error("Invalid P2 space metadata");
    ScalarP2Space s;s.global=meta[1];s.begin=meta[2];s.owned=meta[3];
    const auto keys=read<GlobalId>(g,"entities"),offsets=read<GlobalId>(g,"tag_offsets");
    const auto xyz=read<double>(g,"points");const auto tags=read<int>(g,"tags"),cells=read<int>(g,"cells"),boundaries=read<int>(g,"boundaries");
    s.owners=read<int>(g,"owners");s.algebra_ids=read<GlobalId>(g,"algebra");
    s.entity_ids=read<GlobalId>(g,"entity_ids");
    const auto n=s.algebra_ids.size();
    auto csr=[](const auto& p,std::size_t rows,std::size_t entries){return p.size()==rows+1&&p.front()==0&&p.back()==static_cast<GlobalId>(entries)&&std::is_sorted(p.begin(),p.end());};
    if(n>static_cast<std::size_t>(s.global)||s.entity_ids.size()!=n||s.owned>n||keys.size()!=2*n||xyz.size()!=3*n||s.owners.size()!=n||!csr(offsets,n,tags.size())||cells.size()!=6*mesh.cells2.size()||boundaries.size()!=3*mesh.edges.size())
        throw std::runtime_error("Invalid P2 space array sizes");
    std::set<std::array<GlobalId,2>> identities;std::set<GlobalId> algebra;
    for(std::size_t i=0;i<n;++i) {
        const std::array<GlobalId,2> key{keys[2*i],keys[2*i+1]};
        if(key[0]>key[1]||!identities.insert(key).second||!algebra.insert(s.algebra_ids[i]).second||s.algebra_ids[i]<0||s.algebra_ids[i]>=s.global||s.owners[i]<0||s.owners[i]>=mesh.ranks||
           (i<s.owned&&(s.owners[i]!=mesh.rank||s.algebra_ids[i]!=s.begin+static_cast<GlobalId>(i)))||(i>=s.owned&&s.owners[i]==mesh.rank))throw std::runtime_error("Invalid P2 entity ownership");
        Point x{xyz[3*i],xyz[3*i+1],xyz[3*i+2]};for(double v:x)if(!std::isfinite(v))throw std::runtime_error("Invalid P2 coordinates");
        s.entities.push_back(key);s.points.push_back(x);s.boundary_tags.emplace_back(tags.begin()+offsets[i],tags.begin()+offsets[i+1]);
    }
    for(int v:cells)if(v<0||static_cast<std::size_t>(v)>=n)throw std::runtime_error("Invalid P2 cell index");
    for(int v:boundaries)if(v<0||static_cast<std::size_t>(v)>=n)throw std::runtime_error("Invalid P2 boundary index");
    for(std::size_t i=0;i<cells.size();i+=6){std::array<LocalId,6> c;std::copy_n(cells.begin()+i,6,c.begin());s.cells.push_back(c);}
    for(std::size_t i=0;i<boundaries.size();i+=3){std::array<LocalId,3> b;std::copy_n(boundaries.begin()+i,3,b.begin());s.boundaries.push_back(b);}
    auto check_entity=[&](LocalId index,LocalId a,LocalId b) {
        std::array<GlobalId,2> expected{mesh.nodes.at(a).global_id,mesh.nodes.at(b).global_id};std::sort(expected.begin(),expected.end());
        if(s.entities[index]!=expected)throw std::runtime_error("P2 connectivity does not match geometry");
        for(int d=0;d<3;++d){const double expected_x=.5*mesh.nodes[a].position[d]+.5*mesh.nodes[b].position[d];if(std::abs(s.points[index][d]-expected_x)>1e-13*std::max(1.,std::abs(expected_x)))throw std::runtime_error("P2 midpoint does not match geometry");}
        if(a==b&&s.entity_ids[index]!=expected[0])throw std::runtime_error("P2 vertex identity mismatch");
    };
    for(std::size_t i=0;i<s.cells.size();++i){const auto& c=mesh.cells2[i];if(c.vertices!=3)throw std::runtime_error("P2 requires Tri3 geometry");for(int a=0;a<3;++a){check_entity(s.cells[i][a],c.nodes[a],c.nodes[a]);check_entity(s.cells[i][a+3],c.nodes[a],c.nodes[(a+1)%3]);}}
    for(std::size_t i=0;i<s.boundaries.size();++i){const auto& b=mesh.edges[i];check_entity(s.boundaries[i][0],b.nodes[0],b.nodes[0]);check_entity(s.boundaries[i][1],b.nodes[1],b.nodes[1]);check_entity(s.boundaries[i][2],b.nodes[0],b.nodes[1]);}
    s.row_offsets=read<GlobalId>(g,"row_offsets");s.row_columns=read<GlobalId>(g,"row_columns");
    if(!csr(s.row_offsets,s.owned,s.row_columns.size()))throw std::runtime_error("Invalid P2 sparse graph");
    for(auto c:s.row_columns)if(c<0||c>=s.global)throw std::runtime_error("Invalid P2 sparse column");
    return s;
}
} // namespace eonsim
