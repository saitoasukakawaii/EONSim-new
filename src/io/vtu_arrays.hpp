#pragma once
#include "eonsim/vtu.hpp"
#include "parallel_hdf5.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string_view>

namespace eonsim::output_detail {
VtuOptions claim_vtu_output();
inline std::uint64_t product(std::uint64_t count,std::uint64_t width) {
    if(width&&count>std::numeric_limits<std::uint64_t>::max()/width)
        throw std::runtime_error("VTU array size exceeds UInt64 capacity");
    return count*width;
}

inline bool little_endian() {
    const std::uint16_t one=1;
    return *reinterpret_cast<const unsigned char*>(&one)==1;
}

template<class T> void write_little(std::ostream& out,T* values,std::size_t count) {
    if(!little_endian()&&sizeof(T)>1) {
        auto* bytes=reinterpret_cast<unsigned char*>(values);
        for(std::size_t i=0;i<count;++i) std::reverse(bytes+i*sizeof(T),bytes+(i+1)*sizeof(T));
    }
    out.write(reinterpret_cast<const char*>(values),static_cast<std::streamsize>(count*sizeof(T)));
}

template<class T> class BinaryBlock {
    std::ostream& out_;
    std::array<T,2048> buffer_;
    std::size_t used_=0;
    std::uint64_t written_=0;
public:
    explicit BinaryBlock(std::ostream& out):out_(out) {}
    void append(T value) {
        buffer_[used_++]=value;
        ++written_;
        if(used_==buffer_.size()) flush();
    }
    void flush() {
        if(used_) write_little(out_,buffer_.data(),used_);
        used_=0;
    }
    void finish(std::uint64_t expected) {
        if(written_!=expected) throw std::runtime_error("VTU binary array length mismatch");
        flush();
    }
};

// Traverse the same array descriptions twice for appended output: first emit
// XML offsets, then stream each payload through a bounded buffer. No complete
// coordinates, remapped fields, connectivity, or encoded file are duplicated.
class ArrayWriter {
    std::ostream& out_;
    bool binary_,payload_;
    std::uint64_t offset_=0;
public:
    ArrayWriter(std::ostream& out,bool binary,bool payload=false)
        :out_(out),binary_(binary),payload_(payload) {}
    void markup(const char* text) {if(!payload_) out_<<text;}
    template<class T,class Emit>
    void array(const char* type,std::string_view name,int components,std::uint64_t count,const Emit& emit) {
        const auto bytes=product(count,sizeof(T));
        if(payload_) {
            auto header=bytes;
            write_little(out_,&header,1);
            BinaryBlock<T> block(out_);
            emit([&](T value) {block.append(value);});
            block.finish(count);
            return;
        }
        out_<<"<DataArray type=\""<<type<<'"';
        if(!name.empty()) out_<<" Name=\""<<xml_escape(std::string(name))<<'"';
        if(components>1) out_<<" NumberOfComponents=\""<<components<<'"';
        if(binary_) {
            if(offset_>std::numeric_limits<std::uint64_t>::max()-sizeof(std::uint64_t)||
               bytes>std::numeric_limits<std::uint64_t>::max()-offset_-sizeof(std::uint64_t))
                throw std::runtime_error("VTU appended offset exceeds UInt64 capacity");
            out_<<" format=\"appended\" offset=\""<<offset_<<"\"/>\n";
            offset_+=sizeof(std::uint64_t)+bytes;
        } else {
            out_<<" format=\"ascii\">\n";
            emit([&](T value) {out_<<+value<<'\n';});
            out_<<"</DataArray>\n";
        }
    }
};

} // namespace eonsim::output_detail
