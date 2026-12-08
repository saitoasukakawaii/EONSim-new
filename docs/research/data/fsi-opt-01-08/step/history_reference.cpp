#include "eonsim/time_integration.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <new>

static bool counting = false;
static std::size_t allocations = 0;
void* operator new(std::size_t bytes) {
    if (counting) ++allocations;
    if (void* p = std::malloc(bytes ? bytes : 1)) return p;
    throw std::bad_alloc();
}
void operator delete(void* ptr) noexcept {std::free(ptr);}
void operator delete(void* ptr, std::size_t) noexcept {std::free(ptr);}

int main() {
    constexpr std::size_t entries = 288326;
    constexpr int steps = 200;
    const auto map=eonsim::time_derivative(eonsim::TimeScheme::bdf2, .015, .01);
    eonsim::TimeHistory history(entries);
    std::vector<double> physical(entries), scratch;
    for(std::size_t i=0;i<entries;++i) {
        physical[i]=double(i%524287)/128;
        history.previous[i]=double(i%8651)/256;
    }
    double checksum=0;
    const auto reference=[&](int step) {
        physical[step]+=1./1024;
#if defined(REUSE)
        history.reference_into(physical,map,scratch);
        asm volatile("" : : "r"(scratch.data()) : "memory");
        checksum+=scratch[step];
#else
        auto result=history.reference(physical,map);
        asm volatile("" : : "r"(result.data()) : "memory");
        checksum+=result[step];
#endif
    };
    reference(0);
    counting=true;
    const auto start=std::chrono::steady_clock::now();
    for(int step=1;step<=steps;++step) reference(step);
    const auto end=std::chrono::steady_clock::now();
    counting=false;
    std::printf("%zu,%.17g,%.6f\n",allocations,checksum,std::chrono::duration<double>(end-start).count());
}
