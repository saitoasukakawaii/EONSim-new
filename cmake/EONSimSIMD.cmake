# Select one ISA for all C++ translation units, including inline kernels in tests.
include(CheckCXXSourceCompiles)
include(CheckCXXSourceRuns)
include(CMakePushCheckState)

set(EONSIM_SIMD "AUTO" CACHE STRING "C++ SIMD target: AUTO, AVX512, AVX2, PORTABLE")
set_property(CACHE EONSIM_SIMD PROPERTY STRINGS AUTO AVX512 AVX2 PORTABLE)
string(TOUPPER "${EONSIM_SIMD}" _simd_request)
if(NOT _simd_request MATCHES "^(AUTO|AVX512|AVX2|PORTABLE)$")
    message(FATAL_ERROR "Invalid EONSIM_SIMD=${EONSIM_SIMD}. Choose AUTO, AVX512, AVX2 or PORTABLE.")
endif()

function(eonsim_probe_simd isa)
    if(MSVC)
        set(flags "/arch:${isa}")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
        if(isa STREQUAL "AVX512")
            set(flags -mavx2 -mavx512f -mprefer-vector-width=512)
        else()
            set(flags -mavx2 -mno-avx512f -mprefer-vector-width=256)
        endif()
        # AVX-512 can enable FMA even without -mfma. Keep vectorized and
        # scalar paths bitwise comparable, as in the locked FSI builds.
        list(APPEND flags -ffp-contract=off)
    else()
        return()
    endif()

    cmake_push_check_state(RESET)
    string(JOIN " " CMAKE_REQUIRED_FLAGS ${flags})
    if(isa STREQUAL "AVX512")
        set(probe [=[
            #if !defined(__AVX512F__) || !defined(__AVX2__)
            #error AVX512F and AVX2 required
            #endif
            #include <immintrin.h>
            int main() {
                double x[8]={};
                _mm512_storeu_pd(x, _mm512_i32gather_pd(_mm256_setzero_si256(), x, 8));
                return int(x[0]);
            }]=])
    else()
        set(probe [=[
            #if !defined(__AVX2__) || defined(__AVX512F__)
            #error AVX2 without AVX512F required
            #endif
            #include <immintrin.h>
            int main() {
                double x[4]={};
                _mm256_storeu_pd(x, _mm256_i32gather_pd(x, _mm_setzero_si128(), 8));
                return int(x[0]);
            }]=])
    endif()
    check_cxx_source_compiles("${probe}" EONSIM_CAN_BUILD_${isa})
    cmake_pop_check_state()
    if(EONSIM_CAN_BUILD_${isa})
        set(EONSIM_SIMD_FLAGS "${flags}" PARENT_SCOPE)
        set(EONSIM_SIMD_SELECTED "${isa}" PARENT_SCOPE)
    endif()
endfunction()

set(EONSIM_SIMD_FLAGS "")
set(EONSIM_SIMD_SELECTED PORTABLE)
if(_simd_request STREQUAL "AUTO" AND NOT CMAKE_CROSSCOMPILING AND
   CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64|i.86|x64)$")
    # Probe the build host without ISA flags. The OS must save the vector registers.
    foreach(isa IN ITEMS AVX512 AVX2)
        cmake_push_check_state(RESET)
        set(CMAKE_REQUIRED_DEFINITIONS "-DPROBE_${isa}")
        unset(EONSIM_HOST_${isa} CACHE)
        check_cxx_source_runs([=[
            #if defined(_MSC_VER)
            #include <intrin.h>
            #endif
            int main() {
            #if defined(_MSC_VER)
                int cpu[4];
                __cpuid(cpu, 1);
                if (!(cpu[2] & (1<<27))) return 1;
                const auto xcr = _xgetbv(0);
                __cpuidex(cpu, 7, 0);
                if (!(cpu[1] & (1<<5)) || (xcr & 6) != 6) return 1;
                #ifdef PROBE_AVX512
                if (!(cpu[1] & (1<<16)) || (xcr & 0xe6) != 0xe6) return 1;
                #endif
            #else
                if (!__builtin_cpu_supports("avx2")) return 1;
                #ifdef PROBE_AVX512
                if (!__builtin_cpu_supports("avx512f")) return 1;
                #endif
            #endif
                return 0;
            }]=] EONSIM_HOST_${isa})
        cmake_pop_check_state()
        if(EONSIM_HOST_${isa})
            eonsim_probe_simd(${isa})
            if(EONSIM_SIMD_FLAGS)
                break()
            endif()
        endif()
    endforeach()
elseif(_simd_request MATCHES "^AVX")
    eonsim_probe_simd(${_simd_request})
    if(NOT EONSIM_SIMD_FLAGS)
        message(FATAL_ERROR "Compiler cannot build requested EONSIM_SIMD=${_simd_request}")
    endif()
endif()
message(STATUS "EONSim C++ SIMD: ${EONSIM_SIMD_SELECTED} (requested ${_simd_request})")
