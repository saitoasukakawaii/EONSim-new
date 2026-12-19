# Portable reconstruction of the executed environment; private installation roots removed.
task_deps="${EONSIM_DEPS_ROOT:?Set EONSIM_DEPS_ROOT to the dependency installation root}"
export MAMBA_ROOT_PREFIX="$task_deps/mamba"
eval "$("$task_deps/micromamba" shell hook -s bash)"
micromamba activate "$task_deps/petsc-3.23.7"
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib"
export LIBRARY_PATH="$CONDA_PREFIX/lib"
export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig"
export PETSC_DIR="$CONDA_PREFIX"
export CC="$CONDA_PREFIX/bin/gcc"
export CXX="$CONDA_PREFIX/bin/g++"
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH CMAKE_PREFIX_PATH
unset PETSC_ARCH PYTHONOPTIMIZE CFLAGS CXXFLAGS CPPFLAGS LDFLAGS
export OMPI_MCA_btl=self,sm,tcp
export OMPI_MCA_pml=ob1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMPI_MCA_rmaps_base_oversubscribe=1
export PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
