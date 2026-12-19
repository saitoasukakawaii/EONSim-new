#!/bin/sh
# Run inside a fresh build directory. Arguments are absolute paths to a
# pinned svFSI tree (original or patched) and test_observation.f90.
set -eu
app="$1/Code/Source/svFSI"
lib="$1/Code/Source/svFSILS"
driver="$2"
fc=${FC:-mpifort}
compile() {
    "$fc" -O0 -std=legacy -cpp -ffunction-sections -fdata-sections \
        -I"$app" -I"$lib" -I. -c "$@"
}
for name in TYPEMOD UTIL COMU CHNL MATFUN ECMOD_DCPLD CEPMOD_AP CEPMOD_FN \
    CEPMOD_TTP CEPMOD_BO CEPMOD MOD ALLFUN; do
    compile "$app/$name.f"
done
for source in "$lib"/*.f; do
    name=$(basename "$source" .f)
    compile "$source" -o "fsils_$name.o"
done
compile "$app/LS.f" -o app_ls.o
compile "$driver" -o driver.o
case $(uname -s) in
    Darwin) discard=-Wl,-dead_strip ;;
    Linux)  discard=-Wl,--gc-sections ;;
    *) exit 2 ;;
esac
"$fc" "$discard" ./*.o -o test_observation
