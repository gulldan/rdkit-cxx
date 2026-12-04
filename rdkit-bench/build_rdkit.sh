#!/usr/bin/env bash
# Usage: ./build_rdkit.sh [atomic|counted]...   (default: counted)
# Builds RDKit 2026.09.1 from source with the Ctrl-C handler fixes that release lacks, as conda-forge
# builds it but without the Python wrappers, and installs it beside this checkout (it loads Boost and
# its other dependencies from the bench env):
#   atomic   rdkit/rdkit#9826: the handler's static variables are atomic, as in RDKit 2026.09.3
#   counted  #9826 and #9947 (open upstream; pinned to the commit tested here): RDKit counts live handlers
# The crate finds out which one it has when it builds (wrapper/cmake/RDKitCxxControlC.cmake):
#   RDKIT_PREFIX=<prefix this prints> cargo build
set -euo pipefail
cd "$(dirname "$0")"
export MAMBA_ROOT_PREFIX=$(realpath mmroot)
mm=$(realpath mm/bin/micromamba)
root=$(realpath ..)-rdkit
jobs=${JOBS:-12}
tag=Release_2026_09_1
pr9826=e6f6db72b933fcf5cc3cb024a7c63ec71769a55a
pr9947_base=b7bd112ceaa1c6b3dcbf001f42751dca7c47f5e9
pr9947=d5190d2dcbf737b42eef80eacd25d8be37a9f965

mkdir -p "$root"
# The bench env has libexpat without its header, which RDKit's ChemDraw support includes.
[ -d "$MAMBA_ROOT_PREFIX/envs/threads" ] ||
  "$mm" create -y -n threads -c conda-forge "expat=$("$mm" list -n bench | awk '$1 == "libexpat" { print $2 }')"
[ -d "$root/rdkit" ] || git clone --filter=blob:none --no-checkout https://github.com/rdkit/rdkit "$root/rdkit"
git -C "$root/rdkit" fetch -q origin "$pr9947"
[ -d "$root/src" ] || git -C "$root/rdkit" worktree add -f "$root/src" $tag

for variant in "${@:-counted}"; do
  cd "$root/src"
  git reset -q --hard $tag
  git clean -qfd Code
  # The library's sources only: the tests the pull requests change elsewhere are not built.
  git diff $pr9826~ $pr9826 -- Code/RDGeneral/ControlCHandler.h | git apply
  case $variant in
    atomic) ;;
    counted)
      git diff $pr9947_base $pr9947 -- Code/RDGeneral Code/GraphMol/SynthonSpaceSearch/SynthonSpace.cpp | git apply
      ;;
    *) echo "unknown variant $variant" >&2; exit 1 ;;
  esac
  git status --short
  mkdir -p "$root/build"
  cd "$root/build"
  # conda-forge's build (rdkit-feedstock, recipe/build.sh, and its compilers' flags), less Python, PostgreSQL
  # and Contrib. RDKit builds its own InChI, CoordGen and maeparser there, so the system's are kept out.
  "$mm" run -n bench bash -c 'export CFLAGS="-march=nocona -mtune=haswell -ftree-vectorize -fPIC \
    -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe" &&
    export CXXFLAGS="-fvisibility-inlines-hidden -fmessage-length=0 $CFLAGS" &&
    cmake -S "$1" -B . \
    -D Boost_NO_SYSTEM_PATHS=ON -D BOOST_ROOT="$CONDA_PREFIX" -D CMAKE_PREFIX_PATH="$CONDA_PREFIX" \
    -D EXPAT_INCLUDE_DIR="$MAMBA_ROOT_PREFIX/envs/threads/include" \
    -D EXPAT_LIBRARY="$CONDA_PREFIX/lib/libexpat.so.1" -D EXPAT_LIBRARY_RELEASE="$CONDA_PREFIX/lib/libexpat.so.1" \
    -D CMAKE_DISABLE_FIND_PACKAGE_TBB=ON -D CMAKE_IGNORE_PATH=/usr/include/inchi \
    -D CMAKE_DISABLE_FIND_PACKAGE_maeparser=ON -D CMAKE_DISABLE_FIND_PACKAGE_coordgen=ON \
    -D CMAKE_BUILD_TYPE=Release -D CMAKE_INSTALL_PREFIX="$2" -D CMAKE_INSTALL_LIBDIR=lib \
    -D CMAKE_INSTALL_RPATH="\$ORIGIN;$CONDA_PREFIX/lib" \
    -D RDK_BUILD_PYTHON_WRAPPERS=OFF -D RDK_BUILD_CPP_TESTS=OFF \
    -D RDK_BUILD_AVALON_SUPPORT=ON -D RDK_BUILD_CAIRO_SUPPORT=ON -D RDK_BUILD_FREESASA_SUPPORT=ON \
    -D RDK_BUILD_INCHI_SUPPORT=ON -D RDK_BUILD_XYZ2MOL_SUPPORT=ON -D RDK_BUILD_YAEHMOP_SUPPORT=ON \
    -D RDK_INSTALL_INTREE=OFF -D RDK_INSTALL_STATIC_LIBS=OFF -D RDK_OPTIMIZE_POPCNT=ON &&
    cmake --build . -j "$3" && cmake --install . > install.log' _ "$root/src" "$root/$variant" "$jobs"
  echo "RDKit $variant: $root/$variant"
done
