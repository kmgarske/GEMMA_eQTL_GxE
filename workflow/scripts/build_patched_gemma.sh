#!/usr/bin/env bash
# Build GEMMA 0.98.5 with the BIMBAM -gxe bug fixed.
#
# In GEMMA 0.98.5 (the bioconda release, and still on master as of 2025-12),
# LMM::AnalyzeBimbamGXE opens `file_gene` (an unset, empty string) instead of
# `file_geno`, so every `-g <bimbam> -gxe <env>` run dies with
#   "Parsing input file '' failed in function AnalyzeBimbamGXE"
# (GitHub issue genetics-statistics/GEMMA#261). -bfile -gxe and BIMBAM runs
# without -gxe are unaffected. The fix is one word; nothing else is changed.
#
# Run once, on a node with internet access, with a conda env that has gsl and openblas
# (e.g. one made from workflow/envs/allEnv_GEMMA_withVersions.yml):
#   conda activate gemma_gxe
#   bash workflow/scripts/build_patched_gemma.sh            # uses the active env
#   bash workflow/scripts/build_patched_gemma.sh /path/to/env   # or name the env prefix
# The binary lands in tools/gemma-0.98.5-gxefix/bin/gemma; point GEMMApath at it.
# It links to that env's libraries, so keep the env.

set -euo pipefail

ENV_PREFIX="${1:-${CONDA_PREFIX:-}}"
if [ -z "${ENV_PREFIX}" ]; then
    echo "ERROR: no conda env active; activate one with gsl and openblas or pass its prefix as the first argument." >&2
    exit 1
fi
PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SRC_DIR="${PIPE_DIR}/tools/src"
INSTALL_DIR="${PIPE_DIR}/tools/gemma-0.98.5-gxefix"
VERSION="0.98.5"

for lib in libgsl.so libopenblas.so; do
    if [ ! -e "${ENV_PREFIX}/lib/${lib}" ]; then
        echo "ERROR: ${ENV_PREFIX}/lib/${lib} not found; pass the prefix of a conda env with gsl and openblas as the first argument." >&2
        exit 1
    fi
done

mkdir -p "${SRC_DIR}" "${INSTALL_DIR}/bin"
cd "${SRC_DIR}"

if [ ! -d "GEMMA-${VERSION}" ]; then
    curl -sSL --fail -o "gemma-${VERSION}.tar.gz" \
        "https://github.com/genetics-statistics/GEMMA/archive/refs/tags/v${VERSION}.tar.gz"
    tar xzf "gemma-${VERSION}.tar.gz"
fi
cd "GEMMA-${VERSION}"

# apply the fix (idempotent) and check that exactly the expected two lines read file_geno
sed -i 's/auto infilen = file_gene\.c_str();/auto infilen = file_geno.c_str();/' src/lmm.cpp
nFixed=$(grep -c 'auto infilen = file_geno\.c_str();' src/lmm.cpp)
nBad=$(grep -c 'auto infilen = file_gene\.c_str();' src/lmm.cpp || true)
if [ "${nFixed}" -ne 2 ] || [ "${nBad}" -ne 0 ]; then
    echo "ERROR: expected 2 patched lines and 0 unpatched in src/lmm.cpp, found ${nFixed} and ${nBad}." >&2
    exit 1
fi

make clean > /dev/null 2>&1 || true
make -j 4 release \
    OPENBLAS_INCLUDE_PATH="${ENV_PREFIX}/include" \
    GSL_INCLUDE_PATH="-isystem ${ENV_PREFIX}/include" \
    LIBS="-L${ENV_PREFIX}/lib -Wl,-rpath,${ENV_PREFIX}/lib -lgsl -lopenblas -lz -pthread"

cp bin/gemma "${INSTALL_DIR}/bin/gemma"
"${INSTALL_DIR}/bin/gemma" -h 2>&1 | head -1
echo "Installed patched GEMMA to ${INSTALL_DIR}/bin/gemma"
