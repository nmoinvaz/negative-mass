#!/bin/bash
# Builds ghost_dd (this crate) and, with --cld, the archive's own modecount_cx (the l = 0 control), each in its own target
# directory under ghost_dd/target, for CLD's interpreter (python 3.13) and this machine's instruction set. The extension
# modules land in ghost_dd/build/ghost_dd/ and ghost_dd/build/cld/ with the interpreter's ABI tag in the name.
# usage: ./build.sh [--cld]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
CLDARCH=${CLDARCH:-$(cd "$HERE/../../../.." && pwd)/negative-mass-i350-cld}
PY=${PY:-$(cd "$HERE/../../../.." && pwd)/choptuik-large-d/.venv/bin/python}
export PYO3_PYTHON=$PY
# macOS: a Python extension leaves the interpreter's symbols to the loader (maturin passes the same flags)
export RUSTFLAGS="-C target-cpu=native -C link-arg=-undefined -C link-arg=dynamic_lookup"
EXT=$("$PY" -c "import sysconfig; print(sysconfig.get_config_var('EXT_SUFFIX'))")
mkdir -p "$HERE/build/ghost_dd" "$HERE/build/cld"
(cd "$HERE" && CARGO_TARGET_DIR="$HERE/target/ghost_dd" nice -n 10 cargo build --release --offline -j 2)
cp "$HERE/target/ghost_dd/release/libghostdd.dylib" "$HERE/build/ghost_dd/ghostdd$EXT"
if [ "${1:-}" = "--cld" ]; then
  (cd "$CLDARCH/hp/modecount_cx" && CARGO_TARGET_DIR="$HERE/target/cld_modecount_cx" nice -n 10 cargo build --release --offline -j 2)
  cp "$HERE/target/cld_modecount_cx/release/libmodecount_cx.dylib" "$HERE/build/cld/modecount_cx$EXT"
fi
shasum "$HERE"/build/*/*.so
