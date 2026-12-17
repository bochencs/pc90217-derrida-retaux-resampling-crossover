#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="${TMPDIR:-/tmp}"
LEAN_PATH="${LEAN_PATH:-}"
if [ -n "${MATHLIB_CACHE:-}" ] && [ -d "$MATHLIB_CACHE" ]; then
  [ -d "$MATHLIB_CACHE/build/lib/lean" ] && LEAN_PATH="$MATHLIB_CACHE/build/lib/lean"
  for p in "$MATHLIB_CACHE"/packages/*/.lake/build/lib/lean; do
    [ -d "$p" ] && LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$p"
  done
elif [ -d ".lake/packages" ]; then
  [ -d ".lake/build/lib/lean" ] && LEAN_PATH=".lake/build/lib/lean"
  for p in .lake/packages/*/.lake/build/lib/lean; do
    [ -d "$p" ] && LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$p"
  done
fi
export LEAN_PATH
leanbin="${LEAN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.35.0/bin/lean}"
if [ ! -x "$leanbin" ]; then
  leanbin="$(command -v lean)"
fi
"$leanbin" --version
{
  cat PC90217.lean
  awk '/^(theorem|lemma) /{print "#print axioms PC90217." $2}' PC90217.lean
} | "$leanbin" -j1 --stdin
