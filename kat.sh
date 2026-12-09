#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
#
# kat.sh — run the HAETAE KAT suite for every backend variant and verify the
# committed tests/data files, mirroring the reference implementation's kat.sh.
#
#   ./kat.sh check [variant ...]   run the KAT tests per variant (default: all
#                                  variants this CPU can run)
#   ./kat.sh list                  show variants and this CPU's support
#
# variants:
#   scalar   scalar NTT and SHAKE backends (built with --features force-scalar)
#   simd     default build: AVX2 on x86_64, NEON on aarch64
#
# Each variant builds in its own target dir so the feature sets do not thrash,
# and every check ends with the tests/data SHA-256 integrity check.

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
KAT_DIR="${ROOT}/tests/data"
SUMS_FILE="${KAT_DIR}/SHA256SUMS"
VARIANTS=(scalar simd)

die() { echo "error: $*" >&2; exit 1; }
arch() { uname -m; }

cpu_flag() {
  if [ -r /proc/cpuinfo ]; then grep -qw "$1" /proc/cpuinfo
  elif command -v sysctl >/dev/null 2>&1; then
    sysctl -a 2>/dev/null | tr 'A-Z.' 'a-z ' | grep -qw "$1"
  else return 1; fi
}

variant_supported() {
  case "$1" in
    scalar) return 0 ;;
    simd)
      case "$(arch)" in
        x86_64 | amd64) cpu_flag avx2 ;;
        aarch64 | arm64) return 0 ;;
        *) return 1 ;;
      esac ;;
    *) die "unknown variant: $1 (expected scalar|simd)" ;;
  esac
}

backend_for() {
  case "$1" in
    scalar) echo "scalar (--features force-scalar)" ;;
    simd)
      case "$(arch)" in
        x86_64 | amd64) echo "AVX2" ;;
        aarch64 | arm64) echo "NEON" ;;
        *) echo "none" ;;
      esac ;;
  esac
}

run_variant() {
  local variant="$1"
  local -a flags=()
  if [ "$variant" = scalar ]; then flags=(--features force-scalar); fi
  echo ""
  echo "==> KAT: ${variant} ($(backend_for "$variant"))"
  CARGO_TARGET_DIR="${ROOT}/target/kat-${variant}" \
    cargo test --release --test kat ${flags[@]+"${flags[@]}"}
}

check_sums() {
  echo ""
  echo "==> SHA-256 integrity: tests/data"
  if [ ! -f "${SUMS_FILE}" ]; then
    echo "  [FAIL] $(basename "${SUMS_FILE}") is missing"
    return 1
  fi
  if (cd "${KAT_DIR}" && sha256sum -c --status SHA256SUMS); then
    echo "  [PASS] tests/data files match SHA256SUMS"
  else
    echo "  [FAIL] tests/data files do not match SHA256SUMS"
    (cd "${KAT_DIR}" && sha256sum -c SHA256SUMS 2>&1 | grep -v ': OK$') || true
    return 1
  fi
}

cmd_check() {
  local -a variants=("$@")
  local explicit=1
  if [ ${#variants[@]} -eq 0 ]; then
    variants=("${VARIANTS[@]}")
    explicit=0
  fi

  local overall=0 ran=0 variant
  for variant in "${variants[@]}"; do
    if ! variant_supported "$variant"; then
      if [ "$explicit" -eq 1 ]; then
        die "variant '${variant}' is not supported on this CPU ($(arch))"
      fi
      echo "note: skipping '${variant}' — $(arch) cannot run it"
      continue
    fi
    ran=$((ran + 1))
    run_variant "$variant" || overall=1
  done

  check_sums || overall=1

  echo ""
  if [ "$ran" -eq 0 ]; then echo "warning: no variant was runnable on this CPU" >&2; fi
  if [ "$overall" -ne 0 ]; then
    echo "KAT CHECK FAILED." >&2
    echo "The committed tests/data files are the reference implementation's;" >&2
    echo "a mismatch means this crate's output changed, not that the KAT is stale." >&2
    return 1
  fi
  echo "KAT CHECK PASSED (${ran} variant(s))."
}

cmd_list() {
  printf "%-8s %-32s %s\n" "variant" "backend" "this CPU"
  local variant
  for variant in "${VARIANTS[@]}"; do
    if variant_supported "$variant"; then
      printf "%-8s %-32s %s\n" "$variant" "$(backend_for "$variant")" "yes"
    else
      printf "%-8s %-32s %s\n" "$variant" "$(backend_for "$variant")" "no"
    fi
  done
}

case "${1:-check}" in
  check) shift; cmd_check "$@" ;;
  list) cmd_list ;;
  -h | --help | help) sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//' ;;
  *) die "unknown command: ${1} (expected check|list)" ;;
esac
