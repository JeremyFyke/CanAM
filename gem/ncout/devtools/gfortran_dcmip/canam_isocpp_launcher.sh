#!/bin/bash
# CMake Fortran compiler launcher for building CanAM with gfortran (local only).
# gfortran preprocesses in traditional mode, which lacks the ISO ## and #
# operators that a few CanAM files rely on (Intel fpp supports them). For those
# files only:
#   1. copy the source and the files of every include directory into a mirror,
#      replacing Fortran's // operator by @CAT@ (cpp would read // as a comment);
#   2. run GNU cpp in ISO mode on the mirrored source (-C keeps /* */ text in
#      Fortran comments), then turn @CAT@ back into //;
#   3. compile the result as free-form Fortran.
# Every other file goes straight to the compiler.
set -o pipefail
iso_files='/(agcm_types|phybus|canam_phy_incfgs|phys_arrays_constructor|phybusinit)\.F90$'
args=("$@"); src=""; obj=""
for ((i=0; i<${#args[@]}; i++)); do
  case "${args[$i]}" in
    -c) src="${args[$((i+1))]}" ;;
    -o) obj="${args[$((i+1))]}" ;;
  esac
done
if [[ -z "$src" || ! "$src" =~ $iso_files ]]; then exec "$@"; fi

mirror="${CANAM_ISOCPP_MIRROR:-$PWD/canam_isocpp_mirror}"
protect() {  # protect <file> -> prints mirrored path
  local f; f=$(readlink -f "$1"); local m="$mirror$f"
  if [[ ! -e "$m" || "$f" -nt "$m" ]]; then
    mkdir -p "$(dirname "$m")"
    sed 's#//#@CAT@#g' "$f" > "$m.$$" && mv -f "$m.$$" "$m"
  fi
  echo "$m"
}
mirror_dir() {  # mirror_dir <dir> -> prints mirrored dir
  local d; d=$(readlink -f "$1") || return
  [[ -d "$d" ]] || return
  local f
  for f in "$d"/*; do
    [[ -f "$f" ]] && case "$f" in *.inc|*.h|*.hf|*.cdk|*.cdk90|*.F90|*.ftn90) protect "$f" >/dev/null ;; esac
  done
  echo "$mirror$d"
}

msrc=$(protect "$src")
mirror_dir "$(dirname "$src")" > /dev/null
pp="${obj%.o}.iso.f90"
cppflags=(-x c -std=gnu99 -C -nostdinc -DCANAM_ISO_CPP -D__GFORTRAN__)
newargs=()
for ((i=0; i<${#args[@]}; i++)); do
  a="${args[$i]}"
  case "$a" in
    -I*) md=$(mirror_dir "${a#-I}") && cppflags+=("-I$md"); newargs+=("$a") ;;
    -D*) cppflags+=("$a"); newargs+=("$a") ;;
    -c) newargs+=(-c "$pp" -ffree-form); i=$((i+1)) ;;
    *) newargs+=("$a") ;;
  esac
done
cpp "${cppflags[@]}" "$msrc" 2> "${pp}.cpp.log" | sed 's#@CAT@#//#g' > "$pp" \
  || { cat "${pp}.cpp.log" >&2; exit 1; }
exec "${newargs[@]}"
