#!/bin/bash
# --------------------------------------------------------------------------- #
#    Install the backends of MILPSolver                                       #
#                                                                             #
#    The :MILPSolver of MILPSolver wrap MILP and QP solvers [see the README]. #
#    This script installs the open-source ones, MOSEK, Gurobi and CPLEX, one  #
#    per call, chosen by --backend, under a prefix ($HOME/<dir> by default,   #
#    <dir> the directory below); it is idempotent, and it never asks for      #
#    root but to run the installer of CPLEX on macOS:                         #
#                                                                             #
#        ./install_milp_backends.sh --backend=<name> [--prefix=<dir>]         #
#                                   [--version=<ver>] [--jobs=<n>]            #
#                                   [--system] [--env-file=<file>]            #
#                                   [--toolchain=<t>]                         #
#                                   [--cplex-installer=<file>]                #
#                                                                             #
#    The backends, with their <dir> and the variable of their prefix, are:    #
#                                                                             #
#        highs      HiGHS       HiGHS_ROOT      release, with HiPO            #
#        scip       scip        SCIP_ROOT       archive, PaPILO, SoPlex       #
#        mosek      mosek       MOSEK_ROOT      tools                         #
#        gurobi     gurobi      GUROBI_ROOT     archive                       #
#        pips       pips-ipmpp  PIPS_ROOT       release, Linux                #
#        daqp       daqp        DAQP_ROOT       release                       #
#        qpoases    qpOASES     qpOASES_ROOT    release                       #
#        proxsuite  proxsuite   proxsuite_ROOT  release, headers              #
#        piqp       piqp        piqp_ROOT       release                       #
#        osqp       osqp        osqp_ROOT       release                       #
#        qpmad      qpmad       qpmad_ROOT      release, headers              #
#        hpipm      hpipm       HPIPM_ROOT      release, with BLASFEO         #
#        permon     permon      PERMON_ROOT     release, with PETSc           #
#        quadprog   quadprog    quadprog_ROOT   release, under the GPL        #
#        clarabel   clarabel    Clarabel_ROOT   release, by cargo             #
#        pdhcg      pdhcg       PDHCG_ROOT      release, CPU and CUDA         #
#        cplex      ibm/ILOG/CPLEX_Studio                                     #
#                               CPLEX_ROOT      the installer of IBM          #
#                                                                             #
#    CPLEX is installed from the installer of IBM ILOG CPLEX Optimization     #
#    Studio that --cplex-installer gives, which is never downloaded and       #
#    whose run accepts its license; without it, an installation in the        #
#    prefix is used as it is, and there being none the script exits with 3.   #
#    On macOS that installer runs by sudo, as it installs in /Applications,   #
#    from where the installation is moved to the prefix.                      #
#                                                                             #
#    Each backend is taken at its latest release (SCIP, MOSEK and Gurobi      #
#    within the major.minor version of their cap), and at the fallback when   #
#    the latest cannot be read, both from the records of deps.tsv of the      #
#    umbrella; --version asks for another one. A backend cloned from its      #
#    repository is built again only when the clone has moved, and SCIP, MOSEK #
#    and Gurobi, unpacked from an archive, are installed again when their     #
#    version changes; the license of MOSEK and Gurobi is left to the user. It #
#    builds with the compilers of the toolchain of --toolchain (by default    #
#    that of the system), and it installs the packages that a backend needs   #
#    (OpenBLAS for HiGHS, gfortran and TBB for SCIP, MPI and MUMPS for        #
#    PIPS-IPM++, bzip2 for MOSEK, cargo for Clarabel, OpenBLAS, zlib and the  #
#    OpenMP of LLVM on macOS for PDHCG) by the manager of the toolchain, as   #
#    their records of packages.tsv of the umbrella say: those of the system   #
#    (apt) with --system (when run as root on Linux), which also registers    #
#    the libraries with ldconfig, and those of Homebrew and of MSYS2 always.  #
#    In a shell of MSYS2 it builds as on Linux, but for SCIP, MOSEK and       #
#    Gurobi, whose builds of Windows install_milp_backends.ps1 installs,      #
#    which it runs in its place, and for CPLEX, whose installer of Windows it #
#    runs. It accepts the arguments common to the installers of the modules   #
#    of SMS++, and exits with 0 when the backend is there, 1 on failure, 2 on #
#    a wrong argument, and 3 where the backend is not installed (PIPS-IPM++   #
#    out of Linux, MOSEK on macOS x86_64, PERMON in MSYS2, CPLEX without its  #
#    installer, any of them out of Linux, macOS and MSYS2). It writes into    #
#    the --env-file the variable of the prefix, the directory of the          #
#    libraries (LIBDIR, not for the headers-only ProxSuite and qpmad and for  #
#    PIPS-IPM++, used from its build tree) and the one of the programs of     #
#    HiGHS, SCIP, MOSEK, Gurobi and CPLEX (BINDIR), and for CPLEX also        #
#    cplex_DIR, by which the installer of Fast Downward of PlanningBlock      #
#    finds it.                                                                #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
set -Eeuo pipefail

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.sh of the modules of SMS++, as the CI of  #
# the umbrella checks: the version marker, the set-aside of an installation   #
# replaced, the clone at a reference, the common arguments, and the           #
# toolchain [see the toolchain helpers].                                      #
# --------------------------------------------------------------------------- #

# the installation that an error puts back [see set_aside], and the one that
# it removes, if new
SMSPP_OLD=""
SMSPP_NEW=""
smspp_restore() {
  if [ -n "$SMSPP_NEW" ]; then
    rm -rf "$SMSPP_NEW"
  fi
  if [ -n "$SMSPP_OLD" ] && [ -d "${SMSPP_OLD}.old" ]; then
    rm -rf "$SMSPP_OLD"
    mv "${SMSPP_OLD}.old" "$SMSPP_OLD"
  fi
}
trap 'smspp_restore' ERR

# Whether the installation in $1 cannot be changed by this run (e.g., one
# made by root under /opt): it is then used as it is
read_only() {
  if [ -d "$1" ] && [ ! -w "$1" ]; then
    echo "$1 is not writable, so it is used as it is."
    return 0
  fi
  return 1
}

# Whether the installation in $1 is not at the version $2, i.e., whether to
# install it (again): the version is kept in its file .smspp-version, and an
# installation made before that file existed is taken to be at $2
version_differs() {
  [ -d "$1" ] || return 0
  read_only "$1" && return 1
  if [ ! -f "$1/.smspp-version" ]; then
    echo "$2" > "$1/.smspp-version"
    return 1
  fi
  [ "$(cat "$1/.smspp-version")" != "$2" ]
}

# Before an installation is made again, the old one is moved aside: it is
# removed once the new one is in place [see mark_version], and put back if
# the installation fails
set_aside() {
  SMSPP_NEW=$1
  if [ -d "$1" ]; then
    rm -rf "$1.old"
    mv "$1" "$1.old"
    SMSPP_OLD=$1
  fi
}

# The version $2 of the installation just made in $1, and the one it
# replaced removed
mark_version() {
  mkdir -p "$1"
  echo "$2" > "$1/.smspp-version"
  rm -rf "$1.old"
  SMSPP_OLD=""
  SMSPP_NEW=""
}

# Clone the repository $1 into $2, or bring the clone to the reference $3 (a
# tag or a commit, the version of deps.tsv or the one of --version),
# and say whether there is something new to build (0) or not (1)
git_at() {
  local url=$1 dir=$2 ref=$3 fresh=0 before after
  read_only "$dir" && return 1
  if [ ! -d "$dir/.git" ]; then
    SMSPP_NEW=$dir
    git clone -q "$url" "$dir"
    fresh=1
  fi
  before=$(git -C "$dir" rev-parse HEAD)
  if ! git -C "$dir" rev-parse -q --verify "${ref}^{commit}" > /dev/null
  then
    git -C "$dir" fetch -q --tags --force origin
  fi
  git -C "$dir" checkout -q --detach "${ref}^{commit}"
  git -C "$dir" submodule update -q --init --recursive
  after=$(git -C "$dir" rev-parse HEAD)
  SMSPP_NEW=""
  [ "$fresh" -eq 1 ] || [ "$before" != "$after" ]
}

# The common arguments of every installer, in $prefix, $version, $jobs,
# $system, $env_file, $backend and $toolchain, the others left in the array
# rest; an unknown one is left to the installer, which exits with 2
prefix="" version="" jobs="" system=0 env_file="" backend="" toolchain=""
rest=()
for arg in "$@"; do
  case "$arg" in
    --prefix=*) prefix="${arg#*=}" ;;
    --version=*) version="${arg#*=}" ;;
    --jobs=*) jobs="${arg#*=}" ;;
    --system) system=1 ;;
    --env-file=*) env_file="${arg#*=}" ;;
    --backend=*) backend="${arg#*=}" ;;
    --toolchain=*) toolchain="${arg#*=}" ;;
    *) rest+=( "$arg" ) ;;
  esac
done
if [ -z "$jobs" ]; then
  jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
fi

# Write KEY=VALUE into the env-file, if one is given: where the dependency
# is (<NAME>_ROOT), its libraries (LIBDIR) and its programs (BINDIR)
env_out() {
  if [ -n "$env_file" ]; then
    echo "$1=$2" >> "$env_file"
  fi
}

# The toolchain of --toolchain, of SMSPP_TOOLCHAIN or the default of the
# system [see tc_default], in $toolchain, the manager of its libraries in
# $manager, and the arguments of CMake that build with it in the array
# tc_args [see tc_cmake_args]: called once the helpers of the tables are
# there, it exits with 2 on a toolchain of another system
tc_init() {
  local a
  toolchain=$(tc_default "$toolchain")
  if [ "$(tc_field "$toolchain" os)" != "$(dep_os)" ]; then
    echo "${toolchain}: no toolchain of $(dep_os) [see toolchains.tsv]" >&2
    exit 2
  fi
  manager=$(tc_manager "$toolchain")
  tc_args=()
  while IFS= read -r a; do
    tc_args+=( "$a" )
  done < <(tc_cmake_args "$toolchain")
}

# Install by the manager of the toolchain the packages of the dependencies
# $@ of packages.tsv [see pkg_install]: those of the system only with
# --system, those of Homebrew and of MSYS2 always
sys_install() {
  case "$manager" in
    "") ;;
    brew | msys2) pkg_install "$manager" "$@" ;;
    *)
      if [ "$system" -eq 1 ]; then
        pkg_install "$manager" "$@"
      fi
      ;;
  esac
}

# In MSYS2, run the installer $1 in PowerShell of the module $2 (e.g.,
# install_milp_backends.ps1 of MILPSolver) in place of this one, for what
# has a build of Windows only and needs no compiler (e.g., an MSI), and exit
# with its code: the one next to this installer, or that of
# $SMSPP_INSTALLERS_REF (develop by default) of the repository of the
# module, with the common arguments, the paths and the tables in the form of
# Windows, and the paths it writes into the env-file in the mixed one
run_ps1() {
  local script=$1 module=$2 here ps1 ps url env="" rc=0 k v args=()
  here=$(cd "$(dirname "${BASH_SOURCE[0]:-.}")" 2> /dev/null && pwd)
  ps1="${here}/${script}"
  if [ ! -f "$ps1" ]; then
    url="https://gitlab.com/smspp/$(echo "$module" | tr '[:upper:]' \
           '[:lower:]')/-/raw/${SMSPP_INSTALLERS_REF:-develop}/tools"
    ps1="$(mktemp -d)/${script}"
    curl -fsSL -o "$ps1" "${url}/${script}"
  fi
  ps=$(command -v pwsh.exe || command -v powershell.exe)
  [ -z "$prefix" ] || args+=( -Prefix "$(cygpath -w "$prefix")" )
  [ -z "$version" ] || args+=( -Version "$version" )
  [ -z "$backend" ] || args+=( -Backend "$backend" )
  if [ -n "$env_file" ]; then
    env=$(mktemp)
    args+=( -EnvFile "$(cygpath -w "$env")" )
  fi
  SMSPP_DEPS=$(cygpath -w "${SMSPP_DEPS:-/}") \
  SMSPP_TOOLCHAINS=$(cygpath -w "${SMSPP_TOOLCHAINS:-/}") \
  SMSPP_PACKAGES=$(cygpath -w "${SMSPP_PACKAGES:-/}") \
    "$ps" -NoProfile -ExecutionPolicy Bypass -File "$(cygpath -w "$ps1")" \
          -Toolchain "$toolchain" -Jobs "$jobs" "${args[@]}" || rc=$?
  if [ -n "$env" ]; then
    while IFS='=' read -r k v; do
      v=${v%$'\r'}
      env_out "$k" "$(cygpath -m "$v")"
    done < "$env"
    rm -f "$env"
  fi
  exit "$rc"
}
# ----- END smspp installer helpers ----------------------------------------- #

# ----- BEGIN smspp deps helpers -------------------------------------------- #
# The same in INSTALL.sh and in every tools/install_*.sh of the modules of    #
# SMS++, as the CI of the umbrella checks: the version and the file of a      #
# dependency, read from deps.tsv of the umbrella [see its head].              #
# --------------------------------------------------------------------------- #

# deps.tsv: $SMSPP_DEPS, the one of the checkout that this script is in, or
# the one of the develop of the umbrella, downloaded
if [ -z "${SMSPP_DEPS:-}" ] || [ ! -f "${SMSPP_DEPS:-}" ]; then
  SMSPP_DEPS=""
  smspp_here=$(cd "$(dirname "${BASH_SOURCE[0]:-.}")" 2> /dev/null && pwd)
  for smspp_f in "${smspp_here}/deps.tsv" "${smspp_here}/../../deps.tsv"; do
    if [ -f "$smspp_f" ]; then
      SMSPP_DEPS="$(cd "$(dirname "$smspp_f")" && pwd)/deps.tsv"
      break
    fi
  done
  if [ -z "$SMSPP_DEPS" ]; then
    SMSPP_DEPS=$(mktemp)
    curl -fsL -o "$SMSPP_DEPS" \
         https://gitlab.com/smspp/smspp-project/-/raw/develop/deps.tsv ||
      { rm -f "$SMSPP_DEPS"; SMSPP_DEPS=""; }
  fi
  export SMSPP_DEPS
fi

# The field $2 (name, kind, source, tag, cap, fallback, linux, macos or
# windows) of the record $1 of deps.tsv, nothing if it is "-"
dep_field() {
  local n
  case "$2" in
    name) n=1 ;; kind) n=2 ;; source) n=3 ;; tag) n=4 ;; cap) n=5 ;;
    fallback) n=6 ;; linux) n=7 ;; macos) n=8 ;; windows) n=9 ;;
    *) return 1 ;;
  esac
  [ -n "${SMSPP_DEPS:-}" ] || return 0
  awk -v d="$1" -v n="$n" '
    sub( /\\$/ , "" ) { line = line $0 " " ; next }
    { $0 = line $0 ; line = "" }
    $1 == d { if( $n != "-" ) print $n ; exit }' "$SMSPP_DEPS"
}

# The system: linux, macos or windows
dep_os() {
  case "$(uname -s)" in
    Darwin) echo macos ;;
    MINGW* | MSYS* | CYGWIN*) echo windows ;;
    *) echo linux ;;
  esac
}

# The template $2 of the record $1 for the version $3, with the other
# {<key>} given as key=value by the arguments after it [see deps.tsv]
dep_expand() {
  local d=$1 s=$2 v=${3:-} re cap tag kv key
  shift 2
  [ $# -gt 0 ] && shift
  re=$(dep_field "$d" tag)
  cap=$(dep_field "$d" cap)
  tag=$v
  if [ -n "$re" ] && [ -n "$v" ]; then
    tag=${re#^}
    tag=${tag%\$}
    tag="${tag%%(*}${v}${tag#*)}"
    tag=${tag//\\/}
  fi
  s=${s//\{v\}/$v}
  s=${s//\{tag\}/$tag}
  s=${s//\{cap\}/$cap}
  s=${s//\{vnodot\}/${v//./}}
  for kv in "$@"; do
    s=${s//\{${kv%%=*}\}/${kv#*=}}
  done
  re='\{([a-z0-9-]+)\}'
  while [[ $s =~ $re ]]; do
    key=${BASH_REMATCH[1]}
    s=${s//\{$key\}/$(dep_field "$key" source)}
  done
  echo "$s"
}

# The repository or the address of the record $1
dep_source() {
  dep_expand "$1" "$(dep_field "$1" source)" ""
}

# The address of the file of the record $1 at the version $2 for this
# system, with the {<key>} given as key=value by the arguments after it
dep_url() {
  local d=$1 v=$2 t
  shift 2
  t=$(dep_field "$d" "$(dep_os)")
  [ -n "$t" ] || return 0
  dep_expand "$d" "$t" "$v" "$@"
}

# Whether the address $1 answers
dep_answers() {
  curl -fsIL --max-time 60 -o /dev/null "$1" 2> /dev/null
}

# The version of the record $1 to install: the latest [see deps.tsv], or
# its fallback if the latest cannot be read or has no file for this system;
# the arguments after $1 are the {<key>} of its file, as key=value, and
# $DEP_CAP, if set, is the cap in place of that of the record
dep_version() {
  local d=$1 kind src re cap fb v="" t n
  shift
  kind=$(dep_field "$d" kind)
  src=$(dep_source "$d")
  re=$(dep_field "$d" tag)
  cap=${DEP_CAP:-$(dep_field "$d" cap)}
  fb=$(dep_field "$d" fallback)
  case "$kind" in
    release)
      t=$(curl -fsSIL --max-time 60 -o /dev/null -w '%{url_effective}' \
               "https://github.com/${src}/releases/latest" 2> /dev/null ||
          true)
      t=${t##*/tag/}
      if [[ $t =~ $re ]]; then
        v=${BASH_REMATCH[1]:-$t}
      fi
      ;;
    tag)
      for t in $(git ls-remote --tags --refs --sort=-v:refname "$src" \
                   2> /dev/null | sed 's|^.*refs/tags/||' |
                   grep -E "$re" || true); do
        [[ $t =~ $re ]] || continue
        t=${BASH_REMATCH[1]:-$t}
        if [ -z "$cap" ] || [ "${t#"$cap".}" != "$t" ]; then
          v=$t
          break
        fi
      done
      ;;
    probe)
      v=$fb
      n=0
      if [ "${fb%.*}" = "$cap" ]; then
        n=${fb##*.}
      fi
      while dep_answers "$(dep_url "$d" "${cap}.$((n + 1))" "$@")"; do
        n=$((n + 1))
        v="${cap}.${n}"
      done
      ;;
    text)
      t=$(curl -fsSL --max-time 60 "$src" 2> /dev/null | tr -d '[:space:]' ||
          true)
      if [ "${t%.*}" = "$cap" ]; then
        v=$t
      fi
      ;;
    commit) v=$fb ;;
  esac
  # a version whose file for this system is not there is not taken
  if [ -n "$v" ] && [ "$v" != "$fb" ] && [ "$kind" != probe ]; then
    t=$(dep_url "$d" "$v" "$@")
    if [ -n "$t" ] && ! dep_answers "$t"; then
      v=""
    fi
  fi
  echo "${v:-$fb}"
}
# ----- END smspp deps helpers ---------------------------------------------- #

# ----- BEGIN smspp toolchain helpers --------------------------------------- #
# The same in INSTALL.sh and in every tools/install_*.sh of the modules of    #
# SMS++, as the CI of the umbrella checks: the fields of a toolchain, and the #
# packages that give a dependency with a package manager, read from           #
# toolchains.tsv and packages.tsv of the umbrella [see their heads].          #
# --------------------------------------------------------------------------- #

# toolchains.tsv and packages.tsv: $SMSPP_TOOLCHAINS and $SMSPP_PACKAGES,
# those of the checkout that this script is in, or those of the develop of
# the umbrella, downloaded
for smspp_t in TOOLCHAINS PACKAGES; do
  smspp_v="SMSPP_${smspp_t}"
  smspp_n="$(echo "$smspp_t" | tr '[:upper:]' '[:lower:]').tsv"
  if [ -z "${!smspp_v:-}" ] || [ ! -f "${!smspp_v:-}" ]; then
    printf -v "$smspp_v" '%s' ""
    smspp_here=$(cd "$(dirname "${BASH_SOURCE[0]:-.}")" 2> /dev/null && pwd)
    for smspp_f in "${smspp_here}/${smspp_n}" "${smspp_here}/../../${smspp_n}"
    do
      if [ -f "$smspp_f" ]; then
        printf -v "$smspp_v" '%s' \
               "$(cd "$(dirname "$smspp_f")" && pwd)/${smspp_n}"
        break
      fi
    done
    if [ -z "${!smspp_v}" ]; then
      smspp_f=$(mktemp)
      if curl -fsL -o "$smspp_f" \
              "https://gitlab.com/smspp/smspp-project/-/raw/develop/${smspp_n}"
      then
        printf -v "$smspp_v" '%s' "$smspp_f"
      else
        rm -f "$smspp_f"
      fi
    fi
    export "${smspp_v?}"
  fi
done

# The field $3 (a number) of the record $2 of the table $1, nothing if it is
# "-"; with $2 empty, the field $3 of every record whose field $4 is one of
# the words $5 separated by "|"
tc_record() {
  [ -n "$1" ] && [ -f "$1" ] || return 0
  awk -v d="$2" -v n="$3" -v k="${4:-0}" -v w="${5:-}" '
    sub( /\\$/ , "" ) { line = line $0 " " ; next }
    { $0 = line $0 ; line = "" }
    /^[[:space:]]*(#|$)/ { next }
    d == "" { if( $k ~ "^(" w ")$" ) print $n ; next }
    $1 == d { if( $n != "-" ) print $n ; exit }' "$1"
}

# The field $2 (key, os, manager, cc, cxx, generator, modules, bootstrap or
# tools) of the toolchain $1 of toolchains.tsv, nothing if it is "-"
tc_field() {
  local n
  case "$2" in
    key) n=1 ;; os) n=2 ;; manager) n=3 ;; cc) n=4 ;; cxx) n=5 ;;
    generator) n=6 ;; modules) n=7 ;; bootstrap) n=8 ;; tools) n=9 ;;
    *) return 1 ;;
  esac
  tc_record "${SMSPP_TOOLCHAINS:-}" "$1" "$n"
}

# The toolchains of the system $1 (linux, macos or windows), its default
# first
tc_keys() {
  tc_record "${SMSPP_TOOLCHAINS:-}" "" 1 2 "$1"
}

# The toolchain $1, or else SMSPP_TOOLCHAIN in the environment, or else the
# first toolchain of the system [see dep_os], its default
tc_default() {
  local t=${1:-${SMSPP_TOOLCHAIN:-}}
  if [ -z "$t" ]; then
    t=$(tc_keys "$(dep_os)")
    t=${t%%$'\n'*}
  fi
  echo "$t"
}

# The package manager of the libraries of the toolchain $1: its field
# manager, or on Linux that of the distribution, apt on Debian, Ubuntu and
# their derivatives (as SMSPP_DISTRO, or else the ID and ID_LIKE of
# /etc/os-release, say), and nothing on another one
tc_manager() {
  local m id="" like=""
  m=$(tc_field "$1" manager)
  if [ -z "$m" ] && [ "$(tc_field "$1" os)" = linux ]; then
    if [ -n "${SMSPP_DISTRO:-}" ]; then
      id=$SMSPP_DISTRO
    elif [ -f /etc/os-release ]; then
      id=$(. /etc/os-release && echo "${ID:-}")
      like=$(. /etc/os-release && echo "${ID_LIKE:-}")
    fi
    case " ${id} ${like} " in
      *" debian "* | *" ubuntu "*) m=apt ;;
    esac
  fi
  echo "$m"
}

# The field $2 (name, role, modules, dir, windir, license, users, or a
# manager: apt, aur, msys2, brew, choco, vcpkg) of the dependency $1 of
# packages.tsv, nothing if it is "-"
pkg_field() {
  local n
  case "$2" in
    name) n=1 ;; role) n=2 ;; apt) n=3 ;; aur) n=4 ;; msys2) n=5 ;;
    brew) n=6 ;; choco) n=7 ;; vcpkg) n=8 ;; modules) n=9 ;; dir) n=10 ;;
    windir) n=11 ;; license) n=12 ;; users) n=13 ;;
    *) return 1 ;;
  esac
  tc_record "${SMSPP_PACKAGES:-}" "$1" "$n"
}

# The dependencies of the role $1 (tool, core, dep, opt, build or package,
# or some of them separated by "|") of packages.tsv, in the order of its
# records
pkg_names() {
  tc_record "${SMSPP_PACKAGES:-}" "" 1 2 "$1"
}

# What the manager $2 gives of the dependency $1: the names of its packages
# separated by ",", + if nothing is to be installed, @<Module>/<what>
# [:<backend>] if an installer installs it, and nothing if it is not
# available [see packages.tsv]
pkg_name() {
  pkg_field "$1" "$2"
}

# The packages that the manager $1 installs for the dependencies $2, $3,
# ..., one per line: those that an installer installs, and those that the
# manager does not have, are left out, and on msys2 each has the prefix of
# the environment, but a package msys:<name> of the environment MSYS (e.g.,
# make), which is <name>
pkg_list() {
  local m=$1 d p
  shift
  for d in "$@"; do
    p=$(pkg_name "$d" "$m")
    case "$p" in
      "" | + | @*) continue ;;
    esac
    for p in ${p//,/ }; do
      if [ "$m" = msys2 ]; then
        case "$p" in
          msys:*) p=${p#msys:} ;;
          *) p="${MINGW_PACKAGE_PREFIX:-}-${p}" ;;
        esac
      fi
      echo "$p"
    done
  done
}

# Installs by the manager $1 the packages of the dependencies $2, $3, ...
# [see pkg_list], as root by sudo where the manager is that of the system
# and this script does not run as root; a package cask:<name> of Homebrew
# is the cask <name>
pkg_install() {
  local m=$1 p pkgs=() sudo="" formulae=() casks=()
  shift
  while IFS= read -r p; do
    pkgs+=( "$p" )
  done < <(pkg_list "$m" "$@")
  [ "${#pkgs[@]}" -gt 0 ] || return 0
  if [ "$m" = apt ] && [ "$(id -u)" -ne 0 ]; then
    sudo="sudo"
  fi
  case "$m" in
    apt)
      if [ -z "${smspp_apt_updated:-}" ]; then
        $sudo apt-get update -q
        smspp_apt_updated=1
      fi
      $sudo apt-get install -y -q "${pkgs[@]}"
      ;;
    msys2) pacman -S --needed --noconfirm "${pkgs[@]}" ;;
    brew)
      for p in "${pkgs[@]}"; do
        case "$p" in
          cask:*) casks+=( "${p#cask:}" ) ;;
          *) formulae+=( "$p" ) ;;
        esac
      done
      if [ "${#formulae[@]}" -gt 0 ]; then
        brew install "${formulae[@]}"
      fi
      if [ "${#casks[@]}" -gt 0 ]; then
        brew install --cask "${casks[@]}"
      fi
      ;;
    *)
      echo "pkg_install: $m is not a manager that installs packages" >&2
      return 1
      ;;
  esac
}

# The path $1 as the programs of the toolchain take it: on MSYS2, whose
# compilers and CMake are programs of Windows, in the mixed form of cygpath
# (e.g., C:/msys64/opt), which its shell takes too, elsewhere as it is
tc_path() {
  if [ -n "$1" ] && command -v cygpath > /dev/null 2>&1; then
    cygpath -m "$1"
  else
    echo "$1"
  fi
}

# The arguments of CMake, one per line, that make it build with the
# toolchain $1: its generator and its compilers [see toolchains.tsv]
tc_cmake_args() {
  local g c
  g=$(tc_field "$1" generator)
  case "$g" in
    "" | vs*) ;;
    *) printf '%s\n' -G "$g" ;;
  esac
  c=$(tc_field "$1" cc)
  [ -z "$c" ] || echo "-DCMAKE_C_COMPILER=$c"
  c=$(tc_field "$1" cxx)
  [ -z "$c" ] || echo "-DCMAKE_CXX_COMPILER=$c"
}
# ----- END smspp toolchain helpers ----------------------------------------- #

# the toolchain [see tc_init]
tc_init

# the installer of CPLEX, the one argument of this script that the others do
# not have
cplex_installer=""
args=( "${rest[@]+"${rest[@]}"}" )
rest=()
for arg in "${args[@]+"${args[@]}"}"; do
  case "$arg" in
    --cplex-installer=*) cplex_installer="${arg#*=}" ;;
    *) rest+=( "$arg" ) ;;
  esac
done
if [ "${#rest[@]}" -gt 0 ]; then
  echo "unknown argument: ${rest[0]}" >&2
  exit 2
fi
os=$(uname)
case "$os" in
  MINGW* | MSYS*) os=MSYS2 ;;
esac

# The directory of each backend, under $HOME unless --prefix
case "$backend" in
  highs) dir=HiGHS ;;
  scip) dir=scip ;;
  mosek) dir=mosek ;;
  gurobi) dir=gurobi ;;
  pips) dir=pips-ipmpp ;;
  daqp) dir=daqp ;;
  qpoases) dir=qpOASES ;;
  proxsuite) dir=proxsuite ;;
  piqp) dir=piqp ;;
  osqp) dir=osqp ;;
  qpmad) dir=qpmad ;;
  hpipm) dir=hpipm ;;
  permon) dir=permon ;;
  quadprog) dir=quadprog ;;
  clarabel) dir=clarabel ;;
  pdhcg) dir=pdhcg ;;
  cplex) dir=ibm/ILOG/CPLEX_Studio ;;
  "") echo "no --backend given" >&2; exit 2 ;;
  *) echo "unknown backend: $backend" >&2; exit 2 ;;
esac
if [ "$os" != "Linux" ] && [ "$os" != "Darwin" ] && [ "$os" != "MSYS2" ]; then
  echo "No backend of MILPSolver is installed on ${os}." >&2
  exit 3
fi
prefix=${prefix:-$HOME/$dir}
prefix=$(tc_path "${prefix%/}")
# in MSYS2, SCIP, MOSEK and Gurobi are their builds of Windows, which the
# installer in PowerShell installs, and PIPS-IPM++ and PERMON are not
# installed
if [ "$os" = "MSYS2" ]; then
  case "$backend" in
    scip | mosek | gurobi) run_ps1 install_milp_backends.ps1 MILPSolver ;;
    pips | permon)
      echo "${backend} is not installed in MSYS2." >&2
      exit 3
      ;;
  esac
fi
mkdir -p "$(dirname "$prefix")"

# the directory where an archive is unpacked, removed at the exit
work=""
trap '[ -z "$work" ] || rm -rf "$work"' EXIT

# Register the libraries in the directory $1 with the dynamic linker under
# the name $2, on Linux with --system
ld_register() {
  if [ "$os" = "Linux" ] && [ "$system" -eq 1 ]; then
    echo "$1" > "/etc/ld.so.conf.d/$2.conf"
    ldconfig
  fi
}

# On macOS, the install name of the library $1 made $2, and the library
# signed again (ad hoc), since the change invalidates its signature and on
# Apple silicon a library whose signature is not valid is not loaded
macos_set_install_name() {
  [ "$os" = "Darwin" ] || return 0
  if [ "$(otool -D "$1" | tail -n 1)" != "$2" ]; then
    install_name_tool -id "$2" "$1"
    codesign --force --sign - "$1"
  fi
}

# git_at, with a new clone left as what an error removes [see
# smspp_restore] until this run ends, so that a build of it that fails is
# made again by the next run
follow() {
  local keep=$SMSPP_NEW fresh=0 rc=0
  [ -d "$2/.git" ] || fresh=1
  git_at "$@" || rc=$?
  SMSPP_NEW=$keep
  if [ "$fresh" -eq 1 ]; then
    SMSPP_NEW=$2
  fi
  return "$rc"
}

# A repository built with its CMake, with the toolchain, into the prefix,
# from the clone in it
cmake_install() {
  cmake -S . -B build "${tc_args[@]+"${tc_args[@]}"}" "$@"
  cmake --build build -j "$jobs"
  cmake --install build
}

# HiGHS from its release. HIPO=ON builds the HiPO interior point solver
# (HiGHS >= 1.14), the only solver of HiGHS that handles convex QPs
# reliably, which needs a BLAS: on Linux OpenBLAS, which BLA_VENDOR makes
# CMake take from the system (the OpenBLASConfig.cmake of Ubuntu gives a
# lib/libopenblas.so that does not exist), on macOS the Accelerate
# framework, which needs nothing
install_highs() {
  local ver=${version:-$(dep_version highs)}
  local blas=()
  echo "Installing or updating HiGHS..."
  # in MSYS2, its package [see highs-pkg in packages.tsv]
  if [ "$os" = "MSYS2" ]; then
    sys_install highs-pkg
    return 0
  fi
  sys_install openblas
  if [ "$os" != "Darwin" ]; then
    blas=( -DBLA_VENDOR=OpenBLAS )
  fi
  if follow https://github.com/ERGO-Code/HiGHS.git "$prefix" \
            "v${ver}"; then
    cd "$prefix"
    cmake_install -DFAST_BUILD=ON -DHIPO=ON "${blas[@]+"${blas[@]}"}" \
                  -DCMAKE_INSTALL_PREFIX="$prefix"
    ld_register "${prefix}/lib" highs
  else
    echo "HiGHS already at ${ver}."
  fi
  env_out HiGHS_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
  env_out BINDIR "${prefix}/bin"
}

# SCIP from the archive of its sources, built with PaPILO (its release in
# papilo, cloned into it), TBB and OpenMP; gfortran and TBB come from the
# manager of the toolchain [see packages.tsv]. SCIP up to 9 fetches its LP
# solver SoPlex by itself, SCIP 10 needs it installed: from version 10 on,
# SoPlex (its release in soplex, cloned into it) is built first
install_scip() {
  local ver release papilo soplex=()
  ver=${version:-$(dep_version scip)}
  release="scip-${ver}"
  papilo=$(dep_version papilo)
  echo "Installing or updating SCIP..."
  if version_differs "$prefix" "$release"; then
    set_aside "$prefix"
    sys_install gfortran tbb
    work=$(mktemp -d)
    curl -fL -o "${work}/${release}.tgz" \
         "https://www.scipopt.org/download/release/${release}.tgz"
    tar -xzf "${work}/${release}.tgz" -C "$work"
    mv "${work}/${release}" "$prefix"
    cd "$prefix"
    git clone -q --branch "v${papilo}" https://github.com/scipopt/papilo.git
    cd papilo
    cmake_install -DCMAKE_INSTALL_PREFIX="${prefix}/papilo"
    if [ "${ver%%.*}" -ge 10 ]; then
      cd "$prefix"
      git clone -q --branch "v$(dep_version soplex)" \
          https://github.com/scipopt/soplex.git
      cd soplex
      cmake_install -DCMAKE_INSTALL_PREFIX="${prefix}/soplex" -DPAPILO=OFF
      soplex=( -DSOPLEX_DIR="${prefix}/soplex/lib/cmake/soplex" )
    fi
    cd "$prefix"
    cmake_install -DCMAKE_INSTALL_PREFIX="$prefix" -DAUTOBUILD=ON \
                  -DZIMPL=OFF -DPAPILO_DIR="${prefix}/papilo" -DTBB=ON \
                  -DOPENMP=ON "${soplex[@]+"${soplex[@]}"}" -Wno-dev
    ld_register "${prefix}/lib" scip
    mark_version "$prefix" "$release"
  else
    echo "SCIP already at its version."
  fi
  env_out SCIP_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
  env_out BINDIR "${prefix}/bin"
}

# MOSEK from the archive of its tools, of its version 12.0.x; the archive
# unpacks as mosek/<major.minor>/tools/platform/<platform>, and the
# prefix is the directory mosek, which holds one directory per version.
# MOSEK 12 is built for macOS on Apple Silicon only
install_mosek() {
  local url=https://download.mosek.com/stable platform archive home
  case "${os}/$(uname -m)" in
    Linux/aarch64) platform=linuxaarch64 ;;
    Linux/*) platform=linux64x86 ;;
    Darwin/x86_64)
      echo "No MOSEK 12 for macOS x86_64; skipping MOSEK." >&2
      exit 3
      ;;
    *) platform=osxaarch64 ;;
  esac
  echo "Installing or updating MOSEK..."
  version=${version:-$(dep_version mosek plat="$platform")}
  if version_differs "$prefix" "$version"; then
    set_aside "$prefix"
    sys_install bzip2
    archive="mosektools${platform}.tar.bz2"
    work=$(mktemp -d)
    curl -fL -o "${work}/${archive}" "${url}/${version}/${archive}"
    tar -xjf "${work}/${archive}" -C "$work"
    mv "${work}/mosek" "$prefix"
    home="${prefix}/${version%.*}/tools/platform/${platform}"
    ld_register "${home}/bin" mosek
    mark_version "$prefix" "$version"
  else
    echo "MOSEK already at its version."
  fi
  # the version installed, which one not writable may not be at
  if [ -f "${prefix}/.smspp-version" ]; then
    version=$(cat "${prefix}/.smspp-version")
  fi
  home="${prefix}/${version%.*}/tools/platform/${platform}"
  # on macOS a program looks for a library in its run path only if the
  # install name of the library starts with @rpath/, while MOSEK 12.0 gives
  # its own a bare one (libmosek64.12.0.dylib), with which programs link but
  # do not start; the archive, downloaded by curl, is not in quarantine
  if [ "$os" = "Darwin" ] && [ -w "${home}/bin" ]; then
    local lib
    for lib in "${home}"/bin/libmosek64.*.dylib; do
      [ -f "$lib" ] && [ ! -L "$lib" ] || continue
      macos_set_install_name "$lib" "@rpath/${lib##*/}"
    done
  fi
  echo "MOSEK needs a license (free for academic use, see"
  echo "https://www.mosek.com/products/academic-licenses/): put it in"
  echo "~/mosek/mosek.lic or point MOSEKLM_LICENSE_FILE to it."
  env_out MOSEK_ROOT "$prefix"
  env_out LIBDIR "${home}/bin"
  env_out BINDIR "${home}/bin"
}

# Gurobi from its archive, which unpacks as gurobi<version without
# dots>/<platform>: that directory is the prefix, in which FindGUROBI.cmake
# of the core and makefile-libGUROBI of the umbrella look for the platform.
# On macOS the archive is a package, whose payload pkgutil extracts with no
# installation and no root, and the library takes its new path as its
# install name. The version marker is the name of the archive
install_gurobi() {
  local ver=${version:-} platform archive home lib payload
  case "${os}/$(uname -m)" in
    Linux/aarch64) platform=armlinux64 ;;
    Linux/*) platform=linux64 ;;
    *) platform=macos_universal2 ;;
  esac
  ver=${ver:-$(dep_version gurobi plat="$platform")}
  archive="gurobi${ver}_${platform}.tar.gz"
  if [ "$os" = "Darwin" ]; then
    archive="gurobi${ver}_${platform}.pkg"
  fi
  home="${prefix}/${platform}"
  echo "Installing or updating Gurobi..."
  if version_differs "$prefix" "$archive"; then
    set_aside "$prefix"
    work=$(mktemp -d)
    curl -fL -o "${work}/${archive}" \
         "https://packages.gurobi.com/${ver%.*}/${archive}"
    if [ "$os" = "Darwin" ]; then
      pkgutil --expand-full "${work}/${archive}" "${work}/pkg"
      payload=$(find "${work}/pkg" -type f \
                  -path "*/${platform}/include/gurobi_c.h" | head -1)
      if [ -z "$payload" ]; then
        echo "No ${platform}/include/gurobi_c.h in ${archive}" >&2
        return 1
      fi
      mv "${payload%/"${platform}"/include/gurobi_c.h}" "$prefix"
    else
      tar -xzf "${work}/${archive}" -C "$work"
      mv "${work}/gurobi${ver//./}" "$prefix"
      ld_register "${home}/lib" gurobi
    fi
    mark_version "$prefix" "$archive"
  else
    echo "Gurobi already at its version."
  fi
  if [ "$os" = "Darwin" ] && [ -w "${home}/lib" ]; then
    for lib in "${home}"/lib/libgurobi[0-9]*.dylib; do
      [ -f "$lib" ] && [ ! -L "$lib" ] || continue
      macos_set_install_name "$lib" "$lib"
    done
  fi
  echo "Gurobi needs a license (free for academic use, see"
  echo "https://www.gurobi.com/academia/academic-program-and-licenses/):"
  echo "put it in ~/gurobi.lic or point GRB_LICENSE_FILE to it."
  env_out GUROBI_ROOT "$prefix"
  env_out LIBDIR "${home}/lib"
  env_out BINDIR "${home}/bin"
}

# PIPS-IPM++ from its release, used from its build tree, with no install
# step; the fully open-source build takes MUMPS as its inner linear solver,
# which comes from apt with MPI
install_pips() {
  local ver=${version:-$(dep_version pips)}
  if [ "$os" != "Linux" ]; then
    echo "Skipping PIPS-IPM++ (Linux only)." >&2
    exit 3
  fi
  echo "Installing or updating PIPS-IPM++..."
  sys_install mpi gfortran lapack metis mumps
  if follow https://gitlab.com/pips-ipmpp/pips-ipmpp.git "$prefix" \
            "v${ver}"; then
    cmake -S "$prefix" -B "${prefix}/build" -DCMAKE_BUILD_TYPE=Release \
          "${tc_args[@]+"${tc_args[@]}"}"
    cmake --build "${prefix}/build" -j "$jobs"
  else
    echo "PIPS-IPM++ already at ${ver}."
  fi
  env_out PIPS_ROOT "$prefix"
}

# DAQP from its release, rather than from its development branch, with no
# contraction of its arithmetic into fused multiply-adds, which clang does
# by default where the processor has them (e.g., on arm64) and with which
# DAQP finds infeasible some degenerate problems that are not
install_daqp() {
  local ver=${version:-$(dep_version daqp)}
  echo "Installing or updating DAQP..."
  if follow https://github.com/darnstrom/daqp.git "$prefix" \
            "v${ver}"; then
    cd "$prefix"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DCMAKE_C_FLAGS="${CFLAGS:-} -ffp-contract=off"
    ld_register "${prefix}/lib" daqp
  else
    echo "DAQP already at ${ver}."
  fi
  env_out DAQP_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# qpOASES from its release, as a shared library (a static one in MSYS2,
# where its CMakeLists.txt refuses the shared one) whose replacements
# of the BLAS and LAPACK routines it uses are renamed
# (QPOASES_AVOID_LA_NAMING_CONFLICTS), so that they do not take the place
# of the BLAS and LAPACK of the other libraries; its CMakeLists.txt asks
# for a CMake older than 3.5, which CMake 4 refuses unless told otherwise
install_qpoases() {
  local ver=${version:-$(dep_version qpoases)} shared=ON
  [ "$os" = "MSYS2" ] && shared=OFF
  echo "Installing or updating qpOASES..."
  if follow https://github.com/coin-or/qpOASES.git "$prefix" \
            "releases/${ver}"; then
    cd "$prefix"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS="$shared" \
                  -DQPOASES_BUILD_EXAMPLES=OFF \
                  -DQPOASES_AVOID_LA_NAMING_CONFLICTS=ON \
                  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
                  -DCMAKE_INSTALL_PREFIX="$prefix"
    ld_register "${prefix}/lib" qpoases
  else
    echo "qpOASES already at ${ver}."
  fi
  env_out qpOASES_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# ProxSuite (ProxQP) is header-only: it is configured from its release,
# without the SIMD vectorization that would need Simde and the serialization
# that would need cereal, and only its headers and its CMake configuration
# are installed
install_proxsuite() {
  local ver=${version:-$(dep_version proxsuite)}
  echo "Installing or updating ProxSuite..."
  if follow https://github.com/Simple-Robotics/proxsuite.git "$prefix" \
            "v${ver}"; then
    cd "$prefix"
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
          "${tc_args[@]+"${tc_args[@]}"}" \
          -DCMAKE_INSTALL_PREFIX="$prefix" \
          -DBUILD_WITH_VECTORIZATION_SUPPORT=OFF -DBUILD_TESTING=OFF \
          -DBUILD_PYTHON_INTERFACE=OFF -DBUILD_DOCUMENTATION=OFF \
          -DPROXSUITE_BUILD_WITH_SERIALIZATION=OFF
    cmake --install build
  else
    echo "ProxSuite already at ${ver}."
  fi
  env_out proxsuite_ROOT "$prefix"
}

# PIQP from its release, with its C++ interface alone (the compiled
# library of its common templates and its headers), without the C, Python
# and Matlab interfaces, the tests and the benchmarks
install_piqp() {
  local ver=${version:-$(dep_version piqp)}
  echo "Installing or updating PIQP..."
  if follow https://github.com/PREDICT-EPFL/piqp.git "$prefix" \
            "v${ver}"; then
    cd "$prefix"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DBUILD_C_INTERFACE=OFF -DBUILD_PYTHON_INTERFACE=OFF \
                  -DBUILD_MATLAB_INTERFACE=OFF -DBUILD_TESTS=OFF \
                  -DBUILD_EXAMPLES=OFF -DBUILD_BENCHMARKS=OFF
    ld_register "${prefix}/lib" piqp
  else
    echo "PIQP already at ${ver}."
  fi
  env_out piqp_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# OSQP from its release, with its builtin linear algebra and in
# double precision, without the demo and the unit tests; the version is
# given to its CMake, which otherwise writes 0.0.0 in it
install_osqp() {
  local ver=${version:-$(dep_version osqp)}
  local tag
  echo "Installing or updating OSQP..."
  if follow https://github.com/osqp/osqp.git "$prefix" \
            "v${ver}"; then
    cd "$prefix"
    tag=$(git describe --tags --exact-match)
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DOSQP_VERSION="${tag#v}" -DOSQP_ALGEBRA_BACKEND=builtin \
                  -DOSQP_BUILD_DEMO_EXE=OFF -DOSQP_BUILD_UNITTESTS=OFF
    ld_register "${prefix}/lib" osqp
  else
    echo "OSQP already at ${ver}."
  fi
  env_out osqp_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# qpmad is header-only: it is configured from its release, and only
# its headers and its CMake configuration are installed
install_qpmad() {
  local ver=${version:-$(dep_version qpmad)}
  echo "Installing or updating qpmad..."
  if follow https://github.com/asherikov/qpmad.git "$prefix" \
            "${ver}"; then
    cd "$prefix"
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
          "${tc_args[@]+"${tc_args[@]}"}" \
          -DCMAKE_INSTALL_PREFIX="$prefix"
    cmake --install build
  else
    echo "qpmad already at ${ver}."
  fi
  env_out qpmad_ROOT "$prefix"
}

# HPIPM and BLASFEO, the linear algebra it is built on, from their
# releases, cloned into blasfeo-src and hpipm-src of the prefix and
# installed in it; BLASFEO is built for a generic processor, so that the
# installation (e.g., the image of the CI) also runs on a processor other
# than the one it was built on, and the library of HPIPM finds that of
# BLASFEO next to it by its run-time path
install_hpipm() {
  local ver=${version:-$(dep_version hpipm)} blasfeo
  blasfeo=$(dep_version blasfeo)
  local blasfeo_new=0 origin='$ORIGIN'
  if [ "$os" = "Darwin" ]; then
    origin=@loader_path
  fi
  echo "Installing or updating HPIPM..."
  if follow https://github.com/giaf/blasfeo.git "${prefix}/blasfeo-src" \
            "${blasfeo}"; then
    cd "${prefix}/blasfeo-src"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DTARGET=GENERIC -DBLASFEO_EXAMPLES=OFF \
                  -DBUILD_SHARED_LIBS=ON
    blasfeo_new=1
  fi
  # HPIPM is built again also when BLASFEO, which it is built on, changed
  if follow https://github.com/giaf/hpipm.git "${prefix}/hpipm-src" \
            "${ver}" || [ "$blasfeo_new" -eq 1 ]; then
    cd "${prefix}/hpipm-src"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DTARGET=GENERIC -DBLASFEO_PATH="$prefix" \
                  -DHPIPM_TESTING=OFF -DBUILD_SHARED_LIBS=ON \
                  -DCMAKE_INSTALL_RPATH="$origin"
    ld_register "${prefix}/lib" hpipm
  else
    echo "HPIPM already at ${ver}."
  fi
  env_out HPIPM_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# Build PERMON, whose clone is in permon-src of the prefix, and PETSc, which
# it is built on, into the prefix: PETSc of the version that the release of
# PERMON follows (the major and minor numbers of its tag), from the tarball
# of its release in petsc [see install_permon], sequential (without MPI and
# Fortran, with the BLAS and LAPACK that PETSc downloads, so that no system
# library is needed), built again only when that version changes; PERMON has
# no install target, hence its headers and its library are copied next to
# those of PETSc
build_permon() {
  local tag minor
  local snapshots=https://web.cels.anl.gov/projects/petsc/download
  tag=$(git -C "${prefix}/permon-src" describe --tags --exact-match)
  minor=$(echo "$tag" | sed -E 's/^v([0-9]+\.[0-9]+)\..*/\1/')
  if [ "${petsc%.*}" != "$minor" ]; then
    echo "PERMON ${tag} follows PETSc ${minor}, not PETSc ${petsc}" >&2
    return 1
  fi
  if [ "$(cat "${prefix}/.smspp-petsc-version" 2>/dev/null)" != "$petsc" ]
  then
    cd "$prefix"
    curl -fsSL -o "petsc-${petsc}.tar.gz" \
         "${snapshots}/release-snapshots/petsc-${petsc}.tar.gz"
    rm -rf "petsc-${petsc}"
    tar xzf "petsc-${petsc}.tar.gz"
    cd "petsc-${petsc}"
    ./configure --prefix="$prefix" PETSC_ARCH=arch-smspp --with-mpi=0 \
      --with-fc=0 --with-debugging=0 --with-shared-libraries=1 --with-x=0 \
      --download-f2cblaslapack COPTFLAGS=-O2 CXXOPTFLAGS=-O2
    make PETSC_DIR="$PWD" PETSC_ARCH=arch-smspp MAKE_NP="$jobs" all
    make PETSC_DIR="$PWD" PETSC_ARCH=arch-smspp install
    cd "$prefix"
    rm -rf "petsc-${petsc}" "petsc-${petsc}.tar.gz"
    echo "$petsc" > "${prefix}/.smspp-petsc-version"
  fi
  cd "${prefix}/permon-src"
  make PETSC_DIR="$prefix" PETSC_ARCH= PERMON_DIR="$PWD" -j "$jobs"
  cp -a include/. "${prefix}/include/"
  cp -a lib/libpermon.* "${prefix}/lib/"
}

# PERMON, whose QP solvers PERMONMILPSolver uses, from its release,
# with PETSc [see build_permon]; the library of PERMON finds that of PETSc
# in the same directory
install_permon() {
  local ver=${version:-$(dep_version permon)} petsc
  petsc=$(DEP_CAP="${ver%.*}" dep_version petsc)
  local lib=libpermon.so
  if [ "$os" = "Darwin" ]; then
    lib=libpermon.dylib
  fi
  echo "Installing or updating PERMON..."
  mkdir -p "$prefix"
  if follow https://github.com/permon/permon.git "${prefix}/permon-src" \
            "v${ver}" ||
     [ ! -f "${prefix}/lib/${lib}" ]; then
    build_permon
    ld_register "${prefix}/lib" permon
  else
    echo "PERMON already at ${ver}."
  fi
  env_out PERMON_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# quadprog has no library of its own: its C sources are compiled from its
# release into one, which exports only the function that is called,
# since the others have names (dot, axpy, ...) that other libraries export.
# It is under the GPL, hence a MILPSolver built with it is too
install_quadprog() {
  local ver=${version:-$(dep_version quadprog)}
  local sources=( quadprog/solve.QP.c quadprog/linear-algebra.c
                  quadprog/qr-update.c )
  echo "Installing or updating quadprog..."
  if follow https://github.com/quadprog/quadprog.git "$prefix" \
            "v${ver}"; then
    cd "$prefix"
    mkdir -p lib
    if [ "$os" = "Darwin" ]; then
      cc -O2 -fPIC -dynamiclib -Wl,-exported_symbol,_qpgen2_ \
         -install_name "${prefix}/lib/libquadprog.dylib" \
         -o lib/libquadprog.dylib "${sources[@]}"
    elif [ "$os" = "MSYS2" ]; then
      # a DLL, and the import library by which the linker takes it
      "$(tc_field "$toolchain" cc)" -O2 -shared -o lib/quadprog.dll \
         -Wl,--out-implib,lib/libquadprog.dll.a "${sources[@]}"
    else
      echo "{ global: qpgen2_; local: *; };" > lib/quadprog.map
      cc -O2 -fPIC -shared -Wl,--version-script=lib/quadprog.map \
         -o lib/libquadprog.so "${sources[@]}" -lm
      ld_register "${prefix}/lib" quadprog
    fi
  else
    echo "quadprog already at ${ver}."
  fi
  env_out quadprog_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# The C interface of Clarabel (Clarabel.cpp) at its release, whose
# library is built by cargo from the Rust solver it carries as a submodule,
# with the cargo of the manager of the toolchain (Rust on macOS), where
# none is there; its CMake installs nothing, hence the headers are taken
# from its include directory and the library is copied into its lib
# directory, on macOS with its own path as its install name; it is built
# with the feature faer-sparse, whose supernodal factorization runs on the
# threads that ClarabelMILPSolver gives it (the default QDLDL is
# sequential), and built again where an earlier one lacks it; the crates
# of that feature need cargo 1.85 (the edition 2024 of Rust), and where the
# cargo of the system is older (e.g., that of apt on Ubuntu 24.04) a recent
# one is installed by rustup in the .rust directory of the prefix
install_clarabel() {
  local ver=${version:-$(dep_version clarabel)}
  local features=clarabel/faer-sparse build=0 cargo=cargo v
  echo "Installing or updating Clarabel..."
  if ! command -v cargo > /dev/null 2>&1; then
    sys_install rust
  fi
  if follow https://github.com/oxfordcontrol/Clarabel.cpp.git "$prefix" \
            "v${ver}"; then
    build=1
  elif [ -w "$prefix" ] &&
       [ "$(cat "${prefix}/.smspp-features" 2>/dev/null)" != "$features" ]
  then
    build=1
  fi
  if [ "$build" -eq 1 ]; then
    v=$(cargo --version 2>/dev/null | awk '{ print $2 }')
    if [ "$(printf '%s\n' 1.85.0 "${v:-0}" | sort -V | head -n 1)" != 1.85.0 ]
    then
      export CARGO_HOME="${prefix}/.rust/cargo" \
             RUSTUP_HOME="${prefix}/.rust/rustup"
      if [ ! -x "${CARGO_HOME}/bin/cargo" ]; then
        curl -fsSL https://sh.rustup.rs |
          sh -s -- -y -q --no-modify-path --profile minimal
      fi
      cargo="${CARGO_HOME}/bin/cargo"
    fi
    cd "${prefix}/rust_wrapper"
    "$cargo" build --release --features "$features"
    echo "$features" > "${prefix}/.smspp-features"
    mkdir -p "${prefix}/lib"
    if [ "$os" = "Darwin" ]; then
      cp target/release/libclarabel_c.dylib "${prefix}/lib/"
      macos_set_install_name "${prefix}/lib/libclarabel_c.dylib" \
                             "${prefix}/lib/libclarabel_c.dylib"
    elif [ "$os" = "MSYS2" ]; then
      # the DLL, and the import library by which the linker takes it
      cp target/release/clarabel_c.dll target/release/libclarabel_c.dll.a \
         "${prefix}/lib/"
    else
      cp target/release/libclarabel_c.so "${prefix}/lib/"
      ld_register "${prefix}/lib" clarabel
    fi
  else
    echo "Clarabel already at ${ver}."
  fi
  env_out Clarabel_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# PDHCG from its release, as a shared library alone, with each device
# whose dependencies are there (PDHCG_DEVICES=AUTO): the CPU one needs
# OpenMP and an LP64 BLAS/LAPACK, on Linux OpenBLAS, which BLA_VENDOR makes
# CMake take from the system, on macOS the Accelerate framework and the
# OpenMP of LLVM (that of Homebrew), and the CUDA one the CUDA Toolkit 12.4
# or later; in MSYS2, with the rand_r of POSIX given by a header
install_pdhcg() {
  local ver=${version:-$(dep_version pdhcg)} opts=()
  echo "Installing or updating PDHCG..."
  sys_install openblas zlib
  if [ "$os" = "Darwin" ]; then
    sys_install openmp
    opts=( -DOpenMP_ROOT="$(brew --prefix libomp)" )
  else
    opts=( -DBLA_VENDOR=OpenBLAS )
  fi
  if follow https://github.com/pdhcg/PDHCG.git "$prefix" "v${ver}"; then
    cd "$prefix"
    # the rand_r of POSIX, which the C library of MSYS2 does not have, by a
    # header that every source includes first
    if [ "$os" = "MSYS2" ]; then
      printf '%s\n' '#include <stdlib.h>' \
        'static inline int rand_r( unsigned * s ) {' \
        '  *s = *s * 1103515245u + 12345u;' \
        '  return (int)( ( *s >> 16 ) & 0x7fff ); }' > rand_r.h
      opts+=( -DCMAKE_C_FLAGS="-include $(cygpath -m "${prefix}/rand_r.h")" )
    fi
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DPDHCG_DEVICES=AUTO -DPDHCG_BUILD_STATIC_LIB=OFF \
                  -DPDHCG_BUILD_SHARED_LIB=ON -DPDHCG_BUILD_PYTHON=OFF \
                  "${opts[@]}"
    ld_register "${prefix}/lib" pdhcg
  else
    echo "PDHCG already at ${ver}."
  fi
  env_out PDHCG_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# CPLEX from the installer of IBM ILOG CPLEX Optimization Studio of
# --cplex-installer, which is run unattended on Linux and in MSYS2 (that of
# Windows, whose C library the compilers of MSYS2 link by its import
# library), with its license accepted, into the prefix, and on macOS
# unpacked and run by sudo, its installation in /Applications moved to the
# prefix; an installation in the prefix is used as it is
install_cplex() {
  local arch lib=static_pic bin="" app name inst dir props
  case "${os}/$(uname -m)" in
    Linux/*) arch=x86-64_linux ;;
    Darwin/x86_64) arch=x86-64_osx ;;
    MSYS2/*) arch=x64_windows_msvc14 lib=stat_mda bin=x64_win64 ;;
    *) arch=arm64_osx ;;
  esac
  bin=${bin:-$arch}
  echo "Installing CPLEX..."
  if [ -d "${prefix}/cplex" ]; then
    echo "CPLEX already installed."
  elif [ -z "$cplex_installer" ] || [ ! -f "$cplex_installer" ]; then
    echo "No installer of CPLEX: download IBM ILOG CPLEX Optimization" \
         "Studio (e.g., through the IBM Academic Initiative) and install" \
         "it, or give its installer by --cplex-installer=<file>." >&2
    # the directories made for the prefix, which stay empty
    rmdir -p "$(dirname "$prefix")" 2> /dev/null || true
    exit 3
  elif [ "$os" = "Linux" ] || [ "$os" = "MSYS2" ]; then
    SMSPP_NEW=$prefix
    work=$(mktemp -d)
    chmod u+x "$cplex_installer"
    dir=$prefix
    props="${work}/installer.properties"
    # in MSYS2 the installer of Windows, the same InstallAnywhere, which
    # takes the paths of Windows
    if [ "$os" = "MSYS2" ]; then
      dir=$(cygpath -w "$prefix")
    fi
    printf '%s\n' INSTALLER_UI=silent LICENSE_ACCEPTED=TRUE \
           "USER_INSTALL_DIR=${dir}" > "$props"
    if [ "$os" = "MSYS2" ]; then
      props=$(cygpath -w "$props")
    fi
    # the installer leaves its javasharedresources in the directory it runs
    # in, the one removed at the exit
    ( cd "$work" && "$cplex_installer" -f "$props" )
    SMSPP_NEW=""
  else
    work=$(mktemp -d)
    sudo unzip -q "$cplex_installer" -d "$work"
    # the installer app, whose name has the version of CPLEX
    app=$(find "$work" -maxdepth 1 -name '*.app' | head -n 1)
    name=$(basename "${app%.app}")
    # the quarantine of macOS, which does not run an app that is not signed
    sudo xattr -r -d com.apple.quarantine "$app"
    sudo "${app}/Contents/MacOS/${name}"
    sudo rm -rf "$work"
    work=""
    inst=$(find /Applications -maxdepth 1 -type d -name 'CPLEX_Studio*' |
             head -n 1)
    sudo mv "$inst" "$prefix"
  fi
  ld_register "${prefix}/cplex/lib/${arch}/${lib}" cplex
  env_out CPLEX_ROOT "$prefix"
  env_out cplex_DIR "${prefix}/cplex"
  env_out LIBDIR "${prefix}/cplex/lib/${arch}/${lib}"
  env_out BINDIR "${prefix}/cplex/bin/${bin}"
}

"install_${backend}"
