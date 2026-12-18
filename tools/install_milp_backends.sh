#!/bin/bash
# --------------------------------------------------------------------------- #
#    Install the backends of MILPSolver                                       #
#                                                                             #
#    The :MILPSolver of MILPSolver wrap MILP and QP solvers [see the README]. #
#    This script installs the open-source ones, MOSEK and Gurobi, one per     #
#    call, chosen by --backend, under a prefix ($HOME/<dir> by default, <dir> #
#    the directory below); it is idempotent, and it never asks for root:      #
#                                                                             #
#        ./install_milp_backends.sh --backend=<name> [--prefix=<dir>]         #
#                                   [--version=<ver>] [--jobs=<n>]            #
#                                   [--system] [--env-file=<file>]            #
#                                                                             #
#    The backends, with their <dir> and the variable of their prefix, are:    #
#                                                                             #
#        highs      HiGHS       HiGHS_ROOT      head of its branch, with HiPO #
#        scip       scip        SCIP_ROOT       archive 9.2.1, with PaPILO    #
#        mosek      mosek       MOSEK_ROOT      tools of the latest 12.0.x    #
#        gurobi     gurobi      GUROBI_ROOT     archive 13.0.1                #
#        pips       pips-ipmpp  PIPS_ROOT       head of its branch, Linux     #
#        daqp       daqp        DAQP_ROOT       latest release                #
#        qpoases    qpOASES     qpOASES_ROOT    latest release                #
#        proxsuite  proxsuite   proxsuite_ROOT  latest release, headers       #
#        piqp       piqp        piqp_ROOT       latest release                #
#        osqp       osqp        osqp_ROOT       latest release                #
#        qpmad      qpmad       qpmad_ROOT      latest release, headers       #
#        hpipm      hpipm       HPIPM_ROOT      latest release, with BLASFEO  #
#        permon     permon      PERMON_ROOT     latest release, with PETSc    #
#        quadprog   quadprog    quadprog_ROOT   latest release, under the GPL #
#        clarabel   clarabel    Clarabel_ROOT   latest release, by cargo      #
#        pdhcg      pdhcg       PDHCG_ROOT      latest release, CPU and CUDA  #
#                                                                             #
#    A backend that follows a repository is built again only when the clone   #
#    has moved, and SCIP, MOSEK and Gurobi, unpacked from an archive, are     #
#    installed again when their version (--version, else the one above)       #
#    changes; the license of MOSEK and Gurobi is left to the user. With       #
#    --system (when run as root on Linux) it installs by apt the packages     #
#    that a backend needs (OpenBLAS for HiGHS, gfortran and TBB for SCIP, MPI #
#    and MUMPS for PIPS-IPM++, bzip2 for MOSEK, cargo for Clarabel, OpenBLAS  #
#    and zlib for PDHCG) and registers the libraries with ldconfig; on macOS  #
#    it takes them from Homebrew. It accepts the arguments common to the      #
#    installers of the modules of SMS++, and exits with 0 when the backend is #
#    there, 1 on failure, 2 on a wrong argument, and 3 where the backend is   #
#    not installed (PIPS-IPM++ out of Linux, MOSEK on macOS x86_64, any of    #
#    them out of Linux and macOS). It writes into the --env-file the variable #
#    of the prefix, the directory of the libraries (LIBDIR, not for the       #
#    headers-only ProxSuite and qpmad and for PIPS-IPM++, used from its build #
#    tree) and the one of the programs of HiGHS, SCIP, MOSEK and Gurobi       #
#    (BINDIR).                                                                #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
set -Eeuo pipefail

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.sh of the modules of SMS++, as the CI of  #
# the umbrella checks: the version marker, the set-aside of an installation   #
# replaced, and the clone that follows a repository.                          #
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

# Clone the repository $1 into $2, or bring the clone up to date, and say
# whether there is something new to build (0) or not (1): with a pattern $3
# (an extended regular expression) the clone goes to the latest tag that
# matches it, otherwise it follows its branch
git_latest() {
  local url=$1 dir=$2 pattern=${3:-} fresh=0 before after tag
  read_only "$dir" && return 1
  if [ ! -d "$dir/.git" ]; then
    SMSPP_NEW=$dir
    git clone -q "$url" "$dir"
    fresh=1
  fi
  before=$(git -C "$dir" rev-parse HEAD)
  if [ -n "$pattern" ]; then
    git -C "$dir" fetch -q --tags --force origin
    tag=$(git -C "$dir" tag --sort=-v:refname | grep -E "$pattern" | head -1)
    [ -n "$tag" ] && git -C "$dir" checkout -q "$tag"
  elif [ "$fresh" -eq 0 ]; then
    git -C "$dir" pull -q --ff-only
  fi
  git -C "$dir" submodule update -q --init --recursive
  after=$(git -C "$dir" rev-parse HEAD)
  SMSPP_NEW=""
  [ "$fresh" -eq 1 ] || [ "$before" != "$after" ]
}

# The common arguments of every installer, in $prefix, $version, $jobs,
# $system, $env_file and $backend, the others left in the array rest; an
# unknown one is left to the installer, which exits with 2
prefix="" version="" jobs="" system=0 env_file="" backend=""
rest=()
for arg in "$@"; do
  case "$arg" in
    --prefix=*) prefix="${arg#*=}" ;;
    --version=*) version="${arg#*=}" ;;
    --jobs=*) jobs="${arg#*=}" ;;
    --system) system=1 ;;
    --env-file=*) env_file="${arg#*=}" ;;
    --backend=*) backend="${arg#*=}" ;;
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
# ----- END smspp installer helpers ----------------------------------------- #

if [ "${#rest[@]}" -gt 0 ]; then
  echo "unknown argument: ${rest[0]}" >&2
  exit 2
fi
os=$(uname)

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
  "") echo "no --backend given" >&2; exit 2 ;;
  *) echo "unknown backend: $backend" >&2; exit 2 ;;
esac
if [ "$os" != "Linux" ] && [ "$os" != "Darwin" ]; then
  echo "No backend of MILPSolver is installed on ${os}." >&2
  exit 3
fi
prefix=${prefix:-$HOME/$dir}
prefix=${prefix%/}
mkdir -p "$(dirname "$prefix")"

# the directory where an archive is unpacked, removed at the exit
work=""
trap '[ -z "$work" ] || rm -rf "$work"' EXIT

# Install the packages $@ by apt, with --system
apt_install() {
  if [ "$system" -eq 1 ]; then
    apt-get install -y -q "$@"
  fi
}

# Register the libraries in the directory $1 with the dynamic linker under
# the name $2, on Linux with --system
ld_register() {
  if [ "$os" = "Linux" ] && [ "$system" -eq 1 ]; then
    echo "$1" > "/etc/ld.so.conf.d/$2.conf"
    ldconfig
  fi
}

# git_latest, with a new clone left as what an error removes [see
# smspp_restore] until this run ends, so that a build of it that fails is
# made again by the next run
follow() {
  local keep=$SMSPP_NEW fresh=0 rc=0
  [ -d "$2/.git" ] || fresh=1
  git_latest "$@" || rc=$?
  SMSPP_NEW=$keep
  if [ "$fresh" -eq 1 ]; then
    SMSPP_NEW=$2
  fi
  return "$rc"
}

# A repository built with its CMake into the prefix, from the clone in it
cmake_install() {
  cmake -S . -B build "$@"
  cmake --build build -j "$jobs"
  cmake --install build
}

# HiGHS follows its branch. HIPO=ON builds the HiPO interior point solver
# (HiGHS >= 1.14), the only solver of HiGHS that handles convex QPs
# reliably, which needs a BLAS: on Linux OpenBLAS, which BLA_VENDOR makes
# CMake take from the system (the OpenBLASConfig.cmake of Ubuntu gives a
# lib/libopenblas.so that does not exist), on macOS the Accelerate
# framework, which needs nothing
install_highs() {
  local blas=()
  echo "Installing or updating HiGHS..."
  if [ "$os" = "Linux" ]; then
    apt_install libopenblas-dev
    blas=( -DBLA_VENDOR=OpenBLAS )
  fi
  if follow https://github.com/ERGO-Code/HiGHS.git "$prefix"; then
    cd "$prefix"
    cmake_install -DFAST_BUILD=ON -DHIPO=ON "${blas[@]+"${blas[@]}"}" \
                  -DCMAKE_INSTALL_PREFIX="$prefix"
    ld_register "${prefix}/lib" highs
  else
    echo "HiGHS already up to date."
  fi
  env_out HiGHS_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
  env_out BINDIR "${prefix}/bin"
}

# SCIP from the archive of its sources, built with PaPILO (cloned into it),
# TBB and OpenMP; gfortran and TBB come from apt on Linux, gcc and TBB from
# Homebrew on macOS
install_scip() {
  local release="scip-${version:-9.2.1}"
  echo "Installing or updating SCIP..."
  if version_differs "$prefix" "$release"; then
    set_aside "$prefix"
    if [ "$os" = "Linux" ]; then
      apt_install gfortran libtbb-dev
    else
      brew install gcc tbb
    fi
    work=$(mktemp -d)
    curl -fL -o "${work}/${release}.tgz" \
         "https://www.scipopt.org/download/release/${release}.tgz"
    tar -xzf "${work}/${release}.tgz" -C "$work"
    mv "${work}/${release}" "$prefix"
    cd "$prefix"
    git clone https://github.com/scipopt/papilo.git
    cd papilo
    cmake_install -DCMAKE_INSTALL_PREFIX="${prefix}/papilo"
    cd "$prefix"
    cmake_install -DCMAKE_INSTALL_PREFIX="$prefix" -DAUTOBUILD=ON \
                  -DZIMPL=OFF -DPAPILO_DIR="${prefix}/papilo" -DTBB=ON \
                  -DOPENMP=ON -Wno-dev
    ld_register "${prefix}/lib" scip
    mark_version "$prefix" "$release"
  else
    echo "SCIP already at its version."
  fi
  env_out SCIP_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
  env_out BINDIR "${prefix}/bin"
}

# MOSEK from the archive of its tools, of the latest 12.0.x version, whose
# number is published next to it (12.0.0 if it cannot be read); the
# archive unpacks as mosek/<major.minor>/tools/platform/<platform>, and the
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
  if [ -z "$version" ]; then
    version=$(curl -fsSL "${url}/12.0/version" || true)
    if ! [[ "$version" =~ ^12\.0\.[0-9]+$ ]]; then
      version="12.0.0"
    fi
  fi
  if version_differs "$prefix" "$version"; then
    set_aside "$prefix"
    if [ "$os" = "Linux" ]; then
      apt_install bzip2
    fi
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
  local ver=${version:-13.0.1} platform archive home lib payload
  case "${os}/$(uname -m)" in
    Linux/aarch64) platform=armlinux64 ;;
    Linux/*) platform=linux64 ;;
    *) platform=macos_universal2 ;;
  esac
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
      lib=$(ls "${home}/lib" | grep -E '^libgurobi[0-9]+\.dylib$' | head -1)
      install_name_tool -id "${home}/lib/${lib}" "${home}/lib/${lib}"
      codesign -s - -f "${home}/lib/${lib}"
    else
      tar -xzf "${work}/${archive}" -C "$work"
      mv "${work}/gurobi${ver//./}" "$prefix"
      ld_register "${home}/lib" gurobi
    fi
    mark_version "$prefix" "$archive"
  else
    echo "Gurobi already at its version."
  fi
  echo "Gurobi needs a license (free for academic use, see"
  echo "https://www.gurobi.com/academia/academic-program-and-licenses/):"
  echo "put it in ~/gurobi.lic or point GRB_LICENSE_FILE to it."
  env_out GUROBI_ROOT "$prefix"
  env_out LIBDIR "${home}/lib"
  env_out BINDIR "${home}/bin"
}

# PIPS-IPM++ follows its branch, and it is used from its build tree, with
# no install step; the fully open-source build takes MUMPS as its inner
# linear solver, which comes from apt with MPI
install_pips() {
  if [ "$os" != "Linux" ]; then
    echo "Skipping PIPS-IPM++ (Linux only)." >&2
    exit 3
  fi
  echo "Installing or updating PIPS-IPM++..."
  apt_install libopenmpi-dev gfortran liblapack-dev libmetis-dev \
              libmumps-dev
  if follow https://gitlab.com/pips-ipmpp/pips-ipmpp.git "$prefix"; then
    cmake -S "$prefix" -B "${prefix}/build" -DCMAKE_BUILD_TYPE=Release
    cmake --build "${prefix}/build" -j "$jobs"
  else
    echo "PIPS-IPM++ already up to date."
  fi
  env_out PIPS_ROOT "$prefix"
}

# DAQP from its latest release, rather than from its development branch
install_daqp() {
  echo "Installing or updating DAQP..."
  if follow https://github.com/darnstrom/daqp.git "$prefix" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix"
    ld_register "${prefix}/lib" daqp
  else
    echo "DAQP already up to date."
  fi
  env_out DAQP_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# qpOASES from its latest release, as a shared library whose replacements
# of the BLAS and LAPACK routines it uses are renamed
# (QPOASES_AVOID_LA_NAMING_CONFLICTS), so that they do not take the place
# of the BLAS and LAPACK of the other libraries; its CMakeLists.txt asks
# for a CMake older than 3.5, which CMake 4 refuses unless told otherwise
install_qpoases() {
  echo "Installing or updating qpOASES..."
  if follow https://github.com/coin-or/qpOASES.git "$prefix" \
            '^releases/[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON \
                  -DQPOASES_BUILD_EXAMPLES=OFF \
                  -DQPOASES_AVOID_LA_NAMING_CONFLICTS=ON \
                  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
                  -DCMAKE_INSTALL_PREFIX="$prefix"
    ld_register "${prefix}/lib" qpoases
  else
    echo "qpOASES already up to date."
  fi
  env_out qpOASES_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# ProxSuite (ProxQP) is header-only: it is configured from its latest
# release, without the SIMD vectorization that would need Simde and the
# serialization that would need cereal, and only its headers and its CMake
# configuration are installed
install_proxsuite() {
  echo "Installing or updating ProxSuite..."
  if follow https://github.com/Simple-Robotics/proxsuite.git "$prefix" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
          -DCMAKE_INSTALL_PREFIX="$prefix" \
          -DBUILD_WITH_VECTORIZATION_SUPPORT=OFF -DBUILD_TESTING=OFF \
          -DBUILD_PYTHON_INTERFACE=OFF -DBUILD_DOCUMENTATION=OFF \
          -DPROXSUITE_BUILD_WITH_SERIALIZATION=OFF
    cmake --install build
  else
    echo "ProxSuite already up to date."
  fi
  env_out proxsuite_ROOT "$prefix"
}

# PIQP from its latest release, with its C++ interface alone (the compiled
# library of its common templates and its headers), without the C, Python
# and Matlab interfaces, the tests and the benchmarks
install_piqp() {
  echo "Installing or updating PIQP..."
  if follow https://github.com/PREDICT-EPFL/piqp.git "$prefix" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DBUILD_C_INTERFACE=OFF -DBUILD_PYTHON_INTERFACE=OFF \
                  -DBUILD_MATLAB_INTERFACE=OFF -DBUILD_TESTS=OFF \
                  -DBUILD_EXAMPLES=OFF -DBUILD_BENCHMARKS=OFF
    ld_register "${prefix}/lib" piqp
  else
    echo "PIQP already up to date."
  fi
  env_out piqp_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# OSQP from its latest release, with its builtin linear algebra and in
# double precision, without the demo and the unit tests; the version is
# given to its CMake, which otherwise writes 0.0.0 in it
install_osqp() {
  local tag
  echo "Installing or updating OSQP..."
  if follow https://github.com/osqp/osqp.git "$prefix" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    tag=$(git describe --tags --exact-match)
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DOSQP_VERSION="${tag#v}" -DOSQP_ALGEBRA_BACKEND=builtin \
                  -DOSQP_BUILD_DEMO_EXE=OFF -DOSQP_BUILD_UNITTESTS=OFF
    ld_register "${prefix}/lib" osqp
  else
    echo "OSQP already up to date."
  fi
  env_out osqp_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# qpmad is header-only: it is configured from its latest release, and only
# its headers and its CMake configuration are installed
install_qpmad() {
  echo "Installing or updating qpmad..."
  if follow https://github.com/asherikov/qpmad.git "$prefix" \
            '^[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
          -DCMAKE_INSTALL_PREFIX="$prefix"
    cmake --install build
  else
    echo "qpmad already up to date."
  fi
  env_out qpmad_ROOT "$prefix"
}

# HPIPM and BLASFEO, the linear algebra it is built on, from their latest
# releases, cloned into blasfeo-src and hpipm-src of the prefix and
# installed in it; BLASFEO is built for a generic processor, so that the
# installation (e.g., the image of the CI) also runs on a processor other
# than the one it was built on, and the library of HPIPM finds that of
# BLASFEO next to it by its run-time path
install_hpipm() {
  local blasfeo_new=0 origin='$ORIGIN'
  if [ "$os" = "Darwin" ]; then
    origin=@loader_path
  fi
  echo "Installing or updating HPIPM..."
  if follow https://github.com/giaf/blasfeo.git "${prefix}/blasfeo-src" \
            '^[0-9]+(\.[0-9]+)+$'; then
    cd "${prefix}/blasfeo-src"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DTARGET=GENERIC -DBLASFEO_EXAMPLES=OFF \
                  -DBUILD_SHARED_LIBS=ON
    blasfeo_new=1
  fi
  # HPIPM is built again also when BLASFEO, which it is built on, changed
  if follow https://github.com/giaf/hpipm.git "${prefix}/hpipm-src" \
            '^[0-9]+(\.[0-9]+)+$' || [ "$blasfeo_new" -eq 1 ]; then
    cd "${prefix}/hpipm-src"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DTARGET=GENERIC -DBLASFEO_PATH="$prefix" \
                  -DHPIPM_TESTING=OFF -DBUILD_SHARED_LIBS=ON \
                  -DCMAKE_INSTALL_RPATH="$origin"
    ld_register "${prefix}/lib" hpipm
  else
    echo "HPIPM already up to date."
  fi
  env_out HPIPM_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# Build PERMON, whose clone is in permon-src of the prefix, and PETSc,
# which it is built on, into the prefix: PETSc of the version that the
# release of PERMON follows (the major and minor numbers of its tag), from
# the latest tarball of that version, sequential (without MPI and Fortran,
# with the BLAS and LAPACK that PETSc downloads, so that no system library
# is needed), built again only when that version changes; PERMON has no
# install target, hence its headers and its library are copied next to
# those of PETSc
build_permon() {
  local tag minor petsc
  local snapshots=https://web.cels.anl.gov/projects/petsc/download
  tag=$(git -C "${prefix}/permon-src" describe --tags --exact-match)
  minor=$(echo "$tag" | sed -E 's/^v([0-9]+\.[0-9]+)\..*/\1/')
  petsc=$(git ls-remote --tags --refs https://gitlab.com/petsc/petsc.git \
            "v${minor}.*" | sed 's|.*/v||' | sort -V | tail -1)
  if [ -z "$petsc" ]; then
    echo "No PETSc ${minor} for PERMON ${tag}" >&2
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

# PERMON, whose QP solvers PERMONMILPSolver uses, from its latest release,
# with PETSc [see build_permon]; the library of PERMON finds that of PETSc
# in the same directory
install_permon() {
  local lib=libpermon.so
  if [ "$os" = "Darwin" ]; then
    lib=libpermon.dylib
  fi
  echo "Installing or updating PERMON..."
  mkdir -p "$prefix"
  if follow https://github.com/permon/permon.git "${prefix}/permon-src" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$' ||
     [ ! -f "${prefix}/lib/${lib}" ]; then
    build_permon
    ld_register "${prefix}/lib" permon
  else
    echo "PERMON already up to date."
  fi
  env_out PERMON_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# quadprog has no library of its own: its C sources are compiled from its
# latest release into one, which exports only the function that is called,
# since the others have names (dot, axpy, ...) that other libraries export.
# It is under the GPL, hence a MILPSolver built with it is too
install_quadprog() {
  local sources=( quadprog/solve.QP.c quadprog/linear-algebra.c
                  quadprog/qr-update.c )
  echo "Installing or updating quadprog..."
  if follow https://github.com/quadprog/quadprog.git "$prefix" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    mkdir -p lib
    if [ "$os" = "Darwin" ]; then
      cc -O2 -fPIC -dynamiclib -Wl,-exported_symbol,_qpgen2_ \
         -install_name "${prefix}/lib/libquadprog.dylib" \
         -o lib/libquadprog.dylib "${sources[@]}"
    else
      echo "{ global: qpgen2_; local: *; };" > lib/quadprog.map
      cc -O2 -fPIC -shared -Wl,--version-script=lib/quadprog.map \
         -o lib/libquadprog.so "${sources[@]}" -lm
      ld_register "${prefix}/lib" quadprog
    fi
  else
    echo "quadprog already up to date."
  fi
  env_out quadprog_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# The C interface of Clarabel (Clarabel.cpp) at its latest release, whose
# library is built by cargo from the Rust solver it carries as a submodule,
# with the cargo of apt on Linux and the Rust of Homebrew on macOS, where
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
  local features=clarabel/faer-sparse build=0 cargo=cargo v
  echo "Installing or updating Clarabel..."
  if ! command -v cargo > /dev/null 2>&1; then
    if [ "$os" = "Darwin" ]; then
      brew install rust
    else
      apt_install cargo
    fi
  fi
  if follow https://github.com/oxfordcontrol/Clarabel.cpp.git "$prefix" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$'; then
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
      install_name_tool -id "${prefix}/lib/libclarabel_c.dylib" \
                        "${prefix}/lib/libclarabel_c.dylib"
    else
      cp target/release/libclarabel_c.so "${prefix}/lib/"
      ld_register "${prefix}/lib" clarabel
    fi
  else
    echo "Clarabel already up to date."
  fi
  env_out Clarabel_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

# PDHCG from its latest release, as a shared library alone, with each
# device whose dependencies are there (PDHCG_DEVICES=AUTO): the CPU one
# needs OpenMP and an LP64 BLAS/LAPACK, on Linux OpenBLAS, which BLA_VENDOR
# makes CMake take from the system, on macOS the Accelerate framework and
# the OpenMP of Homebrew, and the CUDA one the CUDA Toolkit 12.4 or later
install_pdhcg() {
  local opts=()
  echo "Installing or updating PDHCG..."
  if [ "$os" = "Linux" ]; then
    apt_install libopenblas-dev zlib1g-dev
    opts=( -DBLA_VENDOR=OpenBLAS )
  else
    brew list libomp > /dev/null 2>&1 || brew install libomp
    opts=( -DOpenMP_ROOT="$(brew --prefix libomp)" )
  fi
  if follow https://github.com/Lhongpei/PDHCG.git "$prefix" \
            '^v[0-9]+\.[0-9]+\.[0-9]+$'; then
    cd "$prefix"
    cmake_install -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
                  -DPDHCG_DEVICES=AUTO -DPDHCG_BUILD_STATIC_LIB=OFF \
                  -DPDHCG_BUILD_SHARED_LIB=ON -DPDHCG_BUILD_PYTHON=OFF \
                  "${opts[@]}"
    ld_register "${prefix}/lib" pdhcg
  else
    echo "PDHCG already up to date."
  fi
  env_out PDHCG_ROOT "$prefix"
  env_out LIBDIR "${prefix}/lib"
}

"install_${backend}"
