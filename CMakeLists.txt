# --------------------------------------------------------------------------- #
#    Main CMake file for SMS++ MILPSolver                                     #
#                                                                             #
#    This file allows one to build the library using CMake.                   #
#    To do so, you can use the following commands:                            #
#                                                                             #
#        $ cmake -S <source-path> -B <build-path>                             #
#        $ cmake --build <build-path>                                         #
#                                                                             #
#    The following command also installs the library in the system:           #
#                                                                             #
#        $ cmake --build <build-path> --target install                        #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
cmake_minimum_required(VERSION 3.24)
cmake_policy(VERSION 3.15)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/DeriveVersion.cmake)
smspp_derive_version(SMSPP_MODULE_VERSION)

project(MILPSolver
        VERSION ${SMSPP_MODULE_VERSION}
        DESCRIPTION "SMS++ MILPSolver module"
        HOMEPAGE_URL https://gitlab.com/smspp/milpsolver
        LANGUAGES C CXX)

# These variables make the code harder to read but easier to change.
set(modName ${PROJECT_NAME})

# C-safe form of modName for the preprocessor macros in <modName>Config.h
string(MAKE_C_IDENTIFIER "${modName}" modMacro)
set(modNamespace "SMS++")

# Find out if it's being called by the umbrella.
get_directory_property(hasParent PARENT_DIRECTORY)

# This adds the cmake directory to the module search paths,
# allowing us to use our modules.
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# ----- Settings ------------------------------------------------------------ #
# This creates an ENABLE_TESTING option (default: ON) and enables the testing
# using the ctest executable.
# See: https://cmake.org/cmake/help/latest/manual/ctest.1.html
include(CTest)

# Sets the default build type (if none was specified).
# See: https://cmake.org/cmake/help/latest/variable/CMAKE_BUILD_TYPE.html
include(BuildType)

# An option is an ON/OFF user-settable cache variable
option(MILPSolver_USE_CPLEX "Whether MILPSolver will use CPLEX or not." ON)
# CPXMILPSolver opens the library of CPLEX when it is used instead of
# linking it, and is built with no CPLEX [see CPXMILPSolverAPI.h]
option(MILPSolver_CPLEX_RUNTIME
        "Whether CPXMILPSolver opens CPLEX at run time, not linking it." OFF)
option(MILPSolver_USE_SCIP "Whether MILPSolver will use SCIP or not." ON)
option(MILPSolver_USE_GUROBI "Whether MILPSolver will use GUROBI or not." ON)
# GRBMILPSolver opens the library of Gurobi when it is used instead of
# linking it, and is built with no Gurobi [see GRBMILPSolverAPI.h]
option(MILPSolver_GUROBI_RUNTIME
        "Whether GRBMILPSolver opens Gurobi at run time, not linking it."
        OFF)
option(MILPSolver_USE_HiGHS "Whether MILPSolver will use HiGHS or not." ON)
option(MILPSolver_USE_PIPS "Whether MILPSolver will use PIPS-IPM++ or not." ON)
option(MILPSolver_USE_DAQP "Whether MILPSolver will use DAQP or not." ON)
option(MILPSolver_USE_qpOASES "Whether MILPSolver will use qpOASES or not." ON)
option(MILPSolver_USE_Clarabel
        "Whether MILPSolver will use Clarabel or not." ON)
option(MILPSolver_USE_MOSEK "Whether MILPSolver will use MOSEK or not." ON)
option(MILPSolver_USE_ProxQP "Whether MILPSolver will use ProxQP or not." ON)
option(MILPSolver_USE_PIQP "Whether MILPSolver will use PIQP or not." ON)
option(MILPSolver_USE_OSQP "Whether MILPSolver will use OSQP or not." ON)
option(MILPSolver_USE_qpmad "Whether MILPSolver will use qpmad or not." ON)
option(MILPSolver_USE_quadprog
        "Whether MILPSolver will use quadprog or not." ON)
option(MILPSolver_USE_HPIPM "Whether MILPSolver will use HPIPM or not." ON)
option(MILPSolver_USE_PERMON "Whether MILPSolver will use PERMON or not." ON)
option(MILPSolver_USE_PDHCG "Whether MILPSolver will use PDHCG or not." ON)

# A lot of debug prints
#if (CMAKE_BUILD_TYPE STREQUAL "Debug")
#    add_compile_definitions(MILPSolver_DEBUG)
#endif ()

# ----- Requirements -------------------------------------------------------- #
# If it's not being called by the umbrella, we need to
# look for the system-installed libraries.
if (NOT hasParent)
    find_package(SMS++ REQUIRED)
endif ()

# The find modules of CPLEX and Gurobi are the ones of the core [see
# SMSppModule.cmake of SMS++].
list(APPEND CMAKE_MODULE_PATH ${SMSpp_CMAKE_DIR})

if (MILPSolver_USE_CPLEX AND NOT MILPSolver_CPLEX_RUNTIME)
    # Needed for CPXMILPSolver
    find_package(CPLEX 12.8.0)
    if (NOT CPLEX_FOUND)
        set(MILPSolver_USE_CPLEX OFF)
    endif ()
endif ()

if (MILPSolver_USE_SCIP)
    # Needed for SCIPMILPSolver
    find_package(SCIP 7.0.0)
    if (NOT SCIP_FOUND)
        set(MILPSolver_USE_SCIP OFF)
    endif ()
endif ()

if (MILPSolver_USE_GUROBI AND NOT MILPSolver_GUROBI_RUNTIME)
    # Needed for GUROBIMILPSolver
    find_package(GUROBI 11.0.0)
    if (NOT GUROBI_FOUND)
        set(MILPSolver_USE_GUROBI OFF)
    endif ()
endif ()

if (MILPSolver_USE_HiGHS)
    # Needed for HiGHSMILPSolver
    # 1.8.0 is the first HiGHS whose C API has all that HiGHSMILPSolver
    # calls: the callbacks are there since 1.6.0, Highs_setSparseSolution
    # since 1.8.0
    find_package(HiGHS 1.8.0)
    if (NOT HiGHS_FOUND)
        set(MILPSolver_USE_HiGHS OFF)
    endif ()
endif ()

if (MILPSolver_USE_PIPS)
    # Needed for PIPSMILPSolver
    # PIPS-IPM++ exposes no version number, so none can be checked here
    find_package(PIPS)
    if (NOT PIPS_FOUND)
        set(MILPSolver_USE_PIPS OFF)
    endif ()
endif ()

if (MILPSolver_USE_DAQP)
    # Needed for DAQPMILPSolver
    # DAQP exposes no version number: FindDAQP accepts 0.8.2 or later only,
    # by a macro of its headers [see FindDAQP.cmake]
    find_package(DAQP)
    if (NOT DAQP_FOUND)
        set(MILPSolver_USE_DAQP OFF)
    endif ()
endif ()

if (MILPSolver_USE_qpOASES)
    # Needed for QPOASESMILPSolver
    find_package(qpOASES 3.2)
    if (NOT qpOASES_FOUND)
        set(MILPSolver_USE_qpOASES OFF)
    endif ()
endif ()

if (MILPSolver_USE_Clarabel)
    # Needed for ClarabelMILPSolver
    # Clarabel exposes no version number: FindClarabel looks for clarabel.h,
    # which Clarabel.cpp has from 0.11.1 [see FindClarabel.cmake]
    find_package(Clarabel)
    if (NOT Clarabel_FOUND)
        set(MILPSolver_USE_Clarabel OFF)
    endif ()
endif ()

if (MILPSolver_USE_MOSEK)
    # Needed for MOSEKMILPSolver
    # 12.0 is the first with the parameter names that the configurations
    # use (e.g., MSK_IPAR_SOLVE_FORM), which the parameter maps generated
    # from the headers of MOSEK 11 reject
    find_package(MOSEK 12.0)
    if (NOT MOSEK_FOUND)
        set(MILPSolver_USE_MOSEK OFF)
    endif ()
endif ()

if (MILPSolver_USE_ProxQP)
    # Needed for ProxQPMILPSolver
    # ProxSuite installs its CMake configuration, which finds Eigen (and
    # Simde, if it has been built with vectorization); proxsuite_ROOT is a
    # hint to its location. 0.4 is the first with the HessianType of dense
    # ProxQP, and its version file accepts any later 0.x
    find_package(proxsuite 0.4 CONFIG)
    if (NOT proxsuite_FOUND)
        set(MILPSolver_USE_ProxQP OFF)
    endif ()
endif ()

if (MILPSolver_USE_PIQP)
    # Needed for PIQPMILPSolver
    # PIQP installs its CMake configuration, which finds Eigen; piqp_ROOT is
    # a hint to its location. Its version file only accepts the exact
    # version, hence 0.6 (the two-sided inequalities) is checked here
    find_package(piqp CONFIG)
    if (NOT piqp_FOUND OR piqp_VERSION VERSION_LESS 0.6)
        set(MILPSolver_USE_PIQP OFF)
    endif ()
endif ()

if (MILPSolver_USE_OSQP)
    # Needed for OSQPMILPSolver
    # OSQP installs its CMake configuration; osqp_ROOT is a hint to its
    # location. Its version file says 0.0.0 unless OSQP_VERSION is given at
    # its build, hence the API of OSQP 1.0 is checked by its header
    # osqp_api_functions.h, which OSQP 0.6 does not have
    find_package(osqp CONFIG)
    if (osqp_FOUND AND TARGET osqp::osqpstatic)
        set(OSQP_TARGET osqp::osqpstatic)
    elseif (osqp_FOUND AND TARGET osqp::osqp)
        set(OSQP_TARGET osqp::osqp)
    endif ()
    if (OSQP_TARGET)
        get_target_property(OSQP_INCLUDE_DIRS ${OSQP_TARGET}
                            INTERFACE_INCLUDE_DIRECTORIES)
        find_file(OSQP_API_FUNCTIONS osqp_api_functions.h
                  PATHS ${OSQP_INCLUDE_DIRS} NO_DEFAULT_PATH)
    endif ()
    if (NOT OSQP_TARGET OR NOT OSQP_API_FUNCTIONS)
        set(MILPSolver_USE_OSQP OFF)
    endif ()
endif ()

if (MILPSolver_USE_qpmad)
    # Needed for QPMADMILPSolver
    # qpmad is header-only and installs its CMake configuration, which finds
    # Eigen; qpmad_ROOT is a hint to its location. 1.5 is the first that
    # exports the target qpmad::qpmad, and its version file accepts any 1.x
    find_package(qpmad 1.5 CONFIG)
    if (NOT qpmad_FOUND)
        set(MILPSolver_USE_qpmad OFF)
    endif ()
endif ()

if (MILPSolver_USE_quadprog)
    # Needed for QuadProgMILPSolver
    # quadprog is under the GPL, hence a MILPSolver built with it is too; it
    # has no version number, and its qpgen2_ has not changed for decades
    find_package(quadprog)
    if (NOT quadprog_FOUND)
        set(MILPSolver_USE_quadprog OFF)
    endif ()
endif ()

if (MILPSolver_USE_HPIPM)
    # Needed for HPIPMMILPSolver
    # HPIPM exposes no version number: FindHPIPM accepts 0.1.2 or later
    # only, by the masks of the bounds in its headers, and finds BLASFEO too
    # [see FindHPIPM.cmake]
    find_package(HPIPM)
    if (NOT HPIPM_FOUND)
        set(MILPSolver_USE_HPIPM OFF)
    endif ()
endif ()

if (MILPSolver_USE_PERMON)
    # Needed for PERMONMILPSolver
    # PERMON installs no CMake or pkg-config file: FindPERMON finds it in
    # PERMON_ROOT, and PETSc (3.22 or later) by its pkg-config file in
    # PETSC_DIR [see FindPERMON.cmake]
    find_package(PERMON)
    if (NOT PERMON_FOUND)
        set(MILPSolver_USE_PERMON OFF)
    endif ()
endif ()

if (MILPSolver_USE_PDHCG)
    # Needed for PDHCGMILPSolver
    # PDHCG installs no CMake or pkg-config file: FindPDHCG finds it in
    # PDHCG_ROOT, and accepts 0.4.0 or later only, by the device of the
    # parameters in its header pdhcg_types.h [see FindPDHCG.cmake]
    find_package(PDHCG)
    if (NOT PDHCG_FOUND)
        set(MILPSolver_USE_PDHCG OFF)
    endif ()
endif ()

# ----- Subdirectories ------------------------------------------------------ #
add_subdirectory(tools)

# ----- Configuration header ------------------------------------------------ #
# This will generate a *Config.h header in the build directory.
configure_file(cmake/${modName}Config.h.in ${modName}Config.h)

# ----- RPATH --------------------------------------------------------------- #
# The installed libraries and executables look for the libraries of the same
# installation relative to their own location, so that the installed tree can
# be moved as a whole [see SMSppModule.cmake of SMS++].
include(GNUInstallDirs)
smspp_install_rpath()

# ----- Library ------------------------------------------------------------- #
# With the BUILD_SHARED_LIBS variable we can specify if the library will
# be STATIC or SHARED, so no reason to do it now.
add_library(${modName})
target_compile_features(${modName} PUBLIC cxx_std_20)

# The name of the shared library carries the version of its binary interface,
# which any minor release may change while the major version is 0, and then
# any major release.
if (PROJECT_VERSION_MAJOR EQUAL 0)
    set(soVersion ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR})
else ()
    set(soVersion ${PROJECT_VERSION_MAJOR})
endif ()
set_target_properties(${modName} PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION ${soVersion})

# The classes of the module register themselves in the factory from a static
# initialiser, and a linker that drops what looks unused takes the
# registration away with it: whoever links the target calls the function
# that forces the module in [see SMSppModule.cmake of SMS++].
smspp_keep_module(${modName})

# Ensure that the executables from /tools are run before adding the /include
# directory to generate the necessary *_defs.h and *_maps.h files of the
# correct solver version installed on the system, if they are not already
# present
add_dependencies(${modName} generate_headers)

# When adding source files with target_sources(), PRIVATE means that the files
# should only be added to this library, whereas PUBLIC means they should be
# added to this library and to any target that links to it.
# INTERFACE can be used for sources that should not be added to this library
# but should be added to anything that links to it.
# Note: do not GLOB files here.
target_sources(${modName} PRIVATE src/MILPSolver.cpp)

# FASTQPAMILPSolver, FASTQPARelaxationSolver and MILPRelaxationSolver need
# no external solver, hence they are always built
target_sources(${modName} PRIVATE src/FASTQPAMILPSolver.cpp
                                  src/FASTQPARelaxationSolver.cpp
                                  src/MILPRelaxationSolver.cpp)

# When using target_include_directories(), PUBLIC means that any targets
# that link to this target also need that include directory.
# Other options are PRIVATE (only affect the current target, not dependencies),
# and INTERFACE (only needed for dependencies).

# Different INSTALL_INTERFACE and BUILD_INTERFACE paths are used when
# generating the target import file (***Targets.cmake).
# This means that if a target finds this library in its build directory
# will look into the BUILD_INTERFACE path for its headers, if it finds it
# installed in the system will look into the INSTALL_INTERFACE path.
target_include_directories(
        ${modName} PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
        $<INSTALL_INTERFACE:include/${modNamespace}>)

# When linking other targets to the library with target_link_libraries(),
# PRIVATE means that the libraries will be linked only to this library,
# PUBLIC means they will be linked also to the targets that depend on this
# library, INTERFACE means they will be linked only to the targets that depend
# on this library.
target_link_libraries(${modName} PUBLIC ${modNamespace}::SMS++)

# ----- Backends ------------------------------------------------------------ #
# With the shared libraries each backend is a plugin of its own, linked to
# the library and to its solver only, which a program loads when it asks the
# factory for it, so that a program built with no solver runs with those
# that are there; with the static ones the backend is in the library [see
# smspp_backend() in SMSppModule.cmake of SMS++]. The macro gives in _bk the
# target that the backend goes in.
macro(milpsolver_backend name)
    smspp_backend(${modName} ${name} _bk)
endmacro()

if (MILPSolver_USE_CPLEX AND MILPSolver_CPLEX_RUNTIME)
    message(STATUS "MILPSolver: configuring CPXMILPSolver, which opens "
            "CPLEX at run time")
    milpsolver_backend(CPXMILPSolver)
    target_sources(${_bk} PRIVATE src/CPXMILPSolver.cpp
                                  src/CPXMILPSolverAPI.cpp)
    target_compile_definitions(${_bk} PUBLIC MILPSolver_CPLEX_RUNTIME=1)
elseif (MILPSolver_USE_CPLEX)
    message(STATUS "MILPSolver: CPLEX found, configuring CPXMILPSolver")
    milpsolver_backend(CPXMILPSolver)
    target_sources(${_bk} PRIVATE src/CPXMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC CPLEX::Cplex)
endif ()

if (MILPSolver_USE_SCIP)
    message(STATUS "MILPSolver: SCIP found, configuring SCIPMILPSolver")
    milpsolver_backend(SCIPMILPSolver)
    target_sources(${_bk} PRIVATE src/SCIPMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC SCIP::SCIP)
endif ()

if (MILPSolver_USE_GUROBI AND MILPSolver_GUROBI_RUNTIME)
    message(STATUS "MILPSolver: configuring GRBMILPSolver, which opens "
            "Gurobi at run time")
    milpsolver_backend(GRBMILPSolver)
    target_sources(${_bk} PRIVATE src/GRBMILPSolver.cpp
                                  src/GRBMILPSolverAPI.cpp)
    target_compile_definitions(${_bk} PUBLIC MILPSolver_GUROBI_RUNTIME=1)
elseif (MILPSolver_USE_GUROBI)
    message(STATUS "MILPSolver: GUROBI found, configuring GRBMILPSolver")
    milpsolver_backend(GRBMILPSolver)
    target_sources(${_bk} PRIVATE src/GRBMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC GUROBI::Gurobi)
endif ()

if (MILPSolver_USE_HiGHS)
    message(STATUS "MILPSolver: HiGHS found, configuring HiGHSMILPSolver")
    milpsolver_backend(HiGHSMILPSolver)
    target_sources(${_bk} PRIVATE src/HiGHSMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC HiGHS::HiGHS)
endif ()

if (MILPSolver_USE_PIPS)
    message(STATUS "MILPSolver: PIPS-IPM++ found, configuring PIPSMILPSolver")
    milpsolver_backend(PIPSMILPSolver)
    target_sources(${_bk} PRIVATE src/PIPSMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC PIPS::PIPS)
endif ()

if (MILPSolver_USE_DAQP)
    message(STATUS "MILPSolver: DAQP found, configuring DAQPMILPSolver")
    milpsolver_backend(DAQPMILPSolver)
    target_sources(${_bk} PRIVATE src/DAQPMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC DAQP::DAQP)
endif ()

if (MILPSolver_USE_qpOASES)
    message(STATUS "MILPSolver: qpOASES found, configuring QPOASESMILPSolver")
    milpsolver_backend(QPOASESMILPSolver)
    target_sources(${_bk} PRIVATE src/QPOASESMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC qpOASES::qpOASES)
endif ()

if (MILPSolver_USE_Clarabel)
    message(STATUS
            "MILPSolver: Clarabel found, configuring ClarabelMILPSolver")
    milpsolver_backend(ClarabelMILPSolver)
    target_sources(${_bk} PRIVATE src/ClarabelMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC Clarabel::Clarabel)
endif ()

if (MILPSolver_USE_MOSEK)
    message(STATUS "MILPSolver: MOSEK found, configuring MOSEKMILPSolver")
    milpsolver_backend(MOSEKMILPSolver)
    target_sources(${_bk} PRIVATE src/MOSEKMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC MOSEK::MOSEK)
    # the installed library finds libmosek64 in the directory of MOSEK, which
    # is not in the link path of the build [see FindMOSEK.cmake]
    if (MOSEK_RUNTIME_DIR)
        set_property(TARGET ${_bk} APPEND PROPERTY
                INSTALL_RPATH "${MOSEK_RUNTIME_DIR}")
    endif ()
endif ()

if (MILPSolver_USE_ProxQP)
    message(STATUS "MILPSolver: ProxQP found, configuring ProxQPMILPSolver")
    milpsolver_backend(ProxQPMILPSolver)
    target_sources(${_bk} PRIVATE src/ProxQPMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC proxsuite::proxsuite)
    # the macros of the headers of ProxQP need the standard preprocessor,
    # which MSVC gives by /Zc:preprocessor (and other compilers by default,
    # not taking the option)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("/Zc:preprocessor" MILPSolver_ZC_PREPROCESSOR)
    if (MILPSolver_ZC_PREPROCESSOR)
        set_property(SOURCE src/ProxQPMILPSolver.cpp APPEND PROPERTY
                COMPILE_OPTIONS "/Zc:preprocessor")
    endif ()
endif ()

if (MILPSolver_USE_PIQP)
    message(STATUS "MILPSolver: PIQP found, configuring PIQPMILPSolver")
    milpsolver_backend(PIQPMILPSolver)
    target_sources(${_bk} PRIVATE src/PIQPMILPSolver.cpp)
    # the compiled library of PIQP, if it has been built, otherwise its
    # header-only target. The header-only one also in a build with
    # AddressSanitizer: there Eigen no longer takes malloc() as aligned and
    # frees by its own aligned_free() what the library, built without it,
    # has allocated by malloc() (a heap-buffer-overflow at the destruction
    # of each solver of PIQP)
    include(CheckCXXSourceCompiles)
    string(TOUPPER "${CMAKE_BUILD_TYPE}" _bt)
    set(CMAKE_REQUIRED_FLAGS "${CMAKE_CXX_FLAGS_${_bt}}")
    set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
    unset(MILPSolver_PIQP_ASAN CACHE)
    check_cxx_source_compiles("
        #if defined( __has_feature )
        #if __has_feature( address_sanitizer )
        #define MILPSOLVER_ASAN
        #endif
        #endif
        #if ! ( defined( __SANITIZE_ADDRESS__ ) || defined( MILPSOLVER_ASAN ) )
        #error no AddressSanitizer
        #endif
        int f( void ) { return( 0 ); }" MILPSolver_PIQP_ASAN)
    unset(CMAKE_TRY_COMPILE_TARGET_TYPE)
    unset(CMAKE_REQUIRED_FLAGS)
    if (TARGET piqp::piqp AND NOT MILPSolver_PIQP_ASAN)
        target_link_libraries(${_bk} PUBLIC piqp::piqp)
    else ()
        target_link_libraries(${_bk} PUBLIC piqp::piqp_header_only)
    endif ()
endif ()

if (MILPSolver_USE_OSQP)
    message(STATUS "MILPSolver: OSQP found, configuring OSQPMILPSolver")
    milpsolver_backend(OSQPMILPSolver)
    target_sources(${_bk} PRIVATE src/OSQPMILPSolver.cpp)
    # the static library of OSQP, if it has been built, otherwise its shared
    # one. OSQP exports its internal functions, some of which have the name
    # of functions of other libraries (e.g., csc_copy, also in HiGHS), and
    # on Linux the first library loaded gives the function to both; hence
    # the symbols of the static library are kept local to the binary, where
    # the linker can do that
    target_link_libraries(${_bk} PUBLIC ${OSQP_TARGET})
    if (OSQP_TARGET STREQUAL "osqp::osqpstatic")
        include(CheckLinkerFlag)
        check_linker_flag(CXX "LINKER:--exclude-libs,libosqpstatic.a"
                          MILPSolver_EXCLUDE_LIBS)
        if (MILPSolver_EXCLUDE_LIBS)
            target_link_options(${_bk} PUBLIC
                                "LINKER:--exclude-libs,libosqpstatic.a")
        endif ()
    endif ()
endif ()

if (MILPSolver_USE_qpmad)
    message(STATUS "MILPSolver: qpmad found, configuring QPMADMILPSolver")
    milpsolver_backend(QPMADMILPSolver)
    target_sources(${_bk} PRIVATE src/QPMADMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC qpmad::qpmad)
endif ()

if (MILPSolver_USE_quadprog)
    message(STATUS
            "MILPSolver: quadprog found, configuring QuadProgMILPSolver")
    milpsolver_backend(QuadProgMILPSolver)
    target_sources(${_bk} PRIVATE src/QuadProgMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC quadprog::quadprog)
endif ()

if (MILPSolver_USE_HPIPM)
    message(STATUS "MILPSolver: HPIPM found, configuring HPIPMMILPSolver")
    milpsolver_backend(HPIPMMILPSolver)
    target_sources(${_bk} PRIVATE src/HPIPMMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC HPIPM::HPIPM)
endif ()

if (MILPSolver_USE_PERMON)
    message(STATUS "MILPSolver: PERMON found, configuring PERMONMILPSolver")
    milpsolver_backend(PERMONMILPSolver)
    target_sources(${_bk} PRIVATE src/PERMONMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC PERMON::PERMON)
endif ()

if (MILPSolver_USE_PDHCG)
    message(STATUS "MILPSolver: PDHCG found, configuring PDHCGMILPSolver")
    milpsolver_backend(PDHCGMILPSolver)
    target_sources(${_bk} PRIVATE src/PDHCGMILPSolver.cpp)
    target_link_libraries(${_bk} PUBLIC PDHCG::PDHCG)
endif ()

# ----- Backends built ------------------------------------------------------ #
# An option MILPSolver_USE_<X> stays ON in the cache when its library is not
# found, so that a later run finds the library once it is installed, and
# only here it is turned OFF. What is built is in the property
# MILPSolver_BACKENDS of the library, which the package exports: a module
# or a test reads it with
#   $<IN_LIST:GUROBI,$<TARGET_PROPERTY:SMS++::MILPSolver,MILPSolver_BACKENDS>>
# which is evaluated at generation, hence also from a module that the
# umbrella configures before this one; the directories that the umbrella
# adds after this one also see the options as they are here.
set(_backends CPLEX SCIP GUROBI HiGHS PIPS DAQP qpOASES Clarabel MOSEK
        ProxQP PIQP OSQP qpmad quadprog HPIPM PERMON PDHCG)
set(_built "")
foreach (backend IN LISTS _backends)
    if (MILPSolver_USE_${backend})
        list(APPEND _built ${backend})
    elseif ($CACHE{MILPSolver_USE_${backend}})
        message(STATUS "MILPSolver: ${backend} not found, "
                "MILPSolver_USE_${backend} is OFF in this build")
    endif ()
    if (hasParent)
        set(MILPSolver_USE_${backend} ${MILPSolver_USE_${backend}}
                PARENT_SCOPE)
    endif ()
endforeach ()
set_target_properties(${modName} PROPERTIES
        MILPSolver_BACKENDS "${_built}"
        EXPORT_PROPERTIES MILPSolver_BACKENDS)
message(STATUS "MILPSolver: backends built: ${_built}")
unset(_built)

# This alias is defined so that executables in this same project can use
# the library with this notation.
add_library(${modNamespace}::${modName} ALIAS ${modName})

# ----- C++20 module -------------------------------------------------------- #
# The module smspp.milpsolver (src/MILPSolver.cppm) exports the names of the
# headers and re-exports smspp; like the module smspp of the core, it is built
# when SMSpp_BUILD_MODULE is ON, which needs CMake 3.28 or later, the Ninja or
# Visual Studio generator and a compiler that scans the dependencies of the
# modules.
# Where these are missing, or a module it imports is not there, the option
# is turned off with a warning [see CheckModule.cmake of SMS++].
smspp_check_module(${modNamespace}::SMS++_module)
if (SMSpp_BUILD_MODULE)
    # the scan of the module dependencies, and $<LINK_ONLY> honoured also for
    # the target itself, which cmake_policy(VERSION 3.15) above leaves off
    cmake_policy(SET CMP0155 NEW)
    cmake_policy(SET CMP0131 NEW)

    add_library(${modName}_module)
    target_sources(${modName}_module PUBLIC
            FILE_SET CXX_MODULES
            BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/src
            FILES src/${modName}.cppm)
    target_compile_features(${modName}_module PUBLIC cxx_std_20)
    # the interface takes the include paths and the definitions of the
    # library, but not its compile options (e.g., the -fopenmp of a source,
    # which no header needs), so that it agrees with the module it imports;
    # the installed package takes them from the installed library, whose
    # target of this name is not there, and gives the include paths as -I
    # options, before which CMake puts no prefix of the package
    set(_inc $<TARGET_PROPERTY:${modName},INTERFACE_INCLUDE_DIRECTORIES>)
    set(_def $<TARGET_PROPERTY:${modName},INTERFACE_COMPILE_DEFINITIONS>)
    target_include_directories(${modName}_module PRIVATE
            $<BUILD_INTERFACE:${_inc}>)
    target_compile_definitions(${modName}_module PRIVATE
            $<BUILD_INTERFACE:${_def}>)
    set(_lib ${modNamespace}::${modName})
    set(_inc $<TARGET_PROPERTY:${_lib},INTERFACE_INCLUDE_DIRECTORIES>)
    set(_def $<TARGET_PROPERTY:${_lib},INTERFACE_COMPILE_DEFINITIONS>)
    target_compile_options(${modName}_module PRIVATE
            $<INSTALL_INTERFACE:$<LIST:TRANSFORM,${_inc},PREPEND,-I>>)
    target_compile_definitions(${modName}_module PRIVATE
            $<INSTALL_INTERFACE:${_def}>)
    unset(_lib)
    unset(_inc)
    unset(_def)
    target_link_libraries(${modName}_module PUBLIC $<LINK_ONLY:${modName}>
            ${modNamespace}::SMS++_module)
    # the interface takes the header and the names of a backend only if it
    # is there [see the #if in src/MILPSolver.cppm], and in the library: a
    # plugin is reached by the factory, or by its header and its target
    foreach (backend IN LISTS _backends)
        if (MILPSolver_USE_${backend} AND NOT BUILD_SHARED_LIBS)
            target_compile_definitions(${modName}_module PRIVATE
                    MILPSolver_MODULE_${backend})
        endif ()
    endforeach ()
    add_library(${modNamespace}::${modName}_module ALIAS ${modName}_module)
endif ()

# ----- Subdirectories ------------------------------------------------------ #
if (BUILD_TESTING)
    add_subdirectory(test)
endif ()

# ----- Install instructions ------------------------------------------------ #
# The following commands are used when installing the library
# and its CMake configuration files on the system.
# They are not required for local builds (see below).

include(GNUInstallDirs)

# Install the library
install(TARGETS ${modName}
        EXPORT ${modName}Targets
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} # .dll
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} # .so .dylib
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}) # .lib

# Install the module, whose interface is compiled again by each importer
if (SMSpp_BUILD_MODULE)
    install(TARGETS ${modName}_module
            EXPORT ${modName}Targets
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
            ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
            FILE_SET CXX_MODULES
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}/modules)
endif ()

# Install the headers
install(FILES
        ${CMAKE_CURRENT_SOURCE_DIR}/include/MILPSolver.h
        ${CMAKE_CURRENT_SOURCE_DIR}/include/FASTQPAMILPSolver.h
        ${CMAKE_CURRENT_SOURCE_DIR}/include/FASTQPARelaxationSolver.h
        ${CMAKE_CURRENT_SOURCE_DIR}/include/MILPRelaxationSolver.h
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace})

if (MILPSolver_USE_CPLEX)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "CPX*")
endif ()

if (MILPSolver_USE_SCIP)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "SCIP*")
endif ()

if (MILPSolver_USE_GUROBI)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "GRB*")
endif ()

if (MILPSolver_USE_HiGHS)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "HiGHS*")
endif ()

if (MILPSolver_USE_PIPS)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "PIPS*")
endif ()

if (MILPSolver_USE_DAQP)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "DAQP*")
endif ()

if (MILPSolver_USE_qpOASES)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "QPOASES*")
endif ()

if (MILPSolver_USE_Clarabel)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "Clarabel*")
endif ()

if (MILPSolver_USE_MOSEK)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "MOSEK*")
endif ()

if (MILPSolver_USE_ProxQP)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "ProxQP*")
endif ()

if (MILPSolver_USE_PIQP)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "PIQP*")
endif ()

if (MILPSolver_USE_OSQP)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "OSQP*")
endif ()

if (MILPSolver_USE_qpmad)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "QPMAD*")
endif ()

if (MILPSolver_USE_quadprog)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "QuadProg*")
endif ()

if (MILPSolver_USE_HPIPM)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "HPIPM*")
endif ()

if (MILPSolver_USE_PERMON)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "PERMON*")
endif ()

if (MILPSolver_USE_PDHCG)
    install(DIRECTORY include/
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}
            FILES_MATCHING PATTERN "PDHCG*")
endif ()

# Install the auto-generated configuration header (see above).
install(FILES ${PROJECT_BINARY_DIR}/${modName}Config.h
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace})

# (Generate and) install the target import file, that allows other
# CMake projects to import the target.
install(EXPORT ${modName}Targets
        NAMESPACE ${modNamespace}::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Generate the package version file, that allows other
# CMake projects to know the version.
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}ConfigVersion.cmake
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY AnyNewerVersion)

# Generate the package configuration file, that allows other
# CMake projects to find the library with find_package().
configure_package_config_file(
        ${CMAKE_CURRENT_LIST_DIR}/cmake/${modName}Config.cmake.in
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}Config.cmake
        INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Install the package version and configuration files.
install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}Config.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}ConfigVersion.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Shipping custom find modules should not be encouraged because third
# party developers should provide for them.
file(GLOB findMods ${CMAKE_CURRENT_LIST_DIR}/cmake/Find*)
install(FILES ${findMods}
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Install the README and LICENSE files.
install(FILES
        ${CMAKE_CURRENT_LIST_DIR}/README.md
        ${CMAKE_CURRENT_LIST_DIR}/LICENSE
        DESTINATION ${CMAKE_INSTALL_DATADIR}/${modName})

# ----- Add the build tree to RPATH------------------------------------------ #
# Add the binary directory to RPATH, so executables that use
# dynamic loading will look into it.
if (hasParent)
    set(SMSPP_BUILD_RPATH
            "${SMSPP_BUILD_RPATH};${CMAKE_CURRENT_BINARY_DIR}"
            PARENT_SCOPE)
endif ()

# ----- Packaging support --------------------------------------------------- #
# The following commands allow one to build a proper package using CPack.
# See: https://cmake.org/cmake/help/latest/manual/cpack.1.html

# Using this with the umbrella project is too messy.
if (NOT hasParent)
    set(CPACK_PACKAGE_VENDOR "SMS++ Team")
    set(CPACK_PACKAGE_CONTACT "Donato Meoli")
    set(CPACK_PACKAGE_DESCRIPTION_SUMMARY ${PROJECT_DESCRIPTION})
    set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_LIST_DIR}/LICENSE")
    set(CPACK_RESOURCE_FILE_README "${CMAKE_CURRENT_LIST_DIR}/README.md")
    set(CPACK_SOURCE_IGNORE_FILES
            \\\\.git/
            \\\\.gitignore$
            \\\\.gitattributes$)
    include(CPack)
endif ()

# --------------------------------------------------------------------------- #
# Remove from the search paths the cmake directory we added at the beginning.
list(REMOVE_AT CMAKE_MODULE_PATH -1 -2)

# --------------------------------------------------------------------------- #
