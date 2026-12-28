# --------------------------------------------------------------------------- #
#    CMake find module for PDHCG                                              #
#                                                                             #
#    This module finds PDHCG include directories and libraries.               #
#    Use it by invoking find_package() with the form:                         #
#                                                                             #
#        find_package(PDHCG [REQUIRED])                                       #
#                                                                             #
#    The results are stored in the following variables:                       #
#                                                                             #
#        PDHCG_FOUND         - True if headers are found                      #
#        PDHCG_INCLUDE_DIRS  - Include directories                            #
#        PDHCG_LIBRARIES     - Libraries to be linked                         #
#                                                                             #
#    This module reads hints about search locations from variables:           #
#                                                                             #
#        PDHCG_ROOT          - Custom path to PDHCG                           #
#                                                                             #
#    The following IMPORTED target is also defined:                           #
#                                                                             #
#        PDHCG::PDHCG                                                         #
#                                                                             #
#    This find module is provided because PDHCG installs no CMake or          #
#    pkg-config file. PDHCG exposes no version number in its headers: only    #
#    0.4.0 or later is accepted, by pdhcg_get_built_devices() in pdhcg.h,     #
#    which comes with the selection of the device used here. The shared       #
#    library is preferred, since it carries its dependencies (OpenMP,         #
#    BLAS/LAPACK and, if built in, CUDA).                                     #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
include(FindPackageHandleStandardArgs)

# Drop the cached paths if one of them does not exist any more, so that
# they are all searched again from the same place
set(_PDHCG_cached PDHCG_INCLUDE_DIR PDHCG_LIBRARY)
foreach (_var ${_PDHCG_cached})
    foreach (_path ${${_var}})
        if (IS_ABSOLUTE "${_path}" AND NOT EXISTS "${_path}")
            set(_PDHCG_stale TRUE)
        endif ()
    endforeach ()
endforeach ()
if (_PDHCG_stale)
    message(STATUS "Cached PDHCG paths not found, searching again")
    foreach (_var ${_PDHCG_cached})
        unset(${_var} CACHE)
    endforeach ()
endif ()
unset(_PDHCG_cached)
unset(_PDHCG_stale)
unset(_var)
unset(_path)

# ----- Find the PDHCG include directory ------------------------------------ #
find_path(PDHCG_INCLUDE_DIR
        NAMES pdhcg.h pdhcg_types.h
        PATHS ${PDHCG_ROOT} $ENV{PDHCG_ROOT}
        PATH_SUFFIXES include
        DOC "PDHCG include directory.")

# ----- Check the version --------------------------------------------------- #
if (PDHCG_INCLUDE_DIR)
    file(STRINGS ${PDHCG_INCLUDE_DIR}/pdhcg.h _PDHCG_devices
         REGEX "pdhcg_get_built_devices")
    if (_PDHCG_devices)
        set(PDHCG_API_OK TRUE)
    else ()
        message(STATUS "PDHCG found in ${PDHCG_INCLUDE_DIR}, but older "
                "than 0.4.0")
    endif ()
    unset(_PDHCG_devices)
endif ()

# ----- Find the PDHCG library ---------------------------------------------- #
# the shared library, which brings OpenMP, BLAS and CUDA along, rather than
# the static one, which PDHCG also builds by default and which does not
find_library(PDHCG_LIBRARY
        NAMES ${CMAKE_SHARED_LIBRARY_PREFIX}pdhcg${CMAKE_SHARED_LIBRARY_SUFFIX}
              pdhcg
        PATHS ${PDHCG_ROOT} $ENV{PDHCG_ROOT}
        PATH_SUFFIXES lib lib64
        DOC "PDHCG library.")

# ----- Handle the standard arguments --------------------------------------- #
# The following macro manages the QUIET and REQUIRED options passed to
# find_package(). It also sets <PackageName>_FOUND if REQUIRED_VARS are
# set. REQUIRED_VARS should be cache entries and not output variables.
# See:
# https://cmake.org/cmake/help/latest/module/FindPackageHandleStandardArgs.html
find_package_handle_standard_args(
        PDHCG
        REQUIRED_VARS PDHCG_LIBRARY PDHCG_INCLUDE_DIR PDHCG_API_OK)

# ----- Export the target --------------------------------------------------- #
if (PDHCG_FOUND)
    set(PDHCG_INCLUDE_DIRS ${PDHCG_INCLUDE_DIR})
    set(PDHCG_LIBRARIES ${PDHCG_LIBRARY})

    if (NOT TARGET PDHCG::PDHCG)
        add_library(PDHCG::PDHCG UNKNOWN IMPORTED)
        set_target_properties(
                PDHCG::PDHCG PROPERTIES
                IMPORTED_LOCATION "${PDHCG_LIBRARY}"
                INTERFACE_INCLUDE_DIRECTORIES "${PDHCG_INCLUDE_DIR}")
    endif ()
endif ()

# Variables marked as advanced are not displayed in CMake GUIs, see:
# https://cmake.org/cmake/help/latest/command/mark_as_advanced.html
mark_as_advanced(PDHCG_INCLUDE_DIR PDHCG_LIBRARY)

# --------------------------------------------------------------------------- #
