# Set a default build type if none was specified
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to 'Release' as none was specified.")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release")
endif()

# By default, static library
option(BUILD_SHARED_LIBS "Build shared libraries" OFF)
option(LINALG_ENABLE_MKL_PARDISO "Build the optional oneMKL PARDISO solver" OFF)

# Export all symbols on Windows when building libraries
SET(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS TRUE)

# Utilize the GNU installation structure
include(GNUInstallDirs)

# Locate the local include directory
if(NOT DEFINED CMAKE_INSTALL_MODULEDIR)
  set(
    CMAKE_INSTALL_MODULEDIR
    "${CMAKE_INSTALL_INCLUDEDIR}"
    CACHE
    STRING
    "Directory in prefix to install generated module files"
  )
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
set(CMAKE_MODULE_PATH "${CMAKE_MODULE_PATH}" PARENT_SCOPE)

# Locate the dependencies.  This must happen before the package config file is
# generated as that file must know whether a dependency was built here.
include(FetchContent)

if(LINALG_ENABLE_MKL_PARDISO)
  if(NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
    message(FATAL_ERROR "PARDISO requires a 64-bit target.")
  endif()
  # Use the oneMKL threading layer that shares the compiler's OpenMP runtime.
  # oneMKL has no GNU threading layer on Windows, so gfortran links to the
  # single dynamic library there, which loads Intel's OpenMP runtime itself.
  if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
    set(MKL_THREADING intel_thread)
    set(MKL_LINK dynamic)
  elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND WIN32)
    set(MKL_THREADING intel_thread)
    set(MKL_LINK sdl)
  elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(MKL_THREADING gnu_thread)
    set(MKL_LINK dynamic)
  else()
    message(FATAL_ERROR
      "PARDISO requires an Intel or GNU Fortran compiler.")
  endif()
  set(MKL_INTERFACE lp64)
  find_package(MKL CONFIG REQUIRED)
  set(BLAS_FOUND TRUE)
  set(LAPACK_FOUND TRUE)
  set(BLAS_LIBRARIES MKL::MKL)
  set(LAPACK_LIBRARIES MKL::MKL)
else()
  find_package(BLAS)
  find_package(LAPACK)
endif()
find_package(arpackng QUIET)

if (NOT BLAS_FOUND OR NOT LAPACK_FOUND)
  message(STATUS "BLAS/LAPACK could not be found.  A reference version will be employed.")
  FetchContent_Declare(
      lapack
      GIT_REPOSITORY "https://github.com/Reference-LAPACK/lapack"
  )
  FetchContent_MakeAvailable(lapack)
  set(BLAS_LIBRARIES blas)
  set(LAPACK_LIBRARIES lapack)
  set(BUILD_LAPACK_BLAS TRUE)

  # ARPACK-NG performs its own REQUIRED search unless these targets already
  # exist, which would either fail or link it against a different BLAS/LAPACK
  if (NOT TARGET BLAS::BLAS)
    add_library(BLAS::BLAS INTERFACE IMPORTED GLOBAL)
    set_target_properties(BLAS::BLAS PROPERTIES
      INTERFACE_LINK_LIBRARIES ${BLAS_LIBRARIES})
  endif()
  if (NOT TARGET LAPACK::LAPACK)
    add_library(LAPACK::LAPACK INTERFACE IMPORTED GLOBAL)
    set_target_properties(LAPACK::LAPACK PROPERTIES
      INTERFACE_LINK_LIBRARIES ${LAPACK_LIBRARIES})
  endif()
else()
  set(BUILD_LAPACK_BLAS FALSE)
endif()

if(LINALG_ENABLE_MKL_PARDISO)
  if(NOT TARGET BLAS::BLAS)
    add_library(BLAS::BLAS INTERFACE IMPORTED GLOBAL)
    set_target_properties(BLAS::BLAS PROPERTIES
      INTERFACE_LINK_LIBRARIES MKL::MKL)
  endif()
  if(NOT TARGET LAPACK::LAPACK)
    add_library(LAPACK::LAPACK INTERFACE IMPORTED GLOBAL)
    set_target_properties(LAPACK::LAPACK PROPERTIES
      INTERFACE_LINK_LIBRARIES MKL::MKL)
  endif()
endif()

if (NOT arpackng_FOUND)
  message(STATUS "ARPACK could not be found.  A reference version will be employed.")
  FetchContent_Declare(
      arpack
      GIT_REPOSITORY "https://github.com/opencollab/arpack-ng.git"
  )
  FetchContent_MakeAvailable(arpack)
endif()
# Both the system package and arpack-ng itself export this target name
set(ARPACK_LIBRARIES arpack)

# oneMKL cannot see the thread teams of another OpenMP runtime, so LINALG must
# limit oneMKL's threads itself inside its own teams.
set(LINALG_BLAS_IS_MKL FALSE)
if(LINALG_ENABLE_MKL_PARDISO)
  set(LINALG_BLAS_IS_MKL TRUE)
elseif(NOT BUILD_LAPACK_BLAS)
  include(CheckFunctionExists)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_LINK_OPTIONS ${BLAS_LINKER_FLAGS})
  set(CMAKE_REQUIRED_LIBRARIES ${BLAS_LIBRARIES})
  check_function_exists(MKL_Set_Num_Threads_Local LINALG_HAVE_MKL_THREADS)
  cmake_pop_check_state()
  if(LINALG_HAVE_MKL_THREADS)
    set(LINALG_BLAS_IS_MKL TRUE)
  endif()
endif()
message(STATUS "LINALG uses oneMKL for BLAS: ${LINALG_BLAS_IS_MKL}")

set(LINALG_BLAS_IS_MKL "${LINALG_BLAS_IS_MKL}" PARENT_SCOPE)
set(BLAS_LIBRARIES "${BLAS_LIBRARIES}" PARENT_SCOPE)
set(LAPACK_LIBRARIES "${LAPACK_LIBRARIES}" PARENT_SCOPE)
set(ARPACK_LIBRARIES "${ARPACK_LIBRARIES}" PARENT_SCOPE)
set(BUILD_LAPACK_BLAS "${BUILD_LAPACK_BLAS}" PARENT_SCOPE)

# Export a pkg-config file
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/template.pc"
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}.pc"
  @ONLY
)

install(
  FILES
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}.pc"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/pkgconfig"
)

# Export CMake package file
include(CMakePackageConfigHelpers)
configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/template.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}-config.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}"
)

if(BUILD_SHARED_LIBS OR PROJECT_VERSION_MAJOR EQUAL 0)
  # Due to the uncertain ABI compatibility of Fortran shared libraries
  # limit compatibility for dynamic linking to same minor version.
  set(COMPATIBILITY SameMinorVersion)
else()
  # Require API compatibility via semantic versioning for static linking.
  set(COMPATIBILITY SameMajorVersion)
endif()

write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}-config-version.cmake"
  VERSION "${PROJECT_VERSION}"
  COMPATIBILITY ${COMPATIBILITY}
)

install(
  FILES
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}-config.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}-config-version.cmake"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}"
)
