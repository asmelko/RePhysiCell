add_library(physicore_adapter)
target_compile_features(physicore_adapter PUBLIC cxx_std_20)

# To use a local PhysiCore install instead of the release, configure with
# -DFETCHCONTENT_SOURCE_DIR_PHYSICORE=<install prefix>
set(PHYSICORE_VERSION "1.5.0-feature-mech-orig.8")

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  set(PHYSICORE_PACKAGE_URL
      https://github.com/bsc-life/PhysiCore/releases/download/v${PHYSICORE_VERSION}/physicore-linux-x64-v${PHYSICORE_VERSION}.tar.gz
  )
elseif(CMAKE_SYSTEM_NAME STREQUAL "Darwin")
  set(PHYSICORE_PACKAGE_URL
      https://github.com/bsc-life/PhysiCore/releases/download/v${PHYSICORE_VERSION}/physicore-macos-arm64-v${PHYSICORE_VERSION}.tar.gz
  )
elseif(CMAKE_SYSTEM_NAME STREQUAL "Windows")
  set(PHYSICORE_PACKAGE_URL
      https://github.com/bsc-life/PhysiCore/releases/download/v${PHYSICORE_VERSION}/physicore-windows-x64-v${PHYSICORE_VERSION}.zip
  )
else()
  message(FATAL_ERROR "Unsupported OS: ${CMAKE_SYSTEM_NAME}")
endif()

include(FetchContent)
FetchContent_Declare(
  physicore
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  URL ${PHYSICORE_PACKAGE_URL})
FetchContent_MakeAvailable(physicore)

set(BioFVM_DIR ${physicore_SOURCE_DIR}/lib/cmake/BioFVM)
find_package(BioFVM CONFIG REQUIRED)

# the mechanics library of PhysiCore
set(PhysiCell_DIR ${physicore_SOURCE_DIR}/lib/cmake/PhysiCell)
find_package(PhysiCell CONFIG REQUIRED)

target_sources(
  physicore_adapter
  PRIVATE mechanics_adapter.cpp
          microenvironment_adapter.cpp
          physicore_core_entity.cpp
          physicore_implementation.cpp)

find_package(OpenMP REQUIRED)
target_link_libraries(
  physicore_adapter
  PUBLIC OpenMP::OpenMP_CXX PhysiCore::reactions-diffusion.biofvm
         PhysiCore::mechanics.physicell BioFVM_legacy BioFVM_utils)

target_link_libraries(BioFVM INTERFACE physicore_adapter)
