add_library(physicore_adapter)
target_compile_features(physicore_adapter PUBLIC cxx_std_20)

# A future PhysiCore release must expose separately callable mechanics phases:
# neighbor/force/motility updates, spring updates, and position integration.
# PhysiCell runs cell interactions and removes cells between these phases, so
# the current combined solver cannot preserve its scheduling. The phases must
# support shared diffusion/mechanics agent storage and removal between calls.
# The current shared library also hides the mechanical_agent,
# mechanical_agent_data and environment symbols needed by the connector.
# Those types and their methods must be exported by the updated release.
set(PHYSICORE_VERSION "1.5.0-feature-mech-orig.2")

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
set(PhysiCell_DIR ${physicore_SOURCE_DIR}/lib/cmake/PhysiCell)
message(STATUS "Setting BioFVM_DIR to ${BioFVM_DIR}")
message(STATUS "Setting PhysiCell_DIR to ${PhysiCell_DIR}")

find_package(BioFVM CONFIG REQUIRED)
find_package(PhysiCell CONFIG REQUIRED)

find_package(OpenMP)
target_link_libraries(physicore_adapter PUBLIC OpenMP::OpenMP_CXX PhysiCore::reactions-diffusion.biofvm PhysiCore::mechanics.physicell)

target_sources(physicore_adapter PRIVATE
               mesh_adapter.cpp
               mechanics_environment_adapter.cpp
               microenvironment_adapter.cpp
               physicore_agent.cpp
               physicore_core_entity.cpp
               physicore_implementation.cpp)

target_link_libraries(BioFVM INTERFACE physicore_adapter)

add_executable(physicore_adapter_test EXCLUDE_FROM_ALL ../../tests/unit/physicore_adapter.cpp)
target_link_libraries(physicore_adapter_test PRIVATE BioFVM PhysiCell-core PhysiCell-mechanics PhysiCell-modules)
