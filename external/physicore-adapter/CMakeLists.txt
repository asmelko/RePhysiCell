add_library(physicore_adapter)
target_compile_features(physicore_adapter PUBLIC cxx_std_20)

# PhysiCell interleaves its own cell interactions and removal between
# mechanics phases, so the adapter uses the separately callable solver stages.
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

set(BioFVM_DIR /home/ady/Desktop/PhysiCore/x/lib/cmake/BioFVM)
set(PhysiCell_DIR /home/ady/Desktop/PhysiCore/x/lib/cmake/PhysiCell)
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

if(PHYSICELL_BUILD_ADAPTER_TESTS)
  add_executable(physicore_mechanics_mesh_test ../../tests/unit/physicore_mechanics_mesh.cpp)
  target_link_libraries(physicore_mechanics_mesh_test PRIVATE BioFVM PhysiCell-mechanics PhysiCell-core PhysiCell-modules)
  add_test(NAME physicore_mechanics_mesh COMMAND physicore_mechanics_mesh_test)
  set_tests_properties(physicore_mechanics_mesh PROPERTIES WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
endif()
