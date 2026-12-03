# CMake project for MAIN: a Geant4 Monte Carlo of a passive standoff proton-shadow
# imaging sensor (see README.md).
cmake_minimum_required(VERSION 3.16)
project(MAIN)

#----------------------------------------------------------------------------
# Find Geant4 package, activating all available UI and Vis drivers by default.
# Set WITH_GEANT4_UIVIS=OFF for a batch-only build (e.g. a cluster node with no
# X11/Qt).
option(WITH_GEANT4_UIVIS "Build with Geant4 UI and Vis drivers" ON)
if(WITH_GEANT4_UIVIS)
  find_package(Geant4 REQUIRED ui_all vis_all)
else()
  find_package(Geant4 REQUIRED)
endif()

include(${Geant4_USE_FILE})
include_directories(${PROJECT_SOURCE_DIR}/include)

#----------------------------------------------------------------------------
# Sources and headers.
file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)

add_executable(MAIN MAIN.cc ${sources} ${headers})
target_link_libraries(MAIN ${Geant4_LIBRARIES})
set_property(TARGET MAIN PROPERTY CXX_STANDARD 20)

install(TARGETS MAIN DESTINATION bin)

#----------------------------------------------------------------------------
# Copy run macros into the build directory alongside the executable.
file(GLOB MAIN_SCRIPTS ${PROJECT_SOURCE_DIR}/mac_files/*.mac)
foreach(_script ${MAIN_SCRIPTS})
  get_filename_component(_script_name ${_script} NAME)
  configure_file(${_script} ${PROJECT_BINARY_DIR}/${_script_name} COPYONLY)
endforeach()

#----------------------------------------------------------------------------
# Copy physics input data (AP9 differential-flux spectrum, IRENE mean-flux
# directional table) into the build directory.
file(GLOB DATA_FILES ${PROJECT_SOURCE_DIR}/*.csv ${PROJECT_SOURCE_DIR}/*.txt)
foreach(_data ${DATA_FILES})
  get_filename_component(_data_name ${_data} NAME)
  configure_file(${_data} ${PROJECT_BINARY_DIR}/${_data_name} COPYONLY)
endforeach()
