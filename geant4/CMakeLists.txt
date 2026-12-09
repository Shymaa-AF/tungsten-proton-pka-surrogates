cmake_minimum_required(VERSION 3.16)
project(w_foil_pka LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

include_directories(${PROJECT_SOURCE_DIR}/include)

file(GLOB SOURCES ${PROJECT_SOURCE_DIR}/src/*.cc)
add_executable(w_foil_pka ${SOURCES})
target_link_libraries(w_foil_pka ${Geant4_LIBRARIES})
