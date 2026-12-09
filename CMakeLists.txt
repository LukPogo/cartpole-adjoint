cmake_minimum_required(VERSION 3.28)

project(cartpole)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")


include(CTest)
include(FetchContent)
find_package(Eigen3 3.4 REQUIRED NO_MODULE)
find_package(Boost REQUIRED)

FetchContent_Declare(
    HighFive
    GIT_REPOSITORY https://github.com/highfive-devs/highfive.git
    GIT_TAG v3.3.0
)
FetchContent_MakeAvailable(HighFive)

add_library(cartpole_core src/dynamics.cpp src/simulation.cpp src/adjoint.cpp
    src/helpers.cpp src/model.cpp
    src/kinematics.cpp
    src/data.cpp
    src/analysis.cpp
    src/discrete_dynamics.cpp
    src/energy.cpp
    src/process_presets.cpp
    src/presets.cpp
    src/functional.cpp
    src/optimization.cpp) 

target_compile_features(cartpole_core PUBLIC cxx_std_23)
target_link_libraries(cartpole_core PUBLIC Eigen3::Eigen Boost::headers HighFive::HighFive)

add_executable(cartpole src/main.cpp)
target_link_libraries(cartpole PRIVATE cartpole_core)

target_compile_options(cartpole_core PRIVATE -Wall -Wextra)
target_compile_options(cartpole PRIVATE -Wall -Wextra)

target_include_directories(cartpole_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

target_compile_definitions(cartpole_core PRIVATE
    OUTPUT_DIR="${PROJECT_SOURCE_DIR}/data")

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()