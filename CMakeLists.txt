cmake_minimum_required(VERSION 3.10)
project(simha2025_rotor_failure LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT TARGET Eigen3::Eigen)
  find_package(Eigen3 3.3 REQUIRED NO_MODULE)
endif()

add_library(simha2025_core STATIC
  src/so3_math.cpp
  src/control_allocator.cpp
  src/geometric_ftc_controller.cpp
  src/so3_geometric_controller.cpp
  src/pid_hover_controller.cpp
  src/trajectory.cpp
  src/disturbances.cpp
  src/quadrotor_plant.cpp
)

target_include_directories(simha2025_core PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(simha2025_core PUBLIC Eigen3::Eigen)
target_compile_options(simha2025_core PRIVATE -O2 -Wall -Wextra)

add_executable(simha2025_sim src/sim_main.cpp)
target_link_libraries(simha2025_sim PRIVATE simha2025_core)
target_compile_options(simha2025_sim PRIVATE -O2 -Wall -Wextra)

add_executable(simha2025_so3_sim src/so3_fault_sim.cpp)
target_link_libraries(simha2025_so3_sim PRIVATE simha2025_core)
target_compile_options(simha2025_so3_sim PRIVATE -O2 -Wall -Wextra)

include(CTest)
if(BUILD_TESTING)
  add_executable(test_simha2025 tests/test_simha2025.cpp)
  target_link_libraries(test_simha2025 PRIVATE simha2025_core)
  target_compile_options(test_simha2025 PRIVATE -O2 -Wall -Wextra)
  add_test(NAME simha2025_unit_and_regression COMMAND test_simha2025)

  add_executable(test_so3_geometric_controller tests/test_so3_geometric_controller.cpp)
  target_link_libraries(test_so3_geometric_controller PRIVATE simha2025_core)
  target_compile_options(test_so3_geometric_controller PRIVATE -O2 -Wall -Wextra)
  add_test(NAME so3_geometric_controller_unit_and_regression COMMAND test_so3_geometric_controller)
endif()
