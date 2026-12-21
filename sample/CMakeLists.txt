# How csNelson is used. Added by the library, and a project of its own: csoptimization builds it alone, on a clean
# machine, against the package just made, and starts it on another one.
cmake_minimum_required(VERSION 3.31)
include(csCMakeSetup)
cs_macos_deployment_target(13.3)
project(csNelsonExample VERSION 1.0.0 LANGUAGES CXX)

if(PROJECT_IS_TOP_LEVEL)
  include(csCMake)
  cs_initialize_project(
    NAMESPACE csNelsonExample
    CXX_STANDARD 17
    DEFAULT_CONFIG Release
    DEFAULT_COMPILE_PROFILES cscmake_checks_standard
  )
endif()

cs_add_executable(csNelsonExample)
if(NOT TARGET csNelson::csNelson)
  cs_find_package(csNelsonExample PRIVATE csNelson REQUIRED CONFIG)
endif()
cs_target_sources(csNelsonExample PRIVATE main.cpp)
cs_target_link_libraries(csNelsonExample PRIVATE csNelson::csNelson)

cs_deployment(sample TARGETS csNelsonExample)
