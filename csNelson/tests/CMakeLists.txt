project(csNelsonTest LANGUAGES CXX)

cs_add_executable(csNelsonTest)

include(CTest)
cs_find_package(csNelsonTest PUBLIC Catch2 3 REQUIRED CONFIG)
include(Catch)

cs_target_sources(csNelsonTest PRIVATE TestPointsProblem.cpp)

cs_target_link_libraries(csNelsonTest PRIVATE csNelson::csNelson Catch2::Catch2WithMain)

# add to tests
catch_discover_tests(csNelsonTest DISCOVERY_MODE "PRE_TEST")

cs_install_target(csNelsonTest COMPONENT csNelsonTest)
