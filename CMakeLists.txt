cmake_minimum_required(VERSION 3.31)

# before project(): the oldest macOS the binaries run on (csCore)
include(csCMakeSetup)
cs_macos_deployment_target(13.3)

project(csNelsonSol VERSION 0.2.0 LANGUAGES CXX)

# add the csCMake system
include(csCMake)

cs_initialize_project(
  NAMESPACE csNelson
  CXX_STANDARD 17
  # the default configurations supported by this project; Paranoid (Debug with every standard library check), Coverage
  # and Sanitize (based on Paranoid) are csCMake's
  DEFAULT_CONFIG Debug Release Paranoid Coverage Sanitize
  DEFAULT_CONFIG_MAPPED RelWithDebInfo
  MAPPED_TO "RelWithDebInfo,Release,"
  # the coverage of the tests may not drop below (percent; measured with csCMake 1.3.0: 21.76 / 14.92)
  COVERAGE_MINIMUM_LINES 20
  COVERAGE_MINIMUM_BRANCHES 12
)

# add libs, executables, etc
add_subdirectory(csNelson)
add_subdirectory(samples)
# add_subdirectory(...)
