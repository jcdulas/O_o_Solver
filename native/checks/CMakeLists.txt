# Checks of the native bridge to the model library (OOS_WITH_MODEL with OOS_BUILD_NATIVE_CHECKS): the decks are made in
# memory through the model library, which the other checks (checks/) do not need. They share the runner of checks/.
file(GLOB oos_bridge_check_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")
add_executable(oos_bridge_checks ${oos_bridge_check_sources} "${PROJECT_SOURCE_DIR}/checks/CheckMain.cpp")
target_include_directories(oos_bridge_checks PRIVATE "${PROJECT_SOURCE_DIR}/checks")
target_link_libraries(oos_bridge_checks PRIVATE oos::api)
oos_enable_warnings(oos_bridge_checks)

# The C++ example of the guides, compiled and run as it is published: it returns 0 when its plate moves as expected.
# Built with the compiler's default warnings: it is written as a reader of the guide would write it.
add_executable(oos_memory_plate_example "${PROJECT_SOURCE_DIR}/docs/examples/memory_plate.cpp")
target_link_libraries(oos_memory_plate_example PRIVATE oos::api)
