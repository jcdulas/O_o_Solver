# The WebAssembly module (64-bit WebAssembly, Memory64: see the top CMakeLists.txt): the solver compiled with Emscripten,
# its embind interface (src/Bindings.cpp), and the JavaScript wrapper (js/). The package is assembled in <build>/dist:
#   oos_solver_core.js / .wasm   the module made by Emscripten
#   index.js, index.d.ts         the wrapper a web application imports
#   package.json
add_executable(oos_solver_core src/Bindings.cpp src/OptimizationBindings.cpp src/TrimResults.cpp)
target_link_libraries(oos_solver_core PRIVATE oos::api)
set_target_properties(oos_solver_core PROPERTIES
    SUFFIX ".js"
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/dist")
target_link_options(oos_solver_core PRIVATE
    -lembind
    -sMODULARIZE=1
    -sEXPORT_ES6=1
    -sEXPORT_NAME=createOosSolverCore
    -sENVIRONMENT=web,worker,node
    -sALLOW_MEMORY_GROWTH=1
    -sMAXIMUM_MEMORY=16GB
    -sINITIAL_MEMORY=64MB
    # The solver recurses (the elimination tree of the sparse factor, the nested dissection): a larger stack than the
    # default 64 KB.
    -sSTACK_SIZE=8MB
    -sFORCE_FILESYSTEM=1
    "-sEXPORTED_RUNTIME_METHODS=['FS']")

function(oos_wasm_workers target)
    if(OOS_WASM_THREADS)
        math(EXPR worker_count "${OOS_WASM_MAX_THREADS} - 1")
        # The allocator made for threads: the default one takes one lock for every allocation and release, and the
        # element kernels allocate many small arrays. Measured on 750 tetrahedra of the mixed hybrid formulation
        # (statics with stresses): 13 s on one thread and 63 s on eight with the default allocator, 11 s and 3 s with
        # this one, for about a tenth more memory. src/base/platform/MemoryInfo.cpp reads the bytes in use from
        # it (src/base/CMakeLists.txt tells that file which allocator the build links).
        target_link_options(${target} PRIVATE
            -sMALLOC=mimalloc
            "-sPTHREAD_POOL_SIZE=${worker_count}"
            -sPTHREAD_POOL_SIZE_STRICT=2
            -sDEFAULT_PTHREAD_STACK_SIZE=8MB
            -sALLOW_BLOCKING_ON_MAIN_THREAD=0)
    endif()
endfunction()
oos_wasm_workers(oos_solver_core)

if(OOS_WASM_THREADS)
    set(OOS_THREADED_JS true)
    set(OOS_MAX_THREADS_JS ${OOS_WASM_MAX_THREADS})
else()
    set(OOS_THREADED_JS false)
    set(OOS_MAX_THREADS_JS 1)
endif()
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/dist")
configure_file(js/build-info.js.in "${CMAKE_BINARY_DIR}/dist/build-info.js" @ONLY)

if(OOS_BUILD_WASM_TESTS)
    add_executable(oos_threading_test test/ThreadPoolChecks.cpp)
    target_link_libraries(oos_threading_test PRIVATE oos::api)
    set_target_properties(oos_threading_test PROPERTIES SUFFIX ".js"
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/dist")
    target_link_options(oos_threading_test PRIVATE -lembind -sMODULARIZE=1 -sEXPORT_ES6=1
        -sENVIRONMENT=web,worker,node -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=16GB
        -sINITIAL_MEMORY=64MB -sSTACK_SIZE=8MB)
    oos_wasm_workers(oos_threading_test)
endif()

# Refresh JavaScript-only edits without relinking the numerical module.
function(oos_copy_wasm_package target)
    foreach(file index.js index.d.ts optimization.js optimization.d.ts numerical-derivatives.js shape-basis.js
                 study.js study.d.ts study-responses.js study-archive.js study-worker.js study-workers.js study-workers.d.ts)
        add_custom_command(TARGET ${target} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different "${CMAKE_CURRENT_SOURCE_DIR}/js/${file}"
                    "${CMAKE_BINARY_DIR}/dist/${file}")
    endforeach()
    add_custom_command(TARGET ${target} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different "${CMAKE_CURRENT_SOURCE_DIR}/package.json"
                "${CMAKE_BINARY_DIR}/dist/package.json")
endfunction()
oos_copy_wasm_package(oos_solver_core)
add_custom_target(oos_solver_package ALL DEPENDS oos_solver_core)
oos_copy_wasm_package(oos_solver_package)
