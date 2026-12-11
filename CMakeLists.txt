cmake_minimum_required(VERSION 3.20)
project(phasepack_cold_handoff LANGUAGES CXX)

# AddressSanitizer 构建：-DCOLDHANDOFF_ASAN=ON
# （同时加 -no-pie：GCC12 ASan 与 PIE+ASLR 组合在启动时间歇性发生
#   影子内存映射冲突，-no-pie 可消除该工具链层抖动）
option(COLDHANDOFF_ASAN "Build all tools with AddressSanitizer" OFF)
set(ASAN_FLAGS "")
if(COLDHANDOFF_ASAN)
  set(ASAN_FLAGS "-fsanitize=address;-fno-omit-frame-pointer;-no-pie")
endif()

add_executable(inspect_curve tools/inspect_curve.cpp)
target_compile_features(inspect_curve PRIVATE cxx_std_20)
target_compile_options(inspect_curve PRIVATE -Wall -Wextra -Wpedantic ${ASAN_FLAGS})
target_link_options(inspect_curve PRIVATE ${ASAN_FLAGS})
enable_testing()
add_test(NAME curve_1 COMMAND inspect_curve "${CMAKE_CURRENT_SOURCE_DIR}/data/reference.csv" chill-hard 4)
add_test(NAME curve_2 COMMAND inspect_curve "${CMAKE_CURRENT_SOURCE_DIR}/data/reference.csv" chill-soft 4)
add_executable(carrier_scan tools/carrier_scan.cpp)
target_compile_features(carrier_scan PRIVATE cxx_std_20)
target_compile_options(carrier_scan PRIVATE -Wall -Wextra -Wpedantic ${ASAN_FLAGS})
target_link_options(carrier_scan PRIVATE ${ASAN_FLAGS})

# 蓄冷板交接工具：焓法相变求解 + 交班案例管线
add_executable(coldhandoff src/main.cpp src/verify.cpp src/scenario.cpp)
target_compile_features(coldhandoff PRIVATE cxx_std_20)
target_compile_options(coldhandoff PRIVATE -Wall -Wextra -Wpedantic ${ASAN_FLAGS})
# GCC 12 对 variant+string 的 -Wmaybe-uninitialized 为已知误报
# (gcc bug 105562)，仅对本目标关闭该项以免淹没真实告警
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_compile_options(coldhandoff PRIVATE -Wno-maybe-uninitialized)
endif()
target_link_options(coldhandoff PRIVATE ${ASAN_FLAGS})
target_include_directories(coldhandoff PRIVATE src)
find_package(Threads REQUIRED)
target_link_libraries(coldhandoff PRIVATE Threads::Threads)

# 独立台架校验：相变面 ≤0.8mm、焓账 ≤1%、单相空间收敛阶 ≥2
add_test(NAME verify_bench COMMAND coldhandoff verify --data "${CMAKE_CURRENT_SOURCE_DIR}/data")
set_tests_properties(verify_bench PROPERTIES PASS_REGULAR_EXPRESSION "ALL CHECKS PASSED")

# 交班案例全流程：延期→换板→错装核对→归还复验→拣货与短缺
add_test(NAME shift_run
         COMMAND coldhandoff run --data "${CMAKE_CURRENT_SOURCE_DIR}/data"
                  --work "${CMAKE_CURRENT_BINARY_DIR}/ctest_work"
                  --carrier-scan "$<TARGET_FILE:carrier_scan>"
                  --out "${CMAKE_CURRENT_BINARY_DIR}/ctest_out")
set_tests_properties(shift_run PROPERTIES
    TIMEOUT 24
    PASS_REGULAR_EXPRESSION "RUN COMPLETE")

# 回查：K25 两条履历在同一面温读数下的辨别
add_test(NAME query_k25
         COMMAND coldhandoff query --data "${CMAKE_CURRENT_SOURCE_DIR}/data"
                  --archive "${CMAKE_CURRENT_BINARY_DIR}/ctest_out/archive.json"
                  --plate K25 --at 500)
set_tests_properties(query_k25 PROPERTIES
    PASS_REGULAR_EXPRESSION "K25\\[second\\]"
    DEPENDS shift_run)
