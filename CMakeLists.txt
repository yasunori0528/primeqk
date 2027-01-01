cmake_minimum_required(VERSION 3.15)

project(primeqk VERSION 0.1.0 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()

# GMP (Windows では vcpkg 経由で探す)
find_path(GMP_INCLUDE_DIR NAMES gmp.h REQUIRED)
find_library(GMP_LIBRARY   NAMES gmp   REQUIRED)
find_library(GMPXX_LIBRARY NAMES gmpxx REQUIRED)
find_package(OpenMP REQUIRED)

# 全プログラム共通の設定
add_library(primeqk_core INTERFACE)
target_compile_definitions(primeqk_core INTERFACE
    $<$<PLATFORM_ID:Windows>:__WINDOWS__>
    $<$<PLATFORM_ID:Linux>:__LINUX__>
)
target_compile_options(primeqk_core INTERFACE
    $<$<CXX_COMPILER_ID:MSVC>:/utf-8>
    $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-O3 -mavx2 -mfma>
)
# core/ には time.h, math.h があるため，インクルードパスには追加しない
target_include_directories(primeqk_core INTERFACE "${GMP_INCLUDE_DIR}")
target_link_libraries(primeqk_core INTERFACE
    "${GMPXX_LIBRARY}"
    "${GMP_LIBRARY}"
    OpenMP::OpenMP_CXX
)

# main を持つ .cpp ごとに実行ファイルを1つ作る
function(add_primeqk_program name source)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE primeqk_core)
endfunction()

add_primeqk_program(test_max_prime test/test_max_prime.cpp)
add_primeqk_program(max_prime_list test/max_prime_list.cpp)
add_primeqk_program(test_search_composite test/test_search_composite.cpp)
add_primeqk_program(search_composite search/search_composite.cpp)

# g++ (libstdc++) の並列ソートを使うプログラム (MSVCでは使えない)
# max_composite_work は並列ソートを使わないが，max_composite のためのもので，OpenMP のループ変数が符号なし (MSVC の OpenMP 2.0 では使えない)
if(NOT MSVC)
    add_primeqk_program(test_max_composite test/test_max_composite.cpp)
    add_primeqk_program(max_composite search/max_composite.cpp)
    add_primeqk_program(max_composite_work search/max_composite_work.cpp)
endif()
