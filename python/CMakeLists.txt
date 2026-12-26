cmake_minimum_required(VERSION 3.15)
project(survx_core LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

file(STRINGS core_vendor/CORE_VERSION _core_line REGEX "^version:")
string(REGEX REPLACE "^version: *" "" SURVCORE_VERSION "${_core_line}")

file(GLOB SURVCORE_SOURCES core_vendor/src/*.cpp)
add_library(survcore SHARED ${SURVCORE_SOURCES})
target_include_directories(survcore PRIVATE core_vendor/include)
target_compile_definitions(survcore PRIVATE SURVCORE_VERSION_STRING="${SURVCORE_VERSION}")
set_target_properties(survcore PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
# products and sums are rounded one after the other on every processor (core_vendor/include/survcore/fp_contract.h)
if(NOT MSVC)
  target_compile_options(survcore PRIVATE -ffp-contract=off)
endif()
find_package(Threads REQUIRED)
target_link_libraries(survcore PRIVATE Threads::Threads)

install(TARGETS survcore LIBRARY DESTINATION survx RUNTIME DESTINATION survx)
