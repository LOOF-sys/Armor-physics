# Standalone build of the asset tool (not part of the game):
#   cmake -S tools/shellgen -B tools/shellgen/build && cmake --build tools/shellgen/build --config Release
cmake_minimum_required(VERSION 3.20)
project(ShellGen LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(MSVC)
    add_compile_options(/W3 /utf-8 /permissive-)
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS NOMINMAX)
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} /O2 /Oi")
endif()
add_executable(ShellGen ShellGen.cpp)
