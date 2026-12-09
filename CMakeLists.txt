cmake_minimum_required(VERSION 3.20)
project(ArmorSim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set_property(GLOBAL PROPERTY USE_FOLDERS ON)

option(ARMOR_AVX2 "Compile with AVX2 (faster; requires a 2013+ CPU)" OFF)

if(MSVC)
    add_compile_options(/W3 /MP /utf-8 /permissive- /Zc:__cplusplus)
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS NOMINMAX WIN32_LEAN_AND_MEAN UNICODE _UNICODE)
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} /O2 /Ob2 /Oi /fp:fast")
    set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} /O2 /Ob2 /Oi /fp:fast")
    if(ARMOR_AVX2)
        add_compile_options(/arch:AVX2)
    endif()
endif()

find_package(OpenMP REQUIRED)

# ---------------------------------------------------------------- physics core
add_library(armorcore STATIC
    src/core/Air.cpp
    src/core/Analysis.cpp
    src/core/Electric.cpp
    src/core/HashGrid.cpp
    src/core/Lattice.cpp
    src/core/Materials.cpp
    src/core/Mesh.cpp
    src/core/Potentials.cpp
    src/core/Replay.cpp
    src/core/Scene.cpp
    src/core/Simulation.cpp
    src/core/SubAtomic.cpp
)
target_include_directories(armorcore PUBLIC src/core)
target_link_libraries(armorcore PUBLIC OpenMP::OpenMP_CXX)
if(WIN32)
    target_link_libraries(armorcore PUBLIC Cabinet) # Windows Compression API (replay files)
endif()

# ---------------------------------------------------------------- circuitry (OpenROAD-style flow)
file(GLOB CIRCUIT_CORE_SOURCES CONFIGURE_DEPENDS src/circuit/core/*.cpp)
if(CIRCUIT_CORE_SOURCES)
    add_library(circuitcore STATIC ${CIRCUIT_CORE_SOURCES})
    target_include_directories(circuitcore PUBLIC src/circuit src/circuit/core)
endif()
file(GLOB CIRCUIT_BENCH_SOURCES CONFIGURE_DEPENDS src/circuit/bench/*.cpp)
if(CIRCUIT_BENCH_SOURCES AND CIRCUIT_CORE_SOURCES)
    add_executable(CircuitBench ${CIRCUIT_BENCH_SOURCES})
    target_link_libraries(CircuitBench PRIVATE circuitcore)
endif()

# ---------------------------------------------------------------- headless benchmark
add_executable(ArmorBench src/bench/bench_main.cpp)
target_link_libraries(ArmorBench PRIVATE armorcore)

# ---------------------------------------------------------------- validation against experiments
file(GLOB VALIDATE_SOURCES CONFIGURE_DEPENDS src/validate/*.cpp)
if(VALIDATE_SOURCES)
    add_executable(ArmorValidate ${VALIDATE_SOURCES})
    target_link_libraries(ArmorValidate PRIVATE armorcore)
endif()

# ---------------------------------------------------------------- Dear ImGui
set(IMGUI_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external/imgui)
if(EXISTS ${IMGUI_DIR}/imgui.cpp)
    add_library(imgui STATIC
        ${IMGUI_DIR}/imgui.cpp
        ${IMGUI_DIR}/imgui_draw.cpp
        ${IMGUI_DIR}/imgui_tables.cpp
        ${IMGUI_DIR}/imgui_widgets.cpp
        ${IMGUI_DIR}/imgui_demo.cpp
        ${IMGUI_DIR}/backends/imgui_impl_win32.cpp
        ${IMGUI_DIR}/backends/imgui_impl_dx11.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/external/ImGuizmo/src/ImGuizmo.cpp
    )
    target_include_directories(imgui PUBLIC ${IMGUI_DIR} ${IMGUI_DIR}/backends ${CMAKE_CURRENT_SOURCE_DIR}/external/ImGuizmo/src)

    # ------------------------------------------------------------ the game
    file(GLOB APP_SOURCES CONFIGURE_DEPENDS src/app/*.cpp src/app/*.h)
    file(GLOB CIRCUIT_UI_SOURCES CONFIGURE_DEPENDS src/circuit/ui/*.cpp src/circuit/*.h)
    add_executable(ArmorSim WIN32 ${APP_SOURCES} ${CIRCUIT_UI_SOURCES})
    target_include_directories(ArmorSim PRIVATE src/circuit)
    target_link_libraries(ArmorSim PRIVATE armorcore imgui d3d11 dxgi d3dcompiler comdlg32 shell32)
    if(CIRCUIT_CORE_SOURCES)
        target_link_libraries(ArmorSim PRIVATE circuitcore)
    endif()
    set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT ArmorSim)
    # Run from the repo root so relative asset paths (assets/...) resolve.
    set_target_properties(ArmorSim PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
else()
    message(WARNING "external/imgui not found - only the physics core and ArmorBench will build. "
                    "Run: git clone --depth 1 --branch v1.91.5 https://github.com/ocornut/imgui external/imgui")
endif()
