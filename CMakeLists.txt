# Choreo — build with:
#   cmake -S . -B build && cmake --build build -j
#   ./build/choreo_test     the headless numerical-core check (no GUI dependencies)
#   ./build/choreo          the studio            (added as the GUI modules land)
#
# Linux is the only supported and tested platform. The numerical core in src/core/ has
# no GUI dependency, so choreo_test builds and runs with only a C++ compiler present —
# the physics is validated before Dear ImGui / OpenGL are wired in. Dear ImGui will be
# vendored under third_party/ (see NOTICE) when the studio target is added; GLFW and
# OpenGL are ordinary system packages.

cmake_minimum_required(VERSION 3.16)
project(Choreo LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# --- Headless numerical-core check (no GUI dependencies) ---
# Verifies the symplectic integrator reproduces the canonical figure-eight:
#   cmake --build build --target choreo_test && ./build/choreo_test
add_executable(choreo_test
    test/test_integrate.cpp
    src/core/integrate.cpp
)
target_include_directories(choreo_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

# The discovery engine's gate: the discrete action's analytic gradient vs finite
# difference, plus the ℤ₃-reduction indexing and COM-projection checks (DESIGN §7).
# A separate binary because each test file has its own main().
#   cmake --build build --target choreo_action_test && ./build/choreo_action_test
add_executable(choreo_action_test
    test/test_action.cpp
    src/core/action.cpp
)
target_include_directories(choreo_action_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

# The discovery engine's check: seed a rough lemniscate and relax it down the action
# gradient into the figure-eight (DESIGN §2.6), then confirm the found orbit closes.
#   cmake --build build --target choreo_minimize_test && ./build/choreo_minimize_test
add_executable(choreo_minimize_test
    test/test_minimize.cpp
    src/core/minimize.cpp
    src/core/action.cpp
    src/core/integrate.cpp
)
target_include_directories(choreo_minimize_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

# Newton refinement: discover by descent, then STM differential-correct to machine precision
# and confirm the orbit closes and lands on the canonical eight (DESIGN §2.7).
#   cmake --build build --target choreo_refine_test && ./build/choreo_refine_test
add_executable(choreo_refine_test
    test/test_variational.cpp
    src/core/variational.cpp
    src/core/minimize.cpp
    src/core/action.cpp
    src/core/integrate.cpp
)
target_include_directories(choreo_refine_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

# --- GUI / rendering dependencies (studio app only; the two test targets need none) ---
find_package(OpenGL REQUIRED)
find_package(PkgConfig REQUIRED)
pkg_check_modules(GLFW REQUIRED glfw3)

# --- Vendored Dear ImGui (docking) as a small static library ---
set(IMGUI_DIR ${CMAKE_CURRENT_SOURCE_DIR}/third_party/imgui)
add_library(imgui STATIC
    ${IMGUI_DIR}/imgui.cpp
    ${IMGUI_DIR}/imgui_draw.cpp
    ${IMGUI_DIR}/imgui_tables.cpp
    ${IMGUI_DIR}/imgui_widgets.cpp
    ${IMGUI_DIR}/backends/imgui_impl_glfw.cpp
    ${IMGUI_DIR}/backends/imgui_impl_opengl3.cpp
)
target_include_directories(imgui PUBLIC
    ${IMGUI_DIR} ${IMGUI_DIR}/backends ${GLFW_INCLUDE_DIRS})

# --- The studio itself: window + docking + the animated orbit drawn behind the panels ---
add_executable(choreo
    src/app/main.cpp
    src/ui/panels.cpp
    src/render/renderer.cpp
    src/core/integrate.cpp
    src/core/action.cpp
    src/core/minimize.cpp
    src/core/variational.cpp
)
target_include_directories(choreo PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src ${GLFW_INCLUDE_DIRS})
target_link_directories(choreo PRIVATE ${GLFW_LIBRARY_DIRS})
target_link_libraries(choreo PRIVATE
    imgui OpenGL::GL ${GLFW_LIBRARIES})
