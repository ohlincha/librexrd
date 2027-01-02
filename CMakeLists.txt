cmake_minimum_required(VERSION 3.21)
project(LibreXRD VERSION 0.3.6 LANGUAGES CXX)
# LibreXRD: powder XRD analysis (analysis only).  src/core: files + analysis (Qt Core)
#   src/cli: librexrd-cli    src/gui + src/app: the window (Qt Widgets)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)
find_package(Qt6 6.2 REQUIRED COMPONENTS Core Widgets Network)
find_package(Threads REQUIRED)
add_compile_definitions(LIBREXRD_VERSION="${PROJECT_VERSION}")
if(MSVC)
  add_compile_options(/W4 /permissive- /utf-8)
  add_compile_definitions(NOMINMAX _USE_MATH_DEFINES)
else()
  add_compile_options(-Wall -Wextra)
endif()
file(GLOB CORE_SOURCES CONFIGURE_DEPENDS src/core/*.cpp src/core/*.h)
add_library(xrd_core STATIC ${CORE_SOURCES} resources/phases.qrc)
target_include_directories(xrd_core PUBLIC src)
target_link_libraries(xrd_core PUBLIC Qt6::Core Threads::Threads)
add_executable(librexrd-cli src/cli/main.cpp)
target_link_libraries(librexrd-cli PRIVATE xrd_core Qt6::Network)

file(GLOB GUI_SOURCES CONFIGURE_DEPENDS src/gui/*.cpp src/gui/*.h src/app/*.cpp src/app/*.h)
qt_add_executable(librexrd WIN32 MACOSX_BUNDLE ${GUI_SOURCES})
target_link_libraries(librexrd PRIVATE xrd_core Qt6::Widgets Qt6::Network)
set_target_properties(librexrd PROPERTIES OUTPUT_NAME LibreXRD)
qt_add_resources(librexrd res PREFIX "/" BASE resources FILES resources/theme.qss resources/icon.png resources/help/instructions.html resources/help/methods.html
                 resources/fonts/Inter-Regular.ttf resources/fonts/Inter-Medium.ttf resources/fonts/Inter-SemiBold.ttf
                 resources/fonts/Inter-Bold.ttf resources/fonts/JetBrainsMono-Regular.ttf resources/fonts/JetBrainsMono-SemiBold.ttf)

enable_testing()
add_executable(test_core tests/test_core.cpp)
target_link_libraries(test_core PRIVATE xrd_core)
target_compile_definitions(test_core PRIVATE PHASES_DIR="${CMAKE_SOURCE_DIR}/resources/phases")
add_test(NAME core COMMAND test_core)
add_executable(test_cli tests/test_cli.cpp)   # number options of librexrd-cli
target_link_libraries(test_cli PRIVATE xrd_core)
target_compile_definitions(test_cli PRIVATE CLI_PATH="$<TARGET_FILE:librexrd-cli>")
add_dependencies(test_cli librexrd-cli)
add_test(NAME cli COMMAND test_cli)

# the window driven from outside, and pictures of every page (no network)
list(FILTER GUI_SOURCES EXCLUDE REGEX "src/gui/main.cpp")
add_executable(librexrd-windowtest tests/window_test.cpp ${GUI_SOURCES})
target_link_libraries(librexrd-windowtest PRIVATE xrd_core Qt6::Widgets Qt6::Network)
qt_add_resources(librexrd-windowtest testres PREFIX "/" BASE resources FILES resources/theme.qss resources/icon.png resources/help/instructions.html resources/help/methods.html
                 resources/fonts/Inter-Regular.ttf resources/fonts/Inter-Medium.ttf resources/fonts/Inter-SemiBold.ttf
                 resources/fonts/Inter-Bold.ttf resources/fonts/JetBrainsMono-Regular.ttf resources/fonts/JetBrainsMono-SemiBold.ttf)
add_test(NAME window-remote COMMAND librexrd-windowtest $<TARGET_FILE:librexrd-cli> ${CMAKE_BINARY_DIR}/pictures)
set_tests_properties(window-remote PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen")

# by hand, needs the internet: coddialog_live QUERY PICTURE.png
add_executable(coddialog_live EXCLUDE_FROM_ALL tests/coddialog_live.cpp src/gui/coddialog.cpp src/gui/coddialog.h)
target_link_libraries(coddialog_live PRIVATE xrd_core Qt6::Widgets Qt6::Network)

include(cmake/Install.cmake)
