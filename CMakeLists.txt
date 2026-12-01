cmake_minimum_required(VERSION 3.20)

project(SchwingerWorm LANGUAGES C)

add_executable(SchwingerWorm
    src/Main.c
    src/Initializer.c
    src/UpdCore.c
    src/Plaq_mod.c
    src/Worm_ferm.c
    src/Measures.c
    src/Visualizer.c
    src/Other.c
)

target_include_directories(SchwingerWorm PRIVATE include)
set_target_properties(SchwingerWorm PROPERTIES
    C_STANDARD 11
    C_STANDARD_REQUIRED ON
    C_EXTENSIONS OFF
)

if(MSVC)
    target_compile_options(SchwingerWorm PRIVATE /W3)
else()
    target_compile_definitions(SchwingerWorm PRIVATE _POSIX_C_SOURCE=200809L)
    target_link_libraries(SchwingerWorm PRIVATE m)
    target_compile_options(SchwingerWorm PRIVATE -Wall -Wextra)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(test_physics tests/test_physics.c
        src/Initializer.c src/UpdCore.c src/Plaq_mod.c src/Worm_ferm.c
        src/Measures.c src/Visualizer.c src/Other.c)
    target_include_directories(test_physics PRIVATE include)
    set_target_properties(test_physics PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
    if(MSVC)
        target_compile_options(test_physics PRIVATE /W3)
    else()
        target_compile_definitions(test_physics PRIVATE _POSIX_C_SOURCE=200809L)
        target_link_libraries(test_physics PRIVATE m)
    endif()
    add_test(NAME local_physics_reference COMMAND test_physics)
endif()
