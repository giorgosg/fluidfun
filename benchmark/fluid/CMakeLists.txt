# Liquid scenes, shared by the samples, the headless runner that tests them, and a comparison tool

add_library(fluid_scenes STATIC scene.c scene.h)
target_include_directories(fluid_scenes PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(fluid_scenes PUBLIC box2d)
set_target_properties(fluid_scenes PROPERTIES C_STANDARD 17 C_STANDARD_REQUIRED YES)

add_executable(fluid_headless headless.c)
target_link_libraries(fluid_headless PRIVATE fluid_scenes)
set_target_properties(fluid_headless PROPERTIES C_STANDARD 17 C_STANDARD_REQUIRED YES)

add_executable(fluid_compare compare.c)
target_link_libraries(fluid_compare PRIVATE box2d)
set_target_properties(fluid_compare PROPERTIES C_STANDARD 17 C_STANDARD_REQUIRED YES)

# getenv and fopen are fine here
if (MSVC)
	target_compile_definitions(fluid_scenes PRIVATE _CRT_SECURE_NO_WARNINGS)
	target_compile_definitions(fluid_headless PRIVATE _CRT_SECURE_NO_WARNINGS)
	target_compile_definitions(fluid_compare PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()

if (BOX2D_COMPILE_WARNING_AS_ERROR)
	set_target_properties(fluid_scenes fluid_headless fluid_compare PROPERTIES COMPILE_WARNING_AS_ERROR ON)
endif()

# Every scene runs at 1, 3, 6 and 12 workers, apart from Sand Mountain (lab_heap), which is too large for it: the final state must hash the same, and no liquid may leak.
# Testing is enabled here only, since Box2D's own unit test target is named test, which CTest reserves.
# Run with: ctest --test-dir build/benchmark/fluid
enable_testing()
set(FLUID_SCENES tank hole boat drum wheel waves splash drain pool drop layers chain tap lava space plunge mercury slime jelly basin sprinkler tiles blade sand beach damp soak vat)
list(LENGTH FLUID_SCENES FLUID_SCENE_COUNT)
math(EXPR FLUID_LAST_SCENE "${FLUID_SCENE_COUNT} - 1")
foreach(index RANGE ${FLUID_LAST_SCENE})
	list(GET FLUID_SCENES ${index} name)
	add_test(NAME fluid_${name} COMMAND fluid_headless 300)
	set_tests_properties(fluid_${name} PROPERTIES ENVIRONMENT "LAB_SCENE=${index};LAB_CHECK=1")
endforeach()

# Far Tanks, every ready-made liquid in one fluid, and Soft Bodies. They come after Sand Mountain, so not from the list above.
math(EXPR FLUID_TANKS "${FLUID_SCENE_COUNT} + 1")
add_test(NAME fluid_tanks COMMAND fluid_headless 300)
set_tests_properties(fluid_tanks PROPERTIES ENVIRONMENT "LAB_SCENE=${FLUID_TANKS};LAB_CHECK=1")
math(EXPR FLUID_SOFT_BODIES "${FLUID_SCENE_COUNT} + 2")
add_test(NAME fluid_soft_bodies COMMAND fluid_headless 300)
set_tests_properties(fluid_soft_bodies PROPERTIES ENVIRONMENT "LAB_SCENE=${FLUID_SOFT_BODIES};LAB_CHECK=1")

# Hole And Slopes through the pull model (LAB_PULL) at 3 and 12 workers, against b2World_Step at 1 and 6. Its bodies
# sleep for most of the run, so both of the solver's ways of running the fluid are covered.
add_test(NAME fluid_pull_hole COMMAND fluid_headless 300)
set_tests_properties(fluid_pull_hole PROPERTIES ENVIRONMENT "LAB_SCENE=1;LAB_PULL=1;LAB_CHECK=1")

# The same with uniform sizes, which take their own paths through the solver
foreach(index 0 2 4 10)
	list(GET FLUID_SCENES ${index} name)
	add_test(NAME fluid_uniform_${name} COMMAND fluid_headless 300)
	set_tests_properties(fluid_uniform_${name} PROPERTIES ENVIRONMENT "LAB_SCENE=${index};LAB_ADAPTIVE=1;LAB_CHECK=1")
endforeach()
