find_package(VTK QUIET)
find_package(Torch QUIET)
if(VTK_FOUND AND Torch_FOUND)
message(STATUS "VTK and Torch were found; enabling support for ml_classify_simulation example.")
IRLAddExample_cpp(
  TARGET_NAME
    ml_classify_simulation
  HDRS
  SRCS
    "main.cpp"
  OUTPUT_DIR
    "${IRL_EXAMPLES_OUTPUT_DIR}/ml_classify_simulation"
  COLLECTION
    "examples_ml_classify_simulation"
)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${TORCH_CXX_FLAGS} ${VTK_CXX_FLAGS}")
target_link_libraries(ml_classify_simulation PRIVATE "${TORCH_LIBRARIES}")
target_link_libraries(ml_classify_simulation PRIVATE "${VTK_LIBRARIES}")
set_property(TARGET ml_classify_simulation PROPERTY CXX_STANDARD 17)
else()
message(STATUS "VTK and/or Torch were not found; disabling support for ml_classify_simulation example.")
endif()