set(pfunit_sources test_MossPrtPhase3.pf)

add_pfunit_ctest(MossPrtPhase3
  TEST_SOURCES "${pfunit_sources}"
  LINK_LIBRARIES fates csm_share)

# No parameter file reaches a unit test through the harness, so pass the moss file's
# absolute path in at compile time. CMAKE_SOURCE_DIR is the FATES root.
target_compile_definitions(MossPrtPhase3 PRIVATE
  FATES_MOSS_PARAM_FILE="${CMAKE_SOURCE_DIR}/parameter_files/fates_params_moss.json")
