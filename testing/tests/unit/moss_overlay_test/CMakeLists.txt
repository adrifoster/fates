set(pfunit_sources
  test_MossCrownAreaInverse.pf
  test_MossStorageRefill.pf
  test_MossStorageExemption.pf
  test_MossCnpStop.pf
  test_MossDbhFromLeaf.pf
  test_MossDeficitDraw.pf
  test_MossRecruitTrim.pf
  test_MossStartupCheck.pf
  test_MossDbhCorrection.pf
  test_MossStressTurnover.pf
  test_MossSelfShading.pf
  test_MossMaintTurnover.pf
  test_MossRecruitCap.pf
  test_MossFire.pf
  test_MossConductance.pf
  test_MossTrsPredicates.pf
  test_MossDbhSkips.pf
  test_MossStartupRefusals.pf)

# Every suite above initializes FATES globals through this one module; see its header.
add_pfunit_ctest(MossOverlay
  TEST_SOURCES "${pfunit_sources}"
  OTHER_SOURCES MossOverlayFixtureMod.F90
  LINK_LIBRARIES fates csm_share)

# No parameter file reaches a unit test through the harness, so pass the moss file's
# absolute path in at compile time. CMAKE_SOURCE_DIR is the FATES root.
target_compile_definitions(MossOverlay PRIVATE
  FATES_MOSS_PARAM_FILE="${CMAKE_SOURCE_DIR}/parameter_files/fates_params_moss.json")
