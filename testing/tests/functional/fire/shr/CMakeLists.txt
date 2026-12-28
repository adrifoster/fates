list(APPEND fates_sources
  FatesTestFireMod.F90
  SyntheticFuelModels.F90
  )
# crown fire tests are excluded until ported to the 6/8-class fuel test API
# (they expect the 7-class SyntheticFuelModels/FatesTestFuel)
#  FatesTestCrownFireMod.F90
#  SyntheticEcosystems.F90

sourcelist_to_parent(fates_sources)