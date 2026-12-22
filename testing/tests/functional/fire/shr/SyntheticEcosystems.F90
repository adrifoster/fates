module SyntheticEcosystems
  !
  ! DESCRIPTION:
  !   Holds data for synthetic "ecosystems" (e.g. upland vs. lowland) used to compare
  !   fire regimes in functional tests.
  !
  !   Fuel loading comes from a (Scott & Burgan or custom) fuel model in
  !   SyntheticFuelModels, so fuel definitions are shared with other fire tests. The
  !   ecosystem adds what fuel models don't carry: vegetation structure that SPITFIRE
  !   uses to modify wind and fire shape, and moss.
  !
  !   Moss is not part of Scott & Burgan fuel models, so it is set per ecosystem and
  !   added to the moss fuel class.
  !
  !   Canopy fuel properties (used for crown fire) are set directly per ecosystem rather
  !   than derived from cohorts, and are held constant in time.
  !

  use FatesConstantsMod,   only : r8 => fates_r8
  use FatesFuelMod,        only : fuel_type
  use SyntheticFuelModels, only : fuel_models_array_class
  use SyntheticFuelModels, only : upland_fuel_model, lowland_fuel_model
  use FatesTestFireMod,    only : SetUpFuel

  implicit none
  private

  integer, parameter, public :: ecosystem_name_len = 50 ! max length of ecosystem name

  type, public :: synthetic_ecosystem

    character(len=ecosystem_name_len) :: name             ! ecosystem name
    integer                           :: fuel_model_index ! fuel model index (SyntheticFuelModels)
    real(r8)                          :: moss             ! moss loading [kgC/m2]
    real(r8)                          :: moss_moisture_scaler ! multiplier on fire-weather moss moisture (<1 drier, >1 wetter) [-]
    real(r8)                          :: moss_moisture_min    ! minimum moss moisture, e.g. from a high water table [m3/m3]

    ! vegetation structure [0-1]
    real(r8)                          :: tree_fraction    ! treed fraction (wind attenuation, fire shape)
    real(r8)                          :: grass_fraction   ! grass fraction (wind attenuation)
    real(r8)                          :: bare_fraction    ! bare ground fraction (wind attenuation)

    ! canopy fuel (crown fire)
    real(r8)                          :: canopy_base_height   ! canopy base height [m]
    real(r8)                          :: canopy_bulk_density  ! canopy fuel bulk density [kg biomass/m3]
    real(r8)                          :: canopy_fuel_load     ! canopy fuel load per unit ground area [kg biomass/m2]
    real(r8)                          :: canopy_water_content ! canopy water content [%]

    contains

      procedure :: SetFuelLoading

  end type synthetic_ecosystem

  public :: GetSyntheticEcosystems

  contains

  !---------------------------------------------------------------------------------------

  subroutine InitEcosystem(eco, name, fuel_model_index, moss, moss_moisture_scaler,     &
      moss_moisture_min, tree_fraction, grass_fraction, bare_fraction,                   &
      canopy_base_height, canopy_bulk_density, canopy_fuel_load, canopy_water_content)
    !
    ! DESCRIPTION:
    ! Initializes a synthetic ecosystem
    !

    ! ARGUMENTS:
    type(synthetic_ecosystem), intent(out) :: eco              ! ecosystem
    character(len=*),          intent(in)  :: name             ! ecosystem name
    integer,                   intent(in)  :: fuel_model_index ! fuel model index
    real(r8),                  intent(in)  :: moss             ! [kgC/m2]
    real(r8),                  intent(in)  :: moss_moisture_scaler ! [-]
    real(r8),                  intent(in)  :: moss_moisture_min    ! [m3/m3]
    real(r8),                  intent(in)  :: tree_fraction    ! [0-1]
    real(r8),                  intent(in)  :: grass_fraction   ! [0-1]
    real(r8),                  intent(in)  :: bare_fraction    ! [0-1]
    real(r8),                  intent(in)  :: canopy_base_height   ! [m]
    real(r8),                  intent(in)  :: canopy_bulk_density  ! [kg biomass/m3]
    real(r8),                  intent(in)  :: canopy_fuel_load     ! [kg biomass/m2]
    real(r8),                  intent(in)  :: canopy_water_content ! [%]

    eco%name = name
    eco%fuel_model_index = fuel_model_index
    eco%moss = moss
    eco%moss_moisture_scaler = moss_moisture_scaler
    eco%moss_moisture_min = moss_moisture_min
    eco%tree_fraction = tree_fraction
    eco%grass_fraction = grass_fraction
    eco%bare_fraction = bare_fraction
    eco%canopy_base_height = canopy_base_height
    eco%canopy_bulk_density = canopy_bulk_density
    eco%canopy_fuel_load = canopy_fuel_load
    eco%canopy_water_content = canopy_water_content

  end subroutine InitEcosystem

  !---------------------------------------------------------------------------------------

  subroutine SetFuelLoading(this, fuel, fuel_models)
    !
    ! DESCRIPTION:
    ! Sets fuel loading of a fuel object from this ecosystem's fuel model, and its
    ! canopy fuel properties from this ecosystem
    !

    ! ARGUMENTS:
    class(synthetic_ecosystem),    intent(in)    :: this        ! ecosystem
    type(fuel_type),               intent(inout) :: fuel        ! fuel object
    type(fuel_models_array_class), intent(in)    :: fuel_models ! array of fuel models

    ! LOCALS:
    character(len=100) :: fuel_name    ! fuel model name (unused)
    character(len=2)   :: fuel_carrier ! fuel model carrier (unused)

    call SetUpFuel(fuel, fuel_models, this%fuel_model_index, fuel_name, fuel_carrier,  &
      moss_litter=this%moss)

    fuel%canopy_base_height = this%canopy_base_height
    fuel%canopy_bulk_density = this%canopy_bulk_density
    fuel%canopy_fuel_load = this%canopy_fuel_load
    fuel%canopy_water_content = this%canopy_water_content

  end subroutine SetFuelLoading

  !---------------------------------------------------------------------------------------

  subroutine GetSyntheticEcosystems(ecosystems)
    !
    ! DESCRIPTION:
    ! Returns the set of synthetic ecosystems to compare
    !
    ! PLACEHOLDER VALUES: moss, vegetation fractions, and canopy fuel below are illustrative only and
    ! are NOT derived from data. Fuel loadings are set in the fuel models
    ! (SyntheticFuelModels%GetFuelModels).
    !

    ! ARGUMENTS:
    type(synthetic_ecosystem), allocatable, intent(out) :: ecosystems(:)

    allocate(ecosystems(2))

    ! ARTIFICIAL MOSS MOISTURE: stands in for moss moisture driven by the ground surface
    ! (e.g. top-soil saturation or water table), which is not available yet:
    !   moss moisture = max(moss_moisture_min, moss_moisture_scaler*fire-weather moisture)
    ! The scaler makes moss drier (<1) or wetter (>1) relative to the fire weather; the
    ! minimum keeps moss from drying below a floor (a scaler alone cannot do this, 
    ! because fire-weather moisture of high-SAV moss approaches zero in dry periods).
    ! For reference, moss moisture of extinction = 0.524 - 0.066*ln(moss SAV).

    ! upland (e.g. black spruce / feathermoss) - drier
    call InitEcosystem(ecosystems(1), name='upland', fuel_model_index=upland_fuel_model, &
      moss=1.00_r8, moss_moisture_scaler=0.75_r8, moss_moisture_min=0.0_r8,               &
      tree_fraction=0.60_r8, grass_fraction=0.00_r8, bare_fraction=0.4_r8,                &
      canopy_base_height=2.0_r8, canopy_bulk_density=0.15_r8, canopy_fuel_load=1.0_r8,    &
      canopy_water_content=100.0_r8)

    ! lowland (e.g. black spruce / sphagnum, sedges) - wetter
    call InitEcosystem(ecosystems(2), name='lowland', fuel_model_index=lowland_fuel_model, &
      moss=1.00_r8, moss_moisture_scaler=1.00_r8, moss_moisture_min=0.13_r8,             &
      tree_fraction=0.60_r8, grass_fraction=0.00_r8, bare_fraction=0.4_r8,                &
      canopy_base_height=2.0_r8, canopy_bulk_density=0.15_r8, canopy_fuel_load=1.0_r8,    &
      canopy_water_content=100.0_r8)

  end subroutine GetSyntheticEcosystems

end module SyntheticEcosystems
