module SyntheticEcosystems
  !
  ! DESCRIPTION:
  !   Holds data for synthetic "ecosystems" (e.g. upland vs. lowland) used to compare
  !   fire regimes in functional tests.
  !
  !   Fuel loading comes from a (Scott & Burgan or custom) fuel model in
  !   SyntheticFuelModels, so fuel definitions are shared with other fire tests. The
  !   ecosystem adds what fuel models don't carry: vegetation, and moss.
  !
  !   Moss is not part of Scott & Burgan fuel models, so it is set per ecosystem and
  !   added to the moss fuel class.
  !
  !   Vegetation comes from a synthetic patch of cohorts (SyntheticPatchTypes). Tree,
  !   grass, and bare fractions and canopy fuel properties (used for crown fire) are
  !   derived from its cohorts once, with production code, and held constant in time.
  !   Canopy water content uses a prescribed soil matric potential in place of the
  !   site's soil matric potential memory.
  !

  use FatesConstantsMod,   only : r8 => fates_r8
  use FatesFuelMod,        only : fuel_type
  use SyntheticFuelModels, only : fuel_models_array_class
  use SyntheticFuelModels, only : upland_fuel_model, lowland_fuel_model
  use SyntheticPatchTypes, only : synthetic_patch_array_type
  use SyntheticPatchTypes, only : upland_patch_id, lowland_patch_id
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
    integer                           :: patch_id         ! synthetic patch id (SyntheticPatchTypes)
    real(r8)                          :: smp              ! prescribed soil matric potential [mm]

    ! derived from the synthetic patch's cohorts (SetUpVegetation)
    real(r8)                          :: patch_area           ! patch area [m2]
    real(r8)                          :: tree_fraction        ! treed fraction (wind attenuation, fire shape) [0-1]
    real(r8)                          :: grass_fraction       ! grass fraction (wind attenuation) [0-1]
    real(r8)                          :: bare_fraction        ! bare ground fraction (wind attenuation) [0-1]
    real(r8)                          :: canopy_base_height   ! canopy base height [m]
    real(r8)                          :: canopy_bulk_density  ! canopy fuel bulk density [kg biomass/m3]
    real(r8)                          :: canopy_fuel_load     ! canopy fuel load on the patch [kg biomass]
    real(r8)                          :: canopy_water_content ! canopy water content [%]

    contains

      procedure :: SetUpVegetation
      procedure :: SetFuelLoading

  end type synthetic_ecosystem

  public :: GetSyntheticEcosystems

  contains

  !---------------------------------------------------------------------------------------

  subroutine InitEcosystem(eco, name, fuel_model_index, moss, moss_moisture_scaler,     &
      moss_moisture_min, patch_id, smp)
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
    integer,                   intent(in)  :: patch_id         ! synthetic patch id
    real(r8),                  intent(in)  :: smp              ! [mm]

    eco%name = name
    eco%fuel_model_index = fuel_model_index
    eco%moss = moss
    eco%moss_moisture_scaler = moss_moisture_scaler
    eco%moss_moisture_min = moss_moisture_min
    eco%patch_id = patch_id
    eco%smp = smp

  end subroutine InitEcosystem

  !---------------------------------------------------------------------------------------

  subroutine SetUpVegetation(this, patch_data, num_levsoil)
    !
    ! DESCRIPTION:
    ! Builds this ecosystem's synthetic patch of cohorts and derives its tree, grass, and
    ! bare fractions and canopy fuel properties from it
    !
    ! Requires FatesFactoryMod's InitializeGlobals to have been called
    !
    use FatesPatchMod,          only : fates_patch_type
    use FatesFactoryMod,        only : GetSyntheticPatch
    use SFMainMod,              only : UpdatePatchCanopyFuel
    use PRTParametersMod,       only : prt_params
    use FatesInterfaceTypesMod, only : hlm_regeneration_model

    ! ARGUMENTS:
    class(synthetic_ecosystem),       intent(inout) :: this        ! ecosystem
    type(synthetic_patch_array_type), intent(in)    :: patch_data  ! synthetic patch data
    integer,                          intent(in)    :: num_levsoil ! number of soil layers

    ! LOCALS:
    type(fates_patch_type), pointer :: patch             ! synthetic patch
    real(r8),           allocatable :: mean_10day_smp(:) ! soil matric potential for each PFT [mm]
    integer                         :: numpft            ! number of PFTs
    integer                         :: i                 ! patch data index

    numpft = size(prt_params%wood_density, dim=1)

    i = patch_data%PatchDataPosition(patch_id=this%patch_id)
    call GetSyntheticPatch(patch_data%patches(i), num_levsoil, patch)

    ! vegetation fractions, as in CalculateTreeGrassAreaSite
    call patch%UpdateTreeGrassArea()
    this%patch_area = patch%area
    this%tree_fraction = patch%total_tree_area/patch%area
    this%grass_fraction = min(patch%total_grass_area/patch%area, 1.0_r8 - this%tree_fraction)
    this%bare_fraction = 1.0_r8 - this%tree_fraction - this%grass_fraction

    ! canopy fuel
    allocate(mean_10day_smp(numpft))
    mean_10day_smp(:) = this%smp
    call UpdatePatchCanopyFuel(patch, mean_10day_smp)
    this%canopy_base_height = patch%fuel%canopy_base_height
    this%canopy_bulk_density = patch%fuel%canopy_bulk_density
    this%canopy_fuel_load = patch%fuel%canopy_fuel_load
    this%canopy_water_content = patch%fuel%canopy_water_content

    call patch%FreeMemory(hlm_regeneration_model, numpft)
    deallocate(patch)

  end subroutine SetUpVegetation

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

  subroutine GetSyntheticEcosystems(ecosystems, num_levsoil)
    !
    ! DESCRIPTION:
    ! Returns the set of synthetic ecosystems to compare, with vegetation set up
    !
    ! Requires FatesFactoryMod's InitializeGlobals to have been called
    !
    ! PLACEHOLDER VALUES: moss and soil matric potential below are illustrative only and
    ! are NOT derived from data. Fuel loadings are set in the fuel models
    ! (SyntheticFuelModels%GetFuelModels) and stand structure in the synthetic patches
    ! (SyntheticPatchTypes%GetSyntheticPatchData).
    !

    ! ARGUMENTS:
    type(synthetic_ecosystem), allocatable, intent(out) :: ecosystems(:)
    integer,                                intent(in)  :: num_levsoil ! number of soil layers

    ! LOCALS:
    type(synthetic_patch_array_type) :: patch_data ! synthetic patch data
    integer                          :: e          ! looping index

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
      patch_id=upland_patch_id, smp=-50000.0_r8)

    ! lowland (e.g. black spruce / sphagnum, sedges) - wetter
    call InitEcosystem(ecosystems(2), name='lowland', fuel_model_index=lowland_fuel_model, &
      moss=1.00_r8, moss_moisture_scaler=1.00_r8, moss_moisture_min=0.13_r8,             &
      patch_id=lowland_patch_id, smp=-5000.0_r8)

    call patch_data%GetSyntheticPatchData()
    do e = 1, size(ecosystems)
      call ecosystems(e)%SetUpVegetation(patch_data, num_levsoil)
    end do

  end subroutine GetSyntheticEcosystems

end module SyntheticEcosystems
