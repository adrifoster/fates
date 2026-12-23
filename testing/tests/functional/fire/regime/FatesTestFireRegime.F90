program FatesTestFireRegime
  !
  ! DESCRIPTION:
  !   Compares fire regimes of synthetic ecosystems (e.g. upland vs. lowland) driven by
  !   the same daily weather. Runs the SPITFIRE daily chain (fuel properties -> rate of
  !   spread -> fuel consumed / intensity -> fire occurrence -> crown fire -> area burnt)
  !   on a single fuel object per ecosystem, using the same per-fuel routines as SFMainMod.
  !
  !   Simplifications relative to a full FATES run:
  !     - fuel loading is static (no litter dynamics, no fuel removal by fire)
  !     - each ecosystem is treated as its own single-patch "site"
  !     - ignitions use the scalar lightning setting (fates_fire_nignitions * cg_strikes)
  !     - prescribed fire is off
  !     - fire intensity is computed every day as a potential intensity, whether or not
  !       a fire occurs
  !     - vegetation is static: tree/grass/bare fractions and canopy fuel properties are
  !       derived once from each ecosystem's synthetic cohorts (no growth or mortality)
  !     - crown fire is always on (hlm_use_crown_fire is not consulted) and is checked
  !       on days with a wildfire
  !
  !   NOTE: fuel moisture depends on the (shared) Nesterov index, except for moss
  !   moisture, which is set per ecosystem (see SyntheticEcosystems). Ecosystems
  !   otherwise differ only through fuel loading, vegetation (stand structure and the
  !   canopy fuel derived from it), and the soil matric potential used for canopy
  !   water content.
  !

  use FatesConstantsMod,           only : r8 => fates_r8
  use FatesConstantsMod,           only : itrue, ifalse, nearzero
  use FatesConstantsMod,           only : sec_per_min, years_per_day
  use FatesArgumentUtils,          only : command_line_arg
  use FatesUnitTestParamReaderMod, only : ReadParameters
  use FatesTestFireMod,            only : ReadDatmData
  use SyntheticEcosystems,         only : synthetic_ecosystem, GetSyntheticEcosystems
  use SyntheticEcosystems,         only : ecosystem_name_len
  use FatesFactoryMod,             only : InitializeGlobals
  use SyntheticFuelModels,         only : fuel_models_array_class
  use SFNesterovMod,               only : nesterov_index
  use FatesFuelMod,                only : fuel_type, CalculateFuelMoistureNesterov
  use FatesFuelClassesMod,         only : num_fuel_classes, fuel_classes
  use SFMainMod,                   only : UpdateFuelProperties, CalculateFuelRateOfSpread
  use SFMainMod,                   only : CalculateFuelConsumed, DetermineFireType
  use SFMainMod,                   only : CalculateNonRxFracBurnt, CalculateCrownFire
  use CrownFireEquationsMod,       only : PassiveCrownFireIntensity
  use SFEquationsMod,              only : FireDangerIndex, FireIntensity
  use SFParamsMod,                 only : SF_val_fdi_alpha, SF_val_SAV, SF_val_drying_ratio
  use EDParamsMod,                 only : ED_val_nignitions, cg_strikes

  implicit none

  ! LOCALS:
  type(synthetic_ecosystem), allocatable :: ecosystems(:)  ! ecosystems to compare
  type(fuel_models_array_class)          :: fuel_models    ! array of fuel models
  type(nesterov_index),      allocatable :: fireWeather(:) ! fire weather (one per ecosystem)
  type(fuel_type),           allocatable :: fuel(:)        ! fuel (one per ecosystem)
  character(len=:),          allocatable :: param_file     ! input parameter file
  character(len=:),          allocatable :: datm_file      ! input DATM driver file

  ! driver data (time)
  real(r8), allocatable :: temp_degC(:) ! daily air temperature [degC]
  real(r8), allocatable :: precip(:)    ! daily precipitation [mm]
  real(r8), allocatable :: rh(:)        ! daily relative humidity [%]
  real(r8), allocatable :: wind(:)      ! daily wind speed [m/s]

  ! output (time, ecosystem)
  real(r8), allocatable :: NI(:,:)                  ! Nesterov index
  real(r8), allocatable :: FDI(:,:)                 ! fire danger index [0-1]
  real(r8), allocatable :: fuel_moisture(:,:)       ! average fuel moisture, no trunks [m3/m3]
  real(r8), allocatable :: fuel_MEF(:,:)            ! average moisture of extinction, no trunks [m3/m3]
  real(r8), allocatable :: moss_moisture(:,:)       ! moss moisture [m3/m3]
  real(r8), allocatable :: moss_rel_moisture(:,:)   ! moss moisture relative to extinction [-]
  real(r8)              :: class_moisture(num_fuel_classes) ! fire-weather moisture by fuel class [m3/m3]
  real(r8), allocatable :: effective_windspeed(:,:) ! effective wind speed [m/min]
  real(r8), allocatable :: ROS_front(:,:)           ! forward rate of spread [m/min]
  real(r8), allocatable :: ROS_back(:,:)            ! backward rate of spread [m/min]
  real(r8), allocatable :: TFC_ROS(:,:)             ! fuel consumed by spreading fire [kgC/m2]
  real(r8), allocatable :: tau_l(:,:)               ! residence time [min]
  real(r8), allocatable :: FI(:,:)                  ! potential fire intensity, including crown fire [kW/m]
  real(r8), allocatable :: ROS_front_surface(:,:)   ! forward rate of spread of the surface fire [m/min]
  real(r8), allocatable :: FI_surface(:,:)          ! potential surface fire intensity [kW/m]
  integer,  allocatable :: active_crown_fire(:,:)   ! is there an active crown fire? [0/1]
  integer,  allocatable :: passive_crown_fire(:,:)  ! is there a passive crown fire? [0/1]
  real(r8), allocatable :: crown_frac_burnt(:,:)    ! crown fraction burnt [0-1]
  integer,  allocatable :: fire(:,:)                ! does a wildfire occur? [0/1]
  real(r8), allocatable :: FD(:,:)                  ! fire duration [min]
  real(r8), allocatable :: frac_burnt(:,:)          ! fraction burnt [0-1/day]

  ! output (fuel class, ecosystem) and (ecosystem)
  real(r8), allocatable :: fuel_loading(:,:)      ! fuel loading [kgC/m2]
  real(r8), allocatable :: frac_loading(:,:)      ! fractional fuel loading [0-1]
  real(r8), allocatable :: non_trunk_loading(:)   ! non-trunk fuel loading [kgC/m2]
  real(r8), allocatable :: bulk_density(:)        ! fuel bulk density, no trunks [kg/m3]
  real(r8), allocatable :: SAV(:)                 ! fuel SAV, no trunks [/cm]
  real(r8), allocatable :: FI_crown_init(:)       ! surface fire intensity needed to ignite the crown [kW/m]

  real(r8) :: NF              ! ignitions [count/km2/day]
  integer  :: rx_fire         ! prescribed fire? (unused - rx fire off)
  logical  :: rxfire_eligible ! prescribed fire eligible? (unused - rx fire off)
  integer  :: n_days          ! number of days
  integer  :: n_eco           ! number of ecosystems
  integer  :: i, e            ! looping indices
  integer  :: ncid            ! output netcdf id (shared by internal write routines)

  ! CONSTANTS:
  character(len=*), parameter :: out_file = 'fire_regime_out.nc' ! output file
  integer,          parameter :: num_levsoil = 10                ! number of soil layers (synthetic patches)
  real(r8),         parameter :: step_size = 1800.0_r8           ! model step size, for global setup [s]
  real(r8),         parameter :: latitude = 65.0_r8            ! site latitude [degrees] (not used by the Nesterov index)

  ! read in parameter file name and DATM file from command line
  param_file = command_line_arg(1)
  datm_file = command_line_arg(2)

  ! read in parameter file and DATM data
  call ReadParameters(param_file)
  call ReadDatmData(datm_file, temp_degC, precip, rh, wind)
  n_days = size(temp_degC)

  ! get fuel models and ecosystems (ecosystem vegetation is built from cohorts)
  call InitializeGlobals(step_size)
  call fuel_models%GetFuelModels()
  call GetSyntheticEcosystems(ecosystems, num_levsoil)
  n_eco = size(ecosystems)

  ! allocate arrays
  allocate(NI(n_days, n_eco), FDI(n_days, n_eco))
  allocate(fuel_moisture(n_days, n_eco), fuel_MEF(n_days, n_eco))
  allocate(moss_moisture(n_days, n_eco), moss_rel_moisture(n_days, n_eco))
  allocate(effective_windspeed(n_days, n_eco))
  allocate(ROS_front(n_days, n_eco), ROS_back(n_days, n_eco))
  allocate(TFC_ROS(n_days, n_eco), tau_l(n_days, n_eco), FI(n_days, n_eco))
  allocate(fire(n_days, n_eco), FD(n_days, n_eco), frac_burnt(n_days, n_eco))
  allocate(ROS_front_surface(n_days, n_eco), FI_surface(n_days, n_eco))
  allocate(active_crown_fire(n_days, n_eco), passive_crown_fire(n_days, n_eco))
  allocate(crown_frac_burnt(n_days, n_eco))
  allocate(fuel_loading(num_fuel_classes, n_eco), frac_loading(num_fuel_classes, n_eco))
  allocate(non_trunk_loading(n_eco), bulk_density(n_eco), SAV(n_eco))
  allocate(FI_crown_init(n_eco))

  ! ignitions - scalar lightning [count/km2/day]
  NF = ED_val_nignitions*years_per_day*cg_strikes

  ! set up fire weather and fuel for each ecosystem
  allocate(fireWeather(n_eco))
  allocate(fuel(n_eco))
  do e = 1, n_eco
    call fireWeather(e)%Init()
    call fuel(e)%Init()
  end do

  ! daily loop
  do i = 1, n_days
    do e = 1, n_eco

      ! fire weather [m/min for wind]
      call fireWeather(e)%UpdateIndex(temp_degC(i), precip(i), rh(i), wind(i), latitude)
      call fireWeather(e)%UpdateEffectiveWindSpeed(wind(i)*sec_per_min,                  &
        ecosystems(e)%tree_fraction, ecosystems(e)%grass_fraction,                       &
        ecosystems(e)%bare_fraction)
      NI(i,e) = fireWeather(e)%fire_weather_index
      effective_windspeed(i,e) = fireWeather(e)%effective_windspeed
      FDI(i,e) = FireDangerIndex(SF_val_fdi_alpha, NI(i,e))

      ! fuel loading (static) and properties
      call ecosystems(e)%SetFuelLoading(fuel(e), fuel_models)
      
      ! artificial moss moisture: fire-weather moss moisture scaled per ecosystem
      call CalculateFuelMoistureNesterov(SF_val_SAV, SF_val_drying_ratio, NI(i,e),        &
        class_moisture)
      moss_moisture(i,e) = max(ecosystems(e)%moss_moisture_min,                          &
        class_moisture(fuel_classes%moss())*ecosystems(e)%moss_moisture_scaler)
      
      call UpdateFuelProperties(fuel(e), fireWeather(e), moss_moisture(i,e))
      moss_rel_moisture(i,e) = fuel(e)%effective_moisture(fuel_classes%moss())
      fuel_moisture(i,e) = fuel(e)%average_moisture_notrunks
      fuel_MEF(i,e) = fuel(e)%MEF_notrunks
      if (i == 1) then
        fuel_loading(:,e) = fuel(e)%loading(:)
        frac_loading(:,e) = fuel(e)%frac_loading(:)
        non_trunk_loading(e) = fuel(e)%non_trunk_loading
        bulk_density(e) = fuel(e)%bulk_density_notrunks
        SAV(e) = fuel(e)%SAV_notrunks
        FI_crown_init(e) = PassiveCrownFireIntensity(fuel(e)%canopy_base_height,         &
          fuel(e)%canopy_water_content)
      end if

      ! rate of spread [m/min]
      ! (SFMainMod leaves ROS at its previous value when there is no fuel; zero it here)
      if (fuel(e)%non_trunk_loading > nearzero) then
        call CalculateFuelRateOfSpread(fuel(e), effective_windspeed(i,e),                &
          wind(i)*sec_per_min, ROS_front(i,e), ROS_back(i,e))
      else
        ROS_front(i,e) = 0.0_r8
        ROS_back(i,e) = 0.0_r8
      end if

      ! fuel consumed and residence time
      call CalculateFuelConsumed(fuel(e), TFC_ROS(i,e), tau_l(i,e))

      ! potential fire intensity [kW/m]
      FI(i,e) = FireIntensity(TFC_ROS(i,e)/0.45_r8, ROS_front(i,e)/60.0_r8)

      ! fire occurrence (wildfire only)
      call DetermineFireType(FI(i,e), fuel(e)%non_trunk_loading, NF, ifalse,             &
        fire(i,e), rx_fire, rxfire_eligible)

      ! crown fire: updates ROS_front and FI when the crown burns
      ROS_front_surface(i,e) = ROS_front(i,e)
      FI_surface(i,e) = FI(i,e)
      active_crown_fire(i,e) = 0
      passive_crown_fire(i,e) = 0
      crown_frac_burnt(i,e) = 0.0_r8
      if (fire(i,e) == itrue) then
        call CalculateCrownFire(fuel(e), fireWeather(e), wind(i)*sec_per_min,             &
          ecosystems(e)%tree_fraction, ecosystems(e)%grass_fraction,                      &
          ecosystems(e)%bare_fraction, ecosystems(e)%patch_area, TFC_ROS(i,e),             &
          ROS_front(i,e), FI(i,e),                                                        &
          active_crown_fire(i,e), passive_crown_fire(i,e), crown_frac_burnt(i,e))
      end if

      ! area burnt
      FD(i,e) = 0.0_r8
      frac_burnt(i,e) = 0.0_r8
      if (fire(i,e) == itrue) then
        call CalculateNonRxFracBurnt(FDI(i,e), NF, effective_windspeed(i,e),             &
          ecosystems(e)%tree_fraction, ROS_front(i,e), ROS_back(i,e), FD(i,e),           &
          frac_burnt(i,e))
      end if

    end do
  end do

  ! write out data
  call WriteFireRegimeData()

  contains

  !---------------------------------------------------------------------------------------

  subroutine WriteFireRegimeData()
    !
    ! DESCRIPTION:
    ! Writes out data from the test
    !
    use FatesUnitTestIOMod, only : OpenNCFile, CloseNCFile, RegisterNCDims
    use FatesUnitTestIOMod, only : RegisterVar, EndNCDef, WriteVar
    use FatesUnitTestIOMod, only : type_int, type_char

    ! LOCALS:
    character(len=20)                      :: dim_names(4) ! dimension names
    integer                                :: dimIDs(4)    ! dimension IDs
    integer                                :: tID, eID, cID, nameID
    integer                                :: j            ! looping index
    integer, allocatable                   :: time_index(:), eco_index(:), class_index(:)
    character(len=ecosystem_name_len)      :: names(n_eco)
    integer                                :: idNI, idFDI, idT, idP, idRH, idW
    integer                                :: idMoist, idMEF, idEW, idROSf, idROSb
    integer                                :: idTFC, idTau, idFI, idFire, idFD, idFB
    integer                                :: idLoad, idFrac, idNTL, idBD, idSAV
    integer                                :: idTree, idGrass, idMoss, idFM
    integer                                :: idMossM, idMossRM, idMossS, idMossMin
    integer                                :: idROSs, idFIs, idAct, idPas, idCFB
    integer                                :: idCBH, idCBD, idCFL, idCWC, idFIinit

    allocate(time_index(n_days), eco_index(n_eco), class_index(num_fuel_classes))
    time_index = [(j, j = 1, n_days)]
    eco_index = [(j, j = 1, n_eco)]
    class_index = [(j, j = 1, num_fuel_classes)]
    do j = 1, n_eco
      names(j) = ecosystems(j)%name
    end do

    dim_names = [character(len=20) :: 'time', 'ecosystem', 'fuel_class', 'name_len']

    call OpenNCFile(trim(out_file), ncid, 'readwrite')
    call RegisterNCDims(ncid, dim_names, (/n_days, n_eco, num_fuel_classes,              &
      ecosystem_name_len/), 4, dimIDs)

    ! dimension variables
    call RegisterVar(ncid, 'time', dimIDs(1:1), type_int,                                &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'days', 'day of simulation'], 2, tID)
    call RegisterVar(ncid, 'ecosystem', dimIDs(2:2), type_int,                           &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'ecosystem index'], 2, eID)
    call RegisterVar(ncid, 'fuel_class', dimIDs(3:3), type_int,                          &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fuel class index'], 2, cID)
    call RegisterVar(ncid, 'ecosystem_name', (/dimIDs(4), dimIDs(2)/), type_char,        &
      [character(len=20) :: 'long_name'], [character(len=150) :: 'ecosystem name'],      &
      1, nameID)

    ! driver data (time)
    call RegDouble('temp_degC', dimIDs(1:1), 'degrees C', 'air temperature', idT)
    call RegDouble('precip', dimIDs(1:1), 'mm', 'precipitation', idP)
    call RegDouble('RH', dimIDs(1:1), '%', 'relative humidity', idRH)
    call RegDouble('wind', dimIDs(1:1), 'm s-1', 'wind speed', idW)

    ! (time, ecosystem)
    call RegDouble('NI', dimIDs(1:2), '', 'Nesterov index', idNI)
    call RegDouble('FDI', dimIDs(1:2), '', 'fire danger index', idFDI)
    call RegDouble('fuel_moisture', dimIDs(1:2), 'm3 m-3',                               &
      'average fuel moisture (no trunks)', idMoist)
    call RegDouble('fuel_MEF', dimIDs(1:2), 'm3 m-3',                                    &
      'average fuel moisture of extinction (no trunks)', idMEF)
    call RegDouble('effective_windspeed', dimIDs(1:2), 'm min-1',                        &
      'effective wind speed', idEW)
    call RegDouble('ROS_front', dimIDs(1:2), 'm min-1', 'forward rate of spread', idROSf)
    call RegDouble('ROS_back', dimIDs(1:2), 'm min-1', 'backward rate of spread', idROSb)
    call RegDouble('TFC_ROS', dimIDs(1:2), 'kgC m-2',                                    &
      'fuel consumed by spreading fire', idTFC)
    call RegDouble('tau_l', dimIDs(1:2), 'min', 'fire residence time', idTau)
    call RegDouble('FI', dimIDs(1:2), 'kW m-1',                                          &
      'potential fire intensity, including crown fire', idFI)
    call RegDouble('ROS_front_surface', dimIDs(1:2), 'm min-1',                          &
      'forward rate of spread of the surface fire', idROSs)
    call RegDouble('FI_surface', dimIDs(1:2), 'kW m-1',                                  &
      'potential surface fire intensity', idFIs)
    call RegisterVar(ncid, 'active_crown_fire', dimIDs(1:2), type_int,                   &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'active crown fire occurrence (0/1)'], 2, idAct)
    call RegisterVar(ncid, 'passive_crown_fire', dimIDs(1:2), type_int,                  &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'passive crown fire occurrence (0/1)'], 2, idPas)
    call RegDouble('crown_frac_burnt', dimIDs(1:2), '', 'crown fraction burnt', idCFB)
    call RegisterVar(ncid, 'fire', dimIDs(1:2), type_int,                                &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'wildfire occurrence (0/1)'], 2, idFire)
    call RegDouble('FD', dimIDs(1:2), 'min', 'fire duration', idFD)
    call RegDouble('frac_burnt', dimIDs(1:2), 'day-1', 'fraction of area burnt', idFB)

    ! (fuel class, ecosystem)
    call RegDouble('fuel_loading', dimIDs(3:2:-1), 'kgC m-2', 'fuel loading', idLoad)
    call RegDouble('frac_loading', dimIDs(3:2:-1), '', 'fractional fuel loading', idFrac)

    ! (ecosystem)
    call RegDouble('non_trunk_loading', dimIDs(2:2), 'kgC m-2',                          &
      'non-trunk fuel loading', idNTL)
    call RegDouble('bulk_density', dimIDs(2:2), 'kg m-3', 'fuel bulk density', idBD)
    call RegDouble('SAV', dimIDs(2:2), 'cm-1', 'fuel surface area to volume ratio', idSAV)
    call RegDouble('tree_fraction', dimIDs(2:2), '', 'tree fraction', idTree)
    call RegDouble('grass_fraction', dimIDs(2:2), '', 'grass fraction', idGrass)
    call RegDouble('canopy_base_height', dimIDs(2:2), 'm', 'canopy base height', idCBH)
    call RegDouble('canopy_bulk_density', dimIDs(2:2), 'kg m-3',                         &
      'canopy fuel bulk density', idCBD)
    call RegDouble('canopy_fuel_load', dimIDs(2:2), 'kg m-2',                            &
      'canopy fuel load per unit ground area', idCFL)
    call RegDouble('canopy_water_content', dimIDs(2:2), '%', 'canopy water content', idCWC)
    call RegDouble('FI_crown_init', dimIDs(2:2), 'kW m-1',                               &
      'surface fire intensity needed to ignite the crown', idFIinit)
    call RegDouble('moss_loading', dimIDs(2:2), 'kgC m-2', 'moss loading', idMoss)
    call RegDouble('moss_moisture_scaler', dimIDs(2:2), '',                              &
      'multiplier on fire-weather moss moisture', idMossS)
    call RegDouble('moss_moisture_min', dimIDs(2:2), 'm3 m-3', 'minimum moss moisture',   &
      idMossMin)
    call RegDouble('moss_moisture', dimIDs(1:2), 'm3 m-3', 'moss moisture', idMossM)
    call RegDouble('moss_rel_moisture', dimIDs(1:2), '',                                 &
      'moss moisture relative to moisture of extinction', idMossRM)
    call RegisterVar(ncid, 'fuel_model', dimIDs(2:2), type_int,                          &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fuel model index'], 2, idFM)

    call EndNCDef(ncid)

    call WriteVar(ncid, tID, time_index)
    call WriteVar(ncid, eID, eco_index)
    call WriteVar(ncid, cID, class_index)
    call WriteVar(ncid, nameID, names)
    call WriteVar(ncid, idT, temp_degC)
    call WriteVar(ncid, idP, precip)
    call WriteVar(ncid, idRH, rh)
    call WriteVar(ncid, idW, wind)
    call WriteVar(ncid, idNI, NI)
    call WriteVar(ncid, idFDI, FDI)
    call WriteVar(ncid, idMoist, fuel_moisture)
    call WriteVar(ncid, idMEF, fuel_MEF)
    call WriteVar(ncid, idEW, effective_windspeed)
    call WriteVar(ncid, idROSf, ROS_front)
    call WriteVar(ncid, idROSb, ROS_back)
    call WriteVar(ncid, idTFC, TFC_ROS)
    call WriteVar(ncid, idTau, tau_l)
    call WriteVar(ncid, idFI, FI)
    call WriteVar(ncid, idROSs, ROS_front_surface)
    call WriteVar(ncid, idFIs, FI_surface)
    call WriteVar(ncid, idAct, active_crown_fire)
    call WriteVar(ncid, idPas, passive_crown_fire)
    call WriteVar(ncid, idCFB, crown_frac_burnt)
    call WriteVar(ncid, idFire, fire)
    call WriteVar(ncid, idFD, FD)
    call WriteVar(ncid, idFB, frac_burnt)
    call WriteVar(ncid, idLoad, fuel_loading)
    call WriteVar(ncid, idFrac, frac_loading)
    call WriteVar(ncid, idNTL, non_trunk_loading)
    call WriteVar(ncid, idBD, bulk_density)
    call WriteVar(ncid, idSAV, SAV)
    call WriteVar(ncid, idTree, ecosystems(:)%tree_fraction)
    call WriteVar(ncid, idGrass, ecosystems(:)%grass_fraction)
    call WriteVar(ncid, idCBH, ecosystems(:)%canopy_base_height)
    call WriteVar(ncid, idCBD, ecosystems(:)%canopy_bulk_density)
    call WriteVar(ncid, idCFL, ecosystems(:)%canopy_fuel_load/ecosystems(:)%patch_area)
    call WriteVar(ncid, idCWC, ecosystems(:)%canopy_water_content)
    call WriteVar(ncid, idFIinit, FI_crown_init)
    call WriteVar(ncid, idMoss, ecosystems(:)%moss)
    call WriteVar(ncid, idMossS, ecosystems(:)%moss_moisture_scaler)
    call WriteVar(ncid, idMossMin, ecosystems(:)%moss_moisture_min)
    call WriteVar(ncid, idMossM, moss_moisture)
    call WriteVar(ncid, idMossRM, moss_rel_moisture)
    call WriteVar(ncid, idFM, ecosystems(:)%fuel_model_index)

    call CloseNCFile(ncid)

  end subroutine WriteFireRegimeData

  !---------------------------------------------------------------------------------------

  subroutine RegDouble(var_name, dims, units, long_name, varID)
    !
    ! DESCRIPTION:
    ! Helper to register a double variable with units and long_name
    !
    use FatesUnitTestIOMod, only : RegisterVar, type_double

    character(len=*), intent(in)  :: var_name
    integer,          intent(in)  :: dims(:)
    character(len=*), intent(in)  :: units
    character(len=*), intent(in)  :: long_name
    integer,          intent(out) :: varID

    call RegisterVar(ncid, var_name, dims, type_double,                              &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: units, long_name], 2, varID)

  end subroutine RegDouble

end program FatesTestFireRegime
