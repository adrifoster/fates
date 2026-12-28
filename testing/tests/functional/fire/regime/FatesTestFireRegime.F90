program FatesTestFireRegime
  !
  ! DESCRIPTION:
  !   Compares fire regimes of synthetic ecosystems (e.g. upland vs. lowland) driven by
  !   the same daily weather, under each fire weather scheme (Nesterov index and the
  !   Canadian Fire Weather System). Runs the SPITFIRE daily chain (fuel properties ->
  !   fire danger -> rate of spread -> fuel consumed / intensity -> fire occurrence ->
  !   crown fire -> area burnt) on a single fuel object per ecosystem and fire weather
  !   scheme, using the same per-fuel routines as SFMainMod.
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
  !     - the CFWS fire danger index is calculated from the buildup index (BUI) with a
  !       provisional coefficient set in this test (fdi_alpha_bui), not a model parameter
  !
  !   NOTE: fuel moisture depends on the (shared) fire weather of each scheme, except for
  !   moss moisture, which is that scheme's moss moisture scaled per ecosystem (see
  !   SyntheticEcosystems). Within a fire weather scheme, ecosystems
  !   otherwise differ only through fuel loading, vegetation (stand structure and the
  !   canopy fuel derived from it), and the soil matric potential used for canopy
  !   water content.
  !

  use FatesConstantsMod,           only : r8 => fates_r8
  use FatesConstantsMod,           only : itrue, ifalse, nearzero
  use FatesConstantsMod,           only : sec_per_min, years_per_day
  use FatesInterfaceTypesMod,      only : hlm_current_month
  use FatesArgumentUtils,          only : command_line_arg
  use FatesUnitTestParamReaderMod, only : ReadParameters
  use FatesTestFireMod,            only : ReadDatmData
  use SyntheticEcosystems,         only : synthetic_ecosystem, GetSyntheticEcosystems
  use SyntheticEcosystems,         only : ecosystem_name_len
  use FatesFactoryMod,             only : InitializeGlobals
  use SyntheticFuelModels,         only : fuel_models_array_class
  use SFFireWeatherMod,            only : fire_weather
  use SFNesterovMod,               only : nesterov_index
  use SFCanadianFireWeatherMod,    only : canadian_fire_weather
  use FatesFuelMod,                only : fuel_type
  use FatesFuelClassesMod,         only : num_fuel_classes, fuel_classes
  use SFMainMod,                   only : UpdateFuelProperties, CalculateFuelRateOfSpread
  use SFMainMod,                   only : CalculateFuelConsumed, DetermineFireType
  use SFMainMod,                   only : CalculateNonRxFracBurnt, CalculateCrownFire
  use CrownFireEquationsMod,       only : PassiveCrownFireIntensity
  use SFEquationsMod,              only : FireDangerIndexNesterov
  use SFEquationsMod,              only : FireIntensity
  use SFParamsMod,                 only : SF_val_fdi_alpha, SF_val_SAV, SF_val_drying_ratio
  use EDParamsMod,                 only : ED_val_nignitions, cg_strikes

  implicit none

  ! holder so that each element of an array can have its own fire weather type
  type :: fire_weather_holder
    class(fire_weather), allocatable :: fw
  end type fire_weather_holder

  ! LOCALS:
  type(synthetic_ecosystem), allocatable :: ecosystems(:)  ! ecosystems to compare
  type(fuel_models_array_class)          :: fuel_models    ! array of fuel models
  type(fire_weather_holder), allocatable :: fireWeather(:,:) ! fire weather (ecosystem, fire weather scheme)
  type(fuel_type),           allocatable :: fuel(:,:)        ! fuel (ecosystem, fire weather scheme)
  character(len=:),          allocatable :: param_file     ! input parameter file
  character(len=:),          allocatable :: datm_file      ! input DATM driver file

  ! driver data (time)
  real(r8), allocatable :: temp_degC(:) ! daily air temperature [degC]
  real(r8), allocatable :: precip(:)    ! daily precipitation [mm]
  real(r8), allocatable :: rh(:)        ! daily relative humidity [%]
  real(r8), allocatable :: wind(:)      ! daily wind speed [m/s]

  ! output (time) - fire weather indices do not depend on ecosystem
  real(r8), allocatable :: NI(:)                    ! Nesterov index
  real(r8), allocatable :: FFMC(:)                  ! fine fuel moisture code
  real(r8), allocatable :: DMC(:)                   ! duff moisture code
  real(r8), allocatable :: ISI(:)                   ! initial spread index
  real(r8), allocatable :: DC(:)                    ! drought code
  real(r8), allocatable :: BUI(:)                   ! buildup index
  real(r8), allocatable :: FWI(:)                   ! fire weather index

  ! output (time, ecosystem, fire weather scheme)
  real(r8), allocatable :: FDI(:,:,:)               ! fire danger index [0-1]
  real(r8), allocatable :: fuel_moisture(:,:,:)       ! average fuel moisture, no trunks [m3/m3]
  real(r8), allocatable :: fuel_MEF(:,:,:)            ! average moisture of extinction, no trunks [m3/m3]
  real(r8), allocatable :: moss_moisture(:,:,:)       ! moss moisture [m3/m3]
  real(r8), allocatable :: moss_rel_moisture(:,:,:)   ! moss moisture relative to extinction [-]
  real(r8)              :: class_moisture(num_fuel_classes) ! fire-weather moisture by fuel class [m3/m3]
  real(r8), allocatable :: effective_windspeed(:,:,:) ! effective wind speed [m/min]
  real(r8), allocatable :: ROS_front(:,:,:)           ! forward rate of spread [m/min]
  real(r8), allocatable :: ROS_back(:,:,:)            ! backward rate of spread [m/min]
  real(r8), allocatable :: TFC_ROS(:,:,:)             ! fuel consumed by spreading fire [kgC/m2]
  real(r8), allocatable :: tau_l(:,:,:)               ! residence time [min]
  real(r8), allocatable :: trunk_consumed(:,:,:)      ! trunk fuel consumed [kgC/m2]
  real(r8), allocatable :: FI(:,:,:)                  ! potential fire intensity, including crown fire [kW/m]
  real(r8), allocatable :: ROS_front_surface(:,:,:)   ! forward rate of spread of the surface fire [m/min]
  real(r8), allocatable :: FI_surface(:,:,:)          ! potential surface fire intensity [kW/m]
  integer,  allocatable :: active_crown_fire(:,:,:)   ! is there an active crown fire? [0/1]
  integer,  allocatable :: passive_crown_fire(:,:,:)  ! is there a passive crown fire? [0/1]
  real(r8), allocatable :: crown_frac_burnt(:,:,:)    ! crown fraction burnt [0-1]
  integer,  allocatable :: fire(:,:,:)                ! does a wildfire occur? [0/1]
  real(r8), allocatable :: FD(:,:,:)                  ! fire duration [min]
  real(r8), allocatable :: frac_burnt(:,:,:)          ! fraction burnt [0-1/day]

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
  integer  :: i, e, w         ! looping indices
  integer  :: ncid            ! output netcdf id (shared by internal write routines)

  ! CONSTANTS:
  character(len=*), parameter :: out_file = 'fire_regime_out.nc' ! output file
  integer,          parameter :: num_levsoil = 10                ! number of soil layers (synthetic patches)
  real(r8),         parameter :: step_size = 1800.0_r8           ! model step size, for global setup [s]
  real(r8),         parameter :: latitude = 61.18_r8           ! latitude of DATM station (Fort Resolution A) [degrees]
  integer,          parameter :: n_fw = 2                        ! number of fire weather schemes
  integer,          parameter :: fw_nesterov = 1                 ! index of Nesterov index scheme
  integer,          parameter :: fw_cfws = 2                     ! index of Canadian Fire Weather System scheme
  ! PROVISIONAL: least-squares fit of 1 - exp(-a*BUI) to the Nesterov-based FDI for the
  ! FTRES2014 forcing, so the two schemes have comparable FDI; not a calibrated value
  real(r8),         parameter :: fdi_alpha_bui = 0.0076_r8       ! CFWS FDI scaling on BUI [unitless]
  ! The DATM data cover one year, so the CFWS is spun up by running it over the same year
  ! first; this gives the Drought Code overwintering a previous fall to start from
  logical,          parameter :: spin_up_cfws = .true.           ! spin up the CFWS over the DATM year?
  character(len=ecosystem_name_len), parameter :: fire_weather_names(n_fw) =             &
    [character(len=ecosystem_name_len) :: 'Nesterov', 'CFWS']    ! fire weather scheme names
  integer, dimension(12), parameter :: last_day = [31, 59, 90, 120, 151, 181, 212, 243,   &
    273, 304, 334, 365]                                          ! last day of year in each month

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
  allocate(NI(n_days), FFMC(n_days), DMC(n_days), ISI(n_days), DC(n_days), BUI(n_days), FWI(n_days))
  allocate(FDI(n_days, n_eco, n_fw))
  allocate(fuel_moisture(n_days, n_eco, n_fw), fuel_MEF(n_days, n_eco, n_fw))
  allocate(moss_moisture(n_days, n_eco, n_fw), moss_rel_moisture(n_days, n_eco, n_fw))
  allocate(effective_windspeed(n_days, n_eco, n_fw))
  allocate(ROS_front(n_days, n_eco, n_fw), ROS_back(n_days, n_eco, n_fw))
  allocate(trunk_consumed(n_days, n_eco, n_fw))
  allocate(TFC_ROS(n_days, n_eco, n_fw), tau_l(n_days, n_eco, n_fw), FI(n_days, n_eco, n_fw))
  allocate(fire(n_days, n_eco, n_fw), FD(n_days, n_eco, n_fw), frac_burnt(n_days, n_eco, n_fw))
  allocate(ROS_front_surface(n_days, n_eco, n_fw), FI_surface(n_days, n_eco, n_fw))
  allocate(active_crown_fire(n_days, n_eco, n_fw), passive_crown_fire(n_days, n_eco, n_fw))
  allocate(crown_frac_burnt(n_days, n_eco, n_fw))
  allocate(fuel_loading(num_fuel_classes, n_eco), frac_loading(num_fuel_classes, n_eco))
  allocate(non_trunk_loading(n_eco), bulk_density(n_eco), SAV(n_eco))
  allocate(FI_crown_init(n_eco))

  ! ignitions - scalar lightning [count/km2/day]
  NF = ED_val_nignitions*years_per_day*cg_strikes

  ! set up fire weather and fuel for each ecosystem and fire weather scheme
  allocate(fireWeather(n_eco, n_fw))
  allocate(fuel(n_eco, n_fw))
  do w = 1, n_fw
    do e = 1, n_eco
      select case (w)
        case (fw_nesterov)
          allocate(nesterov_index :: fireWeather(e,w)%fw)
        case (fw_cfws)
          allocate(canadian_fire_weather :: fireWeather(e,w)%fw)
      end select
      call fireWeather(e,w)%fw%Init()
      call fuel(e,w)%Init()
    end do
  end do

  ! CFWS spin-up (DATM data start on January 1)
  if (spin_up_cfws) then
    hlm_current_month = 1
    do i = 1, n_days
      if (hlm_current_month < 12) then
        if (i > last_day(hlm_current_month)) hlm_current_month = hlm_current_month + 1
      end if
      do e = 1, n_eco
        call fireWeather(e,fw_cfws)%fw%UpdateIndex(temp_degC(i), precip(i), rh(i), wind(i), latitude)
      end do
    end do
  end if

  ! daily loop (DATM data start on January 1)
  hlm_current_month = 1
  do i = 1, n_days

    ! month of year, used for CFWS day-length adjustment
    if (hlm_current_month < 12) then
      if (i > last_day(hlm_current_month)) hlm_current_month = hlm_current_month + 1
    end if

    do w = 1, n_fw
      do e = 1, n_eco

        ! fire weather [m/min for wind]
        call fireWeather(e,w)%fw%UpdateIndex(temp_degC(i), precip(i), rh(i), wind(i), latitude)
        call fireWeather(e,w)%fw%UpdateEffectiveWindSpeed(wind(i)*sec_per_min,           &
          ecosystems(e)%tree_fraction, ecosystems(e)%grass_fraction,                     &
          ecosystems(e)%bare_fraction)
        effective_windspeed(i,e,w) = fireWeather(e,w)%fw%effective_windspeed

        ! fire weather indices are the same for every ecosystem
        if (e == 1) then
          select type (fw => fireWeather(e,w)%fw)
            class is (nesterov_index)
              NI(i) = fw%fire_weather_index
            class is (canadian_fire_weather)
              FFMC(i) = fw%ffmc
              DMC(i) = fw%dmc
              ISI(i) = fw%isi
              DC(i) = fw%dc
              BUI(i) = fw%bui
              FWI(i) = fw%fwi
          end select
        end if

        ! fuel loading (static)
        call ecosystems(e)%SetFuelLoading(fuel(e,w), fuel_models)

        ! artificial moss moisture: this scheme's moss moisture scaled per ecosystem
        ! (UpdateFuelMoisture returns zero moisture until loading has been summed)
        call fuel(e,w)%SumLoading()
        call fuel(e,w)%UpdateFuelMoisture(SF_val_SAV, SF_val_drying_ratio,               &
          fireWeather(e,w)%fw, class_moisture=class_moisture)
        moss_moisture(i,e,w) = max(ecosystems(e)%moss_moisture_min,                      &
          class_moisture(fuel_classes%moss())*ecosystems(e)%moss_moisture_scaler)

        ! fuel properties
        call UpdateFuelProperties(fuel(e,w), fireWeather(e,w)%fw, moss_moisture(i,e,w))
        moss_rel_moisture(i,e,w) = fuel(e,w)%effective_moisture(fuel_classes%moss())
        fuel_moisture(i,e,w) = fuel(e,w)%average_moisture_notrunks
        fuel_MEF(i,e,w) = fuel(e,w)%MEF_notrunks
        if (i == 1 .and. w == 1) then
          fuel_loading(:,e) = fuel(e,w)%loading(:)
          frac_loading(:,e) = fuel(e,w)%frac_loading(:)
          non_trunk_loading(e) = fuel(e,w)%non_trunk_loading
          bulk_density(e) = fuel(e,w)%bulk_density_notrunks
          SAV(e) = fuel(e,w)%SAV_notrunks
          FI_crown_init(e) = PassiveCrownFireIntensity(fuel(e,w)%canopy_base_height,     &
            fuel(e,w)%canopy_water_content)
        end if

        ! fire danger index [0-1]
        select type (fw => fireWeather(e,w)%fw)
          class is (nesterov_index)
            FDI(i,e,w) = FireDangerIndexNesterov(SF_val_fdi_alpha, fw%fire_weather_index)
          class is (canadian_fire_weather)
            ! same saturating form as the Nesterov FDI, driven by the buildup index
            FDI(i,e,w) = FireDangerIndexNesterov(fdi_alpha_bui, fw%bui)
        end select

        ! rate of spread [m/min]
        ! (SFMainMod leaves ROS at its previous value when there is no fuel; zero it here)
        if (fuel(e,w)%non_trunk_loading > nearzero) then
          call CalculateFuelRateOfSpread(fuel(e,w), effective_windspeed(i,e,w),          &
            wind(i)*sec_per_min, ROS_front(i,e,w), ROS_back(i,e,w))
        else
          ROS_front(i,e,w) = 0.0_r8
          ROS_back(i,e,w) = 0.0_r8
        end if

        ! fuel consumed and residence time
        call CalculateFuelConsumed(fuel(e,w), TFC_ROS(i,e,w), tau_l(i,e,w))
        trunk_consumed(i,e,w) = fuel(e,w)%frac_burnt(fuel_classes%trunks())*fuel(e,w)%loading(fuel_classes%trunks())

        ! potential fire intensity [kW/m]
        FI(i,e,w) = FireIntensity(TFC_ROS(i,e,w)/0.45_r8, ROS_front(i,e,w)/60.0_r8)

        ! fire occurrence (wildfire only)
        call DetermineFireType(FI(i,e,w), fuel(e,w)%non_trunk_loading, NF, ifalse,       &
          fire(i,e,w), rx_fire, rxfire_eligible)

        ! crown fire: updates ROS_front and FI when the crown burns
        ROS_front_surface(i,e,w) = ROS_front(i,e,w)
        FI_surface(i,e,w) = FI(i,e,w)
        active_crown_fire(i,e,w) = 0
        passive_crown_fire(i,e,w) = 0
        crown_frac_burnt(i,e,w) = 0.0_r8
        if (fire(i,e,w) == itrue) then
          call CalculateCrownFire(fuel(e,w), fireWeather(e,w)%fw, wind(i)*sec_per_min,    &
            ecosystems(e)%tree_fraction, ecosystems(e)%grass_fraction,                    &
            ecosystems(e)%bare_fraction, ecosystems(e)%patch_area, TFC_ROS(i,e,w),         &
            ROS_front(i,e,w), FI(i,e,w),                                                  &
            active_crown_fire(i,e,w), passive_crown_fire(i,e,w), crown_frac_burnt(i,e,w))
        end if

        ! area burnt
        FD(i,e,w) = 0.0_r8
        frac_burnt(i,e,w) = 0.0_r8
        if (fire(i,e,w) == itrue) then
          call CalculateNonRxFracBurnt(FDI(i,e,w), NF, effective_windspeed(i,e,w),       &
            ecosystems(e)%tree_fraction, ROS_front(i,e,w), ROS_back(i,e,w), FD(i,e,w),   &
            frac_burnt(i,e,w))
        end if

      end do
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
    character(len=20)                      :: dim_names(5) ! dimension names
    integer                                :: dimIDs(5)    ! dimension IDs
    integer                                :: tID, eID, wID, cID, nameID, fwNameID
    integer                                :: j            ! looping index
    integer, allocatable                   :: time_index(:), eco_index(:), class_index(:)
    integer, allocatable                   :: fw_index(:)
    character(len=ecosystem_name_len)      :: names(n_eco)
    integer                                :: idNI, idFDI, idT, idP, idRH, idW
    integer                                :: idFFMC, idDMC, idISI, idDC, idBUI, idFWI
    integer                                :: tef(3)       ! (time, ecosystem, fire weather) dimension IDs
    integer                                :: idMoist, idMEF, idEW, idROSf, idROSb
    integer                                :: idTFC, idTrunk, idTau, idFI, idFire, idFD, idFB
    integer                                :: idLoad, idFrac, idNTL, idBD, idSAV
    integer                                :: idTree, idGrass, idMoss, idFM
    integer                                :: idMossM, idMossRM, idMossS, idMossMin
    integer                                :: idROSs, idFIs, idAct, idPas, idCFB
    integer                                :: idCBH, idCBD, idCFL, idCWC, idFIinit

    allocate(time_index(n_days), eco_index(n_eco), class_index(num_fuel_classes))
    allocate(fw_index(n_fw))
    fw_index = [(j, j = 1, n_fw)]
    time_index = [(j, j = 1, n_days)]
    eco_index = [(j, j = 1, n_eco)]
    class_index = [(j, j = 1, num_fuel_classes)]
    do j = 1, n_eco
      names(j) = ecosystems(j)%name
    end do

    dim_names = [character(len=20) :: 'time', 'ecosystem', 'fire_weather', 'fuel_class',  &
      'name_len']

    call OpenNCFile(trim(out_file), ncid, 'readwrite')
    call RegisterNCDims(ncid, dim_names, (/n_days, n_eco, n_fw, num_fuel_classes,        &
      ecosystem_name_len/), 5, dimIDs)
    tef = dimIDs(1:3)

    ! dimension variables
    call RegisterVar(ncid, 'time', dimIDs(1:1), type_int,                                &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'days', 'day of simulation'], 2, tID)
    call RegisterVar(ncid, 'ecosystem', dimIDs(2:2), type_int,                           &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'ecosystem index'], 2, eID)
    call RegisterVar(ncid, 'fire_weather', dimIDs(3:3), type_int,                        &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fire weather scheme index'], 2, wID)
    call RegisterVar(ncid, 'fuel_class', dimIDs(4:4), type_int,                          &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fuel class index'], 2, cID)
    call RegisterVar(ncid, 'ecosystem_name', (/dimIDs(5), dimIDs(2)/), type_char,        &
      [character(len=20) :: 'long_name'], [character(len=150) :: 'ecosystem name'],      &
      1, nameID)
    call RegisterVar(ncid, 'fire_weather_name', (/dimIDs(5), dimIDs(3)/), type_char,     &
      [character(len=20) :: 'long_name'], [character(len=150) :: 'fire weather scheme name'], &
      1, fwNameID)

    ! driver data (time)
    call RegDouble('temp_degC', dimIDs(1:1), 'degrees C', 'air temperature', idT)
    call RegDouble('precip', dimIDs(1:1), 'mm', 'precipitation', idP)
    call RegDouble('RH', dimIDs(1:1), '%', 'relative humidity', idRH)
    call RegDouble('wind', dimIDs(1:1), 'm s-1', 'wind speed', idW)

    ! fire weather indices (time)
    call RegDouble('NI', dimIDs(1:1), '', 'Nesterov index', idNI)
    call RegDouble('FFMC', dimIDs(1:1), '', 'fine fuel moisture code', idFFMC)
    call RegDouble('DMC', dimIDs(1:1), '', 'duff moisture code', idDMC)
    call RegDouble('ISI', dimIDs(1:1), '', 'initial spread index', idISI)
    call RegDouble('DC', dimIDs(1:1), '', 'drought code', idDC)
    call RegDouble('BUI', dimIDs(1:1), '', 'buildup index', idBUI)
    call RegDouble('FWI', dimIDs(1:1), '', 'fire weather index', idFWI)

    ! (time, ecosystem, fire weather)
    call RegDouble('FDI', tef, '', 'fire danger index', idFDI)
    call RegDouble('fuel_moisture', tef, 'm3 m-3',                               &
      'average fuel moisture (no trunks)', idMoist)
    call RegDouble('fuel_MEF', tef, 'm3 m-3',                                    &
      'average fuel moisture of extinction (no trunks)', idMEF)
    call RegDouble('effective_windspeed', tef, 'm min-1',                        &
      'effective wind speed', idEW)
    call RegDouble('ROS_front', tef, 'm min-1', 'forward rate of spread', idROSf)
    call RegDouble('ROS_back', tef, 'm min-1', 'backward rate of spread', idROSb)
    call RegDouble('TFC_ROS', tef, 'kgC m-2',                                    &
      'fuel consumed by spreading fire', idTFC)
    call RegDouble('trunk_consumed', tef, 'kgC m-2', 'trunk fuel consumed', idTrunk)
    call RegDouble('tau_l', tef, 'min', 'fire residence time', idTau)
    call RegDouble('FI', tef, 'kW m-1',                                          &
      'potential fire intensity, including crown fire', idFI)
    call RegDouble('ROS_front_surface', tef, 'm min-1',                          &
      'forward rate of spread of the surface fire', idROSs)
    call RegDouble('FI_surface', tef, 'kW m-1',                                  &
      'potential surface fire intensity', idFIs)
    call RegisterVar(ncid, 'active_crown_fire', tef, type_int,                   &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'active crown fire occurrence (0/1)'], 2, idAct)
    call RegisterVar(ncid, 'passive_crown_fire', tef, type_int,                  &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'passive crown fire occurrence (0/1)'], 2, idPas)
    call RegDouble('crown_frac_burnt', tef, '', 'crown fraction burnt', idCFB)
    call RegisterVar(ncid, 'fire', tef, type_int,                                &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'wildfire occurrence (0/1)'], 2, idFire)
    call RegDouble('FD', tef, 'min', 'fire duration', idFD)
    call RegDouble('frac_burnt', tef, 'day-1', 'fraction of area burnt', idFB)

    ! (fuel class, ecosystem)
    call RegDouble('fuel_loading', (/dimIDs(4), dimIDs(2)/), 'kgC m-2', 'fuel loading', idLoad)
    call RegDouble('frac_loading', (/dimIDs(4), dimIDs(2)/), '', 'fractional fuel loading', idFrac)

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
    call RegDouble('moss_moisture', tef, 'm3 m-3', 'moss moisture', idMossM)
    call RegDouble('moss_rel_moisture', tef, '',                                 &
      'moss moisture relative to moisture of extinction', idMossRM)
    call RegisterVar(ncid, 'fuel_model', dimIDs(2:2), type_int,                          &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fuel model index'], 2, idFM)

    call EndNCDef(ncid)

    call WriteVar(ncid, tID, time_index)
    call WriteVar(ncid, eID, eco_index)
    call WriteVar(ncid, wID, fw_index)
    call WriteVar(ncid, cID, class_index)
    call WriteVar(ncid, nameID, names)
    call WriteVar(ncid, fwNameID, fire_weather_names)
    call WriteVar(ncid, idT, temp_degC)
    call WriteVar(ncid, idP, precip)
    call WriteVar(ncid, idRH, rh)
    call WriteVar(ncid, idW, wind)
    call WriteVar(ncid, idNI, NI)
    call WriteVar(ncid, idFFMC, FFMC)
    call WriteVar(ncid, idDMC, DMC)
    call WriteVar(ncid, idISI, ISI)
    call WriteVar(ncid, idDC, DC)
    call WriteVar(ncid, idBUI, BUI)
    call WriteVar(ncid, idFWI, FWI)
    call WriteVar(ncid, idFDI, FDI)
    call WriteVar(ncid, idMoist, fuel_moisture)
    call WriteVar(ncid, idMEF, fuel_MEF)
    call WriteVar(ncid, idEW, effective_windspeed)
    call WriteVar(ncid, idROSf, ROS_front)
    call WriteVar(ncid, idROSb, ROS_back)
    call WriteVar(ncid, idTFC, TFC_ROS)
    call WriteVar(ncid, idTau, tau_l)
    call WriteVar(ncid, idTrunk, trunk_consumed)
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
