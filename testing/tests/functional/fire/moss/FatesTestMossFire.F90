program FatesTestMossFire
  !
  ! DESCRIPTION:
  !   Functional test of the moss (non-vascular phototroph) wetness and fire pathway.
  !   It drives the production FATES routines directly and writes their response surfaces
  !   to netCDF for plotting:
  !
  !   1. Wetness proxy: fates_patch_type%UpdateMossFwetTot over a grid of top-soil
  !      saturation x canopy water storage fraction -> fwet_moss_tot.
  !   2. Physiology response to wetness: MossWetnessScaler (vcmax scaler) and
  !      MossCO2FilmFactor (boundary-layer CO2 supply) as functions of fwet.
  !   3. Moss fuel: fuel_type%UpdateFuelMoisture and fuel_type%CalculateFuelBurnt over
  !      fwet_moss_tot -> live/dead moss moisture, relative moisture, fraction burnt.
  !   4. Fire behaviour: Rothermel rate of spread, fuel consumed and fireline intensity
  !      over fwet_moss_tot x Nesterov index, for fuel models with and without moss.
  !      The ROS chain mirrors SFMainMod's CalculateSurfaceRateOfSpread and
  !      CalculateSurfaceFireIntensity, using the SFEquationsMod functions.
  !
  !   Requires a parameter file with the 8 moss fuel classes (fates_params_moss.json).
  !
  use FatesConstantsMod,           only : r8 => fates_r8, nearzero
  use FatesArgumentUtils,          only : command_line_arg
  use FatesUnitTestParamReaderMod, only : ReadParameters
  use FatesGlobals,                only : fates_endrun
  use FatesInterfaceTypesMod,      only : num_fuel_classes
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_live_intercept
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_live_slope
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_dead_intercept
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_dead_slope
  use FatesInterfaceTypesMod,      only : hlm_moss_max_burn_frac
  use FatesInterfaceTypesMod,      only : hlm_moss_vcmax_fwet_thresh
  use LeafBiophysicsMod,           only : lb_params, MossCO2FilmFactor
  use FatesPatchMod,               only : fates_patch_type
  use FatesFuelClassesMod,         only : fuel_classes
  use FatesFuelMod,                only : fuel_type, MoistureOfExtinction
  use FatesTestFireMod,            only : SetUpFuel
  use SyntheticFuelModels,         only : fuel_models_array_class
  use SFFireWeatherMod,            only : fire_weather
  use SFNesterovMod,               only : nesterov_index
  use SFParamsMod,                 only : SF_val_SAV, SF_val_drying_ratio, SF_val_FBD
  use SFParamsMod,                 only : SF_val_miner_total, SF_val_part_dens
  use SFParamsMod,                 only : SF_val_fire_threshold
  use SFEquationsMod,              only : OptimumPackingRatio, ReactionIntensity
  use SFEquationsMod,              only : HeatofPreignition, EffectiveHeatingNumber
  use SFEquationsMod,              only : WindFactor, PropagatingFlux
  use SFEquationsMod,              only : ForwardRateOfSpread, FireIntensity
  use FatesUnitTestIOMod,          only : OpenNCFile, CloseNCFile, RegisterNCDims
  use FatesUnitTestIOMod,          only : RegisterVar, EndNCDef, WriteVar
  use FatesUnitTestIOMod,          only : type_double, type_int, type_char

  implicit none

  ! CONSTANTS:
  character(len=*), parameter :: out_file = 'moss_fire_out.nc' ! output file

  ! Host (CTSM namelist) settings that no standalone driver reads; these are the
  ! defaults given in the moss design spec.
  real(r8), parameter :: live_intercept = 0.0_r8   ! live moss fuel moisture at fwet = 0 [m3/m3]
  real(r8), parameter :: live_slope     = 0.7_r8   ! live moss fuel moisture per unit fwet [m3/m3]
  real(r8), parameter :: dead_intercept = 0.0_r8   ! dead moss fuel moisture at fwet = 0 [m3/m3]
  real(r8), parameter :: dead_slope     = 0.7_r8   ! dead moss fuel moisture per unit fwet [m3/m3]
  real(r8), parameter :: max_burn_frac  = 1.0_r8   ! live moss burn cap [0-1]
  real(r8), parameter :: vcmax_thresh   = 0.6_r8   ! fwet at which moss vcmax is unscaled [0-1]
  real(r8), parameter :: co2_film_min   = 1.0e-6_r8 ! floor on moss CO2 film factor [0-1]

  ! wetness proxy grid
  integer,  parameter :: n_sat = 51                ! number of soil saturation / canopy fill values
  real(r8), parameter :: watsat_top = 0.5_r8       ! top soil layer porosity [m3/m3]
  real(r8), parameter :: canopy_capacity = 1.0_r8  ! canopy liquid/snow storage capacity [kg H2O/m2]

  ! fwet sweep
  integer,  parameter :: n_fwet = 101              ! number of fwet values (0 to 1)

  ! fire behaviour sweep
  integer,  parameter :: n_NI = 41                ! Nesterov index values 0, 250, ..., 10000
  real(r8), parameter :: NI_max = 10000.0_r8       ! maximum Nesterov index
  integer,  parameter :: n_fm = 3
  integer,  parameter :: fuel_model_ids(n_fm) = (/108, 1080, 1081/) ! no moss, moss, grass-moss
  real(r8), parameter :: wind_speed = 120.0_r8     ! (effective) wind speed [m/min] (2 m/s)
  integer,  parameter :: fwet_fuel_model = 1080    ! fuel model used for the moss fuel sweep

  ! LOCALS:
  character(len=:), allocatable :: param_file
  type(fates_patch_type)        :: patch
  type(fuel_models_array_class) :: fuel_models_array
  class(fire_weather), pointer  :: fireWeather
  type(fuel_type)               :: fuel
  character(len=100)            :: fuel_names(n_fm)
  character(len=2)              :: carriers(n_fm)

  real(r8) :: soil_sat(n_sat)                ! top-soil saturation [0-1]
  real(r8) :: canopy_frac(n_sat)             ! canopy storage fraction [0-1]
  real(r8) :: fwet_grid(n_sat, n_sat)        ! fwet_moss_tot (soil_sat, canopy_frac) [0-1]
  real(r8) :: fwet(n_fwet)                   ! fwet sweep [0-1]
  real(r8) :: NI_vals(n_NI)                  ! Nesterov index sweep
  real(r8) :: wetness_scaler(n_fwet)         ! moss vcmax wetness scaler [0-1]
  real(r8) :: co2_film(n_fwet)               ! moss CO2 film factor [0-1]
  real(r8) :: moss_moisture(n_fwet, 2)       ! live, dead moss fuel moisture [m3/m3]
  real(r8) :: moss_rel_moisture(n_fwet, 2)   ! live, dead moss moisture/MEF [-]
  real(r8) :: moss_frac_burnt(n_fwet, 2)     ! live, dead moss fraction burnt [0-1]
  real(r8) :: moss_MEF                       ! moss moisture of extinction [m3/m3]
  real(r8) :: ROS(n_fwet, n_NI, n_fm)        ! forward rate of spread [m/min]
  real(r8) :: i_r(n_fwet, n_NI, n_fm)        ! reaction intensity [kJ/m2/min]
  real(r8) :: TFC(n_fwet, n_NI, n_fm)        ! non-trunk fuel consumed [kgC/m2]
  real(r8) :: FI(n_fwet, n_NI, n_fm)         ! fireline intensity [kW/m]
  real(r8) :: avg_moist(n_fwet, n_NI, n_fm)  ! average non-trunk fuel moisture [m3/m3]
  real(r8) :: avg_MEF(n_fm)                  ! average non-trunk MEF [m3/m3]
  real(r8) :: moss_frac_load(n_fm)           ! fraction of non-trunk fuel that is moss [0-1]
  real(r8) :: non_trunk_load(n_fm)           ! non-trunk fuel load [kgC/m2]
  integer  :: i, j, f

  ! read parameter file
  param_file = command_line_arg(1)
  call ReadParameters(param_file)

  if (.not. fuel_classes%moss_classes_present()) then
    call fates_endrun('FatesTestMossFire requires a parameter file with moss fuel classes (e.g. fates_params_moss.json)')
  end if

  ! host settings
  hlm_moss_fuel_moisture_live_intercept = live_intercept
  hlm_moss_fuel_moisture_live_slope = live_slope
  hlm_moss_fuel_moisture_dead_intercept = dead_intercept
  hlm_moss_fuel_moisture_dead_slope = dead_slope
  hlm_moss_max_burn_frac = max_burn_frac
  hlm_moss_vcmax_fwet_thresh = vcmax_thresh
  lb_params%moss_co2_film_min = co2_film_min

  ! sweeps
  do i = 1, n_sat
    soil_sat(i) = real(i-1, r8)/real(n_sat-1, r8)
    canopy_frac(i) = soil_sat(i)
  end do
  do i = 1, n_fwet
    fwet(i) = real(i-1, r8)/real(n_fwet-1, r8)
  end do
  do i = 1, n_NI
    NI_vals(i) = NI_max*real(i-1, r8)/real(n_NI-1, r8)
  end do

  !-------------------------------------------------------------------------------------
  ! 1. Wetness proxy: total-water proxy over soil saturation x canopy storage fraction
  !    (no canopy snow; exposed vegetation present)
  do i = 1, n_sat
    do j = 1, n_sat
      call patch%UpdateMossFwetTot(liqcan=canopy_frac(j)*canopy_capacity,              &
        liqcanmx=canopy_capacity, snocan=0.0_r8, snocanmx=canopy_capacity,              &
        exposed_vai=1.0_r8, total_vai=1.0_r8,                                           &
        h2o_totvol_top=soil_sat(i)*watsat_top, watsat_top=watsat_top)
      fwet_grid(i, j) = patch%fwet_moss_tot
    end do
  end do

  !-------------------------------------------------------------------------------------
  ! 2. Physiology response to wetness
  do i = 1, n_fwet
    patch%fwet_moss_liq = fwet(i)
    wetness_scaler(i) = patch%MossWetnessScaler()
    co2_film(i) = MossCO2FilmFactor(fwet(i))
  end do

  !-------------------------------------------------------------------------------------
  ! set up fire weather and fuel models
  allocate(nesterov_index :: fireWeather)
  call fireWeather%Init()
  call fuel_models_array%GetFuelModels()

  !-------------------------------------------------------------------------------------
  ! 3. Moss fuel moisture and fraction burnt vs fwet
  call fuel%Init()
  call SetUpFuel(fuel, fuel_models_array, fwet_fuel_model, fuel_names(1), carriers(1))
  call fuel%SumLoading()
  call fuel%CalculateFractionalLoading()
  fireWeather%fire_weather_index = 0.0_r8
  moss_MEF = MoistureOfExtinction(SF_val_SAV(fuel_classes%live_moss()))
  do i = 1, n_fwet
    call fuel%UpdateFuelMoisture(SF_val_SAV, SF_val_drying_ratio, fwet(i), fireWeather)
    call BurnFuel(fuel)
    moss_rel_moisture(i,1) = fuel%effective_moisture(fuel_classes%live_moss())
    moss_rel_moisture(i,2) = fuel%effective_moisture(fuel_classes%dead_moss())
    moss_moisture(i,1) = moss_rel_moisture(i,1)*MoistureOfExtinction(SF_val_SAV(fuel_classes%live_moss()))
    moss_moisture(i,2) = moss_rel_moisture(i,2)*MoistureOfExtinction(SF_val_SAV(fuel_classes%dead_moss()))
    moss_frac_burnt(i,1) = fuel%frac_burnt(fuel_classes%live_moss())
    moss_frac_burnt(i,2) = fuel%frac_burnt(fuel_classes%dead_moss())
  end do
  call fuel%Deallocate()

  !-------------------------------------------------------------------------------------
  ! 4. Fire behaviour over fwet x NI for each fuel model
  do f = 1, n_fm
    call fuel%Init()
    call SetUpFuel(fuel, fuel_models_array, fuel_model_ids(f), fuel_names(f), carriers(f))
    call fuel%SumLoading()
    call fuel%CalculateFractionalLoading()
    call fuel%AverageBulkDensity_NoTrunks(SF_val_FBD)
    call fuel%AverageSAV_NoTrunks(SF_val_SAV)
    non_trunk_load(f) = fuel%non_trunk_loading
    moss_frac_load(f) = fuel%frac_loading(fuel_classes%live_moss()) +                   &
      fuel%frac_loading(fuel_classes%dead_moss())

    do j = 1, n_NI
      fireWeather%fire_weather_index = NI_vals(j)
      do i = 1, n_fwet
        call fuel%UpdateFuelMoisture(SF_val_SAV, SF_val_drying_ratio, fwet(i), fireWeather)
        avg_moist(i,j,f) = fuel%average_moisture_notrunks
        avg_MEF(f) = fuel%MEF_notrunks
        call FireBehaviour(fuel, wind_speed, ROS(i,j,f), i_r(i,j,f), TFC(i,j,f), FI(i,j,f))
      end do
    end do
    call fuel%Deallocate()
  end do

  call WriteOutput()

contains

  !=======================================================================================

  subroutine BurnFuel(fuel)
    ! Calls CalculateFuelBurnt, discarding the consumed amounts
    type(fuel_type), intent(inout) :: fuel
    real(r8) :: fuel_consumed(num_fuel_classes)
    call fuel%CalculateFuelBurnt(fuel_consumed)
  end subroutine BurnFuel

  !=======================================================================================

  subroutine FireBehaviour(fuel, wind, ros_front, reaction_int, tfc_ros, fire_int)
    !
    ! Rate of spread, fuel consumption and fireline intensity for one fuel bed, following
    ! SFMainMod's CalculateSurfaceRateOfSpread and CalculateSurfaceFireIntensity.
    !
    type(fuel_type), intent(inout) :: fuel
    real(r8),        intent(in)    :: wind          ! effective wind speed [m/min]
    real(r8),        intent(out)   :: ros_front     ! forward rate of spread [m/min]
    real(r8),        intent(out)   :: reaction_int  ! reaction intensity [kJ/m2/min]
    real(r8),        intent(out)   :: tfc_ros       ! non-trunk fuel consumed [kgC/m2]
    real(r8),        intent(out)   :: fire_int      ! fireline intensity [kW/m]

    real(r8) :: beta, beta_op, beta_ratio, xi, eps, phi_wind, q_ig, loading
    real(r8) :: fuel_consumed(num_fuel_classes)

    ros_front = 0.0_r8
    reaction_int = 0.0_r8
    tfc_ros = 0.0_r8
    fire_int = 0.0_r8
    if (fuel%non_trunk_loading <= nearzero) return

    beta = fuel%bulk_density_notrunks/SF_val_part_dens
    beta_op = OptimumPackingRatio(fuel%SAV_notrunks)
    if (beta_op < nearzero) then
      beta_ratio = 0.0_r8
    else
      beta_ratio = beta/beta_op
    end if

    ! mineral content removed (SFMainMod modifies the patch's loading in place; here a
    ! local copy is used so the fuel object is unchanged between sweep points)
    loading = fuel%non_trunk_loading*(1.0_r8 - SF_val_miner_total)

    reaction_int = ReactionIntensity(loading/0.45_r8, fuel%SAV_notrunks, beta_ratio,    &
      fuel%average_moisture_notrunks, fuel%MEF_notrunks)
    q_ig = HeatofPreignition(fuel%average_moisture_notrunks)
    eps = EffectiveHeatingNumber(fuel%SAV_notrunks)
    phi_wind = WindFactor(wind, beta_ratio, fuel%SAV_notrunks)
    xi = PropagatingFlux(beta, fuel%SAV_notrunks)
    ros_front = ForwardRateOfSpread(fuel%bulk_density_notrunks, eps, q_ig, reaction_int, &
      xi, phi_wind)

    call fuel%CalculateFuelBurnt(fuel_consumed)
    tfc_ros = sum(fuel_consumed) - fuel_consumed(fuel_classes%trunks())
    fire_int = FireIntensity(tfc_ros/0.45_r8, ros_front/60.0_r8)

  end subroutine FireBehaviour

  !=======================================================================================

  subroutine WriteOutput()

    integer :: ncid
    integer :: dimIDs(7)
    integer :: id_sat, id_can, id_fwet, id_NI, id_fm, id_mc
    integer :: id_fwetgrid, id_scaler, id_film, id_mm, id_mrel, id_mfb, id_mef
    integer :: id_ros, id_ir, id_tfc, id_fi, id_moist, id_amef, id_mfl, id_ntl, id_name
    integer :: id_thresh, id_wind
    character(len=20) :: dim_names(7)
    character(len=100) :: fm_names(n_fm)

    dim_names = [character(len=20) :: 'soil_saturation', 'canopy_fraction', 'fwet',      &
      'NI', 'fuel_model', 'moss_class', 'name_len']

    call OpenNCFile(trim(out_file), ncid, 'readwrite')
    call RegisterNCDims(ncid, dim_names, (/n_sat, n_sat, n_fwet, n_NI, n_fm, 2, 100/), 7, dimIDs)

    call RegisterVar(ncid, 'soil_saturation', dimIDs(1:1), type_double,                  &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'top soil layer total-water saturation'], 2, id_sat)
    call RegisterVar(ncid, 'canopy_fraction', dimIDs(2:2), type_double,                  &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'canopy water storage fraction of capacity'], 2, id_can)
    call RegisterVar(ncid, 'fwet', dimIDs(3:3), type_double,                             &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'moss wetness proxy'], 2, id_fwet)
    call RegisterVar(ncid, 'NI', dimIDs(4:4), type_double,                               &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'Nesterov index'], 2, id_NI)
    call RegisterVar(ncid, 'fuel_model', dimIDs(5:5), type_int,                          &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fuel model index'], 2, id_fm)
    call RegisterVar(ncid, 'moss_class', dimIDs(6:6), type_int,                          &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', '1 = live moss, 2 = dead moss'], 2, id_mc)

    call RegisterVar(ncid, 'fuel_model_name', (/dimIDs(7), dimIDs(5)/), type_char,                    &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fuel model name'], 2, id_name)

    call RegisterVar(ncid, 'fwet_moss_tot', (/dimIDs(1), dimIDs(2)/), type_double,       &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'total-water moss wetness proxy'], 2, id_fwetgrid)
    call RegisterVar(ncid, 'wetness_scaler', dimIDs(3:3), type_double,                   &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'moss vcmax wetness scaler'], 2, id_scaler)
    call RegisterVar(ncid, 'co2_film_factor', dimIDs(3:3), type_double,                  &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'moss CO2 water-film factor'], 2, id_film)

    call RegisterVar(ncid, 'moss_moisture', (/dimIDs(3), dimIDs(6)/), type_double,       &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'm3 m-3', 'moss fuel moisture'], 2, id_mm)
    call RegisterVar(ncid, 'moss_rel_moisture', (/dimIDs(3), dimIDs(6)/), type_double,   &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'moss fuel moisture / moisture of extinction'], 2, id_mrel)
    call RegisterVar(ncid, 'moss_frac_burnt', (/dimIDs(3), dimIDs(6)/), type_double,     &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'fraction of moss fuel burnt'], 2, id_mfb)

    call RegisterVar(ncid, 'ROS', (/dimIDs(3), dimIDs(4), dimIDs(5)/), type_double,      &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'm min-1', 'forward rate of spread'], 2, id_ros)
    call RegisterVar(ncid, 'reaction_intensity', (/dimIDs(3), dimIDs(4), dimIDs(5)/),    &
      type_double, [character(len=20) :: 'units', 'long_name'],                          &
      [character(len=150) :: 'kJ m-2 min-1', 'reaction intensity'], 2, id_ir)
    call RegisterVar(ncid, 'TFC_ROS', (/dimIDs(3), dimIDs(4), dimIDs(5)/), type_double,  &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'kgC m-2', 'non-trunk fuel consumed'], 2, id_tfc)
    call RegisterVar(ncid, 'FI', (/dimIDs(3), dimIDs(4), dimIDs(5)/), type_double,       &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'kW m-1', 'fireline intensity'], 2, id_fi)
    call RegisterVar(ncid, 'average_moisture', (/dimIDs(3), dimIDs(4), dimIDs(5)/),      &
      type_double, [character(len=20) :: 'units', 'long_name'],                          &
      [character(len=150) :: 'm3 m-3', 'average non-trunk fuel moisture'], 2, id_moist)
    call RegisterVar(ncid, 'average_MEF', dimIDs(5:5), type_double,                      &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'm3 m-3', 'average non-trunk moisture of extinction'], 2, id_amef)
    call RegisterVar(ncid, 'moss_frac_loading', dimIDs(5:5), type_double,                &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: '', 'moss fraction of non-trunk fuel'], 2, id_mfl)
    call RegisterVar(ncid, 'non_trunk_loading', dimIDs(5:5), type_double,                &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'kgC m-2', 'non-trunk fuel loading'], 2, id_ntl)

    ! scalars written as length-1 variables along moss_class(1) would be awkward; store
    ! them as global-style variables on the moss_class dimension instead
    call RegisterVar(ncid, 'moss_MEF', dimIDs(6:6), type_double,                         &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'm3 m-3', 'moss moisture of extinction'], 2, id_mef)
    call RegisterVar(ncid, 'fire_threshold', dimIDs(6:6), type_double,                   &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'kW m-1', 'fireline intensity threshold for spreading fire'], 2, id_thresh)
    call RegisterVar(ncid, 'wind_speed', dimIDs(6:6), type_double,                       &
      [character(len=20) :: 'units', 'long_name'],                                       &
      [character(len=150) :: 'm min-1', 'effective wind speed used'], 2, id_wind)

    call EndNCDef(ncid)

    do f = 1, n_fm
      fm_names(f) = fuel_names(f)
    end do

    call WriteVar(ncid, id_sat, soil_sat)
    call WriteVar(ncid, id_can, canopy_frac)
    call WriteVar(ncid, id_fwet, fwet)
    call WriteVar(ncid, id_NI, NI_vals)
    call WriteVar(ncid, id_fm, fuel_model_ids)
    call WriteVar(ncid, id_mc, (/1, 2/))
    call WriteVar(ncid, id_name, fm_names)
    call WriteVar(ncid, id_fwetgrid, fwet_grid)
    call WriteVar(ncid, id_scaler, wetness_scaler)
    call WriteVar(ncid, id_film, co2_film)
    call WriteVar(ncid, id_mm, moss_moisture)
    call WriteVar(ncid, id_mrel, moss_rel_moisture)
    call WriteVar(ncid, id_mfb, moss_frac_burnt)
    call WriteVar(ncid, id_ros, ROS)
    call WriteVar(ncid, id_ir, i_r)
    call WriteVar(ncid, id_tfc, TFC)
    call WriteVar(ncid, id_fi, FI)
    call WriteVar(ncid, id_moist, avg_moist)
    call WriteVar(ncid, id_amef, avg_MEF)
    call WriteVar(ncid, id_mfl, moss_frac_load)
    call WriteVar(ncid, id_ntl, non_trunk_load)
    call WriteVar(ncid, id_mef, (/moss_MEF, moss_MEF/))
    call WriteVar(ncid, id_thresh, (/SF_val_fire_threshold, SF_val_fire_threshold/))
    call WriteVar(ncid, id_wind, (/wind_speed, wind_speed/))

    call CloseNCFile(ncid)

  end subroutine WriteOutput

end program FatesTestMossFire
