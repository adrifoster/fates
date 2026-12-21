program FatesTestFuel
  
  use FatesConstantsMod,           only : r8 => fates_r8 
  use EDTypesMod,                  only : ed_site_type
  use FatesTestFireMod,            only : SetUpFuel, ReadDatmData, WriteFireData
  use FatesArgumentUtils,          only : command_line_arg
  use FatesUnitTestParamReaderMod, only : ReadParameters
  use SyntheticFuelModels,         only : fuel_models_array_class
  use SFFireWeatherMod,            only : fire_weather
  use SFNesterovMod,               only : nesterov_index
  use FatesFuelMod,                only : fuel_type
  use FatesFuelMod,                only : MoistureOfExtinction
  use FatesInterfaceTypesMod,      only : num_fuel_classes
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_live_intercept
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_live_slope
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_dead_intercept
  use FatesInterfaceTypesMod,      only : hlm_moss_fuel_moisture_dead_slope
  use SFParamsMod,                 only : SF_val_SAV, SF_val_drying_ratio
  use SFParamsMod,                 only : SF_val_FBD
  use FatesTestMossBucketMod,      only : n_moss_types, RunMossBucket
  
  implicit none
  
  ! LOCALS:
  type(fuel_models_array_class)                  :: fuel_models_array    ! array of fuel models
  class(fire_weather),               pointer     :: fireWeather          ! fire weather object
  type(fuel_type),                   allocatable :: fuel(:)              ! fuel objects                          
  character(len=:),                  allocatable :: param_file           ! input parameter file
  character(len=:),                  allocatable :: datm_file            ! input DATM driver file
  real(r8),                          allocatable :: temp_degC(:)         ! daily air temperature [degC]
  real(r8),                          allocatable :: precip(:)            ! daily precipitation [mm]
  real(r8),                          allocatable :: rh(:)                ! daily relative humidity [%]
  real(r8),                          allocatable :: wind(:)              ! daily wind speed [m/s]
  real(r8),                          allocatable :: NI(:)                ! Nesterov index
  real(r8),                          allocatable :: fuel_loading(:,:)    ! fuel loading [kgC/m2]
  real(r8),                          allocatable :: non_trunk_loading(:) ! non-trunk fuel loading [kgC/m2]
  real(r8),                          allocatable :: frac_loading(:,:)    ! fractional fuel loading [0-1]
  real(r8),                          allocatable :: fuel_BD(:)           ! bulk density of fuel [kg/m3]
  real(r8),                          allocatable :: fuel_SAV(:)          ! fuel surface area to volume ratio [/cm]
  real(r8),                          allocatable :: fuel_moisture(:,:)   ! fuel moisture [m3/m3]
  real(r8),                          allocatable :: fuel_MEF(:,:)        ! fuel moisture of extinction [m3/m3
  real(r8),                          allocatable :: class_moisture(:,:,:)  ! fuel moisture of each litter class, per moss type [m3/m3]
  real(r8),                          allocatable :: class_eff_moisture(:,:,:) ! effective fuel moisture (moisture/MEF) of each litter class, per moss type [-]
  real(r8),                          allocatable :: fwet_moss(:,:)       ! moss wetness proxy, per moss type [0-1]
  real(r8),                          allocatable :: snowpack(:)          ! snowpack at the end of each day [mm]
  integer                                        :: m                    ! moss type index
  character(len=100),                allocatable :: fuel_names(:)        ! names of fuel models
  character(len=2),                  allocatable :: carriers(:)          ! carriers of fuel models
  integer                                        :: i, f                 ! looping indices
  integer                                        :: c                    ! litter class index
  integer, dimension(3)                          :: fuel_models          ! fuel models to test
  integer                                        :: num_fuel_models      ! number of fuel models to test
  
  ! CONSTANTS:
  integer,          parameter :: n_days = 365             ! number of days to run simulation
  character(len=*), parameter :: out_file = 'fuel_out.nc' ! output file 
  ! Moss fuel moisture is diagnosed from the moss wetness proxy rather than from the Nesterov
  ! index. Here the proxy comes from the daily snowpack and moss water bucket in
  ! FatesTestMossBucketMod, driven by the DATM weather and run for two moss types
  ! (feathermoss and sphagnum) that differ only in the size of their water store. Under
  ! the moss fuel moisture coefficients below, and the moss SAV of 66 /cm in
  ! fates_params_moss.json (which sets the moss moisture of extinction through
  ! MoistureOfExtinction), both moss classes reach extinction at fwet_moss = 0.354. The
  ! per-class effective moisture output (moisture/MEF, crossing 1 at extinction) shows when
  ! each moss type does, independently of the Nesterov index that drives every other class.
  ! The moss fuel moisture coefficients normally arrive from the CTSM namelist, which no
  ! standalone driver reads, so they must be set by hand here. These are the CTSM namelist
  ! defaults (bld/namelist_files/namelist_defaults_ctsm.xml). hlm_moss_max_burn_frac is not
  ! set because this driver never calls CalculateFuelBurnt.
  real(r8),         parameter :: test_live_intercept = 0.0_r8 ! live moss fuel moisture at fwet_moss = 0 [m3/m3]
  real(r8),         parameter :: test_live_slope = 0.7_r8      ! live moss fuel moisture per unit fwet_moss [m3/m3]
  real(r8),         parameter :: test_dead_intercept = 0.0_r8  ! dead moss fuel moisture at fwet_moss = 0 [m3/m3]
  real(r8),         parameter :: test_dead_slope = 0.7_r8      ! dead moss fuel moisture per unit fwet_moss [m3/m3]

  ! read in parameter file name and DATM file from command line
  param_file = command_line_arg(1)
  datm_file = command_line_arg(2)

  ! read in parameter file
  call ReadParameters(param_file)

  ! set the moss fuel moisture coefficients that would otherwise come from the CTSM namelist
  hlm_moss_fuel_moisture_live_intercept = test_live_intercept
  hlm_moss_fuel_moisture_live_slope = test_live_slope
  hlm_moss_fuel_moisture_dead_intercept = test_dead_intercept
  hlm_moss_fuel_moisture_dead_slope = test_dead_slope

  ! fuel models to test
  fuel_models = (/102, 183, 108/)  ! 108 instead of 164 for comparison with moss-enabled ones
  if (num_fuel_classes == 8) then
     fuel_models = (/108, 1080, 1081/)
  end if

  ! number of fuel models to test
  num_fuel_models = size(fuel_models)
  
  ! allocate arrays
  allocate(temp_degC(n_days))
  allocate(precip(n_days))
  allocate(rh(n_days))
  allocate(wind(n_days))
  allocate(NI(n_days))
  allocate(fuel_moisture(n_days, num_fuel_models))
  allocate(fuel_MEF(n_days, num_fuel_models))
  allocate(class_moisture(n_days, num_fuel_classes, n_moss_types))
  allocate(class_eff_moisture(n_days, num_fuel_classes, n_moss_types))
  allocate(fwet_moss(n_days, n_moss_types))
  allocate(snowpack(n_days))
  allocate(fuel_loading(num_fuel_classes, num_fuel_models))
  allocate(frac_loading(num_fuel_classes, num_fuel_models))
  allocate(fuel_BD(num_fuel_models))
  allocate(fuel_SAV(num_fuel_models))
  allocate(non_trunk_loading(num_fuel_models))
  allocate(fuel_names(num_fuel_models))
  allocate(carriers(num_fuel_models))
  
  ! read in DATM data
  call ReadDatmData(datm_file, temp_degC, precip, rh, wind)
  
  ! set up fire weather class
  allocate(nesterov_index :: fireWeather)
  call fireWeather%Init()
  
  ! set up fuel objects and calculate loading
  allocate(fuel(num_fuel_models))
  call fuel_models_array%GetFuelModels()
  do f = 1, num_fuel_models
    
    ! uses data from fuel_models to initialize fuel
    call fuel(f)%Init()
    call SetUpFuel(fuel(f), fuel_models_array, fuel_models(f), fuel_names(f), carriers(f))
    
    ! sum up fuel and calculate loading
    call fuel(f)%SumLoading()
    call fuel(f)%CalculateFractionalLoading()
    
    ! calculate geometric properties
    call fuel(f)%AverageBulkDensity_NoTrunks(SF_val_FBD)
    call fuel(f)%AverageSAV_NoTrunks(SF_val_SAV)
    
    ! save values
    fuel_loading(:,f) = fuel(f)%loading(:)
    non_trunk_loading(f) = fuel(f)%non_trunk_loading
    frac_loading(:,f) = fuel(f)%frac_loading(:)
    fuel_BD(f) = fuel(f)%bulk_density_notrunks
    fuel_SAV(f) = fuel(f)%SAV_notrunks
        
  end do
  
  ! moss wetness proxy for each moss type
  call RunMossBucket(temp_degC, precip, rh, fwet_moss, snowpack)
  
  ! run on time steps
  do i = 1, n_days
    call fireWeather%UpdateIndex(temp_degC(i), precip(i), rh(i), wind(i))
    NI(i) = fireWeather%fire_weather_index
    
    ! calculate fuel moisture [m3/m3]; the loading-weighted per-fuel-model averages are
    ! recorded for feathermoss (moss type 1)
    do f = 1, num_fuel_models
      call fuel(f)%UpdateFuelMoisture(SF_val_SAV, SF_val_drying_ratio, fwet_moss(i, 1),   &
        fireWeather)
      fuel_moisture(i, f) = fuel(f)%average_moisture_notrunks
      fuel_MEF(i, f) = fuel(f)%MEF_notrunks
    end do
    
    ! per-class moisture depends on SAV, the drying ratio, NI, the moss proxy and the moss
    ! coefficients, but not on the fuel model, so take it from the first one, rerun with
    ! each moss type's proxy. That model must have nonzero loading, since
    ! UpdateFuelMoisture otherwise zeroes effective_moisture. fuel_type stores only
    ! moisture/MEF, so moisture is recovered here. Only the moss classes differ between
    ! moss types.
    do m = 1, n_moss_types
      call fuel(1)%UpdateFuelMoisture(SF_val_SAV, SF_val_drying_ratio, fwet_moss(i, m),   &
        fireWeather)
      do c = 1, num_fuel_classes
        class_eff_moisture(i, c, m) = fuel(1)%effective_moisture(c)
        class_moisture(i, c, m) = fuel(1)%effective_moisture(c)*MoistureOfExtinction(SF_val_SAV(c))
      end do
    end do
  end do 
  
  ! write out data
  call WriteFireData(out_file, n_days, num_fuel_models, temp_degC, precip, rh, NI,       &
    fuel_loading, frac_loading, fuel_BD, fuel_SAV, non_trunk_loading, fuel_moisture,         &
    fuel_MEF, fuel_models, carriers, class_moisture, fwet_moss,   &
    class_eff_moisture, n_moss_types)
  
end program FatesTestFuel
