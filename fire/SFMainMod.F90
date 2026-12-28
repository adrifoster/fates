module SFMainMod

  ! ============================================================================
  ! All subroutines related to the SPITFIRE fire routine. 
  ! Code originally developed by Allan Spessa & Rosie Fisher as part of the NERC-QUEST project.  
  ! ============================================================================

  use FatesConstantsMod,      only : r8 => fates_r8
  use FatesConstantsMod,      only : itrue, ifalse
  use FatesConstantsMod,      only : pi_const
  use FatesConstantsMod,      only : nocomp_bareground, nearzero
  use FatesGlobals,           only : fates_log
  use FatesGlobals          , only : endrun => fates_endrun
  use shr_log_mod           , only : errMsg => shr_log_errMsg
  use FatesInterfaceTypesMod, only : hlm_masterproc 
  use FatesInterfaceTypesMod, only : hlm_spitfire_mode
  use FatesInterfaceTypesMod, only : hlm_sf_nofire_def
  use FatesInterfaceTypesMod, only : hlm_sf_scalar_lightning_def
  use FatesInterfaceTypesMod, only : hlm_sf_successful_ignitions_def
  use FatesInterfaceTypesMod, only : hlm_sf_anthro_ignitions_def
  use FatesInterfaceTypesMod, only : bc_in_type
  use EDPftvarcon,            only : EDPftvarcon_inst
  use PRTParametersMod,       only : prt_params
  use PRTGenericMod,          only : element_pos
  use EDtypesMod,             only : ed_site_type
  use FatesPatchMod,          only : fates_patch_type
  use FatesCohortMod,         only : fates_cohort_type
  use EDtypesMod,             only : AREA
  use FatesLitterMod,         only : litter_type
  use FatesInterfaceTypesMod, only : num_fuel_classes
  use FatesInterfaceTypesMod, only : hlm_use_moss
  use PRTGenericMod,          only : carbon12_element
  use PRTGenericMod,          only : leaf_organ
  use PRTGenericMod,          only : sapw_organ
  use PRTGenericMod,          only : struct_organ
  use FatesInterfaceTypesMod, only : numpft
  use FatesAllometryMod,      only : CrownDepth
  use FatesFuelClassesMod,    only : fuel_classes
  use FatesFuelMod,           only : fuel_type
  use SFFireWeatherMod,       only : fire_weather
  use SFNesterovMod,          only : nesterov_index
  use SFCanadianFireWeatherMod, only : canadian_fire_weather

  implicit none
  private

  public :: DailyFireModel
  public :: UpdateFuelCharacteristics
  public :: CalculatePostFireMortality

  ! single-fuel/patch-level routines, callable outside of a site/patch structure
  ! (used by the site-level routines below and by functional tests)
  public :: UpdateFuelProperties
  public :: CalculateFuelRateOfSpread
  public :: CalculateFuelConsumed
  public :: DetermineFireType
  public :: CalculateNonRxFracBurnt
  public :: CalculateCrownFire
  public :: UpdatePatchCanopyFuel

  ! ======================================================================================

contains

  subroutine DailyFireModel(currentSite, bc_in)
    !
    !  DESCRIPTION:
    !  Runs the daily fire model

    ! ARGUMENTS:
    type(ed_site_type), intent(inout), target :: currentSite ! site object
    type(bc_in_type),   intent(in)            :: bc_in       ! BC in object

    ! LOCALS:  
    type (fates_patch_type), pointer :: currentPatch ! patch object
        
    if (hlm_spitfire_mode > hlm_sf_nofire_def) then
      call UpdateFireWeather(currentSite, bc_in)
      call UpdateFuelCharacteristics(currentSite)
      call UpdateCanopyFuelCharacteristics(currentSite, bc_in)
      call CalculateIgnitionsandFDI(currentSite, bc_in)
      call CalculateSurfaceRateOfSpread(currentSite)
      call CalculateSurfaceFireIntensity(currentSite)
      call PassiveActiveCrownFireCheck(currentSite)
      call CalculateAreaBurnt(currentSite)
      call CalculateRxFireAreaBurnt(currentSite)
      call CalculatePostFireMortality(currentSite)
    end if

  end subroutine DailyFireModel

  !---------------------------------------------------------------------------------------
 
  subroutine UpdateFireWeather(currentSite, bc_in)
    !
    !  DESCRIPTION:
    !  Updates the site's fire weather index, burn window for prescribed fire, and calculates effective windspeed based on 
    !   vegetation characteristics
    !
    !  Currently we use tree and grass fraction averaged over whole grid (site) to 
    !  prevent extreme divergence

    use FatesConstantsMod,      only : tfrz => t_water_freeze_k_1atm
    use FatesConstantsMod,      only : sec_per_day, sec_per_min
    use EDTypesMod,             only : CalculateTreeGrassAreaSite
    use FatesInterfaceTypesMod, only : hlm_use_managed_fire
    use SFParamsMod,            only : SF_val_rxfire_tpup, SF_val_rxfire_tplw, SF_val_rxfire_rhup, &
                                       SF_val_rxfire_rhlw, SF_val_rxfire_wdup, SF_val_rxfire_wdlw

    ! ARGUMENTS:
    type(ed_site_type), intent(inout), target :: currentSite
    type(bc_in_type),   intent(in)            :: bc_in

    ! LOCALS:  
    type(fates_patch_type), pointer :: currentPatch   ! patch object
    real(r8)                        :: temp_C         ! daily averaged temperature [deg C]
    real(r8)                        :: precip         ! daily precip [mm/day]
    real(r8)                        :: rh             ! daily relative humidity [%]
    real(r8)                        :: wind           ! wind speed [m/s]
    real(r8)                        :: tree_fraction  ! site-level tree fraction [0-1]
    real(r8)                        :: grass_fraction ! site-level grass fraction [0-1]
    real(r8)                        :: bare_fraction  ! site-level bare ground fraction [0-1]
    integer                         :: iofp           ! index of oldest the fates patch

    ! NOTE that the boundary conditions of temperature, precipitation and relative humidity
    ! are available at the patch level. We are currently using a simplification where the whole site
    ! is simply using the values associated with the first patch.
    ! which probably won't have much impact, unless we decide to ever calculated fire weather for each patch.  

    currentPatch => currentSite%oldest_patch

    ! If the oldest patch is a bareground patch (i.e. nocomp mode is on) use the first vegetated patch
    ! for the iofp index (i.e. the next younger patch)
    if (currentPatch%nocomp_pft_label == nocomp_bareground) then
      currentPatch => currentPatch%younger
    endif

    iofp = currentPatch%patchno
    temp_C = currentPatch%tveg24%GetMean() - tfrz
    precip = bc_in%precip24_pa(iofp)*sec_per_day
    rh = bc_in%relhumid24_pa(iofp)
    wind = bc_in%wind24_pa(iofp)

    ! convert to m/min 
    currentSite%wind = wind*sec_per_min

    ! update fire weather index
    call currentSite%fireWeather%UpdateIndex(temp_C, precip, rh, wind, currentSite%lat)

    ! update prescribed fire burn window
    call currentSite%fireWeather%UpdateRxfireBurnWindow(hlm_use_managed_fire, temp_C, rh, wind, &
      SF_val_rxfire_tpup, SF_val_rxfire_tplw, SF_val_rxfire_rhup, SF_val_rxfire_rhlw,    &
      SF_val_rxfire_wdup, SF_val_rxfire_wdlw)

    ! calculate site-level tree, grass, and bare fraction
    call CalculateTreeGrassAreaSite(currentSite, tree_fraction, grass_fraction, bare_fraction)

    ! update effective wind speed
    call currentSite%fireWeather%UpdateEffectiveWindSpeed(wind*sec_per_min, tree_fraction, &
      grass_fraction, bare_fraction)
    
  end subroutine UpdateFireWeather

  !---------------------------------------------------------------------------------------
  
  subroutine UpdateFuelCharacteristics(currentSite)
    !
    !  DESCRIPTION:
    !  Updates fuel characteristics on each patch of the site
    !

    ! ARGUMENTS:
    type(ed_site_type), intent(in), target :: currentSite  ! site object

    ! LOCALS:
    type(fates_patch_type), pointer :: currentPatch ! FATES patch 
    type(litter_type),      pointer :: litter       ! pointer to patch litter class

    currentPatch => currentSite%oldest_patch 
    do while(associated(currentPatch))  

      if (currentPatch%nocomp_pft_label /= nocomp_bareground) then

        ! calculate live grass and moss [kgC/m2]
        call currentPatch%UpdateLiveNonwoody()

        ! update fuel loading [kgC/m2]
        litter => currentPatch%litter(element_pos(carbon12_element))
        call currentPatch%fuel%UpdateLoading(sum(litter%leaf_fines(:)),                  &
          litter%ag_cwd(1), litter%ag_cwd(2), litter%ag_cwd(3), litter%ag_cwd(4),        &
          currentPatch%livegrass, currentPatch%livemoss, sum(litter%moss_fines(:)))

        ! update aggregate fuel properties (loading, moisture, geometry)
        call UpdateFuelProperties(currentPatch%fuel, currentSite%fireWeather,          &
          currentPatch%fwet_moss_tot)

      end if
      currentPatch => currentPatch%younger
    end do

  end subroutine UpdateFuelCharacteristics

  !---------------------------------------------------------------------------------------

  subroutine UpdateCanopyFuelCharacteristics(currentSite, bc_in)
    !
    ! DESCRIPTION:
    ! Calculate canopy fuel characteristics on each patch of the site
    ! (see UpdatePatchCanopyFuel)
    !
    use EDTypesMod,             only : numWaterMem

    ! ARGUMENTS:
    type(ed_site_type), intent(inout), target :: currentSite  ! site object
    type(bc_in_type),   intent(in)            :: bc_in

    ! LOCALS:
    type(fates_patch_type), pointer :: currentPatch   ! FATES patch
    real(r8) ::  mean_10day_smp(numpft)  ! averaged 10 day soil matric potential for each PFT 
    integer  ::  ipft                    ! pft index

    ! update site level soil matric potential for each PFT
    mean_10day_smp(:) = 0.0_r8

    do ipft=1,numpft
      if(int(prt_params%woody(ipft)) == itrue) then 
         mean_10day_smp(ipft) = sum(currentSite%smp_memory(1:numWaterMem,ipft)) / &
                                real(numWaterMem,r8)
         
      end if
    end do

    currentPatch => currentSite%oldest_patch

    do while(associated(currentPatch))
      if (currentPatch%nocomp_pft_label /= nocomp_bareground) then
        call UpdatePatchCanopyFuel(currentPatch, mean_10day_smp)
      end if ! nocomp_bareground 
      currentPatch => currentPatch%younger;
    end do ! end patch loop

  end subroutine UpdateCanopyFuelCharacteristics

  !---------------------------------------------------------------------------------------

  subroutine UpdatePatchCanopyFuel(patch, mean_10day_smp)
    !
    ! DESCRIPTION:
    ! Calculate canopy fuel load (sum of all 1 hour live fuels, in kg biomass),
    ! canopy base height (minimum canopy height at which canopy fuel bed density > 0.011 kg/m3 for 
    ! vertical fire spread through canopy), canopy bulk desity (kg biomass/m3), and 
    ! canopy water content (%) for a single patch
    !
    ! Operates on a single patch so it can be called outside of a site structure
    ! (e.g. functional tests)
    !
    use FatesLitterMod,         only : ncwd
    use SFParamsMod,            only : SF_val_CWD_frac
    use FatesLitterMod,         only : adjust_SF_CWD_frac
    use CrownFireEquationsMod,  only : MaxHeight
    use CrownFireEquationsMod,  only : BiomassBin
    use CrownFireEquationsMod,  only : LiveFuelMoistureContent
    use FatesInterfaceTypesMod, only : hlm_use_planthydro
    use FatesConstantsMod,      only : denh2o => dens_fresh_liquid_water
    use FatesHydraulicsMemMod,  only : n_hypool_leaf
    use FatesHydraulicsMemMod,  only : ed_cohort_hydr_type
    use SFParamsMod,            only : SF_val_crownfire_min_lfmc, SF_val_crownfire_coeff_lfmc, &
                                       SF_val_crownfire_smp_lfmc, SF_val_crownfire_lai_lfmc, &
                                       SF_val_crownfire_inter_lfmc

    ! ARGUMENTS:
    type(fates_patch_type), intent(inout), target :: patch                  ! patch object
    real(r8),               intent(in)            :: mean_10day_smp(:) ! averaged 10 day soil matric potential for each PFT [mm]

    type(fates_cohort_type),   pointer :: currentCohort  ! FATES cohort
    type(ed_cohort_hydr_type), pointer :: ccohort_hydr   ! current cohort hyro-derived type

    ! Locals:
    real(r8) ::  crown_depth          ! depth of crown [m]
    real(r8) ::  cbh_co               ! canopy base height of cohort [m]
    real(r8) ::  max_height           ! max cohort height on patch (m)
    real(r8) ::  woody_c              ! above-ground tree struct and sapwood biomass in cohort (kgC)
    real(r8) ::  leaf_c               ! leaf carbon (kgC)
    real(r8) ::  sapw_c               ! sapwood carbon (kgC)
    real(r8) ::  struct_c             ! structure carbon (kgC)
    real(r8) ::  canopy_fuel_1h               ! leaf + 1-hour woody fuel [kg biomass]
    real(r8) ::  SF_val_CWD_frac_adj(ncwd)    ! adjusted fractional allocation of woody biomass to coarse wood debris pool
    real(r8) ::  water_mass                   ! canopy water mass per individual plant (kgH2O/plant)
    real(r8), allocatable :: biom_matrix(:)   ! matrix to track biomass from bottom to top

    ! Parameters
    real(r8), parameter :: carbon_2_biomass = 0.45_r8

    !zero Patch level variables
    max_height                            = 0.0_r8
    patch%fuel%canopy_fuel_load    = 0.0_r8
    patch%fuel%canopy_bulk_density = 0.0_r8
    patch%fuel%canopy_base_height  = 0.0_r8
    patch%fuel%canopy_water_content = 0.0_r8
  
    ! find the max cohort height to set the upper bounds of biom_matrix
    currentCohort=>patch%tallest
    do while(associated(currentCohort))

      if ( int(prt_params%woody(currentCohort%pft)) == itrue) then !trees

        call MaxHeight(currentCohort%height, max_height)         
      end if ! trees only
      currentCohort => currentCohort%shorter;
    end do ! end cohort loop

    !allocate and initialize biom_matrix
    allocate(biom_matrix(0:int(max_height)))
    biom_matrix(:) = 0.0_r8


    !loop across cohorts to calculate canopy fuel load by 1m height bin
    currentCohort => patch%tallest
    
    do while(associated(currentCohort))
      !zero cohort level variables
      woody_c            = 0.0_r8
      leaf_c             = 0.0_r8
      sapw_c             = 0.0_r8
      struct_c           = 0.0_r8
      crown_depth        = 0.0_r8
      cbh_co             = 0.0_r8
      SF_val_CWD_frac_adj(ncwd) = 0.0_r8

  
      ! Calculate crown 1hr fuel biomass (leaf, twig sapwood, twig structural biomass)
      if ( int(prt_params%woody(currentCohort%pft)) == itrue) then
        ! calculate canopy base height for cohort, this is a different concept than the canopy fuel bed base height
        call CrownDepth(currentCohort%height,currentCohort%pft,crown_depth)
        cbh_co = currentCohort%height - crown_depth
    
        leaf_c   = currentCohort%prt%GetState(leaf_organ, carbon12_element)
        sapw_c   = currentCohort%prt%GetState(sapw_organ, carbon12_element)
        struct_c = currentCohort%prt%GetState(struct_organ, carbon12_element)
  
        woody_c  = currentCohort%n * (prt_params%allom_agb_frac(currentCohort%pft)* &
                    (sapw_c + struct_c)) / carbon_2_biomass
        leaf_c   = currentCohort%n * leaf_c / carbon_2_biomass
        
        call adjust_SF_CWD_frac(currentCohort%dbh, ncwd, SF_val_CWD_frac, SF_val_CWD_frac_adj)

        ! update canopy fuel load 
        call patch%fuel%CalculateCanopyFuelLoad(leaf_c, woody_c,  &
        SF_val_CWD_frac_adj, canopy_fuel_1h)
        currentCohort%canopy_fuel_1h = canopy_fuel_1h
        ! 1m biomass bin
        call BiomassBin(cbh_co, currentCohort%height, crown_depth, canopy_fuel_1h, biom_matrix)

        ! calculate live canopy water content for current cohort 
        ! either using statistic model- or hydro-derived cwc 
        if (hlm_use_planthydro == itrue) then
           ccohort_hydr => currentCohort%co_hydr
           water_mass = ccohort_hydr%th_ag(n_hypool_leaf) * ccohort_hydr%v_ag(n_hypool_leaf) * &
                        denh2o * currentCohort%n
           if (leaf_c > nearzero) then
             currentCohort%lfmc = water_mass / leaf_c * 100.0_r8 ! leaf water content in percent
           else
             ! no leaves (e.g. leaf-off deciduous): use the minimum live fuel moisture
             currentCohort%lfmc = SF_val_crownfire_min_lfmc
           end if
        else
          currentCohort%lfmc = LiveFuelMoistureContent(currentCohort%treelai, &
                   mean_10day_smp(currentCohort%pft), &
                   SF_val_crownfire_min_lfmc, SF_val_crownfire_coeff_lfmc, &
                   SF_val_crownfire_smp_lfmc, SF_val_crownfire_lai_lfmc, SF_val_crownfire_inter_lfmc)
        end if

      end if ! trees only
      currentCohort => currentCohort%shorter;
    end do ! end cohort loop

    ! loop across cohorts to calculate patch level canopy water content
    ! weighted by the cohort 1 hour canopy fuel
    currentCohort => patch%tallest

    do while(associated(currentCohort))
     if ( int(prt_params%woody(currentCohort%pft)) == itrue) then 
        call patch%fuel%CanopyWaterContent(currentCohort%lfmc, &
        currentCohort%canopy_fuel_1h)
     end if
     currentCohort => currentCohort%shorter;
    end do

    biom_matrix(:) = biom_matrix(:) / patch%area ! kg biomass / m3
    ! update canopy fuel bulk density and canopy base height
    call patch%fuel%CalculateCanopyBulkDensity(biom_matrix, max_height)

    deallocate(biom_matrix)


  end subroutine UpdatePatchCanopyFuel

     
      
  subroutine UpdateFuelProperties(fuel, fireWeather, fwet_moss_tot, moss_moisture)
    !
    !  DESCRIPTION:
    !  Updates aggregate properties of a fuel object whose loading has already been set:
    !  total and fractional loading, fuel moisture, bulk density, and SAV
    !
    !  Operates on a single fuel object so it can be called outside of a site/patch
    !  structure (e.g. functional tests)
    !

    use SFParamsMod, only : SF_val_drying_ratio, SF_val_SAV, SF_val_FBD

    ! ARGUMENTS:
    type(fuel_type),     intent(inout) :: fuel        ! fuel object
    class(fire_weather), intent(in)    :: fireWeather ! fire weather object
    real(r8),            intent(in)    :: fwet_moss_tot ! moss wetness proxy; ignored if moss fuel classes absent [0-1]
    real(r8), optional,  intent(in)    :: moss_moisture ! moss moisture for both moss classes, overrides the wetness-proxy value [m3/m3]

    ! sum up fuel classes and calculate fractional loading for each
    call fuel%SumLoading()
    call fuel%CalculateFractionalLoading()

    ! calculate fuel moisture [m3/m3]
    call fuel%UpdateFuelMoisture(SF_val_SAV, SF_val_drying_ratio, fwet_moss_tot,       &
      fireWeather, moss_moisture)

    ! calculate geometric properties
    call fuel%AverageBulkDensity_NoTrunks(SF_val_FBD)
    call fuel%AverageSAV_NoTrunks(SF_val_SAV)

  end subroutine UpdateFuelProperties

  !---------------------------------------------------------------------------------------
  
  subroutine CalculateIgnitionsandFDI(currentSite, bc_in)
    !
    !  DESCRIPTION:
    !  Calculates ignitions and fire danger index (FDI) for a site
    !
    
    use FatesInterfaceTypesMod, only : hlm_spitfire_mode
    use EDParamsMod,            only : cg_strikes
    use EDParamsMod,            only : ED_val_nignitions
    use SFParamsMod,            only : SF_val_fdi_alpha
    use SFEquationsMod,         only : FireDangerIndexNesterov, FireDangerIndexCFW
    use FatesConstantsMod,      only : years_per_day

    ! ARGUMENTS:
    type(ed_site_type), intent(inout), target :: currentSite ! site object
    type(bc_in_type),   intent(in)            :: bc_in       ! BC in object
    
    ! LOCALS:
    type(fates_patch_type), pointer :: currentPatch            ! patch object
    real(r8)                        :: cloud_to_ground_strikes ! fraction of cloud-to-ground strikes [0-1]
    real(r8)                        :: anthro_ignitions        ! anthropogenic ignitions [count/km2/day]
    integer                         :: iofp                    ! patch index
    
    ! CONSTANTS:
    real(r8), parameter :: igns_per_person_month = 0.0035_r8  ! potential human ignition counts (alpha in Li et al. 2012) (#/person/month)
    real(r8), parameter :: approx_days_per_month = 30.0_r8    ! approximate days per month [days]

    ! initialize site parameters to zero
    currentSite%NF_successful = 0.0_r8
    currentSite%rxfire_area_fi = 0.0_r8
    currentSite%rxfire_area_fuel = 0.0_r8

    ! Equation 7 from Venevsky et al GCB 2002 (modification of equation 8 in Thonicke et al. 2010) 
    ! FDI 0.1 = low, 0.3 moderate, 0.75 high, and 1 = extreme ignition potential for alpha 0.000337
    if (hlm_spitfire_mode == hlm_sf_successful_ignitions_def) then
      ! READING "SUCCESSFUL IGNITION" DATA
      ! force ignition potential to be extreme
      ! cloud_to_ground_strikes = 1 means using 100% of incoming observed ignitions
      currentSite%FDI = 1.0_r8  
      cloud_to_ground_strikes = 1.0_r8   
    else  
      ! USING LIGHTNING STRIKE DATA
      select type (fw => currentSite%fireWeather)
        class is (nesterov_index)
          currentSite%FDI = FireDangerIndexNesterov(SF_val_fdi_alpha, &
            currentSite%fireWeather%fire_weather_index)
        class is (canadian_fire_weather)
          currentSite%FDI = 0.5_r8 !FireDangerIndexCFW()
        class default 
          write(fates_log(), *) 'Unknown fire weather class selected.'
          write(fates_log(), *) 'Choose a different fire weather class or upate this subroutine.'
          call endrun(msg=errMsg( __FILE__, __LINE__))
      end select
      cloud_to_ground_strikes = cg_strikes
    end if

    ! if the oldest patch is a bareground patch (i.e. nocomp mode is on) use the first vegetated patch
    ! for the iofp index (i.e. the next younger patch)
    currentPatch => currentSite%oldest_patch
    if (currentPatch%nocomp_pft_label == nocomp_bareground)then
      currentPatch => currentPatch%younger
    endif
    iofp = currentPatch%patchno

    ! NF = number of lighting strikes per day per km2 scaled by cloud to ground strikes
    if (hlm_spitfire_mode == hlm_sf_scalar_lightning_def) then
      currentSite%NF = ED_val_nignitions*years_per_day*cloud_to_ground_strikes
    else    
      ! use external daily lightning ignition data
      currentSite%NF = bc_in%lightning24(iofp)*cloud_to_ground_strikes
    end if

    ! calculate anthropogenic ignitions according to Li et al. (2012)
    ! add to ignitions by lightning
    if (hlm_spitfire_mode == hlm_sf_anthro_ignitions_def) then
      ! anthropogenic ignitions (count/km2/day)
      !           =  (ignitions/person/month)*6.8*population_density**0.43/approximate days per month
      anthro_ignitions = igns_per_person_month*6.8_r8*bc_in%pop_density(iofp)**0.43_r8/approx_days_per_month
      currentSite%NF = currentSite%NF + anthro_ignitions
    end if

  end subroutine CalculateIgnitionsandFDI
  
  !---------------------------------------------------------------------------------------
  
  subroutine CalculateSurfaceRateOfSpread(currentSite) 
    !
    !  DESCRIPTION:
    !  Calculates potential rate of spread based on fuel characteristics for 
    !  each patch of a site
    !

    ! ARGUMENTS:
    type(ed_site_type), intent(in), target :: currentSite ! site object

    ! LOCALS:
    type(fates_patch_type), pointer :: currentPatch ! patch object 

    currentPatch => currentSite%oldest_patch
    do while(associated(currentPatch))
      
      ! NOTE: if there is no fuel, ROS_front and ROS_back are not updated
      if (currentPatch%nocomp_pft_label /= nocomp_bareground .and.                       &
        currentPatch%fuel%non_trunk_loading > nearzero) then
        
        call CalculateFuelRateOfSpread(currentPatch%fuel,                                &
          currentSite%fireWeather%effective_windspeed, currentSite%wind,                 &
          currentPatch%ROS_front, currentPatch%ROS_back)

      end if 
      currentPatch => currentPatch%younger
    end do

  end subroutine CalculateSurfaceRateOfSpread
  
  !---------------------------------------------------------------------------------------
  
  subroutine CalculateFuelRateOfSpread(fuel, effective_windspeed, wind, ROS_front, ROS_back)
    !
    !  DESCRIPTION:
    !  Calculates forward and backward surface rate of spread for a single fuel object 
    !  using Rothermel (1972) equations
    !
    !  NOTE: this removes mineral content from fuel%non_trunk_loading in place, so 
    !  any downstream use of non_trunk_loading on the same day (residence time, 
    !  prescribed fire fuel check) sees the reduced value
    !

    use SFParamsMod,    only : SF_val_miner_total, SF_val_part_dens
    use SFEquationsMod, only : OptimumPackingRatio, ReactionIntensity
    use SFEquationsMod, only : HeatofPreignition, EffectiveHeatingNumber
    use SFEquationsMod, only : WindFactor, PropagatingFlux
    use SFEquationsMod, only : ForwardRateOfSpread, BackwardRateOfSpread
    
    ! ARGUMENTS:
    type(fuel_type), intent(inout) :: fuel                ! fuel object
    real(r8),        intent(in)    :: effective_windspeed ! effective wind speed (vegetation-adjusted) [m/min]
    real(r8),        intent(in)    :: wind                ! wind speed [m/min]
    real(r8),        intent(out)   :: ROS_front           ! forward rate of spread [m/min]
    real(r8),        intent(out)   :: ROS_back            ! backward rate of spread [m/min]
    
    ! LOCALS:
    real(r8) :: beta       ! packing ratio [unitless]
    real(r8) :: beta_op    ! optimum packing ratio [unitless]
    real(r8) :: beta_ratio ! relative packing ratio [unitless]
    real(r8) :: i_r        ! reaction intensity [kJ/m2/min]
    real(r8) :: xi         ! propagating flux ratio [unitless]
    real(r8) :: eps        ! effective heating number [unitless]
    real(r8) :: phi_wind   ! wind factor [unitless]
    real(r8) :: q_ig       ! heat of pre-ignition [kJ/kg]
    
    ! fraction of fuel array volume occupied by fuel, i.e. compactness of fuel bed [unitless]
    ! Rothermel 1972 Eq. 31
    beta = fuel%bulk_density_notrunks/SF_val_part_dens
    
    ! optimum packing ratio [unitless]
    beta_op = OptimumPackingRatio(fuel%SAV_notrunks)
    
    ! relative packing ratio [unitless]
    if (beta_op < nearzero) then 
      beta_ratio = 0.0_r8
    else
      beta_ratio = beta/beta_op
    end if
    
    ! remove mineral content from fuel load per Thonicke 2010 
    fuel%non_trunk_loading = fuel%non_trunk_loading*(1.0_r8 - SF_val_miner_total) 
    
    ! reaction intensity [kJ/m2/min]
    i_r = ReactionIntensity(fuel%non_trunk_loading/0.45_r8, fuel%SAV_notrunks,           &
      beta_ratio, fuel%average_moisture_notrunks, fuel%MEF_notrunks)

    ! heat of preignition [kJ/kg] 
    q_ig = HeatofPreignition(fuel%average_moisture_notrunks)

    ! effective heating number [unitless]
    eps = EffectiveHeatingNumber(fuel%SAV_notrunks)
    
    ! wind factor [unitless]
    phi_wind = WindFactor(effective_windspeed, beta_ratio, fuel%SAV_notrunks)

    ! propagating flux [unitless]       
    xi = PropagatingFlux(beta, fuel%SAV_notrunks)
    
    ! forward rate of spread [m/min]
    ROS_front = ForwardRateOfSpread(fuel%bulk_density_notrunks, eps, q_ig, i_r, xi,      &
      phi_wind)

    ! backwards rate of spread [m/min]
    !  backward ROS wind not changed by vegetation - so use wind, not effective_windspeed
    ROS_back = BackwardRateOfSpread(ROS_front, wind)
  
  end subroutine CalculateFuelRateOfSpread
  
  !---------------------------------------------------------------------------------------
  
  subroutine CalculateSurfaceFireIntensity(currentSite)
    !
    !  DESCRIPTION:
    !  Calculates surface fireline intensity for each patch of a site
    !  Use calculated fire intensity to determine if prescribed fire or
    !  wildfire happens 
    !

    use SFEquationsMod, only : FireIntensity

    ! ARGUMENTS:
    type(ed_site_type), intent(inout), target :: currentSite
    
    ! LOCALS:
    type(fates_patch_type), pointer :: currentPatch    ! patch object
    logical                         :: rxfire_eligible ! is patch eligible for prescribed fire (burn window + fuel load)?
    integer                         :: nonrx_fire      ! is there a wildfire? (patch%nonrx_fire is real) [itrue/ifalse]
    
    currentPatch => currentSite%oldest_patch
    do while (associated(currentPatch))
      
      currentPatch%fuel%frac_burnt(:) = 0.0_r8

      if (currentPatch%nocomp_pft_label /= nocomp_bareground) then

        ! calculate fuel consumed by spreading fire and residence time
        call CalculateFuelConsumed(currentPatch%fuel, currentPatch%TFC_ROS,              &
          currentPatch%tau_l)

        ! initialize patch parameters to zero
        currentPatch%FI = 0.0_r8        ! either nonrx or rx FI
        currentPatch%nonrx_fire = 0     ! only wildfire 
        currentPatch%rx_fire = 0        ! only rx fire
        currentPatch%rx_FI = 0.0_r8
        currentPatch%nonrx_FI = 0.0_r8

        if (currentSite%NF > 0.0_r8 .or. currentSite%fireWeather%rx_flag == itrue) then
          
          ! fire intensity [kW/m]
          currentPatch%FI = FireIntensity(currentPatch%TFC_ROS/0.45_r8, currentPatch%ROS_front/60.0_r8)
          
          ! determine fire type (wildfire, prescribed fire, or none)
          call DetermineFireType(currentPatch%FI, currentPatch%fuel%non_trunk_loading,   &
            currentSite%NF, currentSite%fireWeather%rx_flag, nonrx_fire,                 &
            currentPatch%rx_fire, rxfire_eligible)
          currentPatch%nonrx_fire = nonrx_fire
          
          ! record burnable area after fuel load check
          if (rxfire_eligible) then
            currentSite%rxfire_area_fuel = currentSite%rxfire_area_fuel + currentPatch%area 
          end if
          
          ! assign fire intensities and ignitions based on fire type
          if (currentPatch%nonrx_fire == itrue) then
            currentSite%NF_successful = currentSite%NF_successful + &
            currentSite%NF*currentSite%FDI*currentPatch%area/area
            currentPatch%nonrx_FI = currentPatch%FI
          else if (currentPatch%rx_fire == itrue) then
            ! record burnable area after FI check
            currentSite%rxfire_area_fi = currentSite%rxfire_area_fi + currentPatch%area
            currentPatch%rx_FI = currentPatch%FI
          end if
        end if
      end if
      currentPatch => currentPatch%younger
    end do    

  end subroutine CalculateSurfaceFireIntensity
  
  !---------------------------------------------------------------------------------------
  
  subroutine CalculateFuelConsumed(fuel, TFC_ROS, tau_l)
    !
    !  DESCRIPTION:
    !  Calculates fraction of each fuel class burnt, total fuel consumed by the 
    !  spreading fire (excluding trunks), and fire residence time for a single fuel object
    !
    
    ! ARGUMENTS:
    type(fuel_type), intent(inout) :: fuel    ! fuel object
    real(r8),        intent(out)   :: TFC_ROS ! total fuel consumed by spreading fire, no trunks [kgC/m2]
    real(r8),        intent(out)   :: tau_l   ! duration of lethal bole heating [min]
    
    ! LOCALS:
    real(r8) :: fuel_consumed(num_fuel_classes) ! fuel consumed [kgC/m2]
    
    call fuel%CalculateFuelBurnt(fuel_consumed)
    call fuel%CalculateResidenceTime(tau_l)

    ! calculate overall fuel consumed by spreading fire
    ! ignore 1000-hr fuels (i.e. trunks)
    TFC_ROS = sum(fuel_consumed) - fuel_consumed(fuel_classes%trunks())  
  
  end subroutine CalculateFuelConsumed
  
  !---------------------------------------------------------------------------------------
  
  subroutine DetermineFireType(FI, non_trunk_loading, NF, rx_flag, nonrx_fire, rx_fire,  &
      rxfire_eligible)
    !
    !  DESCRIPTION:
    !  Determines whether a wildfire, a prescribed fire, or no fire occurs, given 
    !  (potential) fire intensity, fuel load, ignitions, and the prescribed fire burn window
    !
    !  Prescribed fire and wildfire cannot happen on the same patch
    !
    
    use SFParamsMod,    only : SF_val_fire_threshold
    use SFParamsMod,    only : SF_val_rxfire_max_threshold, SF_val_rxfire_min_threshold
    use SFParamsMod,    only : SF_val_rxfire_fuel_max, SF_val_rxfire_fuel_min 
    use FatesRxFireMod, only : is_prescribed_burn
    
    ! ARGUMENTS:
    real(r8), intent(in)  :: FI                ! (potential) fire intensity [kW/m]
    real(r8), intent(in)  :: non_trunk_loading ! non-trunk fuel loading [kgC/m2]
    real(r8), intent(in)  :: NF                ! ignitions [count/km2/day]
    integer,  intent(in)  :: rx_flag           ! is it within the prescribed fire burn window? [itrue/ifalse]
    integer,  intent(out) :: nonrx_fire        ! does a wildfire occur? [itrue/ifalse]
    integer,  intent(out) :: rx_fire           ! does a prescribed fire occur? [itrue/ifalse]
    logical,  intent(out) :: rxfire_eligible   ! within burn window and fuel load thresholds for prescribed fire?
    
    ! LOCALS:
    logical :: has_ignition ! is ignition greater than zero?
    logical :: fi_check     ! is (potential) fire intensity high enough for fire to actually happen?
    
    nonrx_fire = ifalse
    rx_fire = ifalse
    
    has_ignition = NF > 0.0_r8
    fi_check = FI > SF_val_fire_threshold
    
    ! check if prescribed fire can occur based on burn window and fuel load
    rxfire_eligible = rx_flag == itrue .and.                                             &
      non_trunk_loading > SF_val_rxfire_fuel_min .and.                                   &
      non_trunk_loading < SF_val_rxfire_fuel_max

    if (rxfire_eligible) then
      if (is_prescribed_burn(FI, NF, SF_val_rxfire_min_threshold,                        &
        SF_val_rxfire_max_threshold, SF_val_fire_threshold)) then
        rx_fire = itrue
      else if (has_ignition .and. fi_check) then
        ! (potential) intensity is greater than kW/m energy threshold
        nonrx_fire = itrue
      end if
    else if (has_ignition .and. fi_check) then
      ! not a patch suitable for conducting prescribed fire or rxfire is not even 
      ! turned on, but (potential) intensity is greater than kW/m energy threshold
      nonrx_fire = itrue
    end if
  
  end subroutine DetermineFireType
   
  !---------------------------------------------------------------------------------------

  subroutine PassiveActiveCrownFireCheck(currentSite)
    !
    ! DESCRIPTION:
    ! Determines whether there is a passive or active crown fire on each patch with a
    ! wildfire and, if so, updates the patch rate of spread and fire intensity
    ! (see CalculateCrownFire)
    !
    ! Only wildfires are checked: prescribed fires are restricted to a low intensity
    ! window (see DetermineFireType), their area burnt does not depend on rate of
    ! spread, and rx_fire is not final until CalculateRxFireAreaBurnt.
    !
    use EDTypesMod,             only : CalculateTreeGrassAreaSite
    use FatesInterfaceTypesMod, only : hlm_use_crown_fire

    ! ARGUMENTS:
    type(ed_site_type), intent(inout), target :: currentSite

    ! LOCALS:
    type(fates_patch_type), pointer :: currentPatch      ! patch object
    real(r8)                        :: crown_frac_burnt  ! crown fraction burnt [0-1]
    real(r8)                        :: tree_fraction     ! site-level tree fraction [0-1]
    real(r8)                        :: grass_fraction    ! site-level grass fraction [0-1]
    real(r8)                        :: bare_fraction     ! site-level bare ground fraction [0-1]

    currentPatch => currentSite%oldest_patch
    do while(associated(currentPatch))
      ! initialize patch level variables
      currentPatch%passive_crown_fire = 0
      currentPatch%active_crown_fire = 0

      if (currentPatch%nocomp_pft_label /= nocomp_bareground .and.         &
      currentPatch%nonrx_fire == itrue .and. (hlm_use_crown_fire == itrue) ) then

        call CalculateTreeGrassAreaSite(currentSite,tree_fraction, grass_fraction, bare_fraction)

        call CalculateCrownFire(currentPatch%fuel, currentSite%fireWeather,              &
          currentSite%wind, tree_fraction, grass_fraction, bare_fraction,                &
          currentPatch%area, currentPatch%TFC_ROS, currentPatch%ROS_front,               &
          currentPatch%FI,                                                               &
          currentPatch%active_crown_fire, currentPatch%passive_crown_fire,               &
          crown_frac_burnt)

        ! keep wildfire intensity consistent with any crown fire update to FI
        currentPatch%nonrx_FI = currentPatch%FI

      end if ! if there is a fire 

      currentPatch => currentPatch%younger 
    end do ! end patch loop

  end subroutine PassiveActiveCrownFireCheck

  !---------------------------------------------------------------------------------------

  subroutine CalculateCrownFire(fuel, fireWeather, wind, tree_fraction, grass_fraction,   &
      bare_fraction, patch_area, TFC_ROS, ROS_front, FI, active_crownfire,                 &
      passive_crownfire, crown_frac_burnt)
    !
    ! DESCRIPTION:
    ! Determines whether a surface fire on a single fuel object becomes a passive or
    ! active crown fire and, if so, updates its rate of spread and fire intensity.
    ! Operates on a single fuel object so it can be called outside of a site/patch
    ! structure (e.g. functional tests).
    !
    ! 1) Calculate theoretical active crown fire ROS (R_active) using fuel model 10 and Rothermel's ROS model
    ! XLG: the calculation of R_active can also incluede canopy bulk density (CBD) and canopy water content (see EQ. 10),
    ! but those are currently ignored in Scott & Reinhardt 2001 due to contrasting effects of CBD on R_active in lit.,
    ! and the difficulty of obtaining a base-line FME (see discussion in Scott & Reinhardt 2001 pg12-13) 
    ! 2) Calculate the critical mass flow rate for sustaining a fully active crown fire given current
    ! canopy bulk density, which is R'_active in Scott & Reinhardt 2001; 
    ! 3) Calculate the critical open wind speed for sustaining a fully active crown fire, AKA crowning index (CI)
    ! using FM10 fuel characteristics 
    ! and the theoretical surface fire ROS (R'_SA, will be used in calculating final ROS for crown fire) using CI
    ! XLG: I'm not sure what SAV value they used in Scott & Reinhardt 2001 to calculate CI,
    ! Sam Levis used SAV values from the BEHAVE model, but when use that to calculate some constants and comapre
    ! to EQ. 20 it doesn't seem right to me. This is something we have to discuss
    ! 4) Calculate the critical surface fire ROS (R'_initiation) for initiating a crown fire 
    ! 5) Determine passive or active crown fire by comparing current surface ROS_front to R'_initiation, and
    ! R_active to R'_active. Passive: ROS_front > R'_initiation but R_active < R'_active; 
    ! Active: ROS_front > R'_initiation and R_active > R'_active. Note: FI > FI_init is equivalent to ROS_front > R'_initiation
    ! 6) Calculate new ROS and FI and update ROS_front and FI   
    !
    use SFParamsMod,    only : SF_val_part_dens, SF_val_drying_ratio, SF_val_fuel_energy
    use SFEquationsMod, only : OptimumPackingRatio, ReactionIntensity
    use SFEquationsMod, only : HeatofPreignition, EffectiveHeatingNumber
    use SFEquationsMod, only : WindFactor, PropagatingFlux
    use SFEquationsMod, only : ForwardRateOfSpread
    use CrownFireEquationsMod, only : CrownFireBehaveFM10, CrownFireCFB
    use CrownFireEquationsMod, only : PassiveCrownFireIntensity
    use CrownFireEquationsMod, only : CrownFireIntensity

    ! ARGUMENTS:
    type(fuel_type),     intent(in)    :: fuel              ! fuel object
    class(fire_weather), intent(in)    :: fireWeather       ! fire weather object
    real(r8),            intent(in)    :: wind              ! open wind speed [m/min]
    real(r8),            intent(in)    :: tree_fraction     ! tree fraction [0-1]
    real(r8),            intent(in)    :: grass_fraction    ! grass fraction [0-1]
    real(r8),            intent(in)    :: bare_fraction     ! bare ground fraction [0-1]
    real(r8),            intent(in)    :: patch_area        ! area that fuel%canopy_fuel_load is spread over [m2]
    real(r8),            intent(in)    :: TFC_ROS           ! fuel consumed by the spreading surface fire [kgC/m2]
    real(r8),            intent(inout) :: ROS_front         ! forward rate of spread; surface in, final out [m/min]
    real(r8),            intent(inout) :: FI                ! fire intensity; surface in, final out [kW/m]
    integer,             intent(out)   :: active_crownfire  ! 1 = active crown fire
    integer,             intent(out)   :: passive_crownfire ! 1 = passive crown fire
    real(r8),            intent(out)   :: crown_frac_burnt  ! crown fraction burnt [0-1]

    ! LOCALS:
    real(r8)                        :: FI_init           ! critical surface fire intensity for initiating a crown fire [kW/m or kJ/m/s]
    real(r8)                        :: HPA               ! heat release per unit area of the surface fire [kJ/m2]
    real(r8)                        :: ROS_init          ! critical surface ROS for initiating a crown fire [m/min]
    real(r8)                        :: ROS_active_min    ! critical ROS for sustaining a fully active crown fire [m/min]
    real(r8)                        :: ROS_active        ! theoretical crown fire rate of spread using FM 10 fuels [m/min]
    real(r8)                        :: ROS_final         ! final ROS when a crown fire happens [m/min]
    real(r8)                        :: FI_final          ! final fireline intensity with crown consumption [kW/m or kJ/m/s]

    ! local variables for calculating ROS_SA based on current patch fuel condition
    real(r8)                        :: ROS_SA            ! surface ROS calculated at open wind speed of CI [m/min]
    real(r8)                        :: beta         ! packing ratio of current patch [unitless]
    real(r8)                        :: beta_op      ! optimum packing ratio of current patch [unitless]
    real(r8)                        :: beta_ratio   ! relative packing ratio of current patch [unitless]
    real(r8)                        :: i_r          ! reaction intensity of current patch [kJ/m2/min]
    real(r8)                        :: xi           ! propagating flux ratio of current patch [unitless]
    real(r8)                        :: eps          ! effective heating number of current patch [unitless]
    real(r8)                        :: CI                ! crowning index: open wind speed to sustain active crown fire [km/hr]
    real(r8)                        :: CI_effective      ! effective wind speed using CI [m/min]
    real(r8)                        :: phi_wind_SA       ! wind factor for calculating ROS_SA [unitless]
    real(r8)                        :: q_ig         ! heat of pre-ignition of current patch [kJ/kg]

    ! Local parameters
    real(r8), parameter :: wind_atten_tree = 0.4_r8                    ! wind attenuation factor for tree fraction
    real(r8), parameter :: wind_atten_grass = 0.6_r8                   ! wind attenuation factor for grass fraction

    active_crownfire = 0
    passive_crownfire = 0
    crown_frac_burnt = 0.0_r8

    ! no crown fire without canopy fuel (e.g. patches with no woody cohorts)
    if (fuel%canopy_bulk_density <= nearzero .or. fuel%canopy_fuel_load <= nearzero) return

    ! calculate passive crown fire intensity, the minimum surface FI to initiate a crown fire
    FI_init = PassiveCrownFireIntensity(fuel%canopy_base_height, &
                                        fuel%canopy_water_content)
    
    ! check if there is a crown fire 
    if (FI > FI_init ) then
      ! calculate ROS_active and CI using fuel characteristics from fuel model 10
      call CrownFireBehaveFM10(fireWeather, SF_val_drying_ratio, &
        wind, fuel%canopy_bulk_density, ROS_active, CI)

      ! Calculate ROS_acitive_min, EQ 14 in Scott & Reinhardt 2001
      ROS_active_min = 3.0_r8 / fuel%canopy_bulk_density

      ! Calculate ROS_SA using current patch fuel conditions
      beta = fuel%bulk_density_notrunks/SF_val_part_dens
      beta_op = OptimumPackingRatio(fuel%SAV_notrunks)

      if (beta_op < nearzero) then 
        beta_ratio = 0.0_r8
      else
        beta_ratio = beta/beta_op 
      end if

      i_r = ReactionIntensity(fuel%non_trunk_loading/0.45_r8, &
        fuel%SAV_notrunks, beta_ratio,                        &
        fuel%average_moisture_notrunks, fuel%MEF_notrunks)
      q_ig = HeatofPreignition(fuel%average_moisture_notrunks)
      eps = EffectiveHeatingNumber(fuel%SAV_notrunks)


      ! calculate effective wind speed at CI
      ! XLG: this is the disconnection from ROS_active calculation, where they used midflame wind speed 
      ! as effective wind speed. But it might also make sense as ROS_active is theoretical crown fire
      ! rate of spread, and ROS_SA is just the surface fire rate of spread at crowning index wind speed,
      ! so it makes senses to consider wind attenuation for grass cover as it's still surface fire??

      CI_effective = CI * (tree_fraction*wind_atten_tree + &
      (grass_fraction + bare_fraction)*wind_atten_grass)
      ! phi_wind
      phi_wind_SA = WindFactor(CI_effective, beta_ratio,   &
          fuel%SAV_notrunks)
      xi = PropagatingFlux(beta, fuel%SAV_notrunks)
      ! calculate surface fire spread rate at CI 
      ROS_SA = ForwardRateOfSpread(fuel%bulk_density_notrunks, &
          eps, q_ig, i_r, xi, phi_wind_SA)
      
      ! Calculate ROS_init, EQ. 12 in Scott & Reinhardt 2001
      ! first calculate heat release per unit area [kJ/m2]. This is the heat per unit
      ! area implied by the surface fire intensity (FireIntensity: fuel energy * fuel
      ! consumed), rather than Rothermel's reaction intensity * residence time
      ! (HeatReleasePerArea), so that FI > FI_init and ROS_front > ROS_init agree
      HPA = SF_val_fuel_energy*TFC_ROS/0.45_r8
      ROS_init = (60.0_r8 * FI_init) / HPA 

      ! Now check if there is passive or active crown fire and calculate crown fraction burnt (CFB)
      ! XLG: there are alternative ways to calculate CFB, see pg 39-41 in Scott & Reinhardt 2001
      call CrownFireCFB(ROS_active, ROS_active_min, ROS_front, &
      ROS_init, ROS_SA, active_crownfire, passive_crownfire, crown_frac_burnt)

      ! calculate ROS_final EQ. 21 in Scott & Reinhardt 2001
      ROS_final = ROS_front + crown_frac_burnt * &
                  ( ROS_active - ROS_front)
      
      ! calculate final fire intensity by accounting for burned canopy fuels
      ! EQ. 22 in Scott & Reinhardt 2001
      FI_final = CrownFireIntensity(HPA, fuel%canopy_fuel_load, &
      patch_area, crown_frac_burnt, ROS_final)

      ! only update FI and ROS_front when CFB > 0
      if (crown_frac_burnt > 0.0_r8) then
        ROS_front = ROS_final
        FI = FI_final
      end if

    end if ! end check if there is a crown fire 

  end subroutine CalculateCrownFire

  !---------------------------------------------------------------------------------------
  
  subroutine CalculateAreaBurnt(currentSite)
    !
    !  DESCRIPTION:
    !  Calculates area burnt for each patch of a site
    !

    ! ARGUMENTS:
    type(ed_site_type), intent(inout), target :: currentSite
    
    ! LOCALS:
    type(fates_patch_type), pointer :: currentPatch ! patch object
    
    currentPatch => currentSite%oldest_patch 
    do while (associated(currentPatch))

      if (currentPatch%nocomp_pft_label /= nocomp_bareground) then

        ! initialize patch parameters to zero
        currentPatch%FD = 0.0_r8
        currentPatch%nonrx_frac_burnt = 0.0_r8

        if (currentPatch%nonrx_fire == 1) then
          call CalculateNonRxFracBurnt(currentSite%FDI, currentSite%NF,                  &
            currentSite%fireWeather%effective_windspeed,                                 &
            currentPatch%total_tree_area/currentPatch%area, currentPatch%ROS_front,      &
            currentPatch%ROS_back, currentPatch%FD, currentPatch%nonrx_frac_burnt)
        end if
      end if
      currentPatch => currentPatch%younger
    end do    

  end subroutine CalculateAreaBurnt
  
  !---------------------------------------------------------------------------------------
  
  subroutine CalculateNonRxFracBurnt(FDI, NF, effective_windspeed, tree_fraction,        &
      ROS_front, ROS_back, FD, frac_burnt)
    !
    !  DESCRIPTION:
    !  Calculates fire duration and fraction of area burnt per day by wildfire
    !
    
    use FatesConstantsMod, only : m2_per_km2
    use SFEquationsMod,    only : FireDuration, LengthToBreadth
    use SFEquationsMod,    only : AreaBurnt, FireSize
    
    ! ARGUMENTS:
    real(r8), intent(in)  :: FDI                 ! fire danger index [0-1]
    real(r8), intent(in)  :: NF                  ! ignitions [count/km2/day]
    real(r8), intent(in)  :: effective_windspeed ! effective wind speed [m/min]
    real(r8), intent(in)  :: tree_fraction       ! treed fraction of area [0-1]
    real(r8), intent(in)  :: ROS_front           ! forward rate of spread [m/min]
    real(r8), intent(in)  :: ROS_back            ! backward rate of spread [m/min]
    real(r8), intent(out) :: FD                  ! fire duration [min]
    real(r8), intent(out) :: frac_burnt          ! fraction of area burnt [0-1/day]
    
    ! LOCALS:
    real(r8) :: length_to_breadth ! length to breadth ratio of fire ellipse (unitless)
    real(r8) :: fire_size         ! size of fire [m2]
    real(r8) :: area_burnt        ! area burnt [m2/km2]
    
    ! CONSTANTS:
    real(r8), parameter :: max_frac_burnt = 0.99_r8 ! maximum fraction burnt
    
    ! fire duration [min]
    FD = FireDuration(FDI)
    
    ! length-to-breadth ratio of fire ellipse [unitless]
    length_to_breadth = LengthToBreadth(effective_windspeed, tree_fraction)

    ! fire size [m2]
    fire_size = FireSize(length_to_breadth, ROS_back, ROS_front, FD)

    ! area burnt [m2/km2]
    area_burnt = AreaBurnt(fire_size, NF, FDI)
    
    ! convert to area burned per area per day
    ! i.e., fraction of the area burned on that day
    frac_burnt = min(max_frac_burnt, area_burnt/m2_per_km2)
  
  end subroutine CalculateNonRxFracBurnt
   
  !---------------------------------------------------------------------------------------

  subroutine CalculateRxFireAreaBurnt (currentSite)
    !
    !  DESCRIPTION:
    !  Returns burned fraction for prescribed fire per patch by first checking
    !  if total burnable fraction at site level is greater than user defined fraction of site area 
    !  if yes, calculate burned fraction as (user defined frac / total burnable frac)
    !
    use SFParamsMod, only : SF_val_rxfire_AB       ! user defined prescribed fire area in fraction per day to reflect burning capacity
    use SFParamsMod, only : SF_val_rxfire_min_frac ! minimum fraction of land needs to be burnable for conducting prescribed fire

    ! ARGUMENTS
    type(ed_site_type), intent(inout), target :: currentSite

    ! LOCALS
    type(fates_patch_type), pointer :: currentPatch  
    real(r8)                        :: total_burnable_frac ! total fractional land area that can apply prescribed fire after condition checks at site level

    ! initialize site variables
    currentSite%rxfire_area_final = 0.0_r8
    total_burnable_frac = 0.0_r8

    ! update total burnable fraction
    total_burnable_frac = currentSite%rxfire_area_fi/AREA
   
    currentPatch => currentSite%oldest_patch

    do while (associated(currentPatch))
      if (currentPatch%nocomp_pft_label /= nocomp_bareground) then
        currentPatch%fire = 0 ! fire, either rx or non-rx
        currentPatch%frac_burnt = 0.0_r8 ! rx_frac_burnt + nonrx_frac_burnt
        currentPatch%rx_frac_burnt = 0.0_r8
        if (currentPatch%rx_fire == itrue .and. & 
          total_burnable_frac >= SF_val_rxfire_min_frac ) then
          currentSite%rxfire_area_final = currentSite%rxfire_area_final + currentPatch%area ! the final burned total land area 
          currentPatch%rx_frac_burnt = min(0.99_r8, SF_val_rxfire_AB/total_burnable_frac)
        else
          currentPatch%rx_fire = 0 ! update rxfire occurence at patch 
          currentPatch%rx_FI = 0.0_r8
        end if
        
        ! update patch level fire occurence and total frac burnt
        currentPatch%fire = currentPatch%nonrx_fire + currentPatch%rx_fire
        currentPatch%frac_burnt = currentPatch%nonrx_frac_burnt + currentPatch%rx_frac_burnt

        ! currentPatch%fire cannot be >1, which indicates both rx and wildfire are happening
        ! we currently do not allow this to happen on the same patch yet
        if (currentPatch%fire > 1) then
          write(fates_log(),*) 'Both wildfire and management fire are happening at same patch'
          write(fates_log(),*) 'rxfire =', currentPatch%rx_fire
          write(fates_log(),*) 'wildfire =', currentPatch%nonrx_fire
          call endrun(msg=errMsg(__FILE__, __LINE__))
        end if
      end if
      currentPatch => currentPatch%younger
    end do 

  end subroutine CalculateRxFireAreaBurnt
  
  !---------------------------------------------------------------------------------------

  subroutine CalculatePostFireMortality(currentSite)
    !
    !  DESCRIPTION:
    !  Calculates mortality due to fire: for woody PFTs from crown scorching and cambial
    !  damage, and for moss from the fraction of the live-moss fuel class burnt. Other PFTs
    !  get no fire mortality.
    !
    use SFEquationsMod, only : ScorchHeight, CrownFireMortality, CrownFractionBurnt
    use SFEquationsMod, only : CambialMortality, TotalFireMortality
    
    ! ARGUMENTS:
    type(ed_site_type), intent(in), target :: currentSite ! site object
    
    ! LOCALS:
    type(fates_patch_type),  pointer :: currentPatch    ! patch object
    type(fates_cohort_type), pointer :: currentCohort   ! cohort object
    real(r8)                         :: crown_depth     ! crown depth [m]
    integer                          :: i_pft           ! looping index
    
    currentPatch => currentSite%oldest_patch
    do while (associated(currentPatch)) 
      if (currentPatch%nocomp_pft_label /= nocomp_bareground) then
        if (currentPatch%fire == 1) then
          
          ! calculate scorch height [m]
          do i_pft = 1, numpft
            if (prt_params%woody(i_pft) == itrue) then 
              currentPatch%Scorch_ht(i_pft) = ScorchHeight(EDPftvarcon_inst%fire_alpha_SH(i_pft), &
                currentPatch%FI)
            else
              currentPatch%Scorch_ht(i_pft) = 0.0_r8
            end if
          end do
          
          ! calculate fire-related mortality
          currentCohort => currentPatch%tallest
          do while (associated(currentCohort))
            
            currentCohort%fraction_crown_burned = 0.0_r8
            currentCohort%fire_mort = 0.0_r8
            currentCohort%crownfire_mort = 0.0_r8
            currentCohort%cambial_mort = 0.0_r8
            
            if (prt_params%woody(currentCohort%pft) == itrue) then
              
              ! calculate crown fraction burned [0-1]
              call CrownDepth(currentCohort%height, currentCohort%pft, crown_depth) 
              currentCohort%fraction_crown_burned = CrownFractionBurnt(currentPatch%Scorch_ht(currentCohort%pft),  &
              currentCohort%height, crown_depth)
              
              ! If there is an active crown fire, we set CFB to 1
              if(currentPatch%active_crown_fire == 1)then
                currentCohort%fraction_crown_burned = 1.0_r8
              end if


                      
              ! shrink canopy to account for burnt section
              ! currentCohort%canopy_trim = min(currentCohort%canopy_trim, 1.0_r8 - currentCohort%fraction_crown_burned)
              
              ! calculate cambial mortality rate [0-1] 
              currentCohort%cambial_mort = CambialMortality(EDPftvarcon_inst%bark_scaler(currentCohort%pft), & 
                currentCohort%dbh, currentPatch%tau_l)

              ! calculate crown fire mortality [0-1]
              currentCohort%crownfire_mort = CrownFireMortality(EDPftvarcon_inst%crown_kill(currentCohort%pft), &
                currentCohort%fraction_crown_burned)
              
              ! total fire mortality [0-1]
              currentCohort%fire_mort = TotalFireMortality(currentCohort%crownfire_mort, &
                currentCohort%cambial_mort)
              
            else if (prt_params%vascular(currentCohort%pft) == ifalse) then

              ! Moss: a moss plant is a piece of the live-moss fuel bed, so the fire kills
              ! the plants it consumes rather than singeing every plant. The fraction of
              ! the cohort's plants killed is the fraction of the live-moss fuel class
              ! burnt, and a killed plant's whole crown burns, so fire_litter_fluxes sends
              ! all of its aboveground mass (leaf, sapwood, and structure) and its reproductive mass to the atmosphere rather than to
              ! litter. Survivors lose nothing to the fire (see SurvivorLeafBurnFrac). No
              ! PFT can be both non-vascular and woody, so moss never reaches the woody
              ! branch above.
              currentCohort%fire_mort = currentPatch%fuel%frac_burnt(fuel_classes%live_moss())
              currentCohort%fraction_crown_burned = 1.0_r8

            end if 
            currentCohort => currentCohort%shorter
          end do 
        end if 
      end if 
      currentPatch => currentPatch%younger
    end do 
    
  end subroutine CalculatePostFireMortality
  
  !---------------------------------------------------------------------------------------
  
end module SFMainMod
