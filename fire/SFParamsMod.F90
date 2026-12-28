module SFParamsMod
   !
   ! module that deals with reading the SF parameter file
   !
   use FatesConstantsMod,        only : r8 => fates_r8
   use FatesConstantsMod,        only : fates_check_param_set
   use FatesConstantsMod,        only : itrue, ifalse
   use FatesInterfaceTypesMod,   only : num_fuel_classes
   use FatesInterfaceTypesMod,   only : hlm_use_moss
   use FatesLitterMod,           only : ncwd
   use FatesGlobals,             only : fates_log
   use FatesGlobals,             only : endrun => fates_endrun
   use shr_log_mod,              only : errMsg => shr_log_errMsg
   use JSONParameterUtilsMod,only : params_type,param_type
   
   implicit none
   private 
   save

   !
   ! this is what the user can use for the actual values
   !
   real(r8),protected, public :: SF_val_fdi_alpha
   real(r8),protected, public :: SF_val_miner_total
   real(r8),protected, public :: SF_val_fuel_energy
   real(r8),protected, public :: SF_val_part_dens
   real(r8),protected, public :: SF_val_miner_damp
   real(r8),protected, public :: SF_val_max_durat
   real(r8),protected, public :: SF_val_durat_slope
   real(r8),protected, public :: SF_val_drying_ratio
   real(r8),protected, public :: SF_val_fire_threshold    ! threshold for fires that spread or go out. kW/m (Pyne 1996)
   real(r8),protected, public :: SF_val_CWD_frac(ncwd)
   real(r8),protected, allocatable, public :: SF_val_max_decomp(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_SAV(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_FBD(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_min_moisture(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_mid_moisture(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_low_moisture_Coeff(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_low_moisture_Slope(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_mid_moisture_Coeff(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_mid_moisture_Slope(:)  ! [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_frac_burnt_quad_a(:)   ! quadratic fuel-burnt coefficient [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_frac_burnt_quad_b(:)   ! linear fuel-burnt coefficient [num_fuel_classes]
   real(r8),protected, allocatable, public :: SF_val_frac_burnt_quad_c(:)   ! fuel-burnt intercept [num_fuel_classes]
    ! Prescribed fire relevant parameters
   real(r8),protected, public :: SF_val_rxfire_tpup   ! temperature upper threshold above which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_tplw   ! temperature lower threshold below which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_rhup   ! relative humidity upper threshold above which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_rhlw   ! relative humidity lower threshold below which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_wdup   ! wind speed upper threshold above which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_wdlw   ! wind speed lower threshold below which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_AB     ! prescribed fire burned fraction per day
   real(r8),protected, public :: SF_val_rxfire_min_threshold ! minimum fire energy at or below which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_max_threshold ! maximum fire energy at or above which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_fuel_min      ! minimum fuel load at or below which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_fuel_max      ! maximum fuel load at or above which rx fire is disallowed
   real(r8),protected, public :: SF_val_rxfire_min_frac      ! minimum burnable fraction at site level at or above which rx fire is allowed
   ! Crown fire relevant parameters
   real(r8),protected, public :: SF_val_crownfire_min_lfmc   ! minimum live fuel moisture content 
   real(r8),protected, public :: SF_val_crownfire_coeff_lfmc ! live fuel moisture content coefficient
   real(r8),protected, public :: SF_val_crownfire_smp_lfmc   ! slope associated with soil metric potential for LFMC
   real(r8),protected, public :: SF_val_crownfire_lai_lfmc   ! slope associated with LAI for LFMC
   real(r8),protected, public :: SF_val_crownfire_inter_lfmc ! interaction term for SMP and LAI when calculating LFMC  
   

   character(len=*), parameter, private :: sourcefile =  __FILE__
   real(r8),         parameter, private :: min_fire_threshold = 0.0001_r8  ! The minimum reasonable fire intensity threshold [kW/m]

   public :: TransferParamsSpitFire
   public :: SpitFireCheckParams
   public :: SpitFireParamsInitForTesting
   
contains

  ! =====================================================================================

  subroutine SpitFireCheckParams(is_master)

     ! ----------------------------------------------------------------------------------
     !
     ! This subroutine performs logical checks on user supplied parameters.  It cross
     ! compares various parameters and will fail if they don't make sense.  
     ! Examples:
     ! Decomposition rates should not be less than zero or greater than 1
     ! -----------------------------------------------------------------------------------

     logical, intent(in) :: is_master    ! Only log if this is the master proc


     integer :: c      ! debris type loop counter
     integer :: corr_id(1)        ! This is the bin with largest fraction
                                  ! add/subtract any corrections there
     real(r8) :: correction       ! This correction ensures that root fractions
                                  ! sum to 1.0


     if(.not.is_master) return

     ! Make sure number of fuel classes is correct given moss setting
     if (hlm_use_moss == itrue .and. num_fuel_classes /= 8) then
        write(fates_log(),*) 'Size of fates_litterclass on paramfile must be 8 for moss runs, got ' , num_fuel_classes
        call endrun(msg=errMsg(sourcefile, __LINE__))
     else if (hlm_use_moss == ifalse .and. num_fuel_classes /= 6) then
        write(fates_log(),*) 'Size of fates_litterclass on paramfile must be 6 for non-moss runs, got ' , num_fuel_classes
        call endrun(msg=errMsg(sourcefile, __LINE__))
     end if
     
     ! Move these checks to initialization
     do c = 1,num_fuel_classes
        if ( SF_val_max_decomp(c) < 0._r8) then
           write(fates_log(),*) 'Decomposition rates should be >0'
           write(fates_log(),*) 'c = ',c,' SF_val_max_decomp(c) = ',SF_val_max_decomp(c)
           call endrun(msg=errMsg(sourcefile, __LINE__))
        end if
     end do

     ! Check if the CWD fraction sums to unity, if it is not wayyy off,
     ! add a small correction to the largest pool. 
     ! This is important for tight mass conservation
     ! checks

     if(abs(1.0_r8 - sum(SF_val_CWD_frac(1:ncwd))) > 1.e-5_r8) then
         write(fates_log(),*) 'The CWD fractions from index 1:4 must sum to unity'
         write(fates_log(),*) 'SF_val_CWD_frac(1:ncwd) = ',SF_val_CWD_frac(1:ncwd)
         write(fates_log(),*) 'error = ',1.0_r8 - sum(SF_val_CWD_frac(1:ncwd))
         call endrun(msg=errMsg(sourcefile, __LINE__))
     else
         correction = 1._r8 - sum(SF_val_CWD_frac(1:ncwd))
         corr_id = maxloc(SF_val_CWD_frac(1:ncwd))
         SF_val_CWD_frac(corr_id(1)) = SF_val_CWD_frac(corr_id(1)) + correction
     end if

     ! Check to see if the fire threshold is above the minimum and set at all
     if(SF_val_fire_threshold < min_fire_threshold .or. & 
           SF_val_fire_threshold >  fates_check_param_set ) then
         write(fates_log(),*) 'The fates_fire_threshold parameter must be set, and > ',min_fire_threshold
         write(fates_log(),*) 'The value is set at :',SF_val_fire_threshold
         write(fates_log(),*) 'Please provide a reasonable value, aborting.'
         call endrun(msg=errMsg(sourcefile, __LINE__))
     end if


     return
  end subroutine SpitFireCheckParams

  !-----------------------------------------------------------------------
  subroutine SpitFireParamsInit(pstruct)
    ! Initialize all parameters to nan to ensure that we get valid
    ! values back from the host.
    
    use shr_infnan_mod , only : nan => shr_infnan_nan, assignment(=)

    implicit none

    type(params_type), intent(in) :: pstruct  ! Data structure containing all parameters and dimensions

    ! Get number of fuel classes from parameter file
    num_fuel_classes = pstruct%GetDimSizeFromName('fates_litterclass')

    ! Allocate variables with dimension num_fuel_classes
    allocate(SF_val_max_decomp(num_fuel_classes))
    allocate(SF_val_SAV(num_fuel_classes))
    allocate(SF_val_FBD(num_fuel_classes))
    allocate(SF_val_min_moisture(num_fuel_classes))
    allocate(SF_val_mid_moisture(num_fuel_classes))
    allocate(SF_val_low_moisture_Coeff(num_fuel_classes))
    allocate(SF_val_low_moisture_Slope(num_fuel_classes))
    allocate(SF_val_mid_moisture_Coeff(num_fuel_classes))
    allocate(SF_val_mid_moisture_Slope(num_fuel_classes))
    allocate(SF_val_frac_burnt_quad_a(num_fuel_classes))
    allocate(SF_val_frac_burnt_quad_b(num_fuel_classes))
    allocate(SF_val_frac_burnt_quad_c(num_fuel_classes))

    SF_val_fdi_alpha = nan
    SF_val_miner_total = nan
    SF_val_fuel_energy = nan
    SF_val_part_dens = nan
    SF_val_miner_damp = nan
    SF_val_max_durat = nan
    SF_val_durat_slope = nan
    SF_val_drying_ratio = nan
    SF_val_fire_threshold = nan
    SF_val_CWD_frac(:) = nan
    SF_val_max_decomp(:) = nan
    SF_val_SAV(:) = nan
    SF_val_FBD(:) = nan
    SF_val_min_moisture(:) = nan
    SF_val_mid_moisture(:) = nan
    SF_val_low_moisture_Coeff(:) = nan
    SF_val_low_moisture_Slope(:) = nan
    SF_val_mid_moisture_Coeff(:) = nan
    SF_val_mid_moisture_Slope(:) = nan
    SF_val_frac_burnt_quad_a(:) = nan
    SF_val_frac_burnt_quad_b(:) = nan
    SF_val_frac_burnt_quad_c(:) = nan
    SF_val_rxfire_tpup = nan
    SF_val_rxfire_tplw = nan
    SF_val_rxfire_rhup = nan
    SF_val_rxfire_rhlw = nan
    SF_val_rxfire_wdup = nan
    SF_val_rxfire_wdlw = nan
    SF_val_rxfire_AB   = nan
    SF_val_rxfire_min_threshold = nan
    SF_val_rxfire_max_threshold = nan
    SF_val_rxfire_fuel_min = nan
    SF_val_rxfire_fuel_max = nan
    SF_val_rxfire_min_frac = nan
    SF_val_crownfire_min_lfmc = nan
    SF_val_crownfire_coeff_lfmc = nan
    SF_val_crownfire_smp_lfmc = nan
    SF_val_crownfire_lai_lfmc = nan
    SF_val_crownfire_inter_lfmc = nan


  end subroutine SpitFireParamsInit

  ! ======================================================================

  subroutine SpitFireParamsInitForTesting(min_moisture, mid_moisture,                   &
       low_moisture_Coeff, low_moisture_Slope, mid_moisture_Coeff, mid_moisture_Slope,  &
       miner_total, frac_burnt_quad_a, frac_burnt_quad_b, frac_burnt_quad_c)
    !
    ! DESCRIPTION:
    !   Allocates and sets the SPITFIRE parameters that CalculateFuelBurnt reads, taking
    !   them directly as arguments instead of from a parameter file.
    !
    !   FOR UNIT TESTS ONLY. Nothing in the model calls this and nothing in the model
    !   should: the SF_val_* variables are protected so that the parameter file is their
    !   only source in a real run, and this routine is the one sanctioned exception. It
    !   exists because CalculateFuelBurnt is otherwise untestable from pFUnit, which left
    !   the live-moss maximum burn fraction with no coverage at all.
    !
    !   Reading a parameter file instead would not work, and not merely for want of
    !   plumbing: ReadParameters leads to SpitFireParamsInit, which takes num_fuel_classes
    !   from the file. That would override the fuel class count in any test that sweeps
    !   over it -- which the fire_fuel test does, running every case at both 6 and 8
    !   classes. (FatesUnitTestParamReaderMod is linked into the unit-test binaries, so the
    !   route is available; it is simply the wrong one here.)
    !
    !   Covers only what CalculateFuelBurnt reads. Widen it as more of SFParamsMod becomes
    !   testable, but do not widen where it is called from.
    !
    !   num_fuel_classes must already be set by the caller. Any prior allocation is
    !   discarded, so a test may call this repeatedly with different fuel class counts.

    use shr_infnan_mod , only : nan => shr_infnan_nan, assignment(=)

    ! ARGUMENTS:
    real(r8), intent(in) :: min_moisture(num_fuel_classes)       ! litter moisture threshold to be considered very dry
    real(r8), intent(in) :: mid_moisture(num_fuel_classes)       ! litter moisture threshold to be considered medium dry
    real(r8), intent(in) :: low_moisture_Coeff(num_fuel_classes) ! spitfire parameter, equation B1 Thonicke et al 2010
    real(r8), intent(in) :: low_moisture_Slope(num_fuel_classes) ! spitfire parameter, equation B1 Thonicke et al 2010
    real(r8), intent(in) :: mid_moisture_Coeff(num_fuel_classes) ! spitfire parameter, equation B1 Thonicke et al 2010
    real(r8), intent(in) :: mid_moisture_Slope(num_fuel_classes) ! spitfire parameter, equation B1 Thonicke et al 2010
    real(r8), intent(in) :: miner_total                          ! total mineral content of the fuel
    real(r8), optional, intent(in) :: frac_burnt_quad_a(num_fuel_classes) ! quadratic fuel-burnt coefficient (NaN if absent)
    real(r8), optional, intent(in) :: frac_burnt_quad_b(num_fuel_classes) ! linear fuel-burnt coefficient (NaN if absent)
    real(r8), optional, intent(in) :: frac_burnt_quad_c(num_fuel_classes) ! fuel-burnt intercept (NaN if absent)

    if (allocated(SF_val_min_moisture)) deallocate(SF_val_min_moisture)
    if (allocated(SF_val_mid_moisture)) deallocate(SF_val_mid_moisture)
    if (allocated(SF_val_low_moisture_Coeff)) deallocate(SF_val_low_moisture_Coeff)
    if (allocated(SF_val_low_moisture_Slope)) deallocate(SF_val_low_moisture_Slope)
    if (allocated(SF_val_mid_moisture_Coeff)) deallocate(SF_val_mid_moisture_Coeff)
    if (allocated(SF_val_mid_moisture_Slope)) deallocate(SF_val_mid_moisture_Slope)
    if (allocated(SF_val_frac_burnt_quad_a)) deallocate(SF_val_frac_burnt_quad_a)
    if (allocated(SF_val_frac_burnt_quad_b)) deallocate(SF_val_frac_burnt_quad_b)
    if (allocated(SF_val_frac_burnt_quad_c)) deallocate(SF_val_frac_burnt_quad_c)

    allocate(SF_val_min_moisture(num_fuel_classes))
    allocate(SF_val_mid_moisture(num_fuel_classes))
    allocate(SF_val_low_moisture_Coeff(num_fuel_classes))
    allocate(SF_val_low_moisture_Slope(num_fuel_classes))
    allocate(SF_val_mid_moisture_Coeff(num_fuel_classes))
    allocate(SF_val_mid_moisture_Slope(num_fuel_classes))
    allocate(SF_val_frac_burnt_quad_a(num_fuel_classes))
    allocate(SF_val_frac_burnt_quad_b(num_fuel_classes))
    allocate(SF_val_frac_burnt_quad_c(num_fuel_classes))

    SF_val_min_moisture(:) = min_moisture(:)
    SF_val_mid_moisture(:) = mid_moisture(:)
    SF_val_low_moisture_Coeff(:) = low_moisture_Coeff(:)
    SF_val_low_moisture_Slope(:) = low_moisture_Slope(:)
    SF_val_mid_moisture_Coeff(:) = mid_moisture_Coeff(:)
    SF_val_mid_moisture_Slope(:) = mid_moisture_Slope(:)
    SF_val_miner_total = miner_total
    SF_val_frac_burnt_quad_a(:) = nan
    SF_val_frac_burnt_quad_b(:) = nan
    SF_val_frac_burnt_quad_c(:) = nan
    if (present(frac_burnt_quad_a)) SF_val_frac_burnt_quad_a(:) = frac_burnt_quad_a(:)
    if (present(frac_burnt_quad_b)) SF_val_frac_burnt_quad_b(:) = frac_burnt_quad_b(:)
    if (present(frac_burnt_quad_c)) SF_val_frac_burnt_quad_c(:) = frac_burnt_quad_c(:)

  end subroutine SpitFireParamsInitForTesting

  ! ======================================================================

  subroutine TransferParamsSpitFire(pstruct)

    ! -----------------------------------------------------------------------------------
    ! Transfer SpitFire parameter values from the data structure "pstruct"
    ! to named primitive data structures
    ! -----------------------------------------------------------------------------------

    implicit none

    type(params_type) :: pstruct         ! Data structure containing all parameters and dimensions
    type(param_type),pointer :: param_p  ! Pointer to one specific parameter

    call SpitFireParamsInit(pstruct)

    param_p => pstruct%GetParamFromName("fates_fire_fdi_alpha")
    SF_val_fdi_alpha = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_miner_total")
    SF_val_miner_total = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_fuel_energy")
    SF_val_fuel_energy = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_part_dens")
    SF_val_part_dens = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_miner_damp")
    SF_val_miner_damp = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_max_durat")
    SF_val_max_durat = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_durat_slope")
    SF_val_durat_slope = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_drying_ratio")
    SF_val_drying_ratio = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_fire_threshold")
    SF_val_fire_threshold = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_frag_cwd_frac")
    SF_val_CWD_frac(:) = param_p%r_data_1d(:)

    call GetFuelClassParam(pstruct, "fates_frag_maxdecomp", SF_val_max_decomp)
    
    call GetFuelClassParam(pstruct, "fates_fire_SAV", SF_val_SAV)
    
    call GetFuelClassParam(pstruct, "fates_fire_FBD", SF_val_FBD)
    
    call GetFuelClassParam(pstruct, "fates_fire_min_moisture", SF_val_min_moisture)
    
    call GetFuelClassParam(pstruct, "fates_fire_mid_moisture", SF_val_mid_moisture)
    
    call GetFuelClassParam(pstruct, "fates_fire_low_moisture_Coeff", SF_val_low_moisture_Coeff)

    call GetFuelClassParam(pstruct, "fates_fire_low_moisture_Slope", SF_val_low_moisture_Slope)
    
    call GetFuelClassParam(pstruct, "fates_fire_mid_moisture_Coeff", SF_val_mid_moisture_Coeff)
    
    call GetFuelClassParam(pstruct, "fates_fire_mid_moisture_Slope", SF_val_mid_moisture_Slope)

    call GetFuelClassParam(pstruct, "fates_fire_frac_burnt_quad_a", SF_val_frac_burnt_quad_a)

    call GetFuelClassParam(pstruct, "fates_fire_frac_burnt_quad_b", SF_val_frac_burnt_quad_b)

    call GetFuelClassParam(pstruct, "fates_fire_frac_burnt_quad_c", SF_val_frac_burnt_quad_c)
    
    param_p => pstruct%GetParamFromName("fates_rxfire_temp_upthreshold")
    SF_val_rxfire_tpup = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_temp_lwthreshold")
    SF_val_rxfire_tplw = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_rh_upthreshold")
    SF_val_rxfire_rhup = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_rh_lwthreshold")
    SF_val_rxfire_rhlw = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_wind_upthreshold")
    SF_val_rxfire_wdup = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_wind_lwthreshold")
    SF_val_rxfire_wdlw = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_AB")
    SF_val_rxfire_AB = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_min_threshold")
    SF_val_rxfire_min_threshold = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_max_threshold")
    SF_val_rxfire_max_threshold = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_fuel_min")
    SF_val_rxfire_fuel_min = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_fuel_max")
    SF_val_rxfire_fuel_max = param_p%r_data_scalar
    
    param_p => pstruct%GetParamFromName("fates_rxfire_min_frac")
    SF_val_rxfire_min_frac = param_p%r_data_scalar

    param_p => pstruct%GetParamFromName("fates_crownfire_min_lfmc")
    SF_val_crownfire_min_lfmc = param_p%r_data_scalar

    param_p => pstruct%GetParamFromName("fates_crownfire_coeff_lfmc")
    SF_val_crownfire_coeff_lfmc = param_p%r_data_scalar

    param_p => pstruct%GetParamFromName("fates_crownfire_smp_lfmc")
    SF_val_crownfire_smp_lfmc = param_p%r_data_scalar

    param_p => pstruct%GetParamFromName("fates_crownfire_lai_lfmc")
    SF_val_crownfire_lai_lfmc = param_p%r_data_scalar

    param_p => pstruct%GetParamFromName("fates_crownfire_inter_lfmc")
    SF_val_crownfire_inter_lfmc = param_p%r_data_scalar
    
  end subroutine TransferParamsSpitFire

  ! ======================================================================

  subroutine GetFuelClassParam(pstruct, param_name, values)
    !
    ! DESCRIPTION:
    ! Reads a parameter dimensioned by fates_litterclass and checks that the 
    ! parameter file has the same number of fuel classes as the code
    !

    ! ARGUMENTS:
    type(params_type), intent(inout) :: pstruct                    ! all parameters
    character(len=*),  intent(in)    :: param_name                 ! parameter name
    real(r8),          intent(out)   :: values(num_fuel_classes)   ! parameter values

    ! LOCALS:
    type(param_type), pointer :: param_p ! pointer to parameter

    param_p => pstruct%GetParamFromName(param_name)

    if (size(param_p%r_data_1d) /= num_fuel_classes) then
      write(fates_log(),*) 'Parameter ', trim(param_name), ' has ', size(param_p%r_data_1d), &
        ' fuel (litter) classes, but FATES expects ', num_fuel_classes, '.'
      write(fates_log(),*) 'The fates_litterclass dimension of the parameter file must match'
      write(fates_log(),*) 'FatesFuelClassesMod (twig, small branch, large branch, trunk,'
      write(fates_log(),*) 'dead leaves, live grass, moss).'
      call endrun(msg=errMsg(sourcefile, __LINE__))
    end if

    values(:) = param_p%r_data_1d(:)

  end subroutine GetFuelClassParam

end module SFParamsMod
