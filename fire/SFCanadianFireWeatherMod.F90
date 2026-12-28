module SFCanadianFireWeatherMod

  use FatesConstantsMod,      only : r8 => fates_r8
  use FatesConstantsMod,      only : nearzero
  use FatesInterfaceTypesMod, only : hlm_current_month
  use FatesGlobals,           only : endrun => fates_endrun
  use FatesGlobals,           only : fates_log
  use SFFireWeatherMod,       only : fire_weather
  use shr_log_mod,            only : errMsg => shr_log_errMsg
 
  implicit none
  private

  ! Fire season start-up and shut-down, following the guidance in Lawson & Armitage
  ! (2008, Weather Guide for the Canadian Forest Fire Danger Rating System): codes start
  ! on the third successive day at or above start_temp, with the standard start values,
  ! and stop at freeze-up (third successive day below stop_temp), standing in for the
  ! guide's "until snow covers the ground". The guide's temperatures are noon values.
  real(r8), parameter :: start_temp = 12.0_r8  ! temperature for season start-up [degC]
  real(r8), parameter :: stop_temp = 0.0_r8    ! temperature for season shut-down [degC]
  integer,  parameter :: num_season_days = 3   ! successive days needed to start or stop the season
  real(r8), parameter :: ffmc_start = 85.0_r8  ! standard start-up fine fuel moisture code
  real(r8), parameter :: dmc_start = 6.0_r8    ! standard start-up duff moisture code
  real(r8), parameter :: dc_start = 15.0_r8    ! standard start-up drought code

  ! Drought Code overwintering constants (Lawson & Armitage 2008, Table 9)
  ! carry-over fraction of last fall's moisture: 1.0 because codes run until freeze-up
  real(r8), parameter :: dc_carryover_frac = 1.0_r8
  ! effectiveness of winter precipitation in recharging moisture: 0.75 is the guide's value
  ! for moderately drained sites (0.9 for poorly drained, boggy sites; 0.5 for well-drained)
  real(r8), parameter :: dc_winter_precip_eff = 0.75_r8

  public :: OverwinterDroughtCode

  type, public, extends(fire_weather) :: canadian_fire_weather
  
    real(r8) :: dc   ! drought code
    real(r8) :: dmc  ! duff moisture code
    real(r8) :: ffmc ! fine fuel moisture code
    real(r8) :: isi  ! initial spread index
    real(r8) :: bui  ! buildup index
    real(r8) :: fwi  ! fire weather index
    logical  :: in_season     ! are the codes being calculated (i.e., inside the fire season)?
    integer  :: warm_days     ! successive days at or above start_temp while out of season
    integer  :: cold_days     ! successive days below stop_temp while in season
    real(r8) :: dc_fall       ! drought code at the last season shut-down
    real(r8) :: winter_precip ! precipitation since the last season shut-down [mm]

    contains 

      procedure, public :: Init => init_canadian_fire_weather
      procedure, public :: UpdateIndex => update_cfw_index
      procedure, public :: update_dc
      procedure, public :: update_dmc
      procedure, public :: update_ffmc
      procedure, public :: initial_spread_index
      procedure, public :: buildup_index
      procedure, public :: fire_weather_index_cfws
            
  end type canadian_fire_weather

  contains 

    subroutine init_canadian_fire_weather(this)
      !
      !  DESCRIPTION:
      !  Initializes class attributes
      
      ! ARGUMENTS
      class(canadian_fire_weather), intent(inout) :: this ! canadian fire weather index extended class

      ! initialize values to 0.0 (or other initialization)
      this%fire_weather_index   = 0.0_r8
      this%effective_windspeed  = 0.0_r8
      this%dc                   = dc_start
      this%dmc                  = 0.0_r8
      this%ffmc                 = 0.0_r8
      this%isi                  = 0.0_r8
      this%bui                  = 0.0_r8
      this%fwi                  = 0.0_r8
      
      ! start out of season; with no previous fall, overwintering gives the standard DC
      this%in_season            = .false.
      this%warm_days            = 0
      this%cold_days            = 0
      this%dc_fall              = dc_start
      this%winter_precip        = 0.0_r8

    end subroutine init_canadian_fire_weather

    !-------------------------------------------------------------------------------------

    subroutine update_cfw_index(this, temp_C, precip, rh, wind, latitude)
      !
      !  DESCRIPTION:
      !  Updates Canadian Fire Weather Indices
      
      ! ARGUMENTS
      class(canadian_fire_weather), intent(inout) :: this     ! canadian index extended class
      real(r8),                     intent(in)    :: temp_C   ! daily averaged temperature [degrees C]
      real(r8),                     intent(in)    :: precip   ! daily precipitation [mm]
      real(r8),                     intent(in)    :: rh       ! daily relative humidity [%]
      real(r8),                     intent(in)    :: wind     ! daily wind speed [m/s]
      real(r8),                     intent(in)    :: latitude ! latitude of site [degress]
      
      if (this%in_season) then
        ! shut down at freeze-up
        if (temp_C < stop_temp) then
          this%cold_days = this%cold_days + 1
        else
          this%cold_days = 0
        end if
        if (this%cold_days >= num_season_days) then
          this%in_season = .false.
          this%warm_days = 0
          this%dc_fall = this%dc
          this%winter_precip = 0.0_r8
        end if
      else
        ! start up on the last of num_season_days warm days, from the standard
        ! FFMC and DMC and the overwintered DC
        if (temp_C >= start_temp) then
          this%warm_days = this%warm_days + 1
        else
          this%warm_days = 0
        end if
        if (this%warm_days >= num_season_days) then
          this%in_season = .true.
          this%cold_days = 0
          this%ffmc = ffmc_start
          this%dmc = dmc_start
          this%dc = OverwinterDroughtCode(this%dc_fall, this%winter_precip)
        end if
      end if
      
      if (.not. this%in_season) then
        ! no fire danger out of season: FFMC and DMC of zero (saturated fuel), DC held at
        ! its shut-down value until start-up
        this%winter_precip = this%winter_precip + precip
        this%ffmc = 0.0_r8
        this%dmc = 0.0_r8
        this%isi = 0.0_r8
        this%bui = 0.0_r8
        this%fwi = 0.0_r8
        this%fire_weather_index = 0.0_r8
        return
      end if
      
      call this%update_dmc(temp_C, rh, precip, hlm_current_month, latitude)
      call this%update_ffmc(temp_C, rh, wind, precip)
      call this%update_dc(temp_C, precip, hlm_current_month, latitude)
      call this%initial_spread_index(this%ffmc, wind)
      call this%buildup_index(this%dmc, this%dc)
      call this%fire_weather_index_cfws(this%isi, this%bui)
      
      this%fire_weather_index = this%fwi

    end subroutine update_cfw_index

    !-------------------------------------------------------------------------------------
    
    real(r8) function OverwinterDroughtCode(dc_fall, winter_precip)
      !
      !  DESCRIPTION:
      !  Calculates the spring start-up drought code from last fall's drought code and the
      !  precipitation since then. Equations 2-4 in Lawson & Armitage (2008), from 
      !  Van Wagner (1985)
      !
      
      ! ARGUMENTS:
      real(r8), intent(in) :: dc_fall       ! drought code at last fall's shut-down
      real(r8), intent(in) :: winter_precip ! precipitation since last fall's shut-down [mm]
      
      ! LOCALS:
      real(r8) :: Qf ! moisture equivalent of last fall's drought code
      real(r8) :: Qs ! moisture equivalent of the spring start-up drought code
      
      Qf = 800.0_r8*exp(-dc_fall/400.0_r8)
      Qs = dc_carryover_frac*Qf + dc_winter_precip_eff*3.94_r8*winter_precip
      
      ! a wet winter can saturate the moisture equivalent; never start wetter than the
      ! standard start-up value
      OverwinterDroughtCode = max(dc_start, 400.0_r8*log(800.0_r8/Qs))
      
    end function OverwinterDroughtCode
    
    !-------------------------------------------------------------------------------------
    
    subroutine update_dc(this, temp_C, precip, month, latitude)
      !
      !  DESCRIPTION:
      !  Calculates the Canadian Forest Fire Rating System (CFRS) drought code (dc)
      !
      !  Adapted from Wang 2015 NRC Information Report NOR-X-424
      !
      ! ARGUMENTS:
      class(canadian_fire_weather), intent(inout) :: this     ! canadian index extended class
      real(r8),                     intent(in)    :: temp_C   ! daily averaged temperature [degrees C]
      real(r8),                     intent(in)    :: precip   ! daily precipitation [mm]
      integer,                      intent(in)    :: month    ! month of simulation
      real(r8),                     intent(in)    :: latitude ! latitude of site [degrees]
      
      ! LOCALS
      real(r8) :: Rd          ! effective rainfall for calculating DC
      real(r8) :: Qo          ! moisture equivalent of previous day's DC
      real(r8) :: Qr          ! moisture equivalent after rain
      real(r8) :: Dr          ! DC after rain
      real(r8) :: pet         ! potential evapotranspiration [units of 0.254 mm water/day]
      real(r8) :: previous_dc ! previous day's DC
      real(r8) :: dl_adj      ! daylength adjustment
      
      
      ! CONSTANTS:
      
      ! north of 20deg
      real(r8), dimension(12), parameter :: F1 = [-1.6_r8, -1.6_r8, -1.6_r8, 0.9_r8,     &
        3.8_r8, 5.8_r8, 6.4_r8, 5.0_r8, 2.4_r8, 0.4_r8, -1.6_r8, -1.6_r8]
      ! south of -20deg
      real(r8), dimension(12), parameter :: F2 = [6.4_r8, 5.0_r8, 2.4_r8, 0.4_r8,        &
        -1.6_r8, -1.6_r8, -1.6_r8, -1.6_r8, -1.6_r8, 0.9_r8, 3.8_r8, 5.8_r8]
      
      ! save previous day's value of dc
      previous_dc = this%dc
      
      if (precip > 2.8_r8) then
        ! effective rainfall 
        Rd = 0.83_r8*precip - 1.27_r8
        Qo = 800.0_r8 * exp(-1.0_r8*previous_dc/400.0_r8)
        Qr = Qo + 3.937_r8*Rd
        Dr = 400.0_r8*log(800.0_r8/Qr)
        if (Dr > 0.0_r8) then 
          previous_dc = Dr
        else 
          previous_dc = 0.0_r8
        end if 
      end if 
      
      if (latitude > 20.0_r8) then 
        dl_adj = F1(month)
      else if (latitude < -20.0_r8) then 
        dl_adj = F2(month)
      else 
        dl_adj = 1.4_r8
      end if
      
      if (temp_C < -2.8_r8) then 
        pet = dl_adj
      else 
        pet = (0.36_r8*(temp_C + 2.8_r8) + dl_adj)
      end if
      if (pet <= 0.0_r8) pet = 0.0_r8
      
      this%dc = previous_dc + 0.5_r8*pet
      
    end subroutine update_dc
    
    !-------------------------------------------------------------------------------------
    
    subroutine update_dmc(this, temp_C, rh, precip, month, latitude)
      !
      !  DESCRIPTION:
      !  Calculates the Canadian Forest Fire Rating System (CFRS) duff moisture code (dmc)
      !
      !  Adapted from Wang 2015 NRC Information Report NOR-X-424
      !
      ! ARGUMENTS:
      class(canadian_fire_weather), intent(inout) :: this     ! canadian index extended class
      real(r8),                     intent(in)    :: temp_C   ! daily average air temperature [degC]
      real(r8),                     intent(in)    :: rh       ! daily average relative humidity [%]
      real(r8),                     intent(in)    :: precip   ! precipitation over last 24 hrs [mm]
      real(r8),                     intent(in)    :: latitude ! site latitude [degrees]
      integer,                      intent(in)    :: month    ! month of simulation

      ! LOCALS
      real(r8), dimension(12) :: day_length_adj    ! day length adjustment
      real(r8)                :: rw                ! net rainfall [mm]
      real(r8)                :: b                 ! temporary variable to calculate moisture content after rain
      real(r8)                :: temp_constrained  ! corrected temperature [degC]
      real(r8)                :: wmi               ! previous day's duff moisture [%]
      real(r8)                :: wmr               ! moisture content after rain [%]
      real(r8)                :: pr                ! corrected rainfall [mm]
      real(r8)                :: rk                ! log drying rate
      real(r8)                :: previous_dmc      ! previous day's dmc

      ! CONSTANTS:

      ! Day length adjustments
      ! For latitude near equator (-10, 10 degrees), use a factor of 9.0 for all months
      
      ! latititude >= 30 N
      real(r8), dimension(12), parameter :: ELL01 = [6.5_r8, 7.5_r8, 9.0_r8, 12.8_r8,  &
        13.9_r8, 13.9_r8, 12.4_r8, 10.9_r8, 9.4_r8, 8.0_r8, 7.0_r8, 6.0_r8]
        
      ! 30 > latitude >= 10
      real(r8), dimension(12), parameter :: ELL02 = [7.9_r8, 8.4_r8, 8.9_r8, 9.5_r8,   &
        9.9_r8, 10.2_r8, 10.1_r8, 9.7_r8, 9.1_r8, 8.6_r8, 8.1_r8, 7.8_r8] 
      
      ! -10 > latitude >= -30
      real(r8), dimension(12), parameter :: ELL03 = [10.1_r8, 9.6_r8, 9.1_r8, 8.5_r8,  &
        8.1_r8, 7.8_r8, 7.9_r8, 8.3_r8, 8.9_r8, 9.4_r8, 9.9_r8, 10.2_r8]
      
      ! latitude < -30
      real(r8), dimension(12), parameter :: ELL04 = [11.5_r8, 10.5_r8, 9.2_r8, 7.9_r8, 6.8_r8,  &
        6.2_r8, 6.5_r8, 7.4_r8, 8.7_r8, 10.0_r8, 11.2_r8, 11.8_r8]
        
      ! save previous day's value of dmc
      previous_dmc = this%dmc

      ! constrain low end of temperature
      if (temp_C < -1.1_r8) then
        temp_constrained = -1.1_r8
      else
        temp_constrained = temp_C
      end if

      ! determine day length adjustment based on latitude
      if (latitude > 30.0_r8) then
        day_length_adj = ELL01
      else if (latitude <= 30.0_r8 .and. latitude > 10.0_r8) then
        day_length_adj = ELL02
      else if (latitude <= 10.0_r8 .and. latitude > -10.0_r8) then
        day_length_adj = 9.0_r8
      else if (latitude <= -10.0_r8 .and. latitude > -30.0_r8) then
        day_length_adj = ELL03
      else if (latitude <= -30.0_r8) then
        day_length_adj = ELL04
      end if

      ! Log drying rate
      rk = 1.894_r8*(temp_constrained + 1.1_r8)*(100.0_r8 - rh)*(day_length_adj(month)*0.0001_r8)

      ! net rainfall (mm)
      rw = 0.92_r8*precip - 1.27_r8

      ! Alteration to Eq. 12 to calculate more accurately
      wmi = 20.0_r8 + 280.0_r8/exp(0.023_r8*previous_dmc)

      ! Eqs 13a-c
      if (previous_dmc <= 33.0_r8) then
        b = 100.0_r8/(0.5_r8 + 0.3_r8*previous_dmc)
      else if (previous_dmc > 33.0_r8 .and. previous_dmc <= 65.0_r8) then
        b = 14.0_r8 - 1.3_r8*log(previous_dmc)
      else
        b = 6.2_r8*log(previous_dmc) - 17.2_r8
      end if

      ! Moisture content after rain
      wmr = wmi + 1000.0_r8*rw/(48.77_r8 + b*rw)

      ! Constrain p
      if (precip <= 1.5_r8) then
        pr = previous_dmc
      else
        pr = 43.43_r8*(5.6348_r8 - log(wmr - 20.0_r8))
      end if

      if (pr < 0.0_r8) pr = 0.0_r8

      ! Calculate dmc
      this%dmc = pr + rk
      if (this%dmc < nearzero) this%dmc = 0.0_r8

    end subroutine update_dmc
    
    !-------------------------------------------------------------------------------------
    
    subroutine update_ffmc(this, temp_C, rh, wind, precip)
      !
      !  DESCRIPTION:
      !  Calculates the daily Canadian Forest Fire Rating System (CFRS) fine
      !  fuel moisture code (ffmc).
      !
      !  Adapted from Wang 2015 NRC Information Report NOR-X-424
      !
      
      use FatesConstantsMod, only : m_per_km, sec_per_min, min_per_hr

      ! ARGUMENTS:
      class(canadian_fire_weather), intent(inout) :: this ! canadian index extended class
      real(r8),                     intent(in)  :: temp_C ! mean daily air temperature [degC]
      real(r8),                     intent(in)  :: RH     ! mean daily relative humidity [%]
      real(r8),                     intent(in)  :: wind   ! mean wind speed [m/s]
      real(r8),                     intent(in)  :: precip ! precipitation over last 24 hrs [mm]
      
      ! LOCALS:
      real(r8) :: wind_kmhr   ! wind speed [km/hr]
      real(r8) :: moist_prev  ! previous day's fine fuel moisture [%]
      real(r8) :: precip_eff  ! effective precipitation [mm]
      real(r8) :: ed          ! equilibrium moisture content from drying [%]
      real(r8) :: ew          ! equilibrium moisture content from wetting [%]
      real(r8) :: z           ! log drying/wetting rate at 21.1 degC
      real(r8) :: x           ! actual drying/wetting rate
      real(r8) :: moist       ! fine fuel moisture [%]
      real(r8) :: wm          ! fine fuel moisture after drying/wetting [%]
      real(r8) :: ffmc_prev   ! previous day's ffmc
      
      ! save previous day's ffmc
      ffmc_prev = this%ffmc
       
      ! fine fuel moisture content from previous day
      moist_prev = (147.2_r8*(101.0_r8 - ffmc_prev))/(59.5_r8 + ffmc_prev)

      ! convert wind [m/s] to [km/hr]  
      wind_kmhr = wind/m_per_km*sec_per_min*min_per_hr

      ! rain reduction to allow for loss in overhead canopy
      if (precip > 0.5_r8) then
        precip_eff = precip - 0.5_r8
      else
        precip_eff = 0.5_r8
      end if

      ! moisture content from wetting if precipitation is high enough
      if (precip > 0.5_r8) then
        if (moist_prev > 150.0_r8) then
          moist = moist_prev + 0.0015_r8*(moist_prev - 150.0_r8)*(moist_prev - 150.0_r8)*  &
            sqrt(precip_eff) + 42.5_r8*precip_eff*exp(-100.0_r8/(251.0_r8 - moist_prev))*  &
            (1.0_r8 - exp(-6.93_r8/precip_eff))
        else
          moist = moist_prev + 42.5_r8*precip_eff*exp(-100.0_r8/(251.0_r8 - moist_prev))*  &
            (1.0_r8 - exp(-6.93_r8/precip_eff))
        end if
      else
        moist = moist_prev
      end if

      ! cap wmo at 250%
      if (moist > 250.0_r8) moist = 250.0_r8

      ! equilibrium moisture content from drying
      ed = 0.942_r8*(rh**0.679_r8) + (11.0_r8*exp((rh - 100.0_r8)/10.0_r8)) + 0.18_r8*   &
        (21.1_r8 - temp_C)*(1.0_r8 - 1.0_r8/exp(rh*0.115_r8))

      ! equilibrium moisture content from wetting
      ew = 0.618_r8*(rh**0.753_r8) + (10.0_r8*exp((rh - 100.0_r8)/10.0_r8)) + 0.18_r8*   &
        (21.1_r8 - temp_C)*(1.0_r8 - 1.0_r8/exp(rh*0.115_r8))

      ! log drying rate at normal temperature (21.1degC)
      if (moist < ed .and. moist < ew) then
        z = 0.424_r8*(1.0_r8 - (((100.0_r8 - rh)/100.0_r8)**1.7_r8)) +                   &
          0.0694_r8*sqrt(wind_kmhr)*(1.0_r8 - ((100.0_r8 - rh)/100.0_r8)**8.0_r8)
      else
        z = 0.0_r8
      end if

      ! effect of temperature on drying rate
      x = z*0.581_r8*exp(0.0365_r8*temp_C)

      ! calculate moisture
      if (moist < ed .and. moist < ew) then
        wm = ew - (ew - moist)/(10.0_r8**x)
      else
        wm = moist
      end if

      ! log of wetting rate at normal temperature of 21.1degC
      if (moist > ed) then
        z = 0.424_r8*(1.0_r8 - (rh/100.0_r8)**1.7_r8) + 0.0694_r8*sqrt(wind_kmhr)*       &
          (1.0_r8 - (rh/100.0_r8)**8.0_r8)
      end if

      ! effect of temperature on  wetting rate
      x = z*0.581_r8*exp(0.0365_r8*temp_C)

      ! calculate moisture
      if (moist > ed) then
        wm = ed + (moist - ed)/(10.0_r8**x)
      end if

      ! calculate ffmc and correct for outside bounds
      this%ffmc = (59.5_r8*(250.0_r8 - wm))/(147.2_r8 + wm)

      if (this%ffmc > 101.0_r8) this%ffmc = 101.0_r8
      if (this%ffmc <= 0.0_r8) this%ffmc = 0.0_r8

    end subroutine update_ffmc

    !-------------------------------------------------------------------------------------
    
    subroutine initial_spread_index(this, ffmc, wind)
      !
      !  DESCRIPTION:
      !  Calculates the daily Canadian Forest Fire Rating System (CFRS) initial
      !   spread index (ISI)
      !
      !  Adapted from Wang 2015 NRC Information Report NOR-X-424
      !
      
      use FatesConstantsMod, only : m_per_km, sec_per_min, min_per_hr

      ! ARGUMENTS:
      class(canadian_fire_weather), intent(inout) :: this ! canadian index extended class
      real(r8),                     intent(in)    :: ffmc   ! fine fuel moisture content
      real(r8),                     intent(in)    :: wind   ! noon wind speed [m/s]
      
      ! LOCALS:
      real(r8) :: moist     ! fine fuel moisture
      real(r8) :: wind_kmhr ! wind speed [km/hr]
      real(r8) :: f_wind    ! wind function
      real(r8) :: f_moist   ! moist function
      
      ! convert wind [m/s] to [km/hr]  
      wind_kmhr = wind/m_per_km*sec_per_min*min_per_hr
      
      ! fine fuel moisture after drying
      moist = 147.2_r8 * (101.0_r8 - ffmc) / (59.5_r8 + ffmc)
      f_wind = exp(0.05039_r8*wind_kmhr)
      
      f_moist = 91.9_r8*exp(-0.1386_r8*moist)*(1.0_r8 + (moist**5.31_r8)/4.93E7_r8)
      
      this%isi = 0.208_r8*f_wind*f_moist
      
    end subroutine initial_spread_index
    
    !-------------------------------------------------------------------------------------
    
    subroutine buildup_index(this, dmc, dc)
      !
      !  DESCRIPTION:
      !  Calculates the daily Canadian Forest Fire Rating System (CFRS) buildup
      !   index (BUI)
      !
      !  Adapted from Wang 2015 NRC Information Report NOR-X-424
      !
    
      ! ARGUMENTS:
      class(canadian_fire_weather), intent(inout) :: this ! canadian index extended class
      real(r8),                     intent(in)    :: dmc  ! duff moisture content
      real(r8),                     intent(in)    :: dc   ! drought code
      
      if (dmc + 0.4_r8*dc < nearzero) then 
        ! no duff or drought moisture deficit
        this%bui = 0.0_r8
      else if (dmc <= 0.4_r8*dc) then
        this%bui  = (0.8_r8*dmc*dc) / (dmc + 0.4_r8*dc)
      else 
        this%bui  = dmc - (1.0_r8 - 0.8_r8*dc/(dmc + 0.4_r8*dc))*(0.92_r8 + (0.0114_r8*dmc)**1.7_r8)
      end if 
      
      if (this%bui < 0.0_r8) this%bui  = 0.0_r8

    end subroutine buildup_index
    
    !-------------------------------------------------------------------------------------
    
    subroutine fire_weather_index_cfws(this, isi, bui)
      !
      !  DESCRIPTION:
      !  Calculates the daily Canadian Forest Fire Rating System (CFRS) fire weather 
      !   index (FWI)
      !
      !  Adapted from Wang 2015 NRC Information Report NOR-X-424
      !
    
      ! ARGUMENTS:
      class(canadian_fire_weather), intent(inout) :: this ! canadian index extended class
      real(r8),                     intent(in)    :: isi  ! initial spread index
      real(r8),                     intent(in)    :: bui  ! buildup index
      
      ! LOCALS
      real(r8) :: Fd, B ! temp variables
      
      if (bui <= 80.0_r8) then 
        Fd = 0.626_r8*bui**0.809_r8 + 2.0_r8
      else 
        Fd = 1000.0_r8 / (25.0_r8 + 108.64_r8*exp(-0.023_r8*bui))
      end if 
      
      B = 0.1_r8*isi*Fd
      if (B > 1.0_r8) then 
        this%fwi = exp(2.72_r8*(0.434_r8*log(B))**0.647_r8)
      else 
        this%fwi = B
      end if
      
    end subroutine fire_weather_index_cfws
      
end module SFCanadianFireWeatherMod