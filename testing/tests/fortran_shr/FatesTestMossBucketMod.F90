module FatesTestMossBucketMod
  !
  ! DESCRIPTION:
  !   Daily moss water bucket driven by DATM weather, shared by the functional tests that
  !   need a moss wetness proxy through a season. It is run for two moss types that differ
  !   only in the size of their water store:
  !     - A snowpack accumulates precipitation on days at or below 0 degC and melts at
  !       moss_ddf per degree above 0 degC. Rain and melt are the liquid input.
  !     - While snow lies on the ground the moss is buried and reads wet (fwet_moss = 1, as
  !       the model's total-water proxy does), and its store is held full.
  !     - Otherwise the store takes the liquid input up to moss_wmax, then loses
  !       moss_evap_coef times the vapour pressure deficit, and fwet_moss = store/moss_wmax.
  !   The snowpack starts at zero and the store starts full.
  !
  use FatesConstantsMod, only : r8 => fates_r8

  implicit none
  private

  integer,  parameter, public :: n_moss_types = 2         ! number of moss types (1 = feathermoss, 2 = sphagnum)
  real(r8), parameter, public :: moss_wmax(n_moss_types) = (/3.0_r8, 10.0_r8/) ! moss water store capacity: feathermoss, sphagnum [mm]
  real(r8), parameter, public :: moss_evap_coef = 2.0_r8  ! moss water loss per unit vapour pressure deficit [mm/day/kPa]
  real(r8), parameter, public :: moss_ddf = 3.0_r8        ! snowmelt degree-day factor [mm/degC/day]

  public :: RunMossBucket

contains

  !=======================================================================================

  subroutine RunMossBucket(temp_degC, precip, rh, fwet_moss, snowpack)
    !
    ! DESCRIPTION:
    ! Runs the snowpack and moss water bucket over the daily forcing
    !

    ! ARGUMENTS:
    real(r8), intent(in)  :: temp_degC(:)     ! daily air temperature [degC]
    real(r8), intent(in)  :: precip(:)        ! daily precipitation [mm/day]
    real(r8), intent(in)  :: rh(:)            ! daily relative humidity [%]
    real(r8), intent(out) :: fwet_moss(:,:)   ! moss wetness proxy (day, moss type) [0-1]
    real(r8), intent(out) :: snowpack(:)      ! snowpack at the end of each day [mm]

    ! LOCALS:
    real(r8) :: snow                   ! snowpack [mm]
    real(r8) :: water(n_moss_types)    ! moss water store, per moss type [mm]
    real(r8) :: melt                   ! snowmelt [mm/day]
    real(r8) :: liquid_input           ! rain plus snowmelt reaching the moss [mm/day]
    real(r8) :: vpd                    ! vapour pressure deficit [kPa]
    integer  :: i                      ! day index
    integer  :: m                      ! moss type index

    ! moss bucket starts snow-free and full
    snow = 0.0_r8
    water(:) = moss_wmax(:)

    do i = 1, size(temp_degC)

      ! snowpack: accumulate at or below freezing, otherwise melt
      if (temp_degC(i) <= 0.0_r8) then
        snow = snow + precip(i)
        liquid_input = 0.0_r8
      else
        melt = min(snow, moss_ddf*temp_degC(i))
        snow = snow - melt
        liquid_input = precip(i) + melt
      end if
      snowpack(i) = snow

      ! moss water bucket and wetness proxy for each moss type
      vpd = 0.6108_r8*exp(17.27_r8*temp_degC(i)/(temp_degC(i) + 237.3_r8))*(1.0_r8 - rh(i)/100.0_r8)
      do m = 1, n_moss_types
        if (snow > 0.0_r8) then
          water(m) = moss_wmax(m)
          fwet_moss(i, m) = 1.0_r8
        else
          water(m) = min(moss_wmax(m), water(m) + liquid_input)
          water(m) = water(m) - min(water(m), moss_evap_coef*vpd)
          fwet_moss(i, m) = water(m)/moss_wmax(m)
        end if
      end do
    end do

  end subroutine RunMossBucket

  !=======================================================================================

end module FatesTestMossBucketMod
