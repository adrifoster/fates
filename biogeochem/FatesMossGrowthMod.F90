module FatesMossGrowthMod

  ! ============================================================================
  ! Pure functions for moss leaf loss under prolonged carbon stress: the count
  ! of consecutive stress days a moss cohort carries, the daily leaf turnover
  ! rate that count implies, and the count a fused cohort inherits. Also the
  ! daily leaf turnover rate from self-shading when a moss mat's LAI is high.
  ! A cohort-level subroutine applies both rates in a moss cohort's daily
  ! maintenance turnover and records the leaf each one removes.
  ! Also the cap on moss recruitment at the open area of the canopy layer
  ! recruits enter.
  ! ============================================================================

  use FatesConstantsMod, only : r8 => fates_r8
  use FatesCohortMod,    only : fates_cohort_type
  use PRTGenericMod,     only : leaf_organ
  use PRTGenericMod,     only : carbon12_element
  use PRTLossFluxesMod,  only : PRTMaintTurnover

  implicit none
  private

  public :: MossStressDays
  public :: MossStressTurnoverRate
  public :: MossFusedDcum
  public :: MossSelfShadingTurnoverRate
  public :: MossMaintTurnover
  public :: MossRecruitCap

contains

  ! ============================================================================

  pure function MossStressDays(d_cum, npp) result(d_cum_new)
    !
    ! DESCRIPTION:
    ! Update a moss cohort's count of consecutive days with NPP at or below 0.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: d_cum      ! consecutive stress days before today [days]
    real(r8), intent(in) :: npp        ! today's NPP [kgC/plant/day]
    !
    ! RESULT:
    real(r8) :: d_cum_new              ! consecutive stress days including today [days]

    ! Any positive NPP ends the run. NPP of exactly zero counts as a stress day: moss
    ! under snow has NPP of exactly zero, and a long snow season is the stress the count
    ! exists to measure.
    d_cum_new = 0._r8
    if (npp <= 0._r8) then
       d_cum_new = d_cum + 1._r8
    end if

  end function MossStressDays

  ! ============================================================================

  pure function MossStressTurnoverRate(d_cum, d0, dm, df, k_l_max) result(rate)
    !
    ! DESCRIPTION:
    ! Daily fraction of leaf a moss cohort loses to carbon stress, given its
    ! count of consecutive stress days.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: d_cum      ! consecutive stress days [days]
    real(r8), intent(in) :: d0         ! stress days before any loss begins [days]
    real(r8), intent(in) :: dm         ! stress days at which the loss rate peaks [days]
    real(r8), intent(in) :: df         ! stress days after which the loss stops [days]
    real(r8), intent(in) :: k_l_max    ! peak loss rate [1/day]
    !
    ! RESULT:
    real(r8) :: rate                   ! leaf loss rate [1/day]

    ! Zero up to and including d0, rising linearly to k_l_max at dm, falling linearly
    ! back to zero at df, and zero from then on: the fall represents resistance acquired
    ! over a long stress run. Excluding both ends from the ramps means neither divides
    ! by zero when dm equals d0 or df equals dm.
    rate = 0._r8
    if (d_cum > d0 .and. d_cum < df) then
       if (d_cum <= dm) then
          rate = k_l_max * (d_cum - d0) / (dm - d0)
       else
          rate = k_l_max * (df - d_cum) / (df - dm)
       end if
    end if

  end function MossStressTurnoverRate

  ! ============================================================================

  pure function MossFusedDcum(d_cum1, leafc1, d_cum2, leafc2) result(d_cum)
    !
    ! DESCRIPTION:
    ! Consecutive stress days for a cohort formed by fusing two moss cohorts.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: d_cum1     ! surviving cohort's consecutive stress days [days]
    real(r8), intent(in) :: leafc1     ! surviving cohort's leaf carbon, n x per-plant leaf [kgC]
    real(r8), intent(in) :: d_cum2     ! absorbed cohort's consecutive stress days [days]
    real(r8), intent(in) :: leafc2     ! absorbed cohort's leaf carbon, n x per-plant leaf [kgC]
    !
    ! RESULT:
    real(r8) :: d_cum                  ! fused cohort's consecutive stress days [days]

    ! The parent holding more leaf carbon dominates the fused cohort, so its stress
    ! history is the one kept. A tie keeps the surviving cohort's count.
    if (leafc2 > leafc1) then
       d_cum = d_cum2
    else
       d_cum = d_cum1
    end if

  end function MossFusedDcum

  ! ============================================================================

  pure function MossSelfShadingTurnoverRate(lai, lai_lim, l_coef) result(rate)
    !
    ! DESCRIPTION:
    ! Daily fraction of leaf a moss cohort loses to self-shading when its LAI
    ! exceeds a limit (Druel et al. 2017, Eq. 4): exp(l_coef * (lai - lai_lim)) - 1
    ! above lai_lim, and 0 at or below it.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: lai        ! cohort's leaf area per crown area [m2 leaf/m2 crown]
    real(r8), intent(in) :: lai_lim    ! LAI above which self-shading loss begins [m2 leaf/m2 crown]
    real(r8), intent(in) :: l_coef     ! exponential coefficient of the loss [m2 crown/m2 leaf]
    !
    ! RESULT:
    real(r8) :: rate                   ! leaf loss rate [1/day]

    rate = 0._r8
    if (lai > lai_lim) then
       rate = exp(l_coef * (lai - lai_lim)) - 1._r8
    end if

  end function MossSelfShadingTurnoverRate

  ! ============================================================================

  subroutine MossMaintTurnover(currentCohort, is_drought, stress_onset_days, &
       stress_peak_days, stress_end_days, stress_turnover_max, selfshade_lai_lim, &
       selfshade_coef)
    !
    ! DESCRIPTION:
    ! Daily maintenance turnover of a moss cohort: leaf longevity, plus leaf lost
    ! to carbon stress and to self-shading. Advances the cohort's stress-day
    ! count and records the day's leaf loss to each of the three causes. Called
    ! once a day, after the day's NPP is known and after grazing.
    !
    ! ARGUMENTS:
    type(fates_cohort_type), intent(inout) :: currentCohort ! moss cohort
    logical,  intent(in) :: is_drought          ! is the cohort's site in a drought state?
    real(r8), intent(in) :: stress_onset_days   ! stress days before any loss begins [days]
    real(r8), intent(in) :: stress_peak_days    ! stress days at which the loss rate peaks [days]
    real(r8), intent(in) :: stress_end_days     ! stress days after which the loss stops [days]
    real(r8), intent(in) :: stress_turnover_max ! peak stress loss rate [1/day]
    real(r8), intent(in) :: selfshade_lai_lim   ! LAI above which self-shading loss begins [m2 leaf/m2 crown]
    real(r8), intent(in) :: selfshade_coef      ! exponential coefficient of the self-shading loss [m2 crown/m2 leaf]
    !
    ! LOCAL VARIABLES:
    real(r8) :: extra_leaf_turnover   ! moss daily leaf loss on top of leaf longevity [1/day]
    real(r8) :: moss_stress_rate      ! moss daily leaf loss to carbon stress [1/day]
    real(r8) :: moss_selfshade_rate   ! moss daily leaf loss to self-shading [1/day]
    real(r8) :: moss_leaf_c           ! moss leaf carbon entering turnover [kgC/plant]
    real(r8) :: leaf_turnover_c0      ! leaf turnover recorded before today's maintenance turnover [kgC/plant]
    real(r8) :: leaf_turnover_scale   ! leaf removed today over the leaf today's fractions asked for [-]

    ! Moss loses extra leaf once its NPP has been at or below zero for long
    ! enough. Today's NPP is known by now and counts toward the run, and the
    ! leaf the loss acts on is the leaf after grazing.
    currentCohort%d_cum = MossStressDays(currentCohort%d_cum, currentCohort%npp_acc)
    moss_stress_rate = MossStressTurnoverRate(currentCohort%d_cum, &
         stress_onset_days, stress_peak_days, &
         stress_end_days, stress_turnover_max)

    ! It also loses leaf to self-shading once its LAI per crown area exceeds a
    ! limit. treelai still holds the value canopy summarization set at the end
    ! of yesterday, and this loss too acts on the leaf after grazing. The LAI
    ! read is saved because treelai is recomputed before history is written.
    moss_selfshade_rate = MossSelfShadingTurnoverRate(currentCohort%treelai, &
         selfshade_lai_lim, selfshade_coef)
    extra_leaf_turnover = moss_stress_rate + moss_selfshade_rate

    moss_leaf_c = currentCohort%prt%GetState(leaf_organ, carbon12_element)
    currentCohort%moss_stress_turnover = moss_stress_rate * moss_leaf_c
    currentCohort%moss_selfshade_turnover = moss_selfshade_rate * moss_leaf_c
    currentCohort%moss_selfshade_lai = currentCohort%treelai
    leaf_turnover_c0 = currentCohort%prt%GetTurnover(leaf_organ, carbon12_element)

    call PRTMaintTurnover(currentCohort%prt,currentCohort%pft, currentCohort%canopy_layer,is_drought, &
         extra_leaf_turnover=extra_leaf_turnover, leaf_turnover_scale=leaf_turnover_scale)

    ! The leaf turnover slot holds every leaf loss together, so the longevity
    ! part is what remains after the extra fraction is taken out. That can come
    ! out below zero by rounding where longevity removes nothing. A day on which
    ! the leaf floor cut the loss short is recorded below instead.
    currentCohort%moss_longevity_turnover = max(0._r8, &
         currentCohort%prt%GetTurnover(leaf_organ, carbon12_element) - leaf_turnover_c0 - &
         extra_leaf_turnover * moss_leaf_c)

    ! Where the leaf floor cut the day's loss short, each cause is charged its
    ! own fraction's share of the leaf actually removed, so the three still sum
    ! to the day's leaf turnover. Other days keep the values above unchanged.
    if (leaf_turnover_scale < 1._r8) then
       currentCohort%moss_stress_turnover = moss_stress_rate * moss_leaf_c * leaf_turnover_scale
       currentCohort%moss_selfshade_turnover = moss_selfshade_rate * moss_leaf_c * leaf_turnover_scale
       currentCohort%moss_longevity_turnover = max(0._r8, &
            currentCohort%prt%GetTurnover(leaf_organ, carbon12_element) - leaf_turnover_c0 - &
            extra_leaf_turnover * moss_leaf_c * leaf_turnover_scale)
    end if

  end subroutine MossMaintTurnover

  ! ============================================================================

  pure function MossRecruitCap(open_area, carea_per_plant) result(n_max)
    !
    ! DESCRIPTION:
    ! Largest number of moss recruits that fit in the open area of the canopy
    ! layer they enter: the open area divided by one recruit's crown area, and
    ! 0 when the layer has no open area.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: open_area        ! layer area not covered by crowns [m2]
    real(r8), intent(in) :: carea_per_plant  ! crown area of one recruit [m2/plant]
    !
    ! RESULT:
    real(r8) :: n_max                        ! maximum number of recruits [plants]

    ! The open area is negative when the crowns already in the layer overfill it; that
    ! must allow no recruits rather than a negative number of them.
    if (open_area <= 0._r8) then
       n_max = 0._r8
    else
       n_max = open_area / carea_per_plant
    end if

  end function MossRecruitCap

end module FatesMossGrowthMod
