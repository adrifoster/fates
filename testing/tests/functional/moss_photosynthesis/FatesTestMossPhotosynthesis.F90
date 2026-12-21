program FatesTestMossPhotosynthesis
  !
  ! DESCRIPTION:
  !   Functional test of moss (non-vascular) leaf-level photosynthesis.
  !
  !   Drives the production leaf biophysics chain for a single canopy-top leaf layer,
  !   following the call sequence in FatesPlantRespPhotosynthMod:
  !
  !     GetCanopyGasParameters -> LeafLayerMaintenanceRespiration_Ryan_1991
  !       -> (moss) lmr * MossWetnessScaler        [if hlm_moss_scale_resp_by_fwet]
  !       -> LeafLayerBiophysicalRates(..., moss_wetness_scaler, ...)
  !       -> LeafLayerPhotosynthesis(..., is_moss, fwet_moss_tot)
  !
  !   The moss wetness scaler comes from fates_patch_type%MossWetnessScaler and the CO2
  !   water-film factor is applied inside the moss path of CiFunc. In experiments A-D the
  !   liquid and total wetness proxies are set equal (no frozen soil, no canopy snow).
  !
  !   Experiments (moss PFT, with a vascular C3 grass PFT for reference):
  !     A. fwet sweep at reference conditions, moss respiration scaling on and off
  !     B. fwet x absorbed PAR
  !     C. fwet x leaf temperature
  !     D. fwet x leaf boundary-layer resistance
  !     E. a season of daily moss GPP at the BONA site, for feathermoss and sphagnum
  !
  !   Experiment E drives the leaf hourly through the year in the DATM forcing file. The
  !   wetness proxies come from the daily snowpack and moss water bucket in
  !   FatesTestMossBucketMod: the total proxy is the bucket value (1 while snow lies),
  !   and the liquid proxy is the bucket value on snow-free days above 0 degC and 0
  !   otherwise, because frozen or buried moss is inactive. Light is clear-sky PAR from
  !   the solar geometry at the site, and is zero while snow lies, because snow deeper
  !   than the moss fully occludes photosynthesis. The leaf is at the daily air
  !   temperature and relative humidity.
  !
  !   Usage: FATES_mosspsn_exe <parameter file> <DATM file>
  !
  !   Requires a parameter file with a non-vascular PFT (fates_params_moss.json).
  !
  use FatesConstantsMod,           only : r8 => fates_r8, itrue, ifalse
  use FatesConstantsMod,           only : tfrz => t_water_freeze_k_1atm
  use FatesConstantsMod,           only : lmrmodel_ryan_1991
  use FatesArgumentUtils,          only : command_line_arg
  use FatesUnitTestParamReaderMod, only : ReadParameters
  use FatesGlobals,                only : fates_endrun
  use FatesInterfaceTypesMod,      only : hlm_moss_vcmax_fwet_thresh
  use FatesInterfaceTypesMod,      only : hlm_moss_scale_resp_by_fwet
  use FatesInterfaceTypesMod,      only : hlm_maintresp_leaf_model
  use FatesPatchMod,               only : fates_patch_type
  use PRTParametersMod,            only : prt_params
  use PRTGenericMod,               only : leaf_organ
  use EDPftvarcon,                 only : EDPftvarcon_inst
  use FatesParameterDerivedMod,    only : param_derived
  use LeafBiophysicsMod,           only : lb_params, FvCB1980
  use LeafBiophysicsMod,           only : GetCanopyGasParameters, QSat, VeloToMolarCF
  use LeafBiophysicsMod,           only : LeafLayerMaintenanceRespiration_Ryan_1991
  use LeafBiophysicsMod,           only : LeafLayerBiophysicalRates
  use LeafBiophysicsMod,           only : LeafLayerPhotosynthesis
  use FatesUnitTestIOMod,          only : OpenNCFile, CloseNCFile, RegisterNCDims
  use FatesUnitTestIOMod,          only : RegisterVar, EndNCDef, WriteVar
  use FatesUnitTestIOMod,          only : type_double, type_int
  use FatesTestFireMod,            only : ReadDatmData
  use FatesTestMossBucketMod,      only : n_moss_types, RunMossBucket
  use FatesConstantsMod,           only : pi_const, rad_per_deg

  implicit none

  ! CONSTANTS:
  character(len=*), parameter :: out_file = 'moss_photosynthesis_out.nc'

  ! Host (CTSM namelist) settings no standalone driver reads. Moss values are the moss
  ! design-spec defaults. The stomatal and acclimation switches are not the CTSM defaults
  ! (ballberry1987, nonacclimating): the grass reference uses Medlyn, and acclimation is on
  ! with growth and home temperatures held fixed so the temperature sweep is an
  ! instantaneous response of a leaf acclimated to acclim_tempc.
  real(r8), parameter :: vcmax_thresh   = 0.6_r8    ! fwet at which moss vcmax is unscaled
  real(r8), parameter :: co2_film_min   = 1.0e-6_r8 ! floor on moss CO2 film factor
  integer,  parameter :: stomatal_model = 2         ! Medlyn (only affects the vascular PFT)
  integer,  parameter :: stomatal_assim = 1         ! net assimilation
  integer,  parameter :: tempsens_model = 1         ! Kumarathunge et al. 2019 temperature acclimation
  real(r8), parameter :: acclim_tempc = 15.0_r8     ! fixed growth and home temperature for acclimation [degC]
  integer,  parameter :: dayl_switch    = 1

  ! reference conditions
  real(r8), parameter :: can_press = 101325.0_r8              ! [Pa]
  real(r8), parameter :: co2_ppress = 400.e-6_r8*can_press     ! [Pa] (400 ppm)
  real(r8), parameter :: o2_ppress = 0.2095_r8*can_press       ! [Pa]
  real(r8), parameter :: ref_par = 400.0_r8                    ! absorbed PAR [umol photons/m2 leaf/s]
  real(r8), parameter :: ref_tempc = 15.0_r8                   ! leaf temperature [degC]
  real(r8), parameter :: ref_rh = 0.7_r8                       ! relative humidity [0-1]
  real(r8), parameter :: ref_rb = 50.0_r8                      ! leaf boundary-layer resistance [s/m]
  real(r8), parameter :: ci_tol = 0.5_r8                       ! as in FatesPlantRespPhotosynthMod

  ! sweeps
  integer,  parameter :: n_fwet = 101
  integer,  parameter :: n_par  = 31                    ! 0 to 1500
  real(r8), parameter :: par_max = 1500.0_r8
  integer,  parameter :: n_temp = 41                    ! -5 to 35 degC
  real(r8), parameter :: temp_min = -5.0_r8, temp_max = 35.0_r8
  integer,  parameter :: n_rb = 5
  real(r8), parameter :: rb_vals(n_rb) = (/10.0_r8, 25.0_r8, 50.0_r8, 100.0_r8, 200.0_r8/)
  integer,  parameter :: n_resp = 2                     ! 1 = scaling on, 2 = off

  ! E. seasonal run: clear-sky light at the BONA site and daily totals
  real(r8), parameter :: site_lat = 64.7_r8             ! latitude of the BONA site [degrees N]
  real(r8), parameter :: max_declination = 23.44_r8     ! amplitude of the solar declination [degrees]
  real(r8), parameter :: days_per_year = 365.0_r8       ! days in the declination cycle
  real(r8), parameter :: deg_per_hour = 15.0_r8         ! hour angle per hour from solar noon [degrees]
  real(r8), parameter :: solar_const = 1361.0_r8        ! solar constant [W m-2]
  real(r8), parameter :: par_frac = 0.45_r8             ! fraction of shortwave that is PAR [-]
  real(r8), parameter :: umol_per_joule = 4.57_r8       ! PAR photons per unit PAR energy [umol J-1]
  real(r8), parameter :: transmissivity = 0.7_r8        ! clear-sky atmospheric transmissivity at the zenith [-]
  real(r8), parameter :: leaf_absorptance = 0.85_r8     ! fraction of incident PAR absorbed by the moss [-]
  integer,  parameter :: hours_per_day = 24             ! hourly leaf calculation
  real(r8), parameter :: sec_per_hour = 3600.0_r8       ! seconds in an hour
  real(r8), parameter :: gC_per_umolC = 12.011e-6_r8    ! mass of a micromole of carbon [g]

  ! LOCALS:
  character(len=:), allocatable :: param_file
  type(fates_patch_type) :: patch
  integer  :: moss_pft, grass_pft, numpft, ft
  integer  :: leaf_param_id  ! parameter-file column of the leaf organ
  real(r8) :: fwet(n_fwet), par(n_par), tempc(n_temp)
  ! experiment A (fwet, resp_mode)
  real(r8) :: A_vcmax(n_fwet, n_resp), A_agross(n_fwet, n_resp), A_anet(n_fwet, n_resp)
  real(r8) :: A_lmr(n_fwet, n_resp), A_ci(n_fwet, n_resp)
  integer  :: A_iter(n_fwet, n_resp)
  real(r8) :: A_scaler(n_fwet)
  ! vascular grass reference at reference conditions (scalars, stored length-1 arrays)
  real(r8) :: G_agross(1), G_anet(1), G_lmr(1), G_vcmax(1)
  ! B, C, D
  real(r8) :: B_anet(n_fwet, n_par), B_agross(n_fwet, n_par)
  real(r8) :: C_anet(n_fwet, n_temp), C_agross(n_fwet, n_temp)
  real(r8) :: D_anet(n_fwet, n_rb), D_agross(n_fwet, n_rb)
  real(r8) :: G_par_anet(n_par), G_temp_anet(n_temp)
  real(r8) :: vcmax, agross, anet, lmr, ci
  integer  :: iter
  integer  :: i, j, k
  ! E (day, moss_type) and (day)
  character(len=:), allocatable :: datm_file
  real(r8), allocatable :: temp_degC(:), precip(:), rh_pct(:), wind(:)
  real(r8), allocatable :: E_fwet_tot(:,:), E_fwet_liq(:,:)
  real(r8), allocatable :: E_gpp(:,:), E_anet(:,:), E_lmr(:,:)
  real(r8), allocatable :: E_par(:), E_snow(:)
  integer,  allocatable :: E_buried(:)
  integer  :: n_days, d, h, m
  real(r8) :: declination, hour_angle, cos_zenith, par_abs

  ! read parameter file
  param_file = command_line_arg(1)
  call ReadParameters(param_file)

  ! find the moss (non-vascular) PFT and the reference grass PFT
  numpft = size(prt_params%wood_density)
  moss_pft = 0
  do ft = 1, numpft
    if (prt_params%vascular(ft) == ifalse) moss_pft = ft
  end do
  if (moss_pft == 0) then
    call fates_endrun('FatesTestMossPhotosynthesis requires a parameter file with a non-vascular (moss) PFT')
  end if
  grass_pft = 12 ! arctic_c3_grass in the default PFT ordering

  ! parameter-file index of the leaf organ (what prt_params%organ_param_id(leaf_organ)
  ! gives in the full model; PRTDerivedParams is not in the test library)
  leaf_param_id = findloc(prt_params%organ_id, leaf_organ, dim=1)

  ! host settings
  hlm_moss_vcmax_fwet_thresh = vcmax_thresh
  hlm_maintresp_leaf_model = lmrmodel_ryan_1991
  lb_params%moss_co2_film_min = co2_film_min
  lb_params%stomatal_model = stomatal_model
  lb_params%stomatal_assim_model = stomatal_assim
  lb_params%photo_tempsens_model = tempsens_model
  lb_params%electron_transport_model = FvCB1980
  lb_params%dayl_switch = dayl_switch

  ! sweeps
  do i = 1, n_fwet
    fwet(i) = real(i-1, r8)/real(n_fwet-1, r8)
  end do
  do i = 1, n_par
    ! quadratic spacing: resolves the low-light region where moss saturates
    par(i) = par_max*(real(i-1, r8)/real(n_par-1, r8))**2
  end do
  do i = 1, n_temp
    tempc(i) = temp_min + (temp_max - temp_min)*real(i-1, r8)/real(n_temp-1, r8)
  end do

  ! A. fwet sweep, respiration scaling on (k=1) and off (k=2)
  do k = 1, n_resp
    if (k == 1) then
      hlm_moss_scale_resp_by_fwet = itrue
    else
      hlm_moss_scale_resp_by_fwet = ifalse
    end if
    do i = 1, n_fwet
      call Leaf(moss_pft, .true., fwet(i), fwet(i), ref_par, ref_tempc, ref_rh, ref_rb,  &
        A_vcmax(i,k), A_agross(i,k), A_anet(i,k), A_lmr(i,k), A_ci(i,k), A_iter(i,k))
      if (k == 1) then
        patch%fwet_moss_liq = fwet(i)
        A_scaler(i) = patch%MossWetnessScaler()
      end if
    end do
  end do

  ! the remaining experiments use the default (respiration scaling on)
  hlm_moss_scale_resp_by_fwet = itrue

  ! vascular grass reference
  call Leaf(grass_pft, .false., 0.0_r8, 0.0_r8, ref_par, ref_tempc, ref_rh, ref_rb,      &
    G_vcmax(1), G_agross(1), G_anet(1), G_lmr(1), ci, iter)

  ! B. fwet x PAR
  do j = 1, n_par
    do i = 1, n_fwet
      call Leaf(moss_pft, .true., fwet(i), fwet(i), par(j), ref_tempc, ref_rh, ref_rb,   &
        vcmax, B_agross(i,j), B_anet(i,j), lmr, ci, iter)
    end do
    call Leaf(grass_pft, .false., 0.0_r8, 0.0_r8, par(j), ref_tempc, ref_rh, ref_rb,     &
      vcmax, agross, G_par_anet(j), lmr, ci, iter)
  end do

  ! C. fwet x temperature
  do j = 1, n_temp
    do i = 1, n_fwet
      call Leaf(moss_pft, .true., fwet(i), fwet(i), ref_par, tempc(j), ref_rh, ref_rb,   &
        vcmax, C_agross(i,j), C_anet(i,j), lmr, ci, iter)
    end do
    call Leaf(grass_pft, .false., 0.0_r8, 0.0_r8, ref_par, tempc(j), ref_rh, ref_rb,     &
      vcmax, agross, G_temp_anet(j), lmr, ci, iter)
  end do

  ! D. fwet x boundary-layer resistance
  do j = 1, n_rb
    do i = 1, n_fwet
      call Leaf(moss_pft, .true., fwet(i), fwet(i), ref_par, ref_tempc, ref_rh, rb_vals(j), &
        vcmax, D_agross(i,j), D_anet(i,j), lmr, ci, iter)
    end do
  end do

  ! E. a season of daily moss GPP, driven hourly (respiration scaling on)
  datm_file = command_line_arg(2)
  call ReadDatmData(datm_file, temp_degC, precip, rh_pct, wind)
  n_days = size(temp_degC)
  allocate(E_fwet_tot(n_days, n_moss_types), E_fwet_liq(n_days, n_moss_types))
  allocate(E_gpp(n_days, n_moss_types), E_anet(n_days, n_moss_types), E_lmr(n_days, n_moss_types))
  allocate(E_par(n_days), E_snow(n_days), E_buried(n_days))

  ! total proxy: the bucket value, which is 1 while snow lies
  call RunMossBucket(temp_degC, precip, rh_pct, E_fwet_tot, E_snow)

  E_gpp(:,:) = 0.0_r8
  E_anet(:,:) = 0.0_r8
  E_lmr(:,:) = 0.0_r8
  E_par(:) = 0.0_r8
  do d = 1, n_days

    ! liquid proxy: frozen or snow-buried moss is inactive
    if (E_snow(d) > 0.0_r8) then
      E_buried(d) = 1
    else
      E_buried(d) = 0
    end if
    if (temp_degC(d) <= 0.0_r8 .or. E_buried(d) == 1) then
      E_fwet_liq(d,:) = 0.0_r8
    else
      E_fwet_liq(d,:) = E_fwet_tot(d,:)
    end if

    declination = max_declination*rad_per_deg*sin(2.0_r8*pi_const*(284.0_r8 + real(d, r8))/days_per_year)

    do h = 0, hours_per_day - 1

      ! clear-sky absorbed PAR at the middle of the hour (local solar time); none reaches
      ! the moss while snow lies
      hour_angle = deg_per_hour*rad_per_deg*(real(h, r8) + 0.5_r8 - 12.0_r8)
      cos_zenith = sin(site_lat*rad_per_deg)*sin(declination) +                         &
        cos(site_lat*rad_per_deg)*cos(declination)*cos(hour_angle)
      if (cos_zenith > 0.0_r8 .and. E_buried(d) == 0) then
        par_abs = leaf_absorptance*par_frac*umol_per_joule*solar_const*cos_zenith*        &
          transmissivity**(1.0_r8/cos_zenith)
      else
        par_abs = 0.0_r8
      end if
      E_par(d) = E_par(d) + par_abs/real(hours_per_day, r8)

      do m = 1, n_moss_types
        call Leaf(moss_pft, .true., E_fwet_liq(d,m), E_fwet_tot(d,m), par_abs,           &
          temp_degC(d), rh_pct(d)/100.0_r8, ref_rb, vcmax, agross, anet, lmr, ci, iter)
        E_gpp(d,m) = E_gpp(d,m) + agross*sec_per_hour*gC_per_umolC
        E_anet(d,m) = E_anet(d,m) + anet*sec_per_hour*gC_per_umolC
        E_lmr(d,m) = E_lmr(d,m) + lmr*sec_per_hour*gC_per_umolC
      end do
    end do
  end do

  call WriteOutput()

contains

  !=======================================================================================

  subroutine Leaf(ft, is_moss, fwet_liq_in, fwet_tot_in, par_abs, leaf_tempc, rh, rb,     &
      vcmax_out, agross_out, anet_out, lmr_out, ci_out, iter_out)
    !
    ! One canopy-top leaf layer, following FatesPlantRespPhotosynthMod
    !
    integer,  intent(in)  :: ft          ! PFT index
    logical,  intent(in)  :: is_moss     ! moss CO2 pathway?
    real(r8), intent(in)  :: fwet_liq_in ! moss liquid-water wetness proxy, for the wetness scaler [0-1]
    real(r8), intent(in)  :: fwet_tot_in ! moss total-water wetness proxy, for the CO2 film [0-1]
    real(r8), intent(in)  :: par_abs     ! absorbed PAR [umol photons/m2/s]
    real(r8), intent(in)  :: leaf_tempc  ! leaf temperature [degC]
    real(r8), intent(in)  :: rh          ! relative humidity [0-1]
    real(r8), intent(in)  :: rb          ! boundary-layer resistance [s/m]
    real(r8), intent(out) :: vcmax_out, agross_out, anet_out, lmr_out, ci_out
    integer,  intent(out) :: iter_out

    real(r8) :: veg_tempk, mm_kco2, mm_ko2, co2_cpoint, qs, veg_esat, can_vpress
    real(r8) :: gb_mol, lnc_top, scaler, jmax, kp, gs0, gs1, gs2, gs, c13disc

    veg_tempk = leaf_tempc + tfrz

    call GetCanopyGasParameters(can_press, o2_ppress, veg_tempk, mm_kco2, mm_ko2, co2_cpoint)
    call QSat(veg_tempk, can_press, qs, veg_esat)
    can_vpress = rh*veg_esat
    gb_mol = (1.0_r8/rb)*VeloToMolarCF(can_press, veg_tempk)

    ! leaf maintenance respiration at the canopy top (nscaler = 1)
    lnc_top = prt_params%nitr_stoich_p1(ft, leaf_param_id)/     &
      prt_params%slatop(ft)
    call LeafLayerMaintenanceRespiration_Ryan_1991(lnc_top, 1.0_r8, ft, veg_tempk, lmr_out)

    if (is_moss) then
      patch%fwet_moss_liq = fwet_liq_in
      patch%fwet_moss_tot = fwet_tot_in
      scaler = patch%MossWetnessScaler()
      if (hlm_moss_scale_resp_by_fwet == itrue) lmr_out = lmr_out*scaler
    else
      scaler = 1.0_r8
    end if

    call LeafLayerBiophysicalRates(ft, EDPftvarcon_inst%vcmax25top(ft,1),                &
      param_derived%jmax25top(ft,1), param_derived%kp25top(ft,1), 1.0_r8, veg_tempk,     &
      1.0_r8, acclim_tempc + tfrz, acclim_tempc + tfrz, 1.0_r8, scaler, vcmax_out, jmax, kp, gs0, gs1, gs2)

    call LeafLayerPhotosynthesis(par_abs, ft, vcmax_out, jmax, kp, gs0, gs1, gs2,        &
      veg_tempk, can_press, co2_ppress, o2_ppress, veg_esat, gb_mol, can_vpress,         &
      mm_kco2, mm_ko2, co2_cpoint, lmr_out, ci_tol, agross_out, gs, anet_out, c13disc,   &
      ci_out, iter_out, is_moss, fwet_tot_in)

  end subroutine Leaf

  !=======================================================================================

  subroutine WriteOutput()

    integer :: ncid, dimIDs(6)
    integer :: id_fwet, id_par, id_temp, id_rb, id_resp, id_scalar
    integer :: id(30)
    integer :: dimIDs_E(2), id_E(9)
    character(len=20) :: dim_names(6)
    character(len=20), parameter :: an(2) = [character(len=20) :: 'units', 'long_name']

    dim_names = [character(len=20) :: 'fwet', 'par', 'leaf_temp', 'rb', 'resp_scaling', 'scalar']

    call OpenNCFile(trim(out_file), ncid, 'readwrite')
    call RegisterNCDims(ncid, dim_names, (/n_fwet, n_par, n_temp, n_rb, n_resp, 1/), 6, dimIDs)

    call RegisterVar(ncid, 'fwet', dimIDs(1:1), type_double, an,                         &
      [character(len=150) :: '', 'moss wetness proxy'], 2, id_fwet)
    call RegisterVar(ncid, 'par', dimIDs(2:2), type_double, an,                          &
      [character(len=150) :: 'umol m-2 s-1', 'absorbed PAR'], 2, id_par)
    call RegisterVar(ncid, 'leaf_temp', dimIDs(3:3), type_double, an,                    &
      [character(len=150) :: 'degC', 'leaf temperature'], 2, id_temp)
    call RegisterVar(ncid, 'rb', dimIDs(4:4), type_double, an,                           &
      [character(len=150) :: 's m-1', 'leaf boundary-layer resistance'], 2, id_rb)
    call RegisterVar(ncid, 'resp_scaling', dimIDs(5:5), type_int, an,                    &
      [character(len=150) :: '', '1 = moss lmr scaled by wetness, 0 = not'], 2, id_resp)

    call RegisterVar(ncid, 'wetness_scaler', dimIDs(1:1), type_double, an,               &
      [character(len=150) :: '', 'moss vcmax wetness scaler'], 2, id(1))
    call RegisterVar(ncid, 'vcmax', (/dimIDs(1), dimIDs(5)/), type_double, an,           &
      [character(len=150) :: 'umol m-2 s-1', 'moss vcmax'], 2, id(2))
    call RegisterVar(ncid, 'agross', (/dimIDs(1), dimIDs(5)/), type_double, an,          &
      [character(len=150) :: 'umol m-2 s-1', 'moss gross assimilation'], 2, id(3))
    call RegisterVar(ncid, 'anet', (/dimIDs(1), dimIDs(5)/), type_double, an,            &
      [character(len=150) :: 'umol m-2 s-1', 'moss net assimilation'], 2, id(4))
    call RegisterVar(ncid, 'lmr', (/dimIDs(1), dimIDs(5)/), type_double, an,             &
      [character(len=150) :: 'umol m-2 s-1', 'moss leaf maintenance respiration'], 2, id(5))
    call RegisterVar(ncid, 'ci', (/dimIDs(1), dimIDs(5)/), type_double, an,              &
      [character(len=150) :: 'Pa', 'moss internal CO2 partial pressure'], 2, id(6))
    call RegisterVar(ncid, 'solve_iter', (/dimIDs(1), dimIDs(5)/), type_int, an,         &
      [character(len=150) :: '', 'ci solver iterations'], 2, id(7))

    call RegisterVar(ncid, 'anet_par', (/dimIDs(1), dimIDs(2)/), type_double, an,        &
      [character(len=150) :: 'umol m-2 s-1', 'moss net assimilation vs fwet and PAR'], 2, id(8))
    call RegisterVar(ncid, 'agross_par', (/dimIDs(1), dimIDs(2)/), type_double, an,      &
      [character(len=150) :: 'umol m-2 s-1', 'moss gross assimilation vs fwet and PAR'], 2, id(9))
    call RegisterVar(ncid, 'anet_temp', (/dimIDs(1), dimIDs(3)/), type_double, an,       &
      [character(len=150) :: 'umol m-2 s-1', 'moss net assimilation vs fwet and temperature'], 2, id(10))
    call RegisterVar(ncid, 'agross_temp', (/dimIDs(1), dimIDs(3)/), type_double, an,     &
      [character(len=150) :: 'umol m-2 s-1', 'moss gross assimilation vs fwet and temperature'], 2, id(11))
    call RegisterVar(ncid, 'anet_rb', (/dimIDs(1), dimIDs(4)/), type_double, an,         &
      [character(len=150) :: 'umol m-2 s-1', 'moss net assimilation vs fwet and rb'], 2, id(12))
    call RegisterVar(ncid, 'agross_rb', (/dimIDs(1), dimIDs(4)/), type_double, an,       &
      [character(len=150) :: 'umol m-2 s-1', 'moss gross assimilation vs fwet and rb'], 2, id(13))

    call RegisterVar(ncid, 'grass_anet_par', dimIDs(2:2), type_double, an,               &
      [character(len=150) :: 'umol m-2 s-1', 'vascular grass net assimilation vs PAR'], 2, id(14))
    call RegisterVar(ncid, 'grass_anet_temp', dimIDs(3:3), type_double, an,              &
      [character(len=150) :: 'umol m-2 s-1', 'vascular grass net assimilation vs temperature'], 2, id(15))
    call RegisterVar(ncid, 'grass_anet', dimIDs(6:6), type_double, an,                   &
      [character(len=150) :: 'umol m-2 s-1', 'vascular grass net assimilation, reference'], 2, id(16))
    call RegisterVar(ncid, 'grass_agross', dimIDs(6:6), type_double, an,                 &
      [character(len=150) :: 'umol m-2 s-1', 'vascular grass gross assimilation, reference'], 2, id(17))
    call RegisterVar(ncid, 'grass_lmr', dimIDs(6:6), type_double, an,                    &
      [character(len=150) :: 'umol m-2 s-1', 'vascular grass lmr, reference'], 2, id(18))
    call RegisterVar(ncid, 'grass_vcmax', dimIDs(6:6), type_double, an,                  &
      [character(len=150) :: 'umol m-2 s-1', 'vascular grass vcmax, reference'], 2, id(19))

    call RegisterVar(ncid, 'moss_pft', dimIDs(6:6), type_int, an,                        &
      [character(len=150) :: '', 'moss PFT index'], 2, id(20))
    call RegisterVar(ncid, 'grass_pft', dimIDs(6:6), type_int, an,                       &
      [character(len=150) :: '', 'reference grass PFT index'], 2, id(21))
    call RegisterVar(ncid, 'ref_par', dimIDs(6:6), type_double, an,                      &
      [character(len=150) :: 'umol m-2 s-1', 'reference absorbed PAR'], 2, id(22))
    call RegisterVar(ncid, 'ref_temp', dimIDs(6:6), type_double, an,                     &
      [character(len=150) :: 'degC', 'reference leaf temperature'], 2, id(23))
    call RegisterVar(ncid, 'ref_rb', dimIDs(6:6), type_double, an,                       &
      [character(len=150) :: 's m-1', 'reference boundary-layer resistance'], 2, id(24))
    call RegisterVar(ncid, 'vcmax_thresh', dimIDs(6:6), type_double, an,                 &
      [character(len=150) :: '', 'moss vcmax wetness threshold'], 2, id(25))

    ! E. seasonal run
    call RegisterNCDims(ncid, [character(len=20) :: 'day', 'moss_type'], (/n_days, n_moss_types/), 2, dimIDs_E)
    call RegisterVar(ncid, 'fwet_tot', dimIDs_E, type_double, an,                         &
      [character(len=150) :: '', 'moss total-water wetness proxy (moss_type 1 = feathermoss, 2 = sphagnum)'], 2, id_E(1))
    call RegisterVar(ncid, 'fwet_liq', dimIDs_E, type_double, an,                         &
      [character(len=150) :: '', 'moss liquid-water wetness proxy (moss_type 1 = feathermoss, 2 = sphagnum)'], 2, id_E(2))
    call RegisterVar(ncid, 'daily_gpp', dimIDs_E, type_double, an,                        &
      [character(len=150) :: 'gC m-2 leaf day-1', 'moss daily gross assimilation (moss_type 1 = feathermoss, 2 = sphagnum)'], 2, id_E(3))
    call RegisterVar(ncid, 'daily_anet', dimIDs_E, type_double, an,                       &
      [character(len=150) :: 'gC m-2 leaf day-1', 'moss daily net assimilation (moss_type 1 = feathermoss, 2 = sphagnum)'], 2, id_E(4))
    call RegisterVar(ncid, 'daily_lmr', dimIDs_E, type_double, an,                        &
      [character(len=150) :: 'gC m-2 leaf day-1', 'moss daily leaf maintenance respiration (moss_type 1 = feathermoss, 2 = sphagnum)'], 2, id_E(5))
    call RegisterVar(ncid, 'air_temp', dimIDs_E(1:1), type_double, an,                    &
      [character(len=150) :: 'degC', 'daily air temperature (also the leaf temperature)'], 2, id_E(6))
    call RegisterVar(ncid, 'daily_par', dimIDs_E(1:1), type_double, an,                   &
      [character(len=150) :: 'umol m-2 s-1', 'daily mean clear-sky absorbed PAR (zero under snow)'], 2, id_E(7))
    call RegisterVar(ncid, 'snowpack', dimIDs_E(1:1), type_double, an,                    &
      [character(len=150) :: 'mm', 'snowpack at the end of the day'], 2, id_E(8))
    call RegisterVar(ncid, 'snow_buried', dimIDs_E(1:1), type_int, an,                    &
      [character(len=150) :: '', '1 = moss buried by snow, 0 = snow-free'], 2, id_E(9))

    call EndNCDef(ncid)

    call WriteVar(ncid, id_fwet, fwet)
    call WriteVar(ncid, id_par, par)
    call WriteVar(ncid, id_temp, tempc)
    call WriteVar(ncid, id_rb, rb_vals)
    call WriteVar(ncid, id_resp, (/1, 0/))
    call WriteVar(ncid, id(1), A_scaler)
    call WriteVar(ncid, id(2), A_vcmax)
    call WriteVar(ncid, id(3), A_agross)
    call WriteVar(ncid, id(4), A_anet)
    call WriteVar(ncid, id(5), A_lmr)
    call WriteVar(ncid, id(6), A_ci)
    call WriteVar(ncid, id(7), A_iter)
    call WriteVar(ncid, id(8), B_anet)
    call WriteVar(ncid, id(9), B_agross)
    call WriteVar(ncid, id(10), C_anet)
    call WriteVar(ncid, id(11), C_agross)
    call WriteVar(ncid, id(12), D_anet)
    call WriteVar(ncid, id(13), D_agross)
    call WriteVar(ncid, id(14), G_par_anet)
    call WriteVar(ncid, id(15), G_temp_anet)
    call WriteVar(ncid, id(16), G_anet)
    call WriteVar(ncid, id(17), G_agross)
    call WriteVar(ncid, id(18), G_lmr)
    call WriteVar(ncid, id(19), G_vcmax)
    call WriteVar(ncid, id(20), (/moss_pft/))
    call WriteVar(ncid, id(21), (/grass_pft/))
    call WriteVar(ncid, id(22), (/ref_par/))
    call WriteVar(ncid, id(23), (/ref_tempc/))
    call WriteVar(ncid, id(24), (/ref_rb/))
    call WriteVar(ncid, id(25), (/vcmax_thresh/))
    call WriteVar(ncid, id_E(1), E_fwet_tot)
    call WriteVar(ncid, id_E(2), E_fwet_liq)
    call WriteVar(ncid, id_E(3), E_gpp)
    call WriteVar(ncid, id_E(4), E_anet)
    call WriteVar(ncid, id_E(5), E_lmr)
    call WriteVar(ncid, id_E(6), temp_degC)
    call WriteVar(ncid, id_E(7), E_par)
    call WriteVar(ncid, id_E(8), E_snow)
    call WriteVar(ncid, id_E(9), E_buried)

    call CloseNCFile(ncid)

  end subroutine WriteOutput

end program FatesTestMossPhotosynthesis
