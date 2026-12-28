module MossOverlayFixtureMod
  !
  ! DESCRIPTION:
  !   Global initialization shared by every suite in moss_overlay_test. The suites are
  !   built into one executable, and ReadParameters, PRTDerivedParams and
  !   InitializeGlobals all allocate module arrays without checking whether they are
  !   already allocated, so a second call of any of them aborts the whole executable.
  !   Every suite in this directory therefore initializes globals only through
  !   InitMossOverlayGlobals, which does the initialization on its first call only.
  !
  !   Parameters are read from parameter_files/fates_params_moss.json, whose path CMake
  !   passes in as FATES_MOSS_PARAM_FILE.
  !
  !   The suites share every module variable, so the first call also takes a snapshot,
  !   and every later call restores it before returning. The snapshot covers prt_params
  !   (as read from the file), EDPftvarcon_inst%trim_limit, EDPftvarcon_inst%mort_ip_size_senescence, and EDPftvarcon_inst%mort_r_size_senescence (as read from the file), lb_params
  !   (as the file leaves it: the file sets none of its host-set scalars, so a suite that
  !   reads one sets it in setUp), and
  !   the host-model switches the suites set:
  !   hlm_parteh_mode, hlm_use_moss, hlm_nu_com, hlm_use_planthydro, hlm_use_sp,
  !   hlm_use_tree_damage, hlm_use_nocomp, hlm_use_fixed_biogeog,
  !   hlm_use_inventory_init, and hlm_use_ed_prescribed_phys. Nothing else is reset: in particular not the rest of
  !   EDPftvarcon_inst or the other parameter structures, which no suite
  !   overrides. A suite
  !   that starts overriding anything outside the snapshot must add it here. Each
  !   suite's setUp calls InitMossOverlayGlobals first and then writes every override
  !   it depends on, so each test starts from the file and its own overrides, whatever
  !   ran before it.
  !
  use FatesConstantsMod,           only : r8 => fates_r8
  use FatesFactoryMod,             only : InitializeGlobals
  use FatesUnitTestParamReaderMod, only : ReadParameters
  use PRTInitParamsFatesMod,       only : PRTDerivedParams
  use PRTParametersMod,            only : prt_params
  use PRTParametersMod,            only : prt_param_type
  use EDPftvarcon,                 only : EDPftvarcon_inst
  use LeafBiophysicsMod,           only : lb_params
  use LeafBiophysicsMod,           only : leafbiophys_params_type
  use EDParamsMod,                 only : ED_val_history_sizeclass_bin_edges
  use EDParamsMod,                 only : ED_val_history_ageclass_bin_edges
  use FatesInterfaceTypesMod,      only : numpft
  use FatesInterfaceTypesMod,      only : nlevsclass
  use FatesInterfaceTypesMod,      only : nlevage
  use FatesInterfaceTypesMod,      only : hlm_parteh_mode
  use FatesInterfaceTypesMod,      only : hlm_use_moss
  use FatesInterfaceTypesMod,      only : hlm_nu_com
  use FatesInterfaceTypesMod,      only : hlm_use_planthydro
  use FatesInterfaceTypesMod,      only : hlm_use_sp
  use FatesInterfaceTypesMod,      only : hlm_use_tree_damage
  use FatesInterfaceTypesMod,      only : hlm_use_nocomp
  use FatesInterfaceTypesMod,      only : hlm_use_fixed_biogeog
  use FatesInterfaceTypesMod,      only : hlm_use_inventory_init
  use FatesInterfaceTypesMod,      only : hlm_use_ed_prescribed_phys

  implicit none
  private

  public :: InitMossOverlayGlobals

  ! Set once the work in InitMossOverlayGlobals has been done
  logical, save :: initialized = .false.

  ! Snapshot taken at the end of the first call, restored on every later one.
  ! prt_param_type has only allocatable components, so assignment is a deep copy.
  type(prt_param_type), save :: prt_params_snapshot
  real(r8), allocatable, save :: trim_limit_snapshot(:) ! [1:numpft]
  real(r8), allocatable, save :: mort_ip_size_senescence_snapshot(:) ! [1:numpft]
  real(r8), allocatable, save :: mort_r_size_senescence_snapshot(:)  ! [1:numpft]
  ! leafbiophys_params_type's array components are all allocatable, so assignment is a
  ! deep copy here too.
  type(leafbiophys_params_type), save :: lb_params_snapshot
  integer, save :: parteh_mode_snapshot
  integer, save :: use_moss_snapshot
  character(len=len(hlm_nu_com)), save :: nu_com_snapshot
  integer, save :: use_planthydro_snapshot
  integer, save :: use_sp_snapshot
  integer, save :: use_tree_damage_snapshot
  integer, save :: use_nocomp_snapshot
  integer, save :: use_fixed_biogeog_snapshot
  integer, save :: use_inventory_init_snapshot
  integer, save :: use_ed_prescribed_phys_snapshot

  ! Time step InitializeGlobals defines its running means with [s]. Nothing in these
  ! suites reads the running means; the value only has to be valid.
  real(r8), parameter :: step_size = 1800.0_r8

contains

  subroutine InitMossOverlayGlobals()
    !
    ! Reads the moss parameter file and initializes the FATES globals the factories,
    ! PARTEH and the parameter checks need, the first time it is called in this
    ! executable; on every later call, restores the snapshot described in the module
    ! header instead.
    !
    if (initialized) then
       call RestoreSnapshot()
       return
    end if

    call ReadParameters(FATES_MOSS_PARAM_FILE)

    ! Derived PARTEH parameters (the organ lookup), which the model computes right after
    ! reading parameters and before checking them
    call PRTDerivedParams()

    ! Dimensions the host-model interface sets from the parameter file: the PFT count and
    ! the history size- and age-class counts that size the site arrays
    numpft = size(prt_params%wood_density, dim=1)
    nlevsclass = size(ED_val_history_sizeclass_bin_edges, dim=1)
    nlevage = size(ED_val_history_ageclass_bin_edges, dim=1)

    call InitializeGlobals(step_size)

    call TakeSnapshot()
    initialized = .true.

  end subroutine InitMossOverlayGlobals

  ! ------------------------------------------------------------------------------------

  subroutine TakeSnapshot()
    !
    ! Records prt_params, trim_limit, the two size-senescence parameters, lb_params, and the host-model switches listed in the module
    ! header.
    !
    prt_params_snapshot = prt_params
    trim_limit_snapshot = EDPftvarcon_inst%trim_limit
    mort_ip_size_senescence_snapshot = EDPftvarcon_inst%mort_ip_size_senescence
    mort_r_size_senescence_snapshot = EDPftvarcon_inst%mort_r_size_senescence
    lb_params_snapshot = lb_params
    parteh_mode_snapshot = hlm_parteh_mode
    use_moss_snapshot = hlm_use_moss
    nu_com_snapshot = hlm_nu_com
    use_planthydro_snapshot = hlm_use_planthydro
    use_sp_snapshot = hlm_use_sp
    use_tree_damage_snapshot = hlm_use_tree_damage
    use_nocomp_snapshot = hlm_use_nocomp
    use_fixed_biogeog_snapshot = hlm_use_fixed_biogeog
    use_inventory_init_snapshot = hlm_use_inventory_init
    use_ed_prescribed_phys_snapshot = hlm_use_ed_prescribed_phys

  end subroutine TakeSnapshot

  ! ------------------------------------------------------------------------------------

  subroutine RestoreSnapshot()
    !
    ! Puts back what TakeSnapshot recorded.
    !
    prt_params = prt_params_snapshot
    EDPftvarcon_inst%trim_limit = trim_limit_snapshot
    EDPftvarcon_inst%mort_ip_size_senescence = mort_ip_size_senescence_snapshot
    EDPftvarcon_inst%mort_r_size_senescence = mort_r_size_senescence_snapshot
    lb_params = lb_params_snapshot
    hlm_parteh_mode = parteh_mode_snapshot
    hlm_use_moss = use_moss_snapshot
    hlm_nu_com = nu_com_snapshot
    hlm_use_planthydro = use_planthydro_snapshot
    hlm_use_sp = use_sp_snapshot
    hlm_use_tree_damage = use_tree_damage_snapshot
    hlm_use_nocomp = use_nocomp_snapshot
    hlm_use_fixed_biogeog = use_fixed_biogeog_snapshot
    hlm_use_inventory_init = use_inventory_init_snapshot
    hlm_use_ed_prescribed_phys = use_ed_prescribed_phys_snapshot

  end subroutine RestoreSnapshot

end module MossOverlayFixtureMod
