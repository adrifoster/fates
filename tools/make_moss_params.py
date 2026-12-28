#!/usr/bin/env python

#### Standalone generator for the moss (non-vascular phototroph) FATES PFT:
#    adds a 15th FATES PFT column and two new litterclasses (live/dead
#    moss) to build fates_params_moss.json from fates_params_default.json,
#    and adds the fates_vascular parameter to the default file itself.
#    This is deliberately NOT a batch_patch_params.py patch file: that
#    machinery can add a 15th PFT column (via pft_index_swapper.py's numpy
#    indexing) but cannot grow dimensions.fates_litterclass 6 -> 8, nor
#    create a parameter absent from the base file (fates_vascular).
#
#    This script uses only the stdlib json and math modules plus FATES's own
#    write_json helper -- no numpy, no batch_patch_params.py.
#
#    Two independent operations, selected by --mode:
#
#    add-vascular   Add the fates_vascular parameter (all PFTs = 1) to a
#                   FATES parameter JSON that does not yet have it. Used
#                   to add fates_vascular to fates_params_default.json
#                   ahead of the moss PFT work. Safe to add before any
#                   Fortran reads it: FatesTransferParameters claims
#                   parameters by name, so an unclaimed extra parameter is
#                   harmless.
#
#                   fates_params_default.json's on-disk style predates
#                   write_json.py and does not byte-for-byte match what
#                   write_json.traverse_data emits (see _match_repo_style
#                   below for the specifics). Reserializing the whole file
#                   through write_json would therefore reformat every
#                   parameter entry -- a whole-file diff -- which would
#                   defeat the point of this mode being a pure insertion
#                   into an existing, hand-maintained file. So this mode
#                   does NOT reserialize the document: it renders just the
#                   one new parameter block with write_json, fixes up that
#                   fragment's formatting with _match_repo_style, and
#                   splices the result in immediately after the existing
#                   fates_turnover_senleaf_fdrought entry -- the correct
#                   alphabetical slot for fates_vascular, immediately
#                   before fates_wood_density (see sort_parameters.py's
#                   canonical per-dims-group alphabetical ordering). No
#                   existing line in the file is touched.
#
#    make-moss      Build fates_params_moss.json from a base file (which
#                   must already carry fates_vascular, i.e. the output of
#                   --mode add-vascular). This is a brand-new file, so it
#                   is written in full through write_json.traverse_data
#                   and then passed through the same _match_repo_style
#                   fixup, so its on-disk formatting matches every other
#                   FATES parameter file (write_json's raw output does
#                   not -- see _match_repo_style).
#
#                   attributes.history in the output records the actual
#                   invocation (sys.argv, no timestamp -- see
#                   _moss_history_text), so the committed file's bytes
#                   depend on exactly how this script was called: path
#                   spellings, the --fout name, argument order. To
#                   reproduce parameter_files/fates_params_moss.json as
#                   committed byte-for-byte, run this canonical command
#                   from the src/fates directory, verbatim, with the
#                   relative paths shown (an absolute path here would
#                   leak this machine's directory layout into a
#                   committed FATES parameter file):
#
#                       tools/make_moss_params.py --mode make-moss \
#                           --fin parameter_files/fates_params_default.json \
#                           --fout parameter_files/fates_params_moss.json

import argparse
import io
import json
import math
import os
import re
import sys

# 1. Get the directory of the currently executing script
script_dir = os.path.dirname(os.path.abspath(__file__))
# 2. Insert this directory at the beginning of the Python search path so
#    "import write_json" finds the sibling module regardless of cwd.
if script_dir not in sys.path:
    sys.path.insert(0, script_dir)

import write_json


# ----------------------------------------------------------------------
# On-disk style fixup
# ----------------------------------------------------------------------

# Matches a nested-dict's opening line as emitted by write_json.traverse_data
# (e.g. '  "attributes":{'), which has no space before the brace.
_TIGHT_BRACE_RE = re.compile(r'":\{$', re.M)

# Matches the top-level "attributes" dict as rendered (multi-line) by
# write_json.traverse_data, so it can be collapsed onto one line to match
# every other FATES parameter file's layout. Attribute values are JSON
# strings, so any literal newline inside one is escaped ("\n"), not raw --
# the only raw newlines in this span are the structural ones this regex
# is written to find.
_ATTRIBUTES_RE = re.compile(r'  "attributes": \{\n(.*?)\n  \},\n', re.S)


def _match_repo_style(text):
    """Reformat write_json.traverse_data's raw output to match the on-disk
    conventions used by every other FATES parameter file (e.g.
    fates_params_default.json):

    - a space before each nested-dict's opening brace ('"key": {', not
      write_json's raw '"key":{');
    - no space after the comma between a 2-D "data" array's outer
      sublists ('],[', not write_json's/json.dumps's raw '], [');
    - the top-level "attributes" dict collapsed onto one line (write_json
      always expands a dict multi-line; every FATES parameter file keeps
      "attributes" on a single line).

    Used by both --mode add-vascular (applied to its one new-parameter
    fragment; the "attributes" substitution is simply a no-op there,
    since the fragment never contains an "attributes" key) and --mode
    make-moss (applied to the whole rendered document).
    """
    text = _TIGHT_BRACE_RE.sub('": {', text)
    text = text.replace("], [", "],[")

    def _collapse_attributes(match):
        items = [line.strip().rstrip(",") for line in match.group(1).split("\n")]
        return '  "attributes": {' + ", ".join(items) + "},\n"

    text = _ATTRIBUTES_RE.sub(_collapse_attributes, text)
    return text


# ----------------------------------------------------------------------
# Shared constants
# ----------------------------------------------------------------------

GRASS_PFT_INDEX = 11  # 0-based index of arctic_c3_grass (FATES PFT 12)
# The moss PFT's name on Hui's NVP branch (ctsm5.4.028_nvp on the
# huitang-earth remote), called "the NVP branch" throughout below.
MOSS_PFT_NAME = "non_vascular_phototroph"

# ----------------------------------------------------------------------
# Inputs for moss's leaf-based allometry
#
# Under the allometry set below, a moss cohort's dbh is its mat height
# in centimeters, its crown area is a fixed footprint at any dbh, and its
# leaf carbon per plant is (mat height) x (footprint) x (live-mat carbon
# density). The parameters that encode this are derived from the inputs
# here, so changing an input cannot leave them inconsistent.
# ----------------------------------------------------------------------

# Ground area one moss plant covers [m2]: 50 cm2, a chosen starting value
# to be tuned, not taken from Druel et al. or a measurement. It is moss's
# crown area at every dbh and every site spread.
MOSS_FOOTPRINT_M2 = 0.005

# Carbon density of the live moss mat [kgC m-3]: the value of Druel et
# al. (2017) ρ (see their table 2); used in their Eq. 7, which relates
# moss height to its carbon per area.
MOSS_MAT_C_DENSITY = 5.0

# Background leaf longevity [days]. Druel et al. (2017) use a 470-day
# critical leaf age, but in ORCHIDEE that is a parameter of a four-class
# leaf-age law, not a longevity: the steady-state mean leaf residence it
# gives under constant input, counting only the age-based loss, is about
# 550 days at a long-term mean temperature of 20 degC. Used directly as a
# FATES longevity, 470 days would lose leaf faster than ORCHIDEE does.
#
# The 550 days comes from a steady-state solution of ORCHIDEE's daily
# leaf-age update for the NVP (stomate_npp.f90, stomate_vmax.f90, and
# stomate_turnover.f90), with a one-day step:
# - New leaf carbon enters age class 1 at age 0. Every class ages one
#   day, then mass moves from each class to the next older one at
#   1/117.5 per day (470 / 4); class 4 has no outflow.
# - Each class then loses min(0.99, a**4 / A**5) of its mass per day,
#   where a is its mass-weighted mean age, but nothing while a <= A / 2.
#   The critical age A is 470 - 10 * (T_long - 20) days, clamped to
#   [352.5, 705], with T_long a 3-year mean 2 m air temperature [degC].
# - With a constant daily input F, the steady-state total leaf mass M
#   gives a mean residence M / F of 550.6 days at T_long = 20 degC
#   (A = 470), rounded here to 550; the same calculation gives 752.0
#   days at 0 degC and 791.7 days at -3.5 degC or colder (A = 705). The
#   closed-form solution was checked by iterating the full daily update
#   to equilibrium.
MOSS_LEAF_LONGEVITY_DAYS = 550

# Druel's leaf maintenance respiration at 0 degC [gC gC-1 d-1]: 0.0026,
# the CM_ZERO_LEAF__14 value in the run.def of Druel et al. (2017)'s
# simulations (their Table 2 gives 2.57e-3). Converted below into moss's
# fates_maintresp_leaf_ryan1991_baserate.
MOSS_FM_RESP_0C = 0.0026

DAYS_PER_YEAR = 365.0
SECONDS_PER_DAY = 86400.0

# Constants for FATES's leaf maintenance-respiration temperature factor,
# copied so the derived baserate follows FATES's own temperature response.
# From the parameter block of LeafLayerMaintenanceRespiration_Ryan_1991
# (biogeophys/LeafBiophysicsMod.F90):
LMRHA = 46390.0  # lmrha: activation energy [J mol-1]
LMRHD = 150650.0  # lmrhd: deactivation energy [J mol-1]
LMRSE = 490.0  # lmrse: entropy term [J mol-1 K-1]
LMRC = 1.15912391  # lmrc: high-temperature inhibition scaling (25 degC = 1)
# From main/FatesConstantsMod.F90:
RGAS_J_K_MOL = 8.3144598  # rgas_J_K_mol: universal gas constant [J K-1 mol-1]
T_WATER_FREEZE_K_1ATM = 273.15  # t_water_freeze_k_1atm [K]


def _ft1_f(tl, ha):
    """Arrhenius temperature factor normalized to 25 degC; ft1_f in
    biogeophys/LeafBiophysicsMod.F90."""
    t25 = T_WATER_FREEZE_K_1ATM + 25.0
    return math.exp(ha / (RGAS_J_K_MOL * t25) * (1.0 - t25 / tl))


def _fth_f(tl, hd, se, scale_factor):
    """High-temperature inhibition factor; fth_f in
    biogeophys/LeafBiophysicsMod.F90."""
    return scale_factor / (1.0 + math.exp((-hd + se * tl) / (RGAS_J_K_MOL * tl)))


def lmr_temperature_factor_0c():
    """FATES's C3 leaf maintenance-respiration temperature factor at 0 degC
    under the ryan1991 model, as LeafLayerMaintenanceRespiration_Ryan_1991
    applies it to the baserate: the Q10 term 1.5**((25 - 20)/10), which
    moves the baserate's 20 degC reference to 25 degC, times the C3
    branch's ft1_f(veg_tempk, lmrha) * fth_f(veg_tempk, lmrhd, lmrse, lmrc)
    at veg_tempk = 0 degC."""
    tl = T_WATER_FREEZE_K_1ATM
    return (
        1.5 ** ((25.0 - 20.0) / 10.0)
        * _ft1_f(tl, LMRHA)
        * _fth_f(tl, LMRHD, LMRSE, LMRC)
    )


def derived_d2bl1(c2b):
    """fates_allom_d2bl1 for leaf allometry mode 2 with d2bl2 = 1, where
    leaf carbon [kgC] = d2bl1 * dbh / c2b. Setting that equal to
    (dbh / 100 m cm-1) * footprint * density makes leaf carbon the mat's
    carbon at height dbh centimeters."""
    return c2b * MOSS_FOOTPRINT_M2 * MOSS_MAT_C_DENSITY / 100.0


def derived_lmr_baserate(leaf_nc):
    """fates_maintresp_leaf_ryan1991_baserate [gC gN-1 s-1] at which FATES
    leaf maintenance respiration per gram of leaf carbon at 0 degC, before
    any wetness or low-storage reduction, equals Druel's fm_resp, apart
    from the leaf-nitrogen scaling described next. Without that scaling,
    FATES's rate per gram of leaf carbon is baserate * leaf N:C * the
    temperature factor, per second; leaf N:C is what scales nitrogen per
    leaf area to carbon per leaf area, so SLA cancels. On top of that,
    FATES also multiplies leaf respiration by its leaf-nitrogen scaler,
    nscaler = exp(-kn * cumulative LAI), where cumulative LAI runs from the
    top of the patch's canopy to the middle of the leaf layer, so the
    equality holds exactly only in the limit of no leaf above the layer's middle;
    moss beneath other canopy layers, and deeper leaf layers, respire less
    than fm_resp. (The same scaler also lowers photosynthetic capacity with
    depth.)"""
    return MOSS_FM_RESP_0C / SECONDS_PER_DAY / leaf_nc / lmr_temperature_factor_0c()

# Values applied to the moss (new, 15th) FATES PFT column after it is
# seeded by copying the arctic_c3_grass column, harvested from the NVP
# branch's moss column
# (8382939b9:parameter_files/fates_params_default_moss.json) unless
# noted otherwise. See the "harvested" and "corrections" section
# markers below for which values come straight from that file versus
# are deliberately overridden here.
#
# NOTE: fates_allom_fnrt_prof_mode is set below to 5, the top-layer
# profile mode (biogeochem/FatesAllometryMod.F90), which puts the whole
# profile in soil layer 1 and exactly nothing below it. Mode 4 is the
# NVP branch's no-roots profile, which this branch does not use; why
# not is in section 3 of the design spec. Mode 4 being taken there is
# also why the top-layer mode is numbered 5: it keeps the
# parameter-file encoding free of a collision.
MOSS_PFT_OVERRIDES = {
    # --- harvested from the NVP branch's moss column: taken as-is
    #     because staying aligned with that branch is the point ---
    # The NVP branch's name for the moss PFT, kept verbatim.
    "fates_pftname": MOSS_PFT_NAME,
    # Moss photosynthetic capacity (grass is 86.0), harvested from the NVP
    # branch. No source for 30.0 has been found; an earlier label
    # attributing it to Porada et al. (2013) was unsupported.
    "fates_leaf_vcmax25top": 30.0,  # dims include fates_leafage_class too
    # How much self-shading between leaves reduces the canopy's light
    # interception. It multiplies the light-extinction coefficient: at
    # 1 the foliage is randomly dispersed and intercepts everything its
    # leaf area implies, and below 1 it is clumped, with gaps that light
    # slips through (grass is 0.75). The parameter file declares it a
    # fraction on 0-1. Moss's 10.0 is outside that, and FATES neither
    # range-checks nor clamps it, so the value is not inert: it really
    # does give moss ten times the extinction of randomly dispersed
    # foliage, as if the mat had ten times its actual leaf area.
    # Together with the near-opaque transmittances below, that puts
    # essentially all the absorption in the mat's top leaf layer and
    # lets almost nothing reach the ground -- a fair description of a
    # continuous moss surface, got from a knob not meant to provide it.
    # A typo here would pass just as silently. Harvested from the NVP
    # branch as-is.
    "fates_rad_leaf_clumping_index": 10.0,
    # fates_woody (below) is a no-op: the NVP branch's harvested moss
    # value already equals the arctic_c3_grass value the moss column is
    # seeded from. Listed anyway for completeness/parity with the NVP
    # branch's column -- not a moss-vs-grass difference.
    # fates_woody = 0 is also what routes moss through the non-woody
    # paths: live biomass to the live fuel pool, stem litter to leaf
    # fines, no treefall disturbance, dbh forced from leaf carbon.
    "fates_woody": 0,
    # Moss has no stomata; the moss CO2 path replaces the stomatal solve
    # with boundary-layer diffusion, so the two slopes really are unread
    # for moss. fates_leaf_stomatal_intercept is not: it is read on the
    # moss path, in LeafLayerBiophysicalRates
    # (biogeophys/LeafBiophysicsMod.F90), as
    # gs0 = max(gsmin0,lb_params%stomatal_intercept(ft)*btran) under the
    # inherited fates_leaf_stomatal_btran_model = 1 (the else branch,
    # gs0 = max(gsmin0,lb_params%stomatal_intercept(ft)), reads it
    # without the btran factor). The two slopes are
    # zeroed so any stray use shows up as zero rather than as a
    # plausible number.
    #
    # The intercept is Druel et al.'s (2017, GMD 10, 4693-4722, Table 2)
    # non-vascular g0, 0.052 mol CO2 m-2 s-1 bar-1, converted to H2O
    # (x 1.6) and to umol (x 1e6) at exactly 1 bar: 83,200 umol H2O
    # m-2 s-1, rounded to Druel's two significant figures.
    "fates_leaf_stomatal_intercept": 83000.0,
    "fates_leaf_stomatal_slope_ballberry": 0.0,
    "fates_leaf_stomatal_slope_medlyn": 0.0,
    # btran_on_ag_none (the parameter of that name declared in
    # biogeophys/LeafBiophysicsMod.F90): do not apply btran to vcmax or
    # jmax. Moss capacity is limited instead by
    # the fwet proxy (vcmax * min(1, fwet/0.6)); applying btran on top
    # would double-count water limitation.
    "fates_leaf_agross_btran_model": 0,
    # ievergreen (main/FatesConstantsMod.F90; grass is 2). Moss carries
    # its thallus year-round, and evergreen also sidesteps the deciduous
    # phenflush_fraction requirement enforced in FatesCheckParams
    # (main/EDPftvarcon.F90). Moss's leaf-based allometry also needs it:
    # the leaf target is multiplied by elongf_leaf, which is 1 only for
    # an evergreen PFT, so any other habit would break the link between
    # leaf carbon and mat height. FatesCheckParams rejects a non-vascular
    # PFT that is not evergreen.
    "fates_phen_leaf_habit": 1,
    # 0.01 is near-opaque; harvested from the NVP branch.
    "fates_rad_leaf_taunir": 0.01,
    "fates_rad_leaf_tauvis": 0.01,
    "fates_rad_stem_taunir": 0.01,
    "fates_rad_stem_tauvis": 0.01,
    # Leaf-angle orientation index; 0 is random/spherical (grass is
    # -0.23). Harvested from the NVP branch; no rationale is recorded
    # on that side for why moss should have it this way.
    "fates_rad_leaf_xl": 0.0,
    # The flag that identifies moss -- grass and every other PFT are 1.
    # Nothing reads it yet; the Fortran that does arrives in the next
    # task.
    "fates_vascular": 0,
    # --- corrections applied here: the NVP branch's moss column carries
    #     a value we do not want for these five -- the grass value it was
    #     seeded from, except for fates_allom_fnrt_prof_mode, where the
    #     NVP branch's own value is the mode-4 no-roots profile ---
    # Reproductive allocation is two branches (in
    # DailyPRTAllometricCarbon's repro_fraction calculation,
    # parteh/PRTAllometricCarbonMod.F90): below dbh_repro_threshold,
    # repro_fraction = seed_alloc; above it, repro_fraction = seed_alloc
    # + seed_alloc_mature. Moss's dbh is its mat height in centimeters,
    # so a 0.001 cm threshold sits far below any recruit (2 cm) and
    # every moss cohort is mature: its reproductive fraction is
    # seed_alloc (0.0, inherited from grass) + seed_alloc_mature (set
    # below). The threshold must stay below the recruit's dbh, or new
    # recruits would allocate nothing to reproduction.
    "fates_recruit_seed_dbh_repro_threshold": 0.001,
    # fates_allom_dbh_maxheight is inherited from grass (20.0),
    # deliberately NOT overridden. Under moss's allometry it is the mat
    # height, 20 cm, at which height stops growing with dbh, while the
    # leaf allometry (mode 2) has no cap: above it leaf would keep
    # growing at fixed height and leaf carbon would no longer be the
    # mat's carbon at its height. It must therefore stay above any mat
    # height moss reaches. The intended limit on mat height is Druel et
    # al. (2017)'s self-shading leaf loss (their Eq. 4), which at the
    # live-mat carbon density above sets in at a mat height well below
    # 20 cm; revisit the cap if that density is lowered. The TRS tree test (allom_dbh_maxheight >
    # min_max_dbh_for_trees, 15 cm, main/FatesConstantsMod.F90) is
    # irrelevant here because every TRS gate is conjoined with an
    # hlm_regeneration_model test (parteh/PRTAllometricCarbonMod.F90),
    # and fates_regeneration_model defaults to default -- this project
    # does not run the experimental TRS. (If TRS were ever switched on,
    # moss would be classified a tree.)
    # A 2 cm moss recruit: under moss's allometry that is a dbh of 2,
    # and the recruit's carbon is all leaf, height x footprint x
    # live-mat carbon density (0.5 gC at the inputs above). Recruit size
    # sets how fast moss cover can grow through recruitment.
    "fates_recruit_height_min": 0.02,
    # Puts the whole rooting profile in soil layer 1, and exactly nothing
    # below it, so moss water status tracks surface moisture (see the
    # NOTE above for why the mode is 5 and not 4). The grass-copied mode
    # 3 cannot do this at any shape parameters: it is a half-and-half
    # sum of two exponentials, so raising a alone leaves the b limb
    # holding half the profile at a 0.5 m e-folding depth -- only 24.5%
    # of uptake in the top 2 cm -- and making both limbs steep still
    # leaves order 1e-79 in the deep layers, which EDBtranMod treats as
    # a real water source whenever moss's own layer is dry.
    # fates_allom_fnrt_prof_a and _b are deliberately NOT overridden:
    # mode 5 reads neither, so an override there would do nothing and
    # moss keeps the grass-copied 11.0 and 2.0.
    "fates_allom_fnrt_prof_mode": 5,
    # Moss's fine roots are a modelling fiction: this branch gives moss
    # a rooting profile only to open a soil-water uptake pathway,
    # because (unlike the NVP branch) it does not represent the moss mat
    # as a distinct CTSM layer with its own water store. A structure that
    # does not physically exist should carry no carbon, so the
    # fine-root-to-leaf allocation target is zero -- otherwise moss
    # pays fine-root maintenance respiration and prioritized
    # replacement of fine-root turnover out of storage, which is what
    # drives it into C-starvation. Zeroing this does not close the
    # water pathway: the per-layer root fraction FATES hands the HLM
    # (bc_out%rootr_pasl, biogeophys/EDBtranMod.F90) is built from
    # fates_allom_fnrt_prof_mode and its shape parameters and then
    # weighted by leaf-area-weighted stomatal conductance, never by
    # fine-root biomass. Nor is the value floored: l2fr_min
    # (parteh/PRTGenericMod.F90) applies only in the CNP hypothesis,
    # which this carbon-only configuration never reaches.
    "fates_allom_l2fr": 0.0,
    # Switches off FATES's non-hydro hydraulic-failure mortality for moss.
    # That proxy is keyed to btran, and moss's
    # fates_leaf_agross_btran_model = 0 (above) keeps btran out of moss's
    # photosynthetic capacity entirely, so for moss btran feeds only
    # soil-water extraction and this one mortality term -- a vascular
    # mechanism with no moss counterpart, and with the profile now wholly
    # in soil layer 1 it fired on 37 of 730 days at ALP2. What moss
    # therefore cannot do at any dryness, and where a real moss version of
    # it would have to be built, is recorded in section 12 of the design
    # spec. fates_mort_hf_sm_threshold is deliberately NOT overridden:
    # the gate is btran <= threshold
    # (biogeochem/EDMortalityFunctionsMod.F90:193), which moss's exactly
    # zero btran still satisfies at a zero threshold, and the magnitude
    # (threshold - btran)/threshold would then evaluate 0/0.
    "fates_mort_scalar_hydrfailure": 0.0,
    # --- moss's leaf-based allometry: dbh is mat height in centimeters,
    #     crown area is the footprint, and leaf is the mat's carbon. The
    #     moss code (dbh_from_bleaf, the moss deficit draw, and the moss
    #     recruit trim) relies on the leaf mode, d2bl2, store priority,
    #     trim limit, and leaf habit set here, and FatesCheckParams
    #     rejects a non-vascular PFT that does not have them.
    #     fates_allom_d2bl1 and fates_maintresp_leaf_ryan1991_baserate
    #     depend on the moss column's own fates_c2b and leaf N:C and are
    #     derived in do_make_moss, after these are applied. ---
    # Height mode 3 (inherited) is h = d2h1 * min(dbh, dbh_maxheight)**d2h2
    # [m], so these make height = dbh / 100: dbh is height in cm.
    "fates_allom_d2h1": 0.01,
    "fates_allom_d2h2": 1.0,
    # Leaf mode 2 is leaf = d2bl1 * dbh**d2bl2 / c2b with no cap: linear
    # in dbh at d2bl2 = 1, so leaf is proportional to mat height.
    "fates_allom_lmode": 2,
    "fates_allom_d2bl2": 1.0,
    # Crown area is spreadterm * dbh**(d2bl2 + blca_expnt_diff), with
    # spreadterm between the two coefficients by site spread. An exponent
    # of 0 and both coefficients equal to the footprint make crown area
    # the footprint at any dbh and any spread, so moss cover changes only
    # through plant number.
    "fates_allom_blca_expnt_diff": -1.0,
    "fates_allom_d2ca_coefficient_min": MOSS_FOOTPRINT_M2,
    "fates_allom_d2ca_coefficient_max": MOSS_FOOTPRINT_M2,
    # Every pool but leaf and reproduction is zero. agb1 = 0 zeroes
    # above-ground woody mass, and with it the non-woody sapwood
    # (pseudo-stem), which scales with agb1; fine roots are already zero
    # through fates_allom_l2fr above; sai_scaler = 0 zeroes stem area;
    # and a storage cushion of 0 zeroes the storage target, which is
    # leaf target x cushion.
    "fates_allom_agb1": 0.0,
    "fates_allom_sai_scaler": 0.0,
    "fates_alloc_storage_cushion": 0.0,
    # No share of the day's carbon is set aside to replace leaf turnover
    # ahead of growth. Moss's growth scheme is meant to send each day's
    # carbon to growth, split by the reproductive fraction (below) as in
    # Druel et al. (2017), after its leaf target has been reset to its
    # leaf. A nonzero fraction puts leaf back after that reset, which
    # would leave leaf above its target, so growth would skip leaf and
    # send the rest to reproduction.
    "fates_alloc_store_priority_frac": 0.0,
    # Specific leaf area [m2 gC-1]: 0.01, the value in the run.def of
    # Druel et al. (2017)'s simulations (their Table 2 gives 0.0084).
    # slatop = slamax switches off FATES's within-canopy SLA profile, a
    # shade-acclimation model for vascular canopies, so one LAI per crown
    # area, mat height x density x SLA, holds in every leaf layer.
    "fates_leaf_slatop": 0.01,
    "fates_leaf_slamax": 0.01,
    # Reproduction takes 5% of growth carbon, as in Druel et al. (2017).
    # Every moss cohort is mature (see the repro threshold above), so this
    # is the whole reproductive fraction; seed_alloc stays at the grass
    # value of 0.
    "fates_recruit_seed_alloc_mature": 0.05,
    # Background leaf longevity [yr], in both canopy positions.
    "fates_turnover_leaf_canopy": MOSS_LEAF_LONGEVITY_DAYS / DAYS_PER_YEAR,
    "fates_turnover_leaf_ustory": MOSS_LEAF_LONGEVITY_DAYS / DAYS_PER_YEAR,
    # Carbon-starvation mortality and the low-storage respiration throttle
    # both compare storage with the leaf target, and moss has no storage,
    # so the ratio is always 0. A cstarvation scalar of 0 keeps that from
    # killing moss; a reduction intercept of 0 keeps the throttle factor,
    # 1 - intercept at a ratio of 0, at 1 instead of 0, which would
    # otherwise switch moss leaf respiration off entirely.
    "fates_mort_scalar_cstarvation": 0.0,
    "fates_maintresp_reduction_intercept": 0.0,
    # Trim scales the leaf target and would make leaf disagree with mat
    # height by the trim factor. A limit of 1 keeps annual trimming from
    # lowering trim below 1; moss recruits start at trim 1.
    "fates_trim_limit": 1.0,
    # No background mortality, as in Druel et al. (2017)'s code; moss
    # plants are removed by fire, by exhausting their leaf, or by
    # demotion out of the bottom canopy layer.
    "fates_mort_bmort": 0.0,
}

DEAD_LEAVES_INDEX = 4  # 0-based index of "dead leaves" in fates_litterclass
# All ten litterclass-dimensioned parameters grow by copying the
# "dead leaves" values into both new (7th, 8th) slots, except:

LITTERCLASS_OVERRIDE = {
    "fates_frag_maxdecomp": [999.0, 1.0],  # index 6 unread; index 7 read
    "fates_litterclass_name": ["live moss", "dead moss"],
}

# ---------------------------------------------------------------------
# DEFERRED overrides
#
# Any key named below is a genuine moss value that stays in
# MOSS_PFT_OVERRIDES above with its rationale intact -- it is simply NOT
# applied yet. Moss keeps the arctic_c3_grass value it was seeded from
# until the task that needs the moss value lands.
#
# The set is now empty: all thirteen originally deferred parameters have
# been restored (six physiology in Task 10, six radiation in Task 10b,
# and fates_recruit_seed_dbh_repro_threshold here in Task 11). The
# machinery is kept because it costs nothing and is the right way to
# stage any future answer-changing moss parameter.
DEFERRED_PFT_OVERRIDES = set()

MOSS_ATTRIBUTE_KEY = "moss_pft_caveat"
MOSS_ATTRIBUTE_TEXT = (
    "fates_hlm_pft_map row 4 (HLM natpft index 4) is remapped entirely to "
    "FATES PFT 15 (non_vascular_phototroph) in this file. This parameter "
    "file is therefore only sensible for surface datasets where HLM PFT 4 "
    "(broadleaf_evergreen_tropical_tree) carries no real area -- e.g. at "
    "a tropical site it would silently turn broadleaf evergreen tropical "
    "tree area into moss."
)

# Replaces the inherited attributes.history line (which reads "...copied
# from: ../parameter_files/fates_params_default.cdl." -- untrue of this
# generated file) with the actual invocation that produced this file,
# following the change_log convention in sort_parameters.py:97-102 and
# batch_patch_params.py:30 (both build ' '.join(sys.argv[1:])), with two
# deliberate deviations: no datetime.now() prefix -- a timestamp would
# make every regeneration produce different bytes, defeating the
# byte-reproducibility this project verifies every round -- and the
# whole command (sys.argv[0] plus every argument, not just
# sys.argv[1:]) is kept, so the invocation is reproducible from the
# string alone.
def _moss_history_text():
    return " ".join(sys.argv)


# ----------------------------------------------------------------------
# Helpers for walking the innermost (fates_pft) axis of nested lists
# ----------------------------------------------------------------------

def _append_last_axis(data, source_index):
    """Recursively append data[...][source_index] as a new last element
    along the innermost axis of a (possibly nested) list, in place."""
    if isinstance(data, list) and data and isinstance(data[0], list):
        for row in data:
            _append_last_axis(row, source_index)
    elif isinstance(data, list):
        data.append(data[source_index])
    else:
        raise TypeError(f"Expected a list, got {type(data)}")


def _set_last_element(data, value):
    """Recursively set the last element along the innermost axis of a
    (possibly nested) list to value, in place."""
    if isinstance(data, list) and data and isinstance(data[0], list):
        for row in data:
            _set_last_element(row, value)
    elif isinstance(data, list):
        data[-1] = value
    else:
        raise TypeError(f"Expected a list, got {type(data)}")


# ----------------------------------------------------------------------
# --mode add-vascular
# ----------------------------------------------------------------------

def _fates_vascular_entry(npft):
    return {
        "dtype": "integer",
        "dims": ["fates_pft"],
        "long_name": "Whether plant is vascular",
        "units": "unitless - 1 true, 0 false",
        "data": [1] * npft,
    }


def do_add_vascular(args):
    with open(args.inputfname, "r") as fin:
        raw_text = fin.read()
    data = json.loads(raw_text)

    if "fates_vascular" in data["parameters"]:
        existing = data["parameters"]["fates_vascular"]["data"]
        if all(x == 1 for x in existing):
            # Already added (e.g. a repeat run); write the input back out
            # unchanged so this mode is idempotent / reproducible.
            with open(args.outputfname, "w") as fout:
                fout.write(raw_text)
            if not args.silent:
                print("fates_vascular already present (all 1); no change made.")
            return
        raise SystemExit(
            "fates_vascular is already present but is not all 1; refusing "
            "to overwrite blindly -- check the input file by hand."
        )

    npft = data["dimensions"]["fates_pft"]
    entry = _fates_vascular_entry(npft)

    # Render just the new parameter block with FATES's own writer, so its
    # internal formatting (the dtype/dims/long_name/units/data lines)
    # matches every other entry in the file byte-for-byte. last_att=False
    # because it will be inserted ahead of an existing entry (it is not
    # the last parameter in the file), so it needs a trailing comma.
    buf = io.StringIO()
    write_json.traverse_data(
        buf, entry, indent_level=2, current_key="fates_vascular", last_att=False
    )
    fragment = _match_repo_style(buf.getvalue())

    # Splice the fragment in immediately after the existing
    # fates_turnover_senleaf_fdrought entry -- the correct alphabetical
    # slot for fates_vascular (immediately before fates_wood_density; see
    # sort_parameters.py's canonical per-dims-group alphabetical order) --
    # so the diff is a pure insertion -- no existing line is modified.
    # (fates_vascular's metadata is still modeled on fates_woody's, above;
    # only the splice location is fates_turnover_senleaf_fdrought.)
    anchor_open = '    "fates_turnover_senleaf_fdrought": {\n'
    if raw_text.count(anchor_open) != 1:
        raise SystemExit(
            f"Expected exactly one '{anchor_open.strip()}' line; found "
            f"{raw_text.count(anchor_open)}. Refusing to splice blindly."
        )
    idx_open = raw_text.index(anchor_open)
    close_line = "    },\n"
    idx_close = raw_text.index(close_line, idx_open)
    insertion_point = idx_close + len(close_line)

    new_text = raw_text[:insertion_point] + fragment + raw_text[insertion_point:]

    # Sanity check: the spliced text must be valid JSON with the expected
    # shape before we write it out.
    check = json.loads(new_text)
    if check["parameters"]["fates_vascular"]["data"] != [1] * npft:
        raise SystemExit("Post-splice sanity check failed unexpectedly.")

    with open(args.outputfname, "w") as fout:
        fout.write(new_text)
    if not args.silent:
        print(f"Added fates_vascular (all 1, length {npft}) to {args.outputfname}")


# ----------------------------------------------------------------------
# --mode make-moss
# ----------------------------------------------------------------------

def do_make_moss(args):
    with open(args.inputfname, "r") as fin:
        data = json.load(fin)

    params = data["parameters"]
    if "fates_vascular" not in params:
        raise SystemExit(
            "Base file has no fates_vascular parameter; this mode only "
            "overrides parameters that already exist on the base file, so "
            "run --mode add-vascular on it first."
        )

    npft_old = data["dimensions"]["fates_pft"]
    if npft_old != 14:
        raise SystemExit(f"Expected 14 base FATES PFTs, found {npft_old}")
    nlitt_old = data["dimensions"]["fates_litterclass"]
    if nlitt_old != 6:
        raise SystemExit(f"Expected 6 base litterclasses, found {nlitt_old}")
    if params["fates_litterclass_name"]["data"][DEAD_LEAVES_INDEX] != "dead leaves":
        raise SystemExit(
            "fates_litterclass_name[4] is not 'dead leaves'; litterclasses "
            "were reordered"
        )

    # --- 1. Append the 15th (moss) FATES PFT column, seeded from the
    #        arctic_c3_grass column, for every fates_pft-dimensioned
    #        parameter except fates_hlm_pft_map (handled separately: an
    #        area-fraction map is not a "starting point" template). -----
    for key, entry in params.items():
        if "fates_pft" not in entry["dims"]:
            continue
        if entry["dims"][-1] != "fates_pft":
            raise SystemExit(f"{key}: expected fates_pft as the last dim")
        if key == "fates_hlm_pft_map":
            continue
        _append_last_axis(entry["data"], GRASS_PFT_INDEX)

    data["dimensions"]["fates_pft"] = npft_old + 1

    # --- 2. Apply the moss-specific PFT parameter overrides -------------
    missing = sorted(set(MOSS_PFT_OVERRIDES) - set(params))
    if missing:
        raise SystemExit(f"Base file is missing override targets: {missing}")
    unknown = sorted(DEFERRED_PFT_OVERRIDES - set(MOSS_PFT_OVERRIDES))
    if unknown:
        raise SystemExit(f"DEFERRED_PFT_OVERRIDES names non-overrides: {unknown}")
    for key, value in MOSS_PFT_OVERRIDES.items():
        if key in DEFERRED_PFT_OVERRIDES:
            continue
        _set_last_element(params[key]["data"], value)
    if DEFERRED_PFT_OVERRIDES and not args.silent:
        print("Deferred (moss keeps the arctic_c3_grass value for now):")
        for key in sorted(DEFERRED_PFT_OVERRIDES):
            print(f"    {key} -- would have been {MOSS_PFT_OVERRIDES[key]!r}")

    # --- 2b. Derive the moss values that depend on the moss column's own
    #         parameters, now that the overrides above have been applied --
    moss_c2b = params["fates_c2b"]["data"][-1]
    d2bl1 = derived_d2bl1(moss_c2b)
    _set_last_element(params["fates_allom_d2bl1"]["data"], d2bl1)

    # The temperature factor is the C3 branch's, so moss must be C3
    if params["fates_leaf_c3psn"]["data"][-1] != 1:
        raise SystemExit(
            "The moss column is not C3 (fates_leaf_c3psn != 1), but the "
            "derived leaf respiration baserate uses the C3 temperature factor."
        )
    organ_names = params["fates_alloc_organ_name"]["data"]
    if organ_names.count("leaf") != 1:
        raise SystemExit(f"Expected exactly one 'leaf' organ, found {organ_names}")
    moss_leaf_nc = params["fates_stoich_nitr"]["data"][organ_names.index("leaf")][-1]
    lmr_baserate = derived_lmr_baserate(moss_leaf_nc)
    _set_last_element(params["fates_maintresp_leaf_ryan1991_baserate"]["data"], lmr_baserate)
    if not args.silent:
        print(
            f"Derived for moss: fates_allom_d2bl1 = {d2bl1!r} (c2b {moss_c2b!r}); "
            f"fates_maintresp_leaf_ryan1991_baserate = {lmr_baserate!r} "
            f"(leaf N:C {moss_leaf_nc!r}, temperature factor at 0 degC "
            f"{lmr_temperature_factor_0c()!r})"
        )

    # --- 3. fates_hlm_pft_map: the new column starts at 0 for every row,
    #        then HLM PFT 4 (row index 3) is fully remapped to moss.
    #        Row 4 is rebuilt unconditionally, not patched: HLM PFT 4 is
    #        assigned to moss by this file's design, so the rebuild
    #        itself does not depend on the base file's prior content.
    #        But before rebuilding, the base file's row 4 is validated
    #        against that same assumption (all of HLM PFT 4 -> FATES PFT
    #        1) -- a surprising row 4 means the assumption this script is
    #        built on may no longer hold, which is a hard error, not
    #        something to silently paper over. The row-sum loop below
    #        then validates every row, including the just-rebuilt row 4.
    hlm_map = params["fates_hlm_pft_map"]["data"]
    for row in hlm_map:
        row.append(0.0)

    # Hard error, not a note: if the base file's row 4 isn't (within the
    # same 1e-12 tolerance as the row-sum check below) "all of HLM PFT 4
    # -> FATES PFT 1", the assumption this generator is built on may no
    # longer hold. That is a deliberate decision for a person to make --
    # revisit the moss remap target in this script -- not something to
    # force through.
    old_row4 = hlm_map[3]
    expected_row4 = [1.0] + [0.0] * (len(old_row4) - 1)
    if any(abs(o - e) > 1e-12 for o, e in zip(old_row4, expected_row4)):
        raise SystemExit(
            f"fates_hlm_pft_map row 4 is {old_row4}, not entirely FATES "
            "PFT 1 (expected [1.0, 0.0, ..., 0.0]). This generator "
            "requires HLM PFT 4 to map entirely to FATES PFT 1, because it "
            "reassigns that slot to moss. If the base file's row 4 has "
            "legitimately changed upstream, the moss remap target in this "
            "script needs to be revisited -- do not force this check to "
            "pass."
        )

    hlm_map[3] = [0.0] * (npft_old + 1)
    hlm_map[3][npft_old] = 1.0
    for irow, row in enumerate(hlm_map):
        if abs(sum(row) - 1.0) > 1e-12:
            raise SystemExit(f"hlm_pft_map row {irow+1} sums to {sum(row)}, not 1.0")

    # --- 4. Grow fates_litterclass 6 -> 8: slots 7-8 (live/dead moss)
    #        copy the "dead leaves" values as starting points, except
    #        fates_frag_maxdecomp and fates_litterclass_name ------------
    for key, entry in params.items():
        if "fates_litterclass" not in entry["dims"]:
            continue
        if entry["dims"] != ["fates_litterclass"]:
            raise SystemExit(f"{key}: unexpected fates_litterclass dims")
        if key in LITTERCLASS_OVERRIDE:
            entry["data"].extend(LITTERCLASS_OVERRIDE[key])
        else:
            dead_leaves_value = entry["data"][DEAD_LEAVES_INDEX]
            entry["data"].extend([dead_leaves_value, dead_leaves_value])

    data["dimensions"]["fates_litterclass"] = nlitt_old + 2

    # --- 5. Record the HLM-PFT-4 caveat, and replace the (now-false)
    #        inherited history line with accurate, static provenance -----
    data["attributes"][MOSS_ATTRIBUTE_KEY] = MOSS_ATTRIBUTE_TEXT
    data["attributes"]["history"] = _moss_history_text()

    # This is a brand-new file (no prior on-disk formatting to preserve),
    # so it is written in full through write_json, then passed through
    # _match_repo_style so its on-disk formatting matches every other
    # FATES parameter file (write_json's raw output does not).
    buf = io.StringIO()
    write_json.traverse_data(buf, data)
    text = _match_repo_style(buf.getvalue())
    with open(args.outputfname, "w") as fout:
        fout.write(text)
    if not args.silent:
        print(f"Wrote {args.outputfname}")

    _check_leaf_identity(args.outputfname)


def _check_leaf_identity(fname):
    """Check, in the file as written, that moss leaf carbon is the mat's
    carbon at its height: d2bl1 / c2b = footprint x density / 100."""
    with open(fname, "r") as fin:
        written = json.load(fin)["parameters"]
    d2bl1 = written["fates_allom_d2bl1"]["data"][-1]
    c2b = written["fates_c2b"]["data"][-1]
    expected = MOSS_FOOTPRINT_M2 * MOSS_MAT_C_DENSITY / 100.0
    if not math.isclose(d2bl1 / c2b, expected, rel_tol=1e-12, abs_tol=0.0):
        raise SystemExit(
            f"{fname}: moss fates_allom_d2bl1 / fates_c2b = {d2bl1 / c2b!r}, "
            f"not footprint x density / 100 = {expected!r}"
        )


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Generate FATES moss (non_vascular_phototroph) parameter "
            "data: add fates_vascular to a base parameter file "
            "(--mode add-vascular), or build the moss parameter file from "
            "a base file that already has it (--mode make-moss). See "
            "this script's module docstring for details."
        )
    )
    parser.add_argument(
        "--mode",
        dest="mode",
        choices=["add-vascular", "make-moss"],
        required=True,
        help=(
            "add-vascular: add the fates_vascular parameter (all 1) to a "
            "base file that lacks it. make-moss: build the moss parameter "
            "file from a base file that already has fates_vascular."
        ),
    )
    parser.add_argument(
        "--fin", "--input", dest="inputfname", type=str,
        help="Input filename. Required.", required=True,
    )
    parser.add_argument(
        "--fout", "--output", dest="outputfname", type=str,
        help="Output filename. Required.", required=True,
    )
    parser.add_argument(
        "--silent", dest="silent", help="Suppress output messages",
        action="store_true",
    )

    args = parser.parse_args()

    if args.mode == "add-vascular":
        do_add_vascular(args)
    else:
        do_make_moss(args)


if __name__ == "__main__":
    main()
