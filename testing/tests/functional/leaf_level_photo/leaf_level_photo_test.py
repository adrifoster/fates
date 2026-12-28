"""
Concrete class for running a LeafLevelPhoto functional tests for FATES.
"""
import os
import xarray as xr
import matplotlib.pyplot as plt
from framework.functional_test import FunctionalTest


class LeafLevelPhoto(FunctionalTest):
    """LeafLevelPhoto test class
    """
    name = "leaf_level_photo"

    # matches FatesConstantsMod's t_water_freeze_k_1atm, used only to convert
    # the temp sweep's K output to degC for plotting
    _T_FREEZE_K = 273.15

    # matches FatesTestEnvironmentMod's sea_level_press [Pa]
    _CAN_PRESS_PA = 101325.0

    # matches FatesTestEnvironmentMod's default_co2_molfrac [ppm]
    _DEFAULT_CO2_PPM = 380.0

    # (swept dimension, x-axis label, plot-title fragment) for each of the
    # sweeps
    _SWEEPS = [
        ("par", "Absorbed PAR ($\\mu$mol m$^{-2}$ s$^{-1}$)", "PAR"),
        ("co2", "CO$_2$ (ppm)", "CO$_2$"),
        ("vpd", "Vapor pressure deficit (kPa)", "VPD"),
        ("temp", "Leaf temperature ($^{\\circ}$C)", "leaf temperature"),
        ("soilfrac", "Soil water content (fraction of saturation)", "soil water content"),
    ]

    # plot labels that differ for the moss PFT (see LeafLevelPhotoMoss)
    _TITLE_PREFIX = "Leaf-level photosynthesis"
    _GS_LABEL = "Stomatal conductance\n($\\mu$mol H$_2$O m$^{-2}$ s$^{-1}$)"

    def plot_output(self, run_dir: str, save_figs: bool, plot_dir: str):
        """Plots - update this to plot your output

        Args:
            run_dir (str): run directory
            out_file (str): output file name
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory to save the figures to
        """
        data = xr.open_dataset(os.path.join(run_dir, self.out_file))
        for dim, xlabel, title in self._SWEEPS:
            self.plot_sweep(data, dim, xlabel, title, save_figs, plot_dir)


    @staticmethod
    def _style_axis(axis):
        """Applies the shared minimalist axis styling used across these plots

        Args:
            axis (matplotlib.axes.Axes): axis to style
        """
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.tick_params(bottom=False, left=False)
        axis.set_axisbelow(True)
        axis.grid(axis="y", lw=0.5, alpha=0.3, linestyle="--")


    @classmethod
    def plot_sweep(cls, data: xr.Dataset, dim: str, xlabel: str, title: str,
                    save_fig: bool, plot_dir: str = None):
        """Plots gross/net photosynthesis, stomatal conductance, and
        intracellular CO2 against one swept variable, for the single PFT
        the test was run with

        Args:
            data (xarray Dataset): the leaf-level photosynthesis dataset
            dim (str): swept dimension name (e.g. "par" for
                anet_bypar/agross_bypar/gs_bypar/ci_bypar)
            xlabel (str): x-axis label
            title (str): title fragment, e.g. "PAR" -> "... vs. PAR"
            save_fig (bool): whether or not to write out the figure
            plot_dir (str): if saving figure, where to write to
        """
        x = data[dim].values
        if dim == "temp":
            x = x - cls._T_FREEZE_K
        elif dim == "vpd":
            x = x / 1000.0  # Pa -> kPa
        elif dim == "co2":
            x = x / cls._CAN_PRESS_PA * 1.0e6  # Pa -> ppm

        fig, axes = plt.subplots(2, 2, figsize=(11, 8))
        panels = [
            (axes[0, 0], f"agross_by{dim}", "Gross photosynthesis\n($\\mu$molC m$^{-2}$ s$^{-1}$)"),
            (axes[0, 1], f"anet_by{dim}", "Net photosynthesis\n($\\mu$molC m$^{-2}$ s$^{-1}$)"),
            (axes[1, 0], f"gs_by{dim}", cls._GS_LABEL),
            (axes[1, 1], f"ci_by{dim}", "Intracellular CO$_2$\n(ppm)"),
        ]

        for axis, varname, ylabel in panels:
            values = data[varname].values  # (n_sweep,)
            if varname.startswith("ci_by"):
                values = values / cls._CAN_PRESS_PA * 1.0e6  # Pa -> ppm
                if dim == "soilfrac":
                    axis.set_ylim(0.0, 1.5 * cls._DEFAULT_CO2_PPM)
            axis.plot(x, values, lw=1.2, color="tab:blue")
            cls._style_axis(axis)
            axis.set_xlabel(xlabel, fontsize=10)
            axis.set_ylabel(ylabel, fontsize=10)

        fig.suptitle(f"{cls._TITLE_PREFIX} vs. {title}", fontsize=12)

        if save_fig:
            fig.savefig(os.path.join(plot_dir, f"leaf_level_photo_{dim}.png"))


class LeafLevelPhotoMoss(LeafLevelPhoto, FunctionalTest):
    """Leaf-level photosynthesis for the first non-vascular (moss) PFT in the
    parameter file. Same driver as LeafLevelPhoto, run with the PFT argument
    'moss'; needs a parameter file with a moss PFT (run with -f).

    FunctionalTest is listed as a direct base because the test loader only
    registers direct subclasses of it.
    """
    name = "leaf_level_photo_moss"

    _SWEEPS = LeafLevelPhoto._SWEEPS + [
        ("mosswet", "Moss wetness (fraction)", "moss wetness"),
    ]

    _TITLE_PREFIX = "Moss photosynthesis"
    # moss has no stomata: gs is the conductance intercept plus the Druel
    # assimilation-driven term, and plays no part in the moss carbon solve
    _GS_LABEL = "Conductance, no stomata\n($\\mu$mol H$_2$O m$^{-2}$ s$^{-1}$)"

    def plot_output(self, run_dir: str, save_figs: bool, plot_dir: str):
        """Plots every sweep, plus the two moss wetness factors

        Args:
            run_dir (str): run directory
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory to save the figures to
        """
        super().plot_output(run_dir, save_figs, plot_dir)
        data = xr.open_dataset(os.path.join(run_dir, self.out_file))
        self.plot_moss_factors(data, save_figs, plot_dir)

    @classmethod
    def plot_moss_factors(cls, data: xr.Dataset, save_fig: bool, plot_dir: str = None):
        """Plots the moss capacity/respiration wetness scaler and the CO2
        water-film factor against moss wetness, with gross photosynthesis, to
        show the two opposing wetness effects behind the wetness sweep

        Args:
            data (xarray Dataset): the leaf-level photosynthesis dataset
            save_fig (bool): whether or not to write out the figure
            plot_dir (str): if saving figure, where to write to
        """
        x = data["mosswet"].values
        fig, axis = plt.subplots(figsize=(7, 4.5))
        axis.plot(x, data["moss_scaler_bymosswet"].values, lw=1.2, color="tab:green",
                  label="Capacity and respiration scaler")
        axis.plot(x, data["moss_film_bymosswet"].values, lw=1.2, color="tab:purple",
                  label="CO$_2$ water-film factor on boundary-layer conductance")
        axis.set_yscale("log")
        axis.set_ylabel("Factor (-)", fontsize=10)
        axis.set_xlabel("Moss wetness (fraction)", fontsize=10)
        cls._style_axis(axis)

        twin = axis.twinx()
        twin.plot(x, data["agross_bymosswet"].values, lw=1.2, color="k", ls="--",
                  label="Gross photosynthesis")
        twin.set_ylabel("Gross photosynthesis\n($\\mu$molC m$^{-2}$ s$^{-1}$)", fontsize=10)
        twin.spines["top"].set_visible(False)

        lines = axis.get_lines() + twin.get_lines()
        axis.legend(lines, [line.get_label() for line in lines], fontsize=8, loc="lower left")
        fig.suptitle("Moss wetness factors", fontsize=12)

        if save_fig:
            fig.savefig(os.path.join(plot_dir, "leaf_level_photo_moss_factors.png"))
