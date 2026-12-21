"""
Concrete class for running the fuel functional test for FATES.
"""
import os
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from framework.functional_test import FunctionalTest


class FuelTest(FunctionalTest):
    """Fuel test class"""
    name = "fuel"
    
    def plot_output(self, run_dir: str, save_figs: bool, plot_dir: str):
        """Plot output associated with fuel tests

        Args:
            run_dir (str): run directory
            out_file (str): output file
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """

        fuel_dat = xr.open_dataset(os.path.join(run_dir, self.out_file))

        self.plot_NI_dat(fuel_dat, save_figs, plot_dir)
        self.plot_moisture_dat(fuel_dat, save_figs, plot_dir)
        self.plot_class_moisture_dat(fuel_dat, save_figs, plot_dir)
        self.plot_barchart(
            fuel_dat,
            "fuel_loading",
            "Fuel loading",
            "kgC m$^{-2}$",
            save_figs,
            plot_dir,
        )
        self.plot_barchart(
            fuel_dat,
            "frac_loading",
            "Fractional fuel loading",
            "0-1",
            save_figs,
            plot_dir,
        )
        self.plot_barchart(
            fuel_dat,
            "bulk_density",
            "Fuel bulk density",
            "kg m$^{-3}$",
            save_figs,
            plot_dir,
            by_litter_type=False,
        )
        self.plot_barchart(
            fuel_dat,
            "SAV",
            "Fuel surface area to volume ratio",
            "cm$^{-1}$",
            save_figs,
            plot_dir,
            by_litter_type=False,
        )

    @staticmethod
    def litter_class_names_colors(fuel_dat: xr.Dataset):
        """Litter class names and plotting colors, in litter class order

        Args:
            fuel_dat (xr.Dataset): fuel data output

        Returns:
            tuple[list[str], list[str]]: litter class names and colors
        """
        litter_classes = [
            "twigs",
            "small branches",
            "large branches",
            "trunks",
            "dead leaves",
            "live grass",
        ]
        if fuel_dat.sizes["litter_class"] == 8:
            litter_classes += ["live_moss", "dead_moss"]
        colors = [
            "darksalmon",
            "peru",
            "saddlebrown",
            "black",
            "moccasin",
            "yellowgreen",
        ]
        if fuel_dat.sizes["litter_class"] == 8:
            colors += ["aquamarine", "lightseagreen"]
        return litter_classes, colors

    @staticmethod
    def plot_barchart(
        fuel_dat: xr.Dataset,
        var: str,
        varname: str,
        units: str,
        save_figs: bool,
        plot_dir: str,
        by_litter_type: bool = True,
    ):
        """Plots fuel data output as a bar chart

        Args:
            fuel_dat (xr.Dataset): fuel data output
            var (str): variable to plot
            varname (str): variable name for x axis
            units (str): units description
            save_figs (bool): whether or not to save figure
            plot_dir (bool): where to save figure
            by_litter_type (bool, optional): whether the bar chart is by litter type. Defaults to True.
        """

        litter_classes, colors = FuelTest.litter_class_names_colors(fuel_dat)
        fuel_models = [str(f) for f in fuel_dat.fuel_model.values]

        if by_litter_type:
            data_dict = {
                lc: fuel_dat.isel(litter_class=i)[var].values
                for i, lc in enumerate(litter_classes)
            }
        else:
            data_dict = fuel_dat[var].values

        _, ax = plt.subplots()
        if by_litter_type:
            bottom = np.zeros(len(fuel_models))
            for i, (litter_class, dat) in enumerate(data_dict.items()):
                ax.bar(
                    fuel_models,
                    dat,
                    0.5,
                    label=litter_class,
                    bottom=bottom,
                    color=colors[i],
                )
                bottom += dat
            plt.legend(loc="center left", bbox_to_anchor=(1, 0.5))
        else:
            ax.bar(fuel_models, data_dict, color="darkcyan")

        box = ax.get_position()
        ax.set_position([box.x0, box.y0, box.width * 0.75, box.height])
        plt.ylabel(f"{varname} ({units})", fontsize=11)
        plt.xticks(rotation=90)
        plt.xlabel("Fuel Model")

        if save_figs:
            fig_name = os.path.join(plot_dir, f"{varname}_plot.png")
            plt.savefig(fig_name)

    @staticmethod
    def plot_NI_dat(fuel_dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Plot output for Nesterov index

        Args:
            fuel_dat (Xarray Dataset): output fuel data
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """

        plt.figure()
        fuel_dat.NI.plot()
        plt.xlabel("Time", fontsize=11)
        plt.ylabel("Nesterov Index", fontsize=11)

        if save_figs:
            fig_name = os.path.join(plot_dir, "Nesterov_plot.png")
            plt.savefig(fig_name)

    @staticmethod
    def plot_moisture_dat(fuel_dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Plot output for fuel moisture

        Args:
            fuel_dat (Xarray Dataset): output fuel data
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """

        plt.figure()
        fuel_dat.fuel_moisture.plot(hue="fuel_model")
        plt.xlabel("Time", fontsize=11)
        plt.ylabel("Fuel Moisture", fontsize=11)

        if save_figs:
            fig_name = os.path.join(plot_dir, "fuel_moisture_plot.png")
            plt.savefig(fig_name)

    @staticmethod
    def plot_class_moisture_dat(fuel_dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Plot fuel moisture of each litter class over time, with the drivers

        Moss classes take their moisture from the moss wetness proxy, every other class
        from the Nesterov index, so both drivers are shown in an upper panel. Classes have
        different moistures of extinction, so effective moisture (moisture/MEF) is shown
        below absolute moisture; 1 is the moisture of extinction and a class does not burn
        above it.

        Args:
            fuel_dat (Xarray Dataset): output fuel data
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """

        litter_classes, colors = FuelTest.litter_class_names_colors(fuel_dat)
        time = fuel_dat.time.values
        has_moss = "live_moss" in litter_classes
        moss_types = ["feathermoss", "sphagnum"]  # moss_type order written by the driver
        assert fuel_dat.sizes["moss_type"] == len(moss_types), (
            f"expected {len(moss_types)} moss types {moss_types}, "
            f"found {fuel_dat.sizes['moss_type']}"
        )
        moss_styles = ["-", "--"]
        moss_colors = ["lightseagreen", "darkslategray"]

        fig, (ax_drv, ax, ax_eff) = plt.subplots(
            3, 1, sharex=True, figsize=(8, 10), gridspec_kw={"height_ratios": [1, 2, 2]}
        )

        ax_drv.plot(time, fuel_dat.NI.values, color="firebrick")
        ax_drv.set_ylabel("Nesterov Index", color="firebrick", fontsize=11)
        ax_drv.tick_params(axis="y", labelcolor="firebrick")
        if has_moss:
            ax_fwet = ax_drv.twinx()
            for m, moss_type in enumerate(moss_types):
                ax_fwet.plot(
                    time,
                    fuel_dat.fwet_moss.isel(moss_type=m).values,
                    color=moss_colors[m],
                    linestyle=moss_styles[m],
                    label=moss_type,
                )
            ax_fwet.set_ylabel("Moss wetness proxy", color="teal", fontsize=11)
            ax_fwet.tick_params(axis="y", labelcolor="teal")
            ax_fwet.legend(loc="center left", fontsize=8)

        # non-moss classes do not depend on the moss wetness proxy, so take moss type 1.
        # Live grass uses the twigs' drying coefficient, so their absolute moisture is
        # identical; their SAVs (and so MEFs) differ, so their effective moisture does not.
        # Draw twigs dotted and on top so the line stays visible in both panels.
        for axis, var in [(ax, "class_moisture"), (ax_eff, "class_effective_moisture")]:
            for i, litter_class in enumerate(litter_classes):
                if "moss" in litter_class:
                    continue
                axis.plot(
                    time,
                    fuel_dat[var].isel(litter_class=i, moss_type=0).values,
                    color=colors[i],
                    label=litter_class,
                    linewidth=1.5,
                    linestyle=":" if litter_class == "twigs" else "-",
                    zorder=4 if litter_class == "twigs" else 2,
                )
            # one line per moss type when live and dead moss are identical, otherwise both
            if has_moss:
                i_live = litter_classes.index("live_moss")
                i_dead = litter_classes.index("dead_moss")
                for m, moss_type in enumerate(moss_types):
                    live = fuel_dat[var].isel(litter_class=i_live, moss_type=m).values
                    dead = fuel_dat[var].isel(litter_class=i_dead, moss_type=m).values
                    if np.allclose(live, dead):
                        series = [(live, f"live/dead moss ({moss_type})", 2, 1.0)]
                    else:
                        series = [
                            (live, f"live moss ({moss_type})", 2, 1.0),
                            (dead, f"dead moss ({moss_type})", 1, 0.6),
                        ]
                    for dat, label, width, alpha in series:
                        axis.plot(
                            time,
                            dat,
                            color=moss_colors[m],
                            label=label,
                            linewidth=width,
                            alpha=alpha,
                            linestyle=moss_styles[m],
                            zorder=3,
                        )
        ax_eff.axhline(1.0, color="gray", linestyle="-.", linewidth=1, zorder=1)
        ax_eff.text(time[0], 1.02, "extinction", color="gray", va="bottom", fontsize=9)
        ax.set_ylabel("Fuel moisture (m$^{3}$ m$^{-3}$)", fontsize=11)
        ax_eff.set_ylabel("Effective moisture (moisture/MEF)", fontsize=11)
        ax_eff.set_xlabel("Time", fontsize=11)
        ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
        fig.tight_layout()

        if save_figs:
            fig_name = os.path.join(plot_dir, "fuel_moisture_by_class_plot.png")
            plt.savefig(fig_name)
