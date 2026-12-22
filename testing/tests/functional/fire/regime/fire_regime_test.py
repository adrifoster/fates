"""
Concrete class for running the fire regime functional test for FATES.

Compares fire behavior and fire regime metrics across synthetic ecosystems
(e.g. upland vs. lowland) driven by the same weather.
"""
import os
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from framework.functional_test import FunctionalTest

COLORS = ["#2C778A", "#99291F", "#CC9728", "#6B8939", "#793922"]

# fuel class names in FatesFuelClassesMod index order; any extra classes
# fall back to a generic label
FUEL_CLASS_NAMES = {
    1: "twigs",
    2: "small branches",
    3: "large branches",
    4: "trunks",
    5: "dead leaves",
    6: "live grass",
    7: "moss",
}


def ecosystem_names(data: xr.Dataset) -> list[str]:
    """Return ecosystem names, decoding a character array if needed"""
    names = data.ecosystem_name.values
    if names.ndim == 2:
        names = [b"".join(row).decode() for row in names]
    return [(n.decode() if isinstance(n, bytes) else str(n)).strip() for n in names]


class FireRegimeTest(FunctionalTest):
    """Fire regime test class"""

    name = "fire_regime"

    def plot_output(self, run_dir: str, save_figs: bool, plot_dir: str):
        """Plot output associated with fire regime test

        Args:
            run_dir (str): run directory
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """

        # time has units of "days", which xarray would otherwise decode as a timedelta
        data = xr.open_dataset(
            os.path.join(run_dir, self.out_file), decode_timedelta=False
        )
        names = ecosystem_names(data)

        summary = self.regime_summary(data, names)
        print(summary.to_string(float_format=lambda x: f"{x:.3g}"))

        self.plot_timeseries(data, names, save_figs, plot_dir)
        self.plot_fuel_loading(data, names, save_figs, plot_dir)
        self.plot_summary(summary, save_figs, plot_dir)

    @staticmethod
    def regime_summary(data: xr.Dataset, names: list[str]) -> pd.DataFrame:
        """Calculate fire regime metrics for each ecosystem

        Args:
            data (xr.Dataset): test output
            names (list[str]): ecosystem names

        Returns:
            pd.DataFrame: fire regime metrics, one row per ecosystem
        """
        fire = data.fire.astype(bool)

        rows = {}
        for i, name in enumerate(names):
            eco = data.isel(ecosystem=i)
            fire_days = fire.isel(ecosystem=i).values
            days = np.flatnonzero(fire_days)
            rows[name] = {
                "fire_days": int(fire_days.sum()),
                "season_length": int(days[-1] - days[0] + 1) if days.size else 0,
                "mean_FI_fire_days": float(eco.FI.values[fire_days].mean())
                if days.size
                else 0.0,
                "max_FI": float(eco.FI.max()),
                "mean_ROS_front": float(eco.ROS_front.mean()),
                "cumulative_frac_burnt": float(eco.frac_burnt.sum()),
                "mean_TFC_fire_days": float(eco.TFC_ROS.values[fire_days].mean())
                if days.size
                else 0.0,
                "passive_crown_fire_days": int(eco.passive_crown_fire.sum()),
                "active_crown_fire_days": int(eco.active_crown_fire.sum()),
            }
        return pd.DataFrame.from_dict(rows, orient="index")

    @staticmethod
    def plot_timeseries(
        data: xr.Dataset, names: list[str], save_figs: bool, plot_dir: str
    ):
        """Plot daily fire behavior time series for each ecosystem

        Args:
            data (xr.Dataset): test output
            names (list[str]): ecosystem names
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        panels = [
            ("fuel_moisture", "Fuel moisture (m$^3$ m$^{-3}$)"),
            ("moss_rel_moisture", "Moss moisture / extinction"),
            ("ROS_front", "Forward ROS (m min$^{-1}$)"),
            ("FI", "Potential fire intensity (kW m$^{-1}$)"),
            ("crown_frac_burnt", "Crown fraction burnt"),
            ("frac_burnt", "Fraction burnt (day$^{-1}$)"),
        ]

        fig, axes = plt.subplots(len(panels), 1, figsize=(8, 14), sharex=True)
        for ax, (var, label) in zip(axes, panels):
            for i, name in enumerate(names):
                ax.plot(
                    data.time,
                    data[var].isel(ecosystem=i),
                    color=COLORS[i % len(COLORS)],
                    lw=1.5,
                    label=name,
                )
            ax.set_ylabel(label, fontsize=10)
            ax.spines[["top", "right"]].set_visible(False)

        # fire cannot spread when fuel moisture exceeds moisture of extinction
        for i, _ in enumerate(names):
            axes[0].plot(
                data.time,
                data.fuel_MEF.isel(ecosystem=i),
                color=COLORS[i % len(COLORS)],
                lw=1,
                ls="--",
            )
        axes[0].plot([], [], color="grey", lw=1, ls="--", label="moisture of extinction")
        axes[0].legend(frameon=False)

        # moss cannot burn when its moisture exceeds its moisture of extinction
        axes[1].axhline(1.0, color="grey", lw=1, ls="--")

        # surface fire before any crown fire update, and the surface intensity needed
        # to ignite the crown
        ros_ax = axes[[var for var, _ in panels].index("ROS_front")]
        fi_ax = axes[[var for var, _ in panels].index("FI")]
        for i, _ in enumerate(names):
            color = COLORS[i % len(COLORS)]
            ros_ax.plot(
                data.time,
                data.ROS_front_surface.isel(ecosystem=i),
                color=color,
                lw=1,
                ls=":",
            )
            fi_ax.plot(
                data.time,
                data.FI_surface.isel(ecosystem=i),
                color=color,
                lw=1,
                ls=":",
            )
            fi_ax.axhline(
                float(data.FI_crown_init.isel(ecosystem=i)), color=color, lw=1, ls="--"
            )
        ros_ax.plot([], [], color="grey", lw=1, ls=":", label="surface fire")
        ros_ax.legend(frameon=False)
        fi_ax.plot([], [], color="grey", lw=1, ls=":", label="surface fire")
        fi_ax.plot([], [], color="grey", lw=1, ls="--", label="crown ignition threshold")
        fi_ax.legend(frameon=False)
        axes[-1].set_xlabel("Day of year", fontsize=11)
        fig.tight_layout()

        if save_figs:
            fig.savefig(os.path.join(plot_dir, "fire_regime_timeseries.png"))

    @staticmethod
    def plot_fuel_loading(
        data: xr.Dataset, names: list[str], save_figs: bool, plot_dir: str
    ):
        """Plot stacked fuel loading by fuel class for each ecosystem

        Args:
            data (xr.Dataset): test output
            names (list[str]): ecosystem names
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        fig, ax = plt.subplots(figsize=(6, 5))
        bottom = np.zeros(len(names))
        for fuel_class in data.fuel_class.values:
            vals = data.fuel_loading.sel(fuel_class=fuel_class).values
            label = FUEL_CLASS_NAMES.get(int(fuel_class), f"class {int(fuel_class)}")
            ax.bar(names, vals, 0.5, bottom=bottom, label=label)
            bottom += vals
        ax.set_ylabel("Fuel loading (kgC m$^{-2}$)", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
        fig.tight_layout()

        if save_figs:
            fig.savefig(os.path.join(plot_dir, "fire_regime_fuel_loading.png"))

    @staticmethod
    def plot_summary(summary: pd.DataFrame, save_figs: bool, plot_dir: str):
        """Plot fire regime metrics as small-multiple bar charts

        Args:
            summary (pd.DataFrame): fire regime metrics
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        metrics = list(summary.columns)
        ncols = 3
        nrows = int(np.ceil(len(metrics) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(10, 3 * nrows))
        colors = [COLORS[i % len(COLORS)] for i in range(len(summary))]
        for ax, metric in zip(axes.flat, metrics):
            ax.bar(summary.index, summary[metric], color=colors)
            ax.set_title(metric, fontsize=10, loc="left")
            ax.spines[["top", "right"]].set_visible(False)
        for ax in list(axes.flat)[len(metrics):]:
            ax.set_visible(False)
        fig.tight_layout()

        if save_figs:
            fig.savefig(os.path.join(plot_dir, "fire_regime_summary.png"))
