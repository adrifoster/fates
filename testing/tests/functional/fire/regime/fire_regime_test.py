"""
Concrete class for running the fire regime functional test for FATES.

Compares fire behavior and fire regime metrics across synthetic ecosystems
(e.g. upland vs. lowland) driven by the same weather, under each fire weather
scheme (Nesterov index and Canadian Fire Weather System).
"""
import os
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from framework.functional_test import FunctionalTest

COLORS = ["#2C778A", "#99291F", "#CC9728", "#6B8939", "#793922"]

# line styles and bar hatches distinguishing fire weather schemes
LINESTYLES = ["-", "--", ":", "-."]
HATCHES = ["", "//", "..", "xx"]

# CanFIRE output for plot ZF14-207 (lowland, burned in 2014), ranges across its six
# subplots, from a CanFIRE run provided by a colleague (PLOTS_2024-10-18.csv). The fire
# day is inferred as 3 July 2014, the day on which the Fort Resolution station's wind
# speed and Drought Code match CanFIRE's fire-day inputs. Fuel consumed is dry biomass.
CANFIRE_REFERENCE = {
    "plot": "ZF14-207",
    "ecosystem": "lowland",
    "fire_day": 184,
    "ROS": (10.27, 10.27),  # forward rate of spread [m/min]
    "FI_surface": (1599.0, 7080.0),  # surface head fire intensity [kW/m]
    "FI": (9717.0, 16150.0),  # final head fire intensity, including crown [kW/m]
    "consumed_surface": (6.17, 15.19),  # surface fuel consumed, incl. duff [kg/m2]
    "consumed_crown": (1.45, 4.50),  # crown fuel consumed [kg/m2]
}

# conversion from carbon to dry biomass, as used in SFMainMod
CARBON_TO_BIOMASS = 0.45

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


def char_names(var: xr.DataArray) -> list[str]:
    """Return names from a netCDF character variable, decoding a character array if
    needed"""
    names = var.values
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
        names = char_names(data.ecosystem_name)
        fw_names = char_names(data.fire_weather_name)

        summary = self.regime_summary(data, names, fw_names)
        print(summary.to_string(float_format=lambda x: f"{x:.3g}"))

        self.plot_fire_weather(data, names, fw_names, save_figs, plot_dir)
        for w, fw_name in enumerate(fw_names):
            self.plot_timeseries(
                data.isel(fire_weather=w), names, fw_name, save_figs, plot_dir
            )
        self.plot_fuel_loading(data, names, save_figs, plot_dir)
        self.plot_summary(summary, names, fw_names, save_figs, plot_dir)
        if CANFIRE_REFERENCE["ecosystem"] in names:
            self.plot_canfire_comparison(data, names, fw_names, save_figs, plot_dir)

    @staticmethod
    def regime_summary(
        data: xr.Dataset, names: list[str], fw_names: list[str]
    ) -> pd.DataFrame:
        """Calculate fire regime metrics for each fire weather scheme and ecosystem

        Args:
            data (xr.Dataset): test output
            names (list[str]): ecosystem names
            fw_names (list[str]): fire weather scheme names

        Returns:
            pd.DataFrame: fire regime metrics, one row per (fire weather, ecosystem)
        """
        fire = data.fire.astype(bool)

        rows = {}
        for w, fw_name in enumerate(fw_names):
            for i, name in enumerate(names):
                eco = data.isel(ecosystem=i, fire_weather=w)
                fire_days = fire.isel(ecosystem=i, fire_weather=w).values
                rows[(fw_name, name)] = FireRegimeTest.eco_metrics(eco, fire_days)
        summary = pd.DataFrame.from_dict(rows, orient="index")
        summary.index.names = ["fire_weather", "ecosystem"]
        return summary

    @staticmethod
    def eco_metrics(eco: xr.Dataset, fire_days: np.ndarray) -> dict:
        """Calculate fire regime metrics for one ecosystem under one fire weather scheme

        Args:
            eco (xr.Dataset): test output for one ecosystem and fire weather scheme
            fire_days (np.ndarray): boolean array of days with a wildfire

        Returns:
            dict: fire regime metrics
        """
        days = np.flatnonzero(fire_days)
        return {
            "fire_days": int(fire_days.sum()),
            "season_length": int(days[-1] - days[0] + 1) if days.size else 0,
            "mean_FDI": float(eco.FDI.mean()),
            "mean_FI_fire_days": (
                float(eco.FI.values[fire_days].mean()) if days.size else 0.0
            ),
            "max_FI": float(eco.FI.max()),
            "mean_ROS_front": float(eco.ROS_front.mean()),
            "cumulative_frac_burnt": float(eco.frac_burnt.sum()),
            "mean_TFC_fire_days": (
                float(eco.TFC_ROS.values[fire_days].mean()) if days.size else 0.0
            ),
            "passive_crown_fire_days": int(eco.passive_crown_fire.sum()),
            "active_crown_fire_days": int(eco.active_crown_fire.sum()),
        }

    @staticmethod
    def plot_fire_weather(
        data: xr.Dataset,
        names: list[str],
        fw_names: list[str],
        save_figs: bool,
        plot_dir: str,
    ):
        """Plot fire weather indices and the fire danger index of each scheme

        Args:
            data (xr.Dataset): test output
            names (list[str]): ecosystem names
            fw_names (list[str]): fire weather scheme names
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        fig, axes = plt.subplots(9, 1, figsize=(8, 20), sharex=True)
        index_panels = [
            ("NI", "Nesterov index"),
            ("FFMC", "Fine fuel moisture code"),
            ("DMC", "Duff moisture code"),
            ("DC", "Drought code"),
            ("ISI", "Initial spread index"),
            ("BUI", "Buildup index"),
            ("FWI", "Fire weather index"),
        ]
        for ax, (var, label) in zip(axes, index_panels):
            ax.plot(data.time, data[var], color="black", lw=1.5)
            ax.set_ylabel(label, fontsize=10)

        # fire danger index and fuel moisture depend on ecosystem and scheme
        for ax, var, label in [
            (axes[7], "FDI", "Fire danger index"),
            (axes[8], "fuel_moisture", "Fuel moisture (m$^3$ m$^{-3}$)"),
        ]:
            for w, _ in enumerate(fw_names):
                for i, _ in enumerate(names):
                    ax.plot(
                        data.time,
                        data[var].isel(ecosystem=i, fire_weather=w),
                        color=COLORS[i % len(COLORS)],
                        ls=LINESTYLES[w % len(LINESTYLES)],
                        lw=1.5,
                    )
            ax.set_ylabel(label, fontsize=10)

        for i, name in enumerate(names):
            axes[7].plot([], [], color=COLORS[i % len(COLORS)], lw=1.5, label=name)
        for w, fw_name in enumerate(fw_names):
            axes[7].plot(
                [], [], color="grey", ls=LINESTYLES[w % len(LINESTYLES)], label=fw_name
            )
        axes[7].legend(frameon=False, ncol=2)

        for ax in axes:
            ax.spines[["top", "right"]].set_visible(False)
        axes[-1].set_xlabel("Day of year", fontsize=11)
        fig.tight_layout()

        if save_figs:
            fig.savefig(os.path.join(plot_dir, "fire_regime_fire_weather.png"))

    @staticmethod
    def plot_timeseries(
        data: xr.Dataset, names: list[str], fw_name: str, save_figs: bool, plot_dir: str
    ):
        """Plot daily fire behavior time series for each ecosystem, for one fire weather
        scheme

        Args:
            data (xr.Dataset): test output for one fire weather scheme
            names (list[str]): ecosystem names
            fw_name (str): fire weather scheme name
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
        # CanFIRE fire-day reference (see CANFIRE_REFERENCE)
        if CANFIRE_REFERENCE["ecosystem"] in names:
            day = CANFIRE_REFERENCE["fire_day"]
            for ax in axes:
                ax.axvline(day, color="grey", lw=0.8, ls="-.")
            for ax, key in [(ros_ax, "ROS"), (fi_ax, "FI")]:
                low, high = CANFIRE_REFERENCE[key]
                ax.errorbar(
                    day,
                    (low + high) / 2,
                    yerr=(high - low) / 2,
                    fmt="o",
                    color="black",
                    ms=4,
                    capsize=3,
                    label=f"CanFIRE {CANFIRE_REFERENCE['plot']}",
                )
        ros_ax.plot([], [], color="grey", lw=1, ls=":", label="surface fire")
        ros_ax.legend(frameon=False)
        fi_ax.plot([], [], color="grey", lw=1, ls=":", label="surface fire")
        fi_ax.plot([], [], color="grey", lw=1, ls="--", label="crown ignition threshold")
        fi_ax.legend(frameon=False)
        axes[-1].set_xlabel("Day of year", fontsize=11)
        axes[0].set_title(f"Fire weather: {fw_name}", fontsize=11, loc="left")
        fig.tight_layout()

        if save_figs:
            fig.savefig(os.path.join(plot_dir, f"fire_regime_timeseries_{fw_name}.png"))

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
    def plot_summary(
        summary: pd.DataFrame,
        names: list[str],
        fw_names: list[str],
        save_figs: bool,
        plot_dir: str,
    ):
        """Plot fire regime metrics as small-multiple bar charts, grouped by ecosystem
        with one bar per fire weather scheme

        Args:
            summary (pd.DataFrame): fire regime metrics, indexed by (fire weather, ecosystem)
            names (list[str]): ecosystem names
            fw_names (list[str]): fire weather scheme names
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        metrics = list(summary.columns)
        ncols = 3
        nrows = int(np.ceil(len(metrics) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(10, 3 * nrows))
        x = np.arange(len(names))
        width = 0.8 / len(fw_names)
        colors = [COLORS[i % len(COLORS)] for i in range(len(names))]
        for ax, metric in zip(axes.flat, metrics):
            for w, fw_name in enumerate(fw_names):
                ax.bar(
                    x + (w - (len(fw_names) - 1) / 2) * width,
                    summary.loc[fw_name, metric].reindex(names),
                    width,
                    color=colors,
                    hatch=HATCHES[w % len(HATCHES)],
                    edgecolor="white",
                )
            ax.set_xticks(x, names)
            ax.set_title(metric, fontsize=10, loc="left")
            ax.spines[["top", "right"]].set_visible(False)
        for ax in list(axes.flat)[len(metrics):]:
            ax.set_visible(False)
        handles = [
            plt.Rectangle(
                (0, 0), 1, 1, facecolor="grey", edgecolor="white", hatch=HATCHES[w]
            )
            for w in range(len(fw_names))
        ]
        fig.legend(handles, fw_names, loc="upper right", frameon=False)
        fig.tight_layout()

        if save_figs:
            fig.savefig(os.path.join(plot_dir, "fire_regime_summary.png"))

    @staticmethod
    def plot_canfire_comparison(
        data: xr.Dataset,
        names: list[str],
        fw_names: list[str],
        save_figs: bool,
        plot_dir: str,
    ):
        """Compare fire behavior on the CanFIRE fire day with CanFIRE output, for the
        ecosystem CanFIRE represents (see CANFIRE_REFERENCE)

        Args:
            data (xr.Dataset): test output
            names (list[str]): ecosystem names
            fw_names (list[str]): fire weather scheme names
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        ref = CANFIRE_REFERENCE
        e = names.index(ref["ecosystem"])
        day = data.isel(ecosystem=e).sel(time=ref["fire_day"])

        # test values on the fire day, one entry per fire weather scheme
        test = {
            "ROS": day.ROS_front.values,
            "FI_surface": day.FI_surface.values,
            "FI": day.FI.values,
            "consumed_surface": day.TFC_ROS.values / CARBON_TO_BIOMASS,
            "consumed_crown": day.crown_frac_burnt.values
            * float(data.canopy_fuel_load.isel(ecosystem=e)),
        }
        panels = [
            ("ROS", "Forward ROS (m min$^{-1}$)", False),
            ("FI_surface", "Surface fire intensity (kW m$^{-1}$)", True),
            ("FI", "Final fire intensity (kW m$^{-1}$)", True),
            ("consumed_surface", "Surface fuel consumed (kg m$^{-2}$)", False),
            ("consumed_crown", "Crown fuel consumed (kg m$^{-2}$)", False),
        ]

        rows = {}
        for w, fw_name in enumerate(fw_names):
            rows[f"test {fw_name}"] = {key: float(test[key][w]) for key, _, _ in panels}
        rows[f"CanFIRE {ref['plot']} (min)"] = {
            key: ref[key][0] for key, _, _ in panels
        }
        rows[f"CanFIRE {ref['plot']} (max)"] = {
            key: ref[key][1] for key, _, _ in panels
        }
        print(
            f"\n{ref['ecosystem']} on day {ref['fire_day']} vs. CanFIRE {ref['plot']}:"
        )
        print(
            pd.DataFrame.from_dict(rows, orient="index").to_string(
                float_format=lambda x: f"{x:.3g}"
            )
        )

        fig, axes = plt.subplots(1, len(panels), figsize=(14, 3.5))
        labels = ["CanFIRE"] + list(fw_names)
        for ax, (key, label, log) in zip(axes, panels):
            low, high = ref[key]
            ax.bar(0, high - low, bottom=low, width=0.6, color="lightgrey")
            ax.hlines([low, high], -0.3, 0.3, color="black", lw=1)
            for w, _ in enumerate(fw_names):
                ax.plot(
                    w + 1,
                    test[key][w],
                    "o",
                    color=COLORS[e % len(COLORS)],
                    ms=7,
                )
            ax.set_xticks(range(len(labels)), labels)
            ax.set_title(label, fontsize=9, loc="left")
            if log:
                ax.set_yscale("log")
            ax.spines[["top", "right"]].set_visible(False)
        fig.suptitle(
            f"{ref['ecosystem']} on day {ref['fire_day']} vs. CanFIRE {ref['plot']} "
            "(grey: range across subplots)",
            fontsize=10,
        )
        fig.tight_layout()

        if save_figs:
            fig.savefig(os.path.join(plot_dir, "fire_regime_canfire_comparison.png"))
