"""
Concrete class for running the moss fire functional test for FATES.

Plots the moss wetness proxy, moss physiology response to wetness, moss fuel moisture
and consumption, and fire behaviour (rate of spread, fireline intensity) across moss
wetness and Nesterov index for fuel models with and without moss.
"""
import os
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from framework.functional_test import FunctionalTest

MOSS_COLORS = {"live": "#2C778A", "dead": "#CC9728"}
FM_COLORS = ["#793922", "#2C778A", "#6B8939"]
NI_CMAP = plt.get_cmap("YlOrRd")
NI_LINES = [0, 1000, 2500, 5000, 10000]  # NI values shown as lines


def _style(axis):
    """Common axis styling"""
    for side in ["top", "right"]:
        axis.spines[side].set_visible(False)
    axis.grid(True, alpha=0.3)


def _save(fig, save_figs: bool, plot_dir: str, name: str):
    fig.tight_layout()
    if save_figs:
        fig.savefig(os.path.join(plot_dir, f"{name}.png"), dpi=200)


class MossFireTest(FunctionalTest):
    """Moss fire test class"""

    name = "moss_fire"

    def plot_output(self, run_dir: str, save_figs: bool, plot_dir: str):
        """Plot output associated with the moss fire test

        Args:
            run_dir (str): run directory
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        dat = xr.open_dataset(os.path.join(run_dir, self.out_file))

        self.print_summary(dat)
        self.plot_wetness_proxy(dat, save_figs, plot_dir)
        self.plot_physiology(dat, save_figs, plot_dir)
        self.plot_moss_fuel(dat, save_figs, plot_dir)
        self.plot_fire_behaviour(dat, save_figs, plot_dir)
        self.plot_fi_surface(dat, save_figs, plot_dir)

    @staticmethod
    def fuel_model_labels(dat: xr.Dataset) -> list:
        """Fuel model labels, e.g. '1080: high load humid climate moss (79% moss)'"""
        labels = []
        for i, fm in enumerate(dat.fuel_model.values):
            name = dat.fuel_model_name.values[i]
            if isinstance(name, bytes):
                name = name.decode()
            name = str(name).strip()
            moss_pct = 100.0 * float(dat.moss_frac_loading.values[i])
            labels.append(f"{fm}: {name} ({moss_pct:.0f}% moss)")
        return labels

    @staticmethod
    def extinction_fwet(dat: xr.Dataset, cls: int) -> float:
        """fwet at which a moss class reaches its moisture of extinction"""
        rel = dat.moss_rel_moisture.isel(moss_class=cls).values
        above = np.where(rel >= 1.0)[0]
        return float(dat.fwet.values[above[0]]) if above.size else np.nan

    def print_summary(self, dat: xr.Dataset):
        """Print key numbers for the report"""
        print("\nMoss fire functional test summary")
        print(f"  moss moisture of extinction: {float(dat.moss_MEF[0]):.4f} m3/m3")
        for cls, lab in enumerate(["live", "dead"]):
            print(
                f"  {lab} moss reaches extinction at fwet = "
                f"{self.extinction_fwet(dat, cls):.2f}"
            )
        thresh = float(dat.fire_threshold[0])
        for f, label in enumerate(self.fuel_model_labels(dat)):
            print(f"  {label}")
            for ni in NI_LINES:
                fi = dat.FI.sel(fuel_model=dat.fuel_model[f], NI=ni).values
                burns = np.where(fi > thresh)[0]
                max_fwet = dat.fwet.values[burns[-1]] if burns.size else np.nan
                print(
                    f"    NI={ni:6.0f}: FI(fwet=0)={fi[0]:8.1f} kW/m, "
                    f"spreading fire up to fwet={max_fwet:.2f}"
                )

    @staticmethod
    def plot_wetness_proxy(dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """fwet_moss_tot as a function of soil saturation and canopy storage"""
        fig, axis = plt.subplots(figsize=(6, 5))
        mesh = axis.pcolormesh(
            dat.canopy_fraction,
            dat.soil_saturation,
            dat.fwet_moss_tot.transpose("soil_saturation", "canopy_fraction"),
            cmap="BuGn",
            vmin=0,
            vmax=1,
            shading="auto",
        )
        cont = axis.contour(
            dat.canopy_fraction,
            dat.soil_saturation,
            dat.fwet_moss_tot.transpose("soil_saturation", "canopy_fraction"),
            levels=[0.2, 0.4, 0.6, 0.8],
            colors="k",
            linewidths=0.8,
        )
        axis.clabel(cont, fontsize=8)
        fig.colorbar(mesh, ax=axis, label="Moss wetness proxy, fwet_moss_tot")
        axis.set_xlabel("Canopy water storage (fraction of capacity)")
        axis.set_ylabel("Top-soil saturation")
        axis.set_title("Moss wetness proxy = max(soil, canopy)")
        _save(fig, save_figs, plot_dir, "moss_wetness_proxy")

    @staticmethod
    def plot_physiology(dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Moss vcmax wetness scaler and CO2 film factor vs fwet"""
        fig, axis = plt.subplots(figsize=(6, 4.5))
        _style(axis)
        axis.plot(dat.fwet, dat.wetness_scaler, lw=2, color="#2C778A",
                  label="vcmax wetness scaler (liquid proxy)")
        axis.plot(dat.fwet, dat.co2_film_factor, lw=2, color="#99291F",
                  label="CO$_2$ water-film factor (total proxy)")
        axis.plot(dat.fwet, dat.wetness_scaler * dat.co2_film_factor, lw=2, ls="--",
                  color="k", label="product")
        axis.set_xlabel("Moss wetness proxy, fwet")
        axis.set_ylabel("Factor (0–1)")
        axis.set_xlim(0, 1)
        axis.set_ylim(0, 1.05)
        axis.legend(frameon=False)
        axis.set_title("Moss physiological response to wetness")
        _save(fig, save_figs, plot_dir, "moss_physiology_wetness")

    def plot_moss_fuel(self, dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Moss fuel moisture and fraction burnt vs fwet"""
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
        mef = float(dat.moss_MEF[0])
        for cls, lab in enumerate(["live", "dead"]):
            ls = "-" if lab == "live" else ":"
            ax1.plot(dat.fwet, dat.moss_moisture.isel(moss_class=cls), lw=2, ls=ls,
                     color=MOSS_COLORS[lab], label=f"{lab} moss")
            ax2.plot(dat.fwet, dat.moss_frac_burnt.isel(moss_class=cls), lw=2, ls=ls,
                     color=MOSS_COLORS[lab], label=f"{lab} moss")
        ax1.axhline(mef, color="k", ls="--", lw=1)
        ax1.text(0.02, mef, f" moisture of extinction ({mef:.3f})", va="bottom", fontsize=9)
        ext = self.extinction_fwet(dat, 0)
        for axis in (ax1, ax2):
            _style(axis)
            axis.axvline(ext, color="grey", ls="--", lw=1)
            axis.set_xlim(0, 1)
            axis.set_xlabel("Moss wetness proxy, fwet_moss_tot")
        ax1.set_ylabel("Moss fuel moisture (m$^3$ m$^{-3}$)")
        ax2.set_ylabel("Fraction of moss fuel consumed")
        ax2.set_ylim(0, 1.05)
        ax1.legend(frameon=False, title="(identical at default\n a, b coefficients)")
        ax1.set_title("Moss fuel moisture = a + b·fwet")
        ax2.set_title(f"Consumption (extinct above fwet ≈ {ext:.2f})")
        _save(fig, save_figs, plot_dir, "moss_fuel_moisture_consumption")

    def plot_fire_behaviour(self, dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """ROS and FI vs fwet at each NI, one column per fuel model"""
        labels = self.fuel_model_labels(dat)
        n_fm = dat.sizes["fuel_model"]
        fig, axes = plt.subplots(2, n_fm, figsize=(4.2 * n_fm, 7.5), sharex=True,
                                 sharey="row")
        thresh = float(dat.fire_threshold[0])
        colors = NI_CMAP(np.linspace(0.3, 1.0, len(NI_LINES)))
        for f in range(n_fm):
            for j, ni in enumerate(NI_LINES):
                sub = dat.isel(fuel_model=f).sel(NI=ni)
                axes[0, f].plot(dat.fwet, sub.ROS, lw=2, color=colors[j],
                                label=f"NI = {ni:.0f}")
                axes[1, f].plot(dat.fwet, sub.FI, lw=2, color=colors[j])
            axes[1, f].axhline(thresh, color="k", ls="--", lw=1)
            axes[0, f].set_title(labels[f].replace(': ', ':\n', 1), fontsize=9)
            axes[1, f].set_xlabel("Moss wetness proxy, fwet_moss_tot")
            for axis in axes[:, f]:
                _style(axis)
                axis.set_xlim(0, 1)
        axes[0, 0].set_ylabel("Forward rate of spread (m min$^{-1}$)")
        axes[1, 0].set_ylabel("Fireline intensity (kW m$^{-1}$)")
        axes[1, 0].text(0.99, thresh, "spreading-fire threshold", ha="right",
                        va="bottom", fontsize=8, transform=axes[1, 0].get_yaxis_transform())
        axes[0, 0].legend(frameon=False, fontsize=8)
        fig.suptitle(
            f"Fire behaviour vs moss wetness (wind {float(dat.wind_speed[0]):.0f} m/min)"
        )
        _save(fig, save_figs, plot_dir, "moss_fire_behaviour")

    def plot_fi_surface(self, dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Fireline intensity over fwet x NI for each fuel model"""
        labels = self.fuel_model_labels(dat)
        n_fm = dat.sizes["fuel_model"]
        thresh = float(dat.fire_threshold[0])
        fig, axes = plt.subplots(1, n_fm, figsize=(4.6 * n_fm, 4.6), sharey=True,
                                 constrained_layout=True)
        vmax = float(dat.FI.max())
        for f in range(n_fm):
            axis = axes[f]
            fi = dat.FI.isel(fuel_model=f).transpose("NI", "fwet").values
            mesh = axis.pcolormesh(dat.fwet, dat.NI, fi, cmap="inferno", vmin=0,
                                   vmax=vmax, shading="auto")
            if (fi > thresh).any() and (fi <= thresh).any():
                axis.contour(dat.fwet, dat.NI, fi, levels=[thresh], colors="cyan",
                             linewidths=1.5)
            axis.set_title(labels[f].replace(": ", ":\n", 1), fontsize=9)
            axis.set_xlabel("Moss wetness proxy, fwet_moss_tot")
        axes[0].set_ylabel("Nesterov index")
        fig.colorbar(mesh, ax=axes, label="Fireline intensity (kW m$^{-1}$)")
        fig.suptitle("Fireline intensity (cyan: spreading-fire threshold)")
        if save_figs:
            fig.savefig(os.path.join(plot_dir, "moss_fire_intensity_surface.png"), dpi=200)
