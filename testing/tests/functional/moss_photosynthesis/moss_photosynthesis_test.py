"""
Concrete class for running the moss photosynthesis functional test for FATES.

Plots moss leaf-level photosynthesis (gross, net, respiration) against the moss wetness
proxy, and its interaction with light, temperature and boundary-layer resistance, with a
vascular C3 grass for reference. A seasonal run at the BONA site shows daily moss GPP for
feathermoss and sphagnum following the moss wetness proxies through the year.
"""
import os
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from framework.functional_test import FunctionalTest

# moss_type order written by the driver, with one colour per moss type
_MOSS_TYPES = [("feathermoss", "#2C778A"), ("sphagnum", "#CC9728")]


def _style(axis):
    for side in ["top", "right"]:
        axis.spines[side].set_visible(False)
    axis.grid(True, alpha=0.3)


def _save(fig, save_figs: bool, plot_dir: str, name: str, tight: bool = True):
    if tight:
        fig.tight_layout()
    if save_figs:
        fig.savefig(os.path.join(plot_dir, f"{name}.png"), dpi=200)


def _scalar(dat: xr.Dataset, name: str) -> float:
    return float(dat[name].values.ravel()[0])


class MossPhotosynthesisTest(FunctionalTest):
    """Moss photosynthesis test class"""

    name = "moss_photosynthesis"

    def plot_output(self, run_dir: str, save_figs: bool, plot_dir: str):
        """Plot output associated with the moss photosynthesis test

        Args:
            run_dir (str): run directory
            save_figs (bool): whether or not to save the figures
            plot_dir (str): plot directory
        """
        dat = xr.open_dataset(os.path.join(run_dir, self.out_file))

        self.print_summary(dat)
        self.plot_fwet_response(dat, save_figs, plot_dir)
        self.plot_surface(dat, "anet_par", "par", "Absorbed PAR (µmol m$^{-2}$ s$^{-1}$)",
                          "moss_anet_fwet_par", save_figs, plot_dir)
        self.plot_surface(dat, "anet_temp", "leaf_temp", "Leaf temperature (°C)",
                          "moss_anet_fwet_temp", save_figs, plot_dir)
        self.plot_rb(dat, save_figs, plot_dir)
        self.plot_vs_grass(dat, save_figs, plot_dir)
        self.plot_seasonal(dat, save_figs, plot_dir)

    @staticmethod
    def conditions(dat: xr.Dataset) -> str:
        return (f"PAR {_scalar(dat, 'ref_par'):.0f} µmol m$^{{-2}}$ s$^{{-1}}$, "
                f"{_scalar(dat, 'ref_temp'):.0f} °C, r$_b$ {_scalar(dat, 'ref_rb'):.0f} s m$^{{-1}}$")

    @staticmethod
    def print_summary(dat: xr.Dataset):
        """Print key numbers for the report"""
        print("\nMoss photosynthesis functional test summary")
        print(f"  moss PFT {int(_scalar(dat, 'moss_pft'))}, "
              f"reference grass PFT {int(_scalar(dat, 'grass_pft'))}")
        fwet = dat.fwet.values
        for k, lab in enumerate(["lmr scaled by wetness", "lmr not scaled"]):
            anet = dat.anet.isel(resp_scaling=k).values
            imax = int(np.argmax(anet))
            pos = fwet[anet > 0]
            window = f"{pos.min():.2f}-{pos.max():.2f}" if pos.size else "none"
            print(f"  [{lab}] max Anet = {anet[imax]:.3f} umol/m2/s at fwet = {fwet[imax]:.2f}; "
                  f"Anet > 0 for fwet in {window}; Anet(fwet=1) = {anet[-1]:.3f}")
        iters = dat.solve_iter.isel(resp_scaling=0).values
        bis = fwet[iters > 10]
        print(f"  max solver iterations (moss): {int(iters.max())}; bisection fallback "
              f"(>10 iterations) for fwet >= {bis.min():.2f}" if bis.size else
              f"  max solver iterations (moss): {int(iters.max())}")
        ci = dat.ci.isel(resp_scaling=0)
        print("  ci (Pa) at fwet 0.05/0.25/0.4/1.0: " + ", ".join(
            f"{float(ci.sel(fwet=x, method='nearest')):.1f}" for x in [0.05, 0.25, 0.4, 1.0]))
        print(f"  grass reference: Agross = {_scalar(dat, 'grass_agross'):.2f}, "
              f"Anet = {_scalar(dat, 'grass_anet'):.2f}, lmr = {_scalar(dat, 'grass_lmr'):.3f}, "
              f"vcmax = {_scalar(dat, 'grass_vcmax'):.1f} umol/m2/s")
        snow_free = dat.snow_buried.values == 0
        print(f"  seasonal run: {int(snow_free.sum())} snow-free days of {dat.sizes['day']}")
        for m, (moss_type, _) in enumerate(_MOSS_TYPES):
            gpp = dat.daily_gpp.isel(moss_type=m).values
            anet = dat.daily_anet.isel(moss_type=m).values
            n_loss = int(((anet < 0) & snow_free).sum())
            print(f"  [{moss_type}] annual GPP = {gpp.sum():.1f} gC/m2 leaf, annual net "
                  f"assimilation = {anet.sum():.1f} gC/m2 leaf; snow-free days with net "
                  f"uptake < 0: {n_loss}")

    def plot_fwet_response(self, dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Agross, lmr and Anet vs fwet, with and without respiration scaling"""
        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16, 4.5))
        for k, (lab, ls) in enumerate([("lmr scaled by wetness (default)", "-"),
                                       ("lmr not scaled", "--")]):
            sub = dat.isel(resp_scaling=k)
            ax1.plot(dat.fwet, sub.agross, color="#2C778A", lw=2, ls=ls,
                     label="gross assimilation" if k == 0 else None)
            ax1.plot(dat.fwet, sub.lmr, color="#99291F", lw=2, ls=ls,
                     label="leaf maintenance resp." if k == 0 else None)
            ax1.plot(dat.fwet, sub.anet, color="k", lw=2, ls=ls,
                     label="net assimilation" if k == 0 else None)
        ax1.axhline(0, color="grey", lw=0.8)
        ax1.plot([], [], color="grey", ls="--", label="(dashed: lmr not scaled)")
        ax1.set_ylabel("Flux (µmol CO$_2$ m$^{-2}$ s$^{-1}$)")
        ax1.legend(frameon=False, fontsize=8)
        ax1.set_title("Moss leaf fluxes vs wetness")

        film = np.maximum(np.maximum(1 - dat.fwet.values, 0.1) ** 12, 1.0e-6)
        ax2.plot(dat.fwet, dat.wetness_scaler, color="#2C778A", lw=2,
                 label="vcmax wetness scaler")
        ax2.plot(dat.fwet, dat.vcmax.isel(resp_scaling=0) / float(dat.vcmax.max()),
                 color="#6B8939", lw=2, ls=":", label="vcmax / max(vcmax)")
        ax2.plot(dat.fwet, film, color="#CC9728", lw=2, label="CO$_2$ film factor")
        ax2.set_ylabel("Factor (0–1)")
        ax2.legend(frameon=False, fontsize=8)
        ax2.set_title("Wetness controls")
        ax3.plot(dat.fwet, dat.ci.isel(resp_scaling=0), color="#2C778A", lw=2,
                 label="internal CO$_2$, c$_i$")
        ax3.axhline(400.e-6 * 101325.0, color="#2C778A", ls=":", lw=1)
        ax3.set_ylabel("c$_i$ (Pa)  [dotted: ambient]", color="#2C778A")
        ax3b = ax3.twinx()
        ax3b.step(dat.fwet, dat.solve_iter.isel(resp_scaling=0), where="mid",
                  color="#793922", lw=1.5)
        ax3b.axhline(10, color="#793922", ls=":", lw=1)
        ax3b.set_ylabel("c$_i$ solver iterations  [dotted: Newton limit]", color="#793922")
        ax3.set_title("Limitation and solver cost")
        for axis in (ax1, ax2, ax3):
            _style(axis)
            axis.set_xlim(0, 1)
            axis.set_xlabel("Moss wetness proxy, fwet")
            axis.axvline(_scalar(dat, "vcmax_thresh"), color="grey", ls=":", lw=1)
        fig.suptitle(self.conditions(dat), fontsize=10)
        _save(fig, save_figs, plot_dir, "moss_photosynthesis_fwet")

    def plot_surface(self, dat: xr.Dataset, var: str, dim: str, ylabel: str, name: str,
                     save_figs: bool, plot_dir: str):
        """Anet over fwet x (PAR or temperature)"""
        fig, axis = plt.subplots(figsize=(6.5, 5))
        z = dat[var].transpose(dim, "fwet").values
        lim = np.nanmax(np.abs(z))
        mesh = axis.pcolormesh(dat.fwet, dat[dim], z, cmap="RdBu_r", vmin=-lim, vmax=lim,
                               shading="auto")
        if (z > 0).any() and (z < 0).any():
            axis.contour(dat.fwet, dat[dim], z, levels=[0], colors="k", linewidths=1.2)
        # fwet of maximum Anet at each row
        best = dat.fwet.values[np.argmax(z, axis=1)]
        axis.plot(best, dat[dim], color="gold", lw=1.5, ls="--", label="fwet of max A$_{net}$")
        fig.colorbar(mesh, ax=axis, label="Moss A$_{net}$ (µmol m$^{-2}$ s$^{-1}$)")
        axis.set_xlabel("Moss wetness proxy, fwet")
        axis.set_ylabel(ylabel)
        axis.legend(frameon=False, fontsize=8, loc="upper right")
        axis.set_title("Moss net assimilation (black: A$_{net}$ = 0)")
        _save(fig, save_figs, plot_dir, name)

    def plot_rb(self, dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Anet vs fwet for several boundary-layer resistances"""
        fig, axis = plt.subplots(figsize=(6.5, 4.5))
        colors = plt.get_cmap("viridis")(np.linspace(0, 0.9, dat.sizes["rb"]))
        for j, rb in enumerate(dat.rb.values):
            axis.plot(dat.fwet, dat.anet_rb.isel(rb=j), lw=2, color=colors[j],
                      label=f"r$_b$ = {rb:.0f} s m$^{{-1}}$")
        axis.axhline(0, color="grey", lw=0.8)
        _style(axis)
        axis.set_xlim(0, 1)
        axis.set_xlabel("Moss wetness proxy, fwet")
        axis.set_ylabel("Moss A$_{net}$ (µmol m$^{-2}$ s$^{-1}$)")
        axis.legend(frameon=False, fontsize=8)
        axis.set_title("Sensitivity to leaf boundary-layer resistance")
        _save(fig, save_figs, plot_dir, "moss_anet_fwet_rb")

    def plot_vs_grass(self, dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Light and temperature responses of moss (at its best fwet) vs grass"""
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
        fwet_lines = [0.05, 0.1, 0.2, 0.4]
        colors = plt.get_cmap("BuGn")(np.linspace(0.45, 1.0, len(fwet_lines)))
        for axis, var, gvar, dim, xlabel in [
            (ax1, "anet_par", "grass_anet_par", "par", "Absorbed PAR (µmol m$^{-2}$ s$^{-1}$)"),
            (ax2, "anet_temp", "grass_anet_temp", "leaf_temp", "Leaf temperature (°C)"),
        ]:
            for c, fw in zip(colors, fwet_lines):
                axis.plot(dat[dim], dat[var].sel(fwet=fw, method="nearest"), lw=2, color=c,
                          label=f"moss, fwet = {fw}")
            axis.plot(dat[dim], dat[gvar], lw=2, color="#793922", ls="--",
                      label=f"C3 grass (PFT {int(_scalar(dat, 'grass_pft'))})")
            axis.axhline(0, color="grey", lw=0.8)
            _style(axis)
            axis.set_xlabel(xlabel)
            axis.set_ylabel("A$_{net}$ (µmol m$^{-2}$ s$^{-1}$)")
        ax1.legend(frameon=False, fontsize=8)
        ax1.set_title("Light response")
        ax2.set_title("Temperature response")
        _save(fig, save_figs, plot_dir, "moss_vs_grass_responses")

    def plot_seasonal(self, dat: xr.Dataset, save_figs: bool, plot_dir: str):
        """Daily moss wetness proxy and GPP through the BONA year"""
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
        day = np.arange(1, dat.sizes["day"] + 1)

        for m, (moss_type, color) in enumerate(_MOSS_TYPES):
            ax1.plot(day, dat.fwet_tot.isel(moss_type=m), color=color, lw=1.5, label=moss_type)
            ax2.plot(day, dat.daily_gpp.isel(moss_type=m), color=color, lw=1.5)
        ax1.set_ylim(0, 1.05)
        ax1.set_ylabel("Moss wetness, fwet")
        ax1.legend(frameon=False)
        ax2.set_ylabel("GPP (gC m$^{-2}$ leaf d$^{-1}$)")
        ax2.set_xlabel("Day")

        for axis in (ax1, ax2):
            _style(axis)
            axis.set_xlim(day[0], day[-1])
        _save(fig, save_figs, plot_dir, "moss_seasonal_gpp")
