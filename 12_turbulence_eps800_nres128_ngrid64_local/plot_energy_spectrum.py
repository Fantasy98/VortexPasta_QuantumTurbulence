#!/usr/bin/env python3
"""Energy-spectrum figure for the local eps=800, Nres=128, Ngrid=64 turbulence case.

Reads saved spectra and scalar statistics from consecutive run directories (earliest
first); runs no simulation and modifies no input. Compares E(k) with the
parameter-free random-vortex-line asymptote E_line(k) = Gamma^2 Lambda / (4 pi k),
where Lambda = L/V is the vortex-line density at the same instant.

Binning (VortexPasta 0.34.19, Diagnostics/spectra.jl): shell label k collects
modes with k - 1/2 <= |k| < k + 1/2, so labels are shell centres. The k = 32 shell
is only partly inside the 64^3 Fourier grid and is omitted from the plots.
"""
import argparse
import json
import os
from pathlib import Path
import re
import tempfile

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="vfm-spectrum-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np

GAMMA = 1.0
VOLUME = (2 * np.pi) ** 3
KMAX_PLOT = 31            # last fully sampled shell on the 64^3 grid
FORCING_EDGE = 2.5        # FourierBandForcingBS(kmin=0.5, kmax=2.5)
WINDOW = (0.18, 0.20)     # late-time averaging window
TRAP = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

# Chart tokens (reference palette, light mode).
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
SERIES1, SERIES2 = "#257de0", "#f47230"
BAND = "#efefef"
TIME_CMAP = LinearSegmentedColormap.from_list(
    "blue_seq", ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"])


def time_mean(t, y, a, b):
    """Trapezoidal time mean over [a, b] with interpolated endpoints (adaptive dt)."""
    assert t[0] <= a < b <= t[-1]
    grid = np.r_[a, t[(t > a) & (t < b)], b]
    vals = (np.interp(grid, t, y) if y.ndim == 1 else
            np.column_stack([np.interp(grid, t, col) for col in y.T]))
    return TRAP(vals, grid, axis=0) / (b - a)


def load(runs):
    times, lengths, spectra = [], [], []
    k = None
    for run in runs:
        times.append(np.loadtxt(run / "stats/time.dat", ndmin=1))
        lengths.append(np.loadtxt(run / "stats/vortex_length.dat", ndmin=1))
        assert len(times[-1]) == len(lengths[-1])
        for file in (run / "stats/spectra").glob("energy_spectrum_*.dat"):
            with file.open() as stream:
                match = re.fullmatch(r"# nstep = (\d+), t = (\S+)\s*", stream.readline())
            assert match, file
            values = np.loadtxt(file)
            if k is None:
                k = values[:, 0]
            assert np.array_equal(values[:, 0], k) and np.isfinite(values).all()
            spectra.append((float(match[2]), int(match[1]), values[:, 1]))
    t, length = np.concatenate(times), np.concatenate(lengths)
    assert np.all(np.diff(t) > 0), "runs overlap or are out of order"
    spectra.sort(key=lambda row: row[0])
    st = np.array([row[0] for row in spectra])
    steps = np.array([row[1] for row in spectra])
    ek = np.stack([row[2] for row in spectra])
    assert np.all(np.diff(st) > 0) and np.array_equal(k, np.arange(len(k)))
    # Every spectrum is written at a step that also has a scalar record.
    nearest = np.abs(t[np.searchsorted(t, st).clip(0, len(t) - 1)] - st)
    assert nearest.max() < 1e-12, "spectrum times do not match scalar times"
    return t, length / VOLUME, st, steps, k, ek


def style_axis(ax):
    ax.set_xscale("log")
    ax.set_xlim(0.9, 42)
    ax.set_xticks([1, 2, 4, 8, 16, 32], labels=["1", "2", "4", "8", "16", "32"])
    ax.set_xlabel(r"Wavenumber $k$", color=INK2)
    ax.axvspan(0.9, FORCING_EDGE, color=BAND, zorder=0, lw=0)
    ax.axvspan(KMAX_PLOT + 0.5, 42, color=BAND, zorder=0, lw=0)
    ax.grid(True, which="major", color=GRID, lw=0.6)
    ax.tick_params(colors=INK2, which="both")
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)


def band_labels(ax, y, unsaved=True):
    kw = dict(color=INK2, fontsize=8, va="top", ha="center", transform=ax.get_xaxis_transform())
    ax.text(np.sqrt(0.9 * FORCING_EDGE), y, "forcing\nband", **kw)
    if unsaved:
        ax.text(np.sqrt((KMAX_PLOT + 0.5) * 42), y, "not\nsaved", **kw)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runs", nargs="+", type=Path, help="Consecutive run directories, earliest first")
    parser.add_argument("--output", type=Path, help="Default: LAST_RUN/visualization/energy_spectrum")
    args = parser.parse_args()
    runs = [p.resolve() for p in args.runs]
    out = (args.output or runs[-1] / "visualization/energy_spectrum").resolve()
    out.mkdir(parents=True, exist_ok=True)

    t, density, st, steps, k, ek = load(runs)
    a, b = WINDOW
    assert st[-1] >= b, f"data end at t={st[-1]}, before the averaging window ends"
    lam = np.interp(st, t, density)                       # Lambda at each spectrum
    kk = k[1:KMAX_PLOT + 1]                               # shells 1..31
    E = ek[:, 1:KMAX_PLOT + 1]
    E_line = GAMMA**2 * lam[:, None] / (4 * np.pi * kk[None, :])
    ratio = E / E_line

    # Late-time window statistics (time-weighted, adaptive sampling respected).
    in_win = (st >= a) & (st <= b)
    E_mean = time_mean(st, E, a, b)
    E_lo, E_hi = E[in_win].min(axis=0), E[in_win].max(axis=0)
    lam_mean = time_mean(t, density, a, b)
    E_line_mean = GAMMA**2 * lam_mean / (4 * np.pi * kk)
    k_ell = 2 * np.pi * np.sqrt(lam_mean)                 # 2 pi / ell, ell = Lambda^-1/2

    # Subset of spectra for the evolution panels: nearest saved spectrum to each target.
    targets = np.linspace(st[0], st[-1], 41)
    shown = np.unique([int(np.argmin(np.abs(st - x))) for x in targets])
    norm = Normalize(st[0], st[-1])

    # Validation of the normalisation: random rings at t = 0.
    hi_k = kk >= 8
    r0 = ratio[0, hi_k]
    rmid = ratio[-1]

    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11.5, "axes.titleweight": "bold",
                         "axes.titlecolor": INK, "axes.labelcolor": INK2, "axes.titlelocation": "left",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "figure.facecolor": "white",
                         "savefig.facecolor": "white", "text.color": INK})
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.6), layout="constrained")
    fig.suptitle(r"Energy spectrum $E(k)$  ·  forced VFM turbulence, $\varepsilon$ = 800, "
                 r"$N_{res}$ = 128, 64$^3$ grid, $t$ = 0–0.2 (3 runs, 401 saved spectra)",
                 fontsize=14, color=INK, x=0.01, ha="left")

    # (a) evolution
    ax = axes[0]
    for i in shown:
        ax.plot(kk, E[i], color=TIME_CMAP(norm(st[i])), lw=1.1, alpha=0.9)
    style_axis(ax); ax.set_yscale("log")
    ax.set_ylabel(r"$E(k)$  (energy per unit mass per unit $k$)")
    ax.set_title(f"a  Growth of the spectrum ({len(shown)} of {len(st)} spectra)")
    band_labels(ax, 0.06)
    cbar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=TIME_CMAP), ax=ax, pad=0.01, aspect=30)
    cbar.set_label("Simulation time", color=INK2); cbar.outline.set_visible(False)
    cbar.ax.tick_params(colors=INK2)

    # (b) late-time mean vs line asymptote
    ax = axes[1]
    ax.fill_between(kk, E_lo, E_hi, color=SERIES1, alpha=0.18, lw=0,
                    label=f"Range of {in_win.sum()} spectra in window")
    ax.plot(kk, E_mean, color=SERIES1, lw=2, marker="o", ms=3.5,
            label=f"Time-weighted mean, t = {a:.2f}–{b:.2f}")
    kx = np.geomspace(1, 42, 100)
    ax.plot(kx, GAMMA**2 * lam_mean / (4 * np.pi * kx), color=SERIES2, lw=2,
            label=r"Random-line asymptote $\Gamma^2\Lambda/(4\pi k)$")
    k53 = np.geomspace(3, 12, 20)
    ax.plot(k53, 1.6 * E_mean[3] * (k53 / 4) ** (-5 / 3), color=INK2, lw=1, ls=(0, (4, 3)),
            label=r"$k^{-5/3}$ slope (reference, not a fit)")
    ax.axvline(k_ell, color=INK, lw=1, ls=":")
    ax.text(k_ell * 0.96, 0.55, rf"$k_\ell = 2\pi/\ell \approx {k_ell:.0f}$ (beyond saved shells)", rotation=90,
            transform=ax.get_xaxis_transform(), ha="right", va="center", fontsize=9, color=INK)
    style_axis(ax); ax.set_yscale("log")
    ax.set_ylabel(r"$E(k)$")
    ax.set_title("b  Late-time spectrum against the line asymptote")
    ax.legend(loc="lower left", fontsize=8.5)
    band_labels(ax, 0.995, unsaved=False)

    # (c) compensated by the instantaneous asymptote
    ax = axes[2]
    for i in shown:
        ax.plot(kk, ratio[i], color=TIME_CMAP(norm(st[i])), lw=1.1, alpha=0.9)
    ax.axhline(1, color=SERIES2, lw=2, label="Random-line asymptote (ratio = 1)")
    ax.legend(loc="lower right", fontsize=8.5)
    style_axis(ax); ax.set_yscale("log")
    ax.set_ylabel(r"$E(k)\,/\,[\Gamma^2\Lambda(t)/(4\pi k)]$")
    ax.set_title("c  Spectrum compensated by the line asymptote")
    ax.annotate(f"t = 0 (random rings): ratio\n{r0.min():.2f}–{r0.max():.2f} for k ≥ 8, mean {r0.mean():.3f}",
                xy=(12, ratio[0, 11]), xytext=(2.7, 0.62), va="top", fontsize=8.5, color=INK2,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.annotate(f"t = {st[-1]:.2f}: {rmid[-1]:.1f}× at k = {KMAX_PLOT}",
                xy=(KMAX_PLOT, rmid[-1]), xytext=(10, 28), fontsize=8.5, color=INK2,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.set_ylim(0.3, 2.4 * ratio[shown].max())   # headroom for the band labels
    band_labels(ax, 0.995)
    cbar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=TIME_CMAP), ax=ax, pad=0.01, aspect=30)
    cbar.set_label("Simulation time", color=INK2); cbar.outline.set_visible(False)
    cbar.ax.tick_params(colors=INK2)

    fig.supxlabel(
        r"$\Lambda = L/V$ is the vortex-line density at the same instant, $\ell = \Lambda^{-1/2}$, $\Gamma = 1$, "
        r"$V = (2\pi)^3$; the asymptote has no fitted parameters." "\n"
        r"Shell labels are centres ($k\pm\frac{1}{2}$); the k = 32 shell is partly outside the 64$^3$ grid and omitted. "
        "Energy and line density are still growing, so the window mean is not a stationary average.",
        fontsize=8.5, color=INK2)

    for ext in ("png", "pdf"):
        fig.savefig(out / f"energy_spectrum.{ext}", dpi=180)
    plt.close(fig)

    header = "k,mean_E,min_E,max_E,line_asymptote,mean_E_over_line_asymptote"
    np.savetxt(out / "late_time_spectrum.csv",
               np.column_stack([kk, E_mean, E_lo, E_hi, E_line_mean, E_mean / E_line_mean]),
               delimiter=",", header=header, comments="", fmt="%.10g")
    np.savetxt(out / "compensated_spectra.csv",
               np.column_stack([np.repeat(st, len(kk)), np.repeat(steps, len(kk)),
                                np.tile(kk, len(st)), E.ravel(), np.repeat(lam, len(kk)),
                                ratio.ravel()]),
               delimiter=",", header="time,step,k,E,line_density,E_over_line_asymptote",
               comments="", fmt="%.10g")
    summary = {
        "source_runs": [str(r) for r in runs],
        "saved_spectra": int(len(st)), "plotted_shells": [1, KMAX_PLOT],
        "late_window": list(WINDOW), "spectra_in_window": int(in_win.sum()),
        "mean_line_density_in_window": float(lam_mean),
        "intervortex_wavenumber_2pi_over_ell": float(k_ell),
        "t0_ratio_k_ge_8": {"min": float(r0.min()), "max": float(r0.max()), "mean": float(r0.mean())},
        "final_ratio": {f"k={int(x)}": float(rmid[int(x) - 1]) for x in (1, 4, 8, 16, KMAX_PLOT)},
        "binning": "label k collects k-1/2 <= |k| < k+1/2 (VortexPasta 0.34.19 Diagnostics/spectra.jl)",
        "asymptote": "E_line(k) = Gamma^2 * Lambda / (4*pi*k), Lambda = vortex_length / V",
    }
    (out / "energy_spectrum_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({key: summary[key] for key in
                      ("spectra_in_window", "mean_line_density_in_window",
                       "intervortex_wavenumber_2pi_over_ell", "t0_ratio_k_ge_8", "final_ratio")}, indent=1))
    print("Wrote", out)


if __name__ == "__main__":
    main()
