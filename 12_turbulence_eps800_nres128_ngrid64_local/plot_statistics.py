#!/usr/bin/env python3
"""Plot saved diagnostics for the local Nres=128/Ngrid=64 case; no simulation.

Combines consecutive runs, respects adaptive time sampling, and produces PNGs,
a PDF report, CSV data, and animation frames at the geometry-checkpoint times.
"""
import argparse
import json
import os
from pathlib import Path
import re
import tempfile

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="vfm-statistics-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm, SymLogNorm
import numpy as np

VOLUME = (2 * np.pi) ** 3
DELTA = 2 * np.pi / 128
TRAP = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
BLUE, RED, GREEN, GOLD = "#256ea3", "#b43e3e", "#22866c", "#ba7b21"
FIELDS = ["time", "timestep", "energy", "vortex_length", "helicity",
          "injection_forcing", "dissipation", "transfer_smallscale",
          "number_of_points", "number_of_filaments", "deltat",
          "reconnection_rate", "reconnection_passes_per_timestep"]


def average(t, y, a, b):
    """Trapezoidal time mean with interpolated window endpoints."""
    assert t[0] <= a < b <= t[-1]
    grid = np.r_[a, t[(t > a) & (t < b)], b]
    values = (np.interp(grid, t, y) if y.ndim == 1 else
              np.column_stack([np.interp(grid, t, column) for column in y.T]))
    return TRAP(values, grid, axis=0) / (b - a)


def load(runs):
    chunks = {field: [] for field in FIELDS}
    accumulated, lengths, spectra, checkpoints, spans = [], [], [], [], []
    k = None
    for run in runs:
        source = (run / "run_eps800_nres128_ngrid64.jl").read_text()
        assert re.search(r"Nres\s*=\s*128\b", source)
        assert re.search(r"Ngrid\s*=\s*64\b", source)
        assert "Ls = (2π, 2π, 2π)" in source
        values = {field: np.loadtxt(run / "stats" / (field + ".dat"), ndmin=1) for field in FIELDS}
        assert all(len(v) == len(values["time"]) and np.isfinite(v).all() for v in values.values())
        assert np.all(np.diff(values["time"]) > 0)
        for field in FIELDS:
            chunks[field].append(values[field])
        spans.append([float(values["time"][0]), float(values["time"][-1])])
        accumulated.append(np.loadtxt(run / "stats/accumulated_stats.dat", ndmin=2))
        lengths.append(np.loadtxt(run / "stats/integral_lengthscale.dat", ndmin=2))
        for file in (run / "stats/spectra").glob("energy_spectrum_*.dat"):
            with file.open() as stream:
                match = re.fullmatch(r"# nstep = (\d+), t = (\S+)\s*", stream.readline())
            assert match, file
            values = np.loadtxt(file)
            assert values.shape == (33, 3) and np.isfinite(values).all()
            if k is None:
                k = values[:, 0]
            assert np.array_equal(k, values[:, 0]) and np.all(values[:, 1] >= 0)
            spectra.append((float(match[2]), int(match[1]), values[:, 1], values[:, 2], str(file)))
        series_files = list((run / "checkpoints").glob("*.series"))
        assert len(series_files) == 1
        for entry in json.loads(series_files[0].read_text())["files"]:
            checkpoints.append((entry["time"], int(Path(entry["name"]).stem.split("_")[-1])))
    data = {field: np.concatenate(values) for field, values in chunks.items()}
    assert np.all(np.diff(data["time"]) > 0), "Runs overlap or are out of order"
    assert np.all(np.diff(data["timestep"]) == 1), "Missing or overlapping steps"
    accumulated = np.concatenate(accumulated)
    assert np.array_equal(accumulated[:, 0], data["timestep"])
    assert np.array_equal(accumulated[:, 1], data["time"])
    assert np.all(np.diff(accumulated[:, 2:], axis=0) >= -1e-12)
    spectra.sort(key=lambda row: row[0])
    st = np.array([row[0] for row in spectra])
    steps = np.array([row[1] for row in spectra])
    ek = np.stack([row[2] for row in spectra])
    hk = np.stack([row[3] for row in spectra])
    assert np.all(np.diff(st) > 0) and np.array_equal(k, np.arange(33))
    lengths = np.concatenate(lengths)
    assert np.array_equal(lengths[:, 0], steps) and np.allclose(lengths[:, 1], st, atol=1e-14, rtol=0)
    positions = np.searchsorted(data["timestep"], steps)
    assert np.array_equal(data["timestep"][positions], steps)
    assert np.allclose(data["time"][positions], st, atol=1e-14, rtol=0)
    lookup = {int(step): i for i, step in enumerate(steps)}
    checkpoint_indices = []
    for time, step in sorted(checkpoints):
        index = lookup[step]
        assert abs(st[index] - time) < 1e-14
        checkpoint_indices.append(index)
    assert len(set(checkpoint_indices)) == len(checkpoint_indices)
    data["line_density"] = data["vortex_length"] / VOLUME
    data["intervortex_spacing"] = np.sqrt(VOLUME / data["vortex_length"])
    data["helicity_density"] = data["helicity"] / VOLUME
    data["actual_dt"] = np.r_[0, np.diff(data["time"])]
    return data, accumulated, lengths, st, steps, k, ek, hk, checkpoint_indices, spans


def time_axis(ax, end, joins):
    ax.set_xlim(0, end)
    ax.set_xlabel("Simulation time")
    for join in joins:
        ax.axvline(join, color="0.65", lw=0.8, ls=":", zorder=0)


def spectral_axis(ax, ylabel, log_y=True):
    ax.set_xscale("log")
    if log_y:
        ax.set_yscale("log")
    ax.set_xlim(1, 32)
    ax.set_xticks([1, 2, 4, 8, 16, 32], labels=[1, 2, 4, 8, 16, 32])
    ax.set_xlabel(r"Wavenumber $k$ (saved shell labels)")
    ax.set_ylabel(ylabel)
    ax.axvspan(1, 2.5, color=GOLD, alpha=0.10, zorder=0)


def save_figure(fig, name, out, pdf):
    fig.savefig(out / (name + ".png"), dpi=180)
    pdf.savefig(fig)
    plt.close(fig)
    print("Saved", name, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path, help="Consecutive run directories, earliest first")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--skip-animation", action="store_true", help="Only regenerate the report, PNGs and CSV data")
    args = parser.parse_args()
    runs = [p.resolve() for p in args.runs]
    out = (args.output or runs[-1] / "visualization/statistics").resolve()
    out.mkdir(parents=True, exist_ok=True)
    data, accum, lengths, st, steps, k, ek, hk, video_indices, spans = load(runs)
    t, energy, density = data["time"], data["energy"], data["line_density"]
    end, joins = float(t[-1]), [span[1] for span in spans[:-1]]
    assert end == 0.2, "This report's comparison windows are configured for t=0.2"
    edges = np.linspace(0, end, 51)
    centres = (edges[:-1] + edges[1:]) / 2
    means = {field: np.array([average(t, data[field], a, b) for a, b in zip(edges[:-1], edges[1:])])
             for field in ["energy", "line_density", "injection_forcing", "dissipation", "transfer_smallscale"]}
    growth = np.diff(np.interp(edges, t, energy)) / np.diff(edges)
    residual = means["injection_forcing"] - means["dissipation"] - growth
    rate = np.diff(np.interp(edges, t, accum[:, 4])) / np.diff(edges)
    e_saved = ek.sum(axis=1) * (k[1] - k[0])
    h_saved = hk.sum(axis=1) * (k[1] - k[0]) / VOLUME
    h_density = hk / VOLUME
    selected = [int(np.argmin(abs(st - x))) for x in [0, .032, .08, .12, .16, .2]]
    windows = [(.12, .16), (.16, .18), (.18, .2)]
    window_ek = [average(st, ek, a, b) for a, b in windows]
    window_hk = [average(st, h_density, a, b) for a, b in windows]
    colours = plt.get_cmap("viridis")(np.linspace(.08, .85, len(selected)))
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 12, "axes.labelsize": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": .16, "legend.frameon": False,
                         "figure.facecolor": "white", "savefig.facecolor": "white"})
    report_pdf = out / "spectra_and_statistics.pdf"
    with PdfPages(report_pdf) as pdf:
        fig, axes = plt.subplots(2, 3, figsize=(14, 8.5), layout="constrained")
        fig.suptitle("Turbulence diagnostics | all three runs, t = 0 to 0.2", fontsize=18)
        for ax, field, title, label in [
            (axes[0, 0], "energy", "Kinetic energy", r"$E$ per unit mass"),
            (axes[0, 1], "line_density", "Vortex-line density", r"$L_v / V$"),
            (axes[0, 2], "helicity_density", "Signed helicity density", r"$H / V$"),
            (axes[1, 1], "number_of_points", "Filament discretisation", "Number of nodes"),
            (axes[1, 2], "number_of_filaments", "Connected filaments", "Number of filaments"),
        ]:
            ax.plot(t, data[field], color=BLUE, lw=1.2)
            ax.set_title(title); ax.set_ylabel(label)
        axes[0, 2].axhline(0, color="0.4", lw=.8)
        ax = axes[1, 0]
        ax.plot(st, lengths[:, 2], label=r"Integral scale $L_{int}$", color=BLUE)
        ax.plot(t, data["intervortex_spacing"], label=r"Intervortex spacing $\ell$", color=GREEN)
        ax.axhline(DELTA, color=GOLD, ls="--", label=r"Nominal line spacing $2\pi/128$")
        ax.set_yscale("log"); ax.set_ylabel("Length (simulation units)")
        ax.set_title("Flow and discretisation scales")
        ax.legend(fontsize=8, frameon=True, facecolor="white", edgecolor="none", framealpha=1)
        for ax in axes.flat:
            time_axis(ax, end, joins)
        fig.supxlabel("Dotted lines mark restarts. All plotted values are in simulation units.", fontsize=10)
        save_figure(fig, "statistics_overview", out, pdf)

        fig, axes = plt.subplots(2, 2, figsize=(13, 9), layout="constrained")
        fig.suptitle("Energy spectra | evolution and saved spectral range", fontsize=18)
        for index, colour in zip(selected, colours):
            axes[0, 0].plot(k[1:], ek[index, 1:], color=colour, label=f"t = {st[index]:.3f}")
        spectral_axis(axes[0, 0], r"$E(k)$")
        axes[0, 0].set_title("Selected saved times"); axes[0, 0].legend(fontsize=9, ncol=2)
        for values, window, colour in zip(window_ek, windows, [BLUE, GREEN, RED]):
            axes[0, 1].plot(k[1:], values[1:], color=colour, label=f"{window[0]:.2f}–{window[1]:.2f}")
        x = np.linspace(3, 12, 50)
        axes[0, 1].plot(x, window_ek[-1][4] * (x / 4) ** (-5/3), "--", color="0.25", label=r"$k^{-5/3}$ guide")
        x = np.linspace(12, 30, 50)
        axes[0, 1].plot(x, window_ek[-1][20] * (x / 20) ** (-1), ":", color="0.25", label=r"$k^{-1}$ guide")
        spectral_axis(axes[0, 1], r"Time-averaged $E(k)$")
        axes[0, 1].set_title("Time-weighted windows; slopes are guides only")
        axes[0, 1].legend(fontsize=9, ncol=2)
        ax = axes[1, 0]
        image = ax.pcolormesh(k[1:], st, ek[:, 1:], shading="nearest", cmap="viridis",
                              norm=LogNorm(vmin=ek[:, 1:].min(), vmax=ek[:, 1:].max()), rasterized=True)
        ax.set_xscale("log"); ax.set_xlim(1, 32); ax.set_ylim(0, end)
        ax.set_xlabel(r"Wavenumber $k$"); ax.set_ylabel("Simulation time")
        ax.set_title("All 401 saved spectra")
        fig.colorbar(image, ax=ax, label=r"$E(k)$ (log colour scale)")
        ax = axes[1, 1]
        ax.plot(t, energy, color=BLUE, label="Full filament energy")
        ax.plot(st, e_saved, color=GREEN, label=r"Sum of saved bins: $\sum E(k)\Delta k$")
        ax.plot(st, ek[:, 1:3].sum(axis=1), color=GOLD, label="Saved bins k = 1, 2")
        ax.set_ylabel("Energy per unit mass"); ax.set_title("Saved spectral energy is a partial sum")
        time_axis(ax, end, joins); ax.legend(fontsize=9)
        fig.supxlabel("Saved bins end at k = 32. Orange shading marks the forcing range. Reference slopes are not fitted inertial ranges.", fontsize=10)
        save_figure(fig, "energy_spectra", out, pdf)

        fig, axes = plt.subplots(2, 2, figsize=(13, 9), layout="constrained")
        fig.suptitle("Signed helicity spectra | normalised by domain volume", fontsize=18)
        for index, colour in zip(selected, colours):
            axes[0, 0].plot(k[1:], h_density[index, 1:], color=colour, label=f"t = {st[index]:.3f}")
        for values, window, colour in zip(window_hk, windows, [BLUE, GREEN, RED]):
            axes[1, 0].plot(k[1:], values[1:], color=colour, label=f"{window[0]:.2f}–{window[1]:.2f}")
        for ax in [axes[0, 0], axes[1, 0]]:
            spectral_axis(ax, r"$H(k)/V$", log_y=False)
            ax.set_yscale("symlog", linthresh=.1)
            ax.axhline(0, color="0.4", lw=.8); ax.legend(fontsize=9, ncol=2)
        axes[0, 0].set_title("Selected times; signed symmetric-log y axis")
        axes[1, 0].set_title("Time-weighted windows; sign preserved")
        ax = axes[0, 1]
        hmax = float(np.max(np.abs(h_density[:, 1:])))
        image = ax.pcolormesh(k[1:], st, h_density[:, 1:], shading="nearest", cmap="RdBu_r",
                              norm=SymLogNorm(linthresh=.1, vmin=-hmax, vmax=hmax), rasterized=True)
        ax.set_xscale("log"); ax.set_xlim(1, 32); ax.set_ylim(0, end)
        ax.set_xlabel(r"Wavenumber $k$"); ax.set_ylabel("Simulation time")
        ax.set_title("Blue negative / white zero / red positive")
        fig.colorbar(image, ax=ax, label=r"$H(k)/V$ (symmetric-log colours)")
        ax = axes[1, 1]
        ax.plot(t, data["helicity_density"], color=BLUE, lw=1, label="Full filament helicity / V")
        ax.plot(st, h_saved, color=RED, lw=1, label="Sum of saved helicity bins / V")
        ax.axhline(0, color="0.4", lw=.8); ax.set_ylabel(r"$H/V$")
        ax.set_title("Full and Fourier-truncated helicity"); ax.legend(fontsize=9)
        time_axis(ax, end, joins)
        fig.supxlabel("Stored H(k) is volume-integrated; these panels divide by V = (2π)³. Symmetric-log scales preserve the sign.", fontsize=10)
        save_figure(fig, "helicity_spectra", out, pdf)

        fig, axes = plt.subplots(2, 2, figsize=(13, 9), layout="constrained")
        fig.suptitle("Energy injection, growth and balance diagnostics", fontsize=18)
        ax = axes[0, 0]
        ax.plot(t, data["injection_forcing"], color="0.7", alpha=.5, lw=.65, label="Instantaneous injection")
        ax.plot(centres, means["injection_forcing"], color=BLUE, lw=2, label="Time-weighted injection")
        ax.axhline(800, color=GOLD, ls="--", label="Forcing parameter: 800")
        ax.plot(t, data["dissipation"], color=RED, ls=":", label="Explicit dissipation: zero")
        ax.set_title("Measured injection and forcing parameter"); ax.set_ylabel("Energy rate")
        ax.legend(fontsize=9)
        ax = axes[0, 1]
        ax.plot(centres, means["injection_forcing"], color=BLUE, label=r"$\langle\epsilon_{in}\rangle$")
        ax.plot(centres, growth, color=GREEN, label=r"$\Delta E/\Delta t$")
        ax.plot(centres, residual, color=RED, label="Budget residual")
        ax.axhline(0, color="0.4", lw=.8); ax.set_ylabel("Energy rate")
        ax.set_title("Fixed-time windows: width 0.004"); ax.legend(fontsize=9)
        ax = axes[1, 0]
        net = data["injection_forcing"] - data["dissipation"]
        integrated = np.r_[0, np.cumsum((net[1:] + net[:-1]) * np.diff(t) / 2)]
        ax.plot(t, integrated, color=BLUE, label="Integrated injection − explicit dissipation")
        ax.plot(t, energy - energy[0], color=GREEN, label="Measured energy increase")
        ax.plot(t, integrated - (energy - energy[0]), color=RED, label="Integrated budget residual")
        ax.set_title("Accumulated energy balance"); ax.set_ylabel("Energy per unit mass")
        ax.legend(fontsize=8)
        ax = axes[1, 1]
        ax.plot(t, data["transfer_smallscale"], color="0.7", lw=.6, label="Instantaneous estimate")
        ax.plot(centres, means["transfer_smallscale"], color=BLUE, lw=1.8, label="Time-weighted estimate")
        ax.axhline(0, color="0.4", lw=.8); ax.set_title("Non-local to local transfer estimate")
        ax.set_ylabel(r"Saved curvature-based $\epsilon_\infty$"); ax.legend(fontsize=9)
        for ax in axes.flat:
            time_axis(ax, end, joins)
        fig.supxlabel("Residual = injection − explicit dissipation − energy growth; it includes unrecorded losses and numerical/diagnostic errors.\nThe curvature estimate is not an independent dissipation term. No spectral energy flux was saved.", fontsize=10)
        save_figure(fig, "energy_balance", out, pdf)

        fig, axes = plt.subplots(2, 3, figsize=(14, 8.5), layout="constrained")
        fig.suptitle("Reconnections, removal and numerical resolution", fontsize=18)
        ax = axes[0, 0]
        ax.plot(t, accum[:, 4] / 1e6, color=BLUE); ax.set_ylabel("Reconnections (millions)")
        ax.set_title("Cumulative reconnection events")
        ax = axes[0, 1]
        ax.plot(centres, rate / 1e6, color=BLUE); ax.set_ylabel("Events / time (millions)")
        ax.set_title("Reconnection rate over 0.004-time windows")
        ax = axes[0, 2]
        ax.plot(t, accum[:, 5], color=BLUE, label="Reconnection length loss")
        ax.plot(t, accum[:, 3], color=RED, label="Length of removed filaments")
        ax.set_ylabel("Cumulative length"); ax.set_title("Recorded length losses (separate counters)")
        ax.legend(fontsize=8)
        ax = axes[1, 0]
        ax.semilogy(t[1:], np.diff(t), color=BLUE, lw=.55)
        ax.set_title("Actual step duration from saved times"); ax.set_ylabel(r"$t_n-t_{n-1}$")
        ax = axes[1, 1]
        ax.plot(t, data["intervortex_spacing"] / DELTA, color=BLUE)
        ax.set_title("Intervortex spacing / nominal line spacing")
        ax.set_ylabel(r"$\ell / (2\pi/128)$")
        ax = axes[1, 2]
        passes = data["reconnection_passes_per_timestep"][1:]
        ax.hist(passes, bins=np.arange(-.5, 11.5), weights=np.full(len(passes), 1/len(passes)), color=BLUE, rwidth=.82)
        ax.set_xlabel("Reconnection passes per timestep"); ax.set_ylabel("Fraction of timesteps")
        ax.set_xticks(range(0, 11, 2)); ax.set_title(f"{100*np.mean(passes == 10):.1f}% of steps used 10 passes")
        for ax in list(axes.flat)[:-1]:
            time_axis(ax, end, joins)
        fig.supxlabel("Counters remain cumulative across restarts. The spacing ratio is a resolution diagnostic, not a convergence certificate.", fontsize=10)
        save_figure(fig, "reconnections_and_resolution", out, pdf)

    # Machine-readable data and estimates. Preserve signed quantities and actual times.
    csv_fields = FIELDS + ["line_density", "intervortex_spacing", "helicity_density", "actual_dt"]
    np.savetxt(out / "combined_statistics.csv", np.column_stack([data[f] for f in csv_fields]),
               delimiter=",", header=",".join(csv_fields), comments="", fmt="%.17g")
    np.savetxt(out / "combined_spectra.csv",
               np.column_stack([np.repeat(st, len(k)), np.repeat(steps, len(k)), np.tile(k, len(st)),
                                ek.ravel(), hk.ravel(), h_density.ravel()]),
               delimiter=",", header="time,step,k,energy_spectrum,helicity_spectrum,helicity_spectrum_per_volume",
               comments="", fmt="%.17g")
    np.savetxt(out / "block_statistics.csv",
               np.column_stack([edges[:-1], edges[1:], means["energy"], means["line_density"],
                                means["injection_forcing"], means["dissipation"], growth, residual, rate]),
               delimiter=",", header="start,end,mean_energy,mean_line_density,mean_injection,mean_explicit_dissipation,energy_growth_rate,budget_residual,reconnection_rate",
               comments="", fmt="%.17g")
    np.savetxt(out / "length_scales.csv",
               np.column_stack([st, steps, lengths[:, 2], np.interp(st, t, data["intervortex_spacing"]),
                                lengths[:, 2] / np.sqrt(2 * np.interp(st, t, energy) / 3)]),
               delimiter=",", header="time,step,integral_length,intervortex_spacing,instantaneous_turnover_estimate",
               comments="", fmt="%.17g")
    a, b = .18, .2
    summary = {"source_runs": [str(run) for run in runs], "scalar_records": len(t),
               "saved_spectra": len(st), "geometry_checkpoint_frames": len(video_indices),
               "time_range": [float(t[0]), end], "saved_wavenumber_range": [float(k[0]), float(k[-1])],
               "domain_volume": VOLUME, "nominal_line_spacing": DELTA,
               "last_energy": float(energy[-1]), "last_line_density": float(density[-1]),
               "last_node_count": int(data["number_of_points"][-1]),
               "late_window": {"start": a, "end": b,
                   "energy_growth_percent": float(100*(energy[-1]/np.interp(a, t, energy)-1)),
                   "line_density_growth_percent": float(100*(density[-1]/np.interp(a, t, density)-1)),
                   "mean_energy": float(average(t, energy, a, b)),
                   "mean_line_density": float(average(t, density, a, b)),
                   "mean_injection": float(average(t, data["injection_forcing"], a, b)),
                   "mean_energy_growth_rate": float((energy[-1]-np.interp(a, t, energy))/(b-a))},
               "stationarity_note": "Energy and line density still increase over the final 0.02 time units; these figures do not establish statistical convergence.",
               "spectral_note": "Only stored bins k=0..32 are summed. Full filament energy includes contributions beyond these bins.",
               "sources": ["https://jipolanco.github.io/VortexPasta.jl/dev/modules/Diagnostics",
                           "https://jipolanco.github.io/VortexPasta.jl/dev/modules/Forcing"]}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Report: {report_pdf}", flush=True)
    if args.skip_animation:
        return

    # Animation: use exactly the 51 spectral records matching geometry checkpoints.
    frames_dir = out / "animation_frames"
    frames_dir.mkdir(exist_ok=True)
    records = []
    for index, j in enumerate(video_indices):
        fig, axes = plt.subplots(2, 2, figsize=(12.8, 7.2), layout="constrained")
        fig.suptitle(f"Spectra and statistics at t = {st[j]:.5f}  |  step {steps[j]}", fontsize=17)
        ax = axes[0, 0]
        ax.plot(k[1:], window_ek[-1][1:], color="0.7", ls="--", label="Mean over t=0.18–0.20")
        ax.plot(k[1:], ek[j, 1:], color=BLUE, lw=2, label="Current saved spectrum")
        spectral_axis(ax, r"$E(k)$")
        ax.set_ylim(ek[:, 1:].min() * .7, ek[:, 1:].max() * 1.5)
        ax.set_title("Energy spectrum"); ax.legend(fontsize=8)
        ax = axes[0, 1]
        values = h_density[j, 1:]
        ax.plot(k[1:], values, color="0.45", lw=.8)
        ax.scatter(k[1:], values, c=np.where(values < 0, BLUE, RED), s=14, zorder=3)
        spectral_axis(ax, r"$H(k)/V$", log_y=False)
        ax.set_yscale("symlog", linthresh=.1); ax.set_ylim(-hmax*1.4, hmax*1.4)
        ax.axhline(0, color="0.6", lw=.7)
        ax.set_title("Signed helicity spectrum: blue − / red +")
        for ax, values, label in [(axes[1, 0], energy, "Energy per unit mass"),
                                  (axes[1, 1], density, "Vortex-line density")]:
            ax.plot(t, values, color="0.8", lw=1)
            mask = t <= st[j]
            ax.plot(t[mask], values[mask], color=BLUE, lw=1.7)
            ax.plot(st[j], np.interp(st[j], t, values), "o", color=RED, ms=5)
            ax.axvline(st[j], color=RED, ls=":", lw=.8)
            ax.set_ylabel(label); time_axis(ax, end, joins)
            margin = .07 * np.ptp(values)
            ax.set_ylim(values.min()-margin, values.max()+margin)
        fig.supxlabel("Axes stay fixed. Spectra stop at k=32; slopes and energy flux are not inferred from this animation.", fontsize=9)
        filename = f"snapshot_{index:02d}_step_{steps[j]:05d}.png"
        fig.savefig(frames_dir / filename, dpi=150)
        plt.close(fig)
        records.append({"index": index, "time": float(st[j]), "step": int(steps[j]), "figure": filename})
        if (index+1) % 10 == 0 or index+1 == len(video_indices):
            print(f"Rendered spectrum animation {index+1}/{len(video_indices)}", flush=True)
    manifest = {"title": "Energy and helicity spectra with turbulence statistics",
                "description": "Saved spectra at geometry-checkpoint times; fixed axes; no temporal interpolation.",
                "field": "energy and helicity spectra; energy and vortex-line density",
                "quantity": "diagnostic_panels", "source_runs": [str(run) for run in runs],
                "colormap": {"energy_heatmap": "viridis", "signed_helicity": "RdBu_r"},
                "fixed_axes": True, "snapshots": records}
    (frames_dir / "figures.json").write_text(json.dumps(manifest, indent=2)+"\n")
    print(f"Animation manifest: {frames_dir / 'figures.json'}", flush=True)


if __name__ == "__main__":
    main()
