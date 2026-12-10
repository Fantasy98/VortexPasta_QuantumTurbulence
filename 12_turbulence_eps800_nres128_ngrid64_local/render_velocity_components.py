#!/usr/bin/env python3
"""Render the signed x/y/z components of saved vs in three matching panels.

Uses the stored vector components without subtracting a mean or taking their
magnitudes. A common symmetric colour scale is fixed across panels and times.
"""
import argparse
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET

from render_snapshots import draw_snapshot, read_snapshot
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import TwoSlopeNorm
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", type=Path, help="Combined vortex_tangle.pvd")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--dpi", type=int, default=150)
    parser.add_argument("--vmax", type=float,
                        help="Symmetric colour limit; default: pooled 99th percentile of absolute components")
    args = parser.parse_args()
    if not 72 <= args.dpi <= 300:
        parser.error("--dpi must be between 72 and 300")
    if args.vmax is not None and (not math.isfinite(args.vmax) or args.vmax <= 0):
        parser.error("--vmax must be finite and positive")
    series = args.series.resolve()
    entries = sorted(ET.parse(series).findall("./Collection/DataSet"),
                     key=lambda entry: float(entry.get("timestep")))
    if not entries or len({entry.get("timestep") for entry in entries}) != len(entries):
        parser.error("The series must have snapshots with unique times")
    out = (args.output or series.parent / "signed_velocity_components").resolve()
    out.mkdir(parents=True, exist_ok=True)
    frames = []
    for entry in entries:
        source = series.parent / entry.get("file")
        frame = read_snapshot(source, with_velocity=True)
        frame.update(source=entry.get("file"), time=float(entry.get("timestep")),
                     step=int(source.stem.split("_")[-1]))
        frames.append(frame)
    point_values = np.concatenate([frame["point_velocity"] for frame in frames])
    vmax = args.vmax if args.vmax is not None else float(np.percentile(np.abs(point_values), 99))
    vmax = vmax if vmax > 0 else 1.0
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    cmap = "RdBu_r"  # blue negative, white zero, red positive
    scalar = ScalarMappable(norm=norm, cmap=cmap)
    records = []
    for index, frame in enumerate(frames):
        fig = plt.figure(figsize=(19.2, 10.8), facecolor="white")
        fig.suptitle(f"Signed superfluid velocity at t = {frame['time']:.5f}",
                     fontsize=24, y=0.965)
        fig.text(0.5, 0.915, f"Step {frame['step']}  |  Saved velocity components along the filaments",
                 ha="center", fontsize=14, color="0.3")
        for component, axis_name in enumerate("xyz"):
            ax = fig.add_subplot(1, 3, component + 1, projection="3d")
            ax.set_facecolor("#f4f5f7")
            draw_snapshot(ax, frame, norm, values=frame["segment_velocity"][:, component], cmap=cmap)
            ax.set_title(r"$v_{s," + axis_name + r"}$", fontsize=24, pad=8)
        fig.subplots_adjust(left=0.01, right=0.99, bottom=0.19, top=0.835, wspace=0.015)
        colour_axis = fig.add_axes([0.30, 0.105, 0.40, 0.023])
        cbar = fig.colorbar(scalar, cax=colour_axis, orientation="horizontal", extend="both")
        cbar.set_label("Signed velocity component (simulation units)", fontsize=13)
        cbar.ax.tick_params(labelsize=12)
        fig.text(0.5, 0.026,
                 f"Blue: negative   |   White: zero   |   Red: positive     "
                 f"Fixed scale: -{vmax:.1f} to +{vmax:.1f}; values beyond the limits saturate.",
                 ha="center", fontsize=12, color="0.35")
        filename = f"snapshot_{index:02d}_step_{frame['step']:05d}.png"
        fig.savefig(out / filename, dpi=args.dpi)
        plt.close(fig)
        records.append({"index": index, "time": frame["time"], "step": frame["step"],
                        "source": frame["source"], "figure": filename,
                        "saved_points": frame["points"], "line_pieces": frame["line_pieces"]})
        print(f"Rendered signed components {index + 1}/{len(frames)}: {filename}", flush=True)
    manifest = {
        "source_series": str(series), "field": "vs", "quantity": "signed_components",
        "components": ["x", "y", "z"], "layout": "three panels, x/y/z from left to right",
        "component_transform": "none; signed saved components, no mean subtraction or magnitude",
        "line_colour_sampling": "arithmetic mean of the signed component at segment endpoints",
        "colour_range": [-vmax, vmax], "colour_centre": 0, "colormap": cmap,
        "upper_limit": "explicit --vmax" if args.vmax is not None else
                       "99th percentile of absolute component values pooled across all times and components",
        "point_component_extrema": {"min": point_values.min(axis=0).tolist(),
                                    "max": point_values.max(axis=0).tolist()},
        "saturated_point_component_fraction": float(np.mean(np.abs(point_values) > vmax)),
        "camera": {"elevation": 23, "azimuth": -55}, "domain": [0, 2 * math.pi],
        "dpi": args.dpi, "size_pixels": [round(19.2 * args.dpi), round(10.8 * args.dpi)],
        "snapshots": records,
    }
    (out / "figures.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Signed component figures: {out}\nShared colour limits: {-vmax:g}, {vmax:g}")


if __name__ == "__main__":
    main()
