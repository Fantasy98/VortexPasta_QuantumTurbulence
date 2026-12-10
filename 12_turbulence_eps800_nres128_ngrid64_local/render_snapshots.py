#!/usr/bin/env python3
"""Render every saved VTP/PVD snapshot with a fixed camera and speed colour scale.

Reads the visualization copies only; does not run the simulation. Produces one
PNG per snapshot, an overview, a manifest, and a ZIP containing the figures.
"""
import argparse
import json
import math
import os
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET
import zipfile

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="vfm-mpl-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np


def read_snapshot(path, *, with_velocity=False):
    piece = ET.parse(path).find("./PolyData/Piece")
    if piece is None:
        raise ValueError(f"Missing PolyData/Piece in {path}")

    def array(section, name=None, dtype=float):
        arrays = piece.findall(section + "/DataArray")
        node = arrays[0] if name is None else next(a for a in arrays if a.get("Name") == name)
        if node.get("format") != "ascii":
            raise ValueError("This renderer expects the ASCII VTP files from export_paraview.py")
        return np.fromstring(node.text or "", sep=" ", dtype=dtype)

    points = array("Points").reshape(-1, 3)
    velocity = array("PointData", "vs").reshape(-1, 3)
    connectivity = array("Lines", "connectivity", np.int64)
    ends = array("Lines", "offsets", np.int64)
    starts = np.r_[0, ends[:-1]]
    assert points.shape == velocity.shape
    assert ends[-1] == len(connectivity)
    assert np.all(np.isfinite(points)) and np.all(np.isfinite(velocity))
    assert connectivity.min() >= 0 and connectivity.max() < len(points)
    # Connect consecutive nodes only within each saved periodic line piece.
    left = np.concatenate([connectivity[a:b-1] for a, b in zip(starts, ends) if b-a > 1])
    right = np.concatenate([connectivity[a+1:b] for a, b in zip(starts, ends) if b-a > 1])
    speed = np.linalg.norm(velocity, axis=1)
    frame = {
        "segments": np.stack([points[left], points[right]], axis=1),
        "segment_speed": (speed[left] + speed[right]) / 2,
        "point_speed": speed,
        "points": len(points),
        "line_pieces": len(ends),
    }
    if with_velocity:
        frame["point_velocity"] = velocity
        frame["segment_velocity"] = (velocity[left] + velocity[right]) / 2
    return frame


def draw_snapshot(ax, frame, norm, compact=False, *, values=None, cmap="viridis"):
    collection = Line3DCollection(
        frame["segments"], cmap=cmap, norm=norm,
        linewidths=0.25 if compact else 0.48, alpha=0.94,
    )
    collection.set_array(frame["segment_speed"] if values is None else values)
    ax.add_collection3d(collection)
    for setter in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
        setter(0, 2 * np.pi)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_ticks([0, np.pi, 2 * np.pi])
        axis.set_ticklabels(["0", r"$\pi$", r"$2\pi$"])
        axis.pane.fill = False
    # Avoid overlapping x=2pi and y=0 tick labels at the shared front corner.
    ax.yaxis.set_ticklabels(["", r"$\pi$", r"$2\pi$"])
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=23, azim=-55)
    ax.grid(False)
    ax.tick_params(labelsize=7 if compact else 10, pad=0 if compact else 2)
    for label, setter in zip("xyz", (ax.set_xlabel, ax.set_ylabel, ax.set_zlabel)):
        setter(label, fontsize=8 if compact else 11, labelpad=-3 if compact else 4)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", type=Path, help="vortex_tangle.pvd")
    parser.add_argument("--output", type=Path, help="Default: snapshot_figures beside the PVD")
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--vmax", type=float,
                        help="Fixed speed colour maximum, e.g. from an earlier figures.json")
    parser.add_argument("--frames-only", action="store_true",
                        help="Render PNGs and manifest only; skip the overview and ZIP for long videos")
    args = parser.parse_args()
    if not 72 <= args.dpi <= 600:
        parser.error("--dpi must be between 72 and 600")
    if args.vmax is not None and (not math.isfinite(args.vmax) or args.vmax <= 0):
        parser.error("--vmax must be finite and positive")

    series = args.series.resolve()
    entries = sorted(ET.parse(series).findall("./Collection/DataSet"),
                     key=lambda e: float(e.get("timestep")))
    if not entries:
        parser.error("The PVD contains no snapshots")
    outdir = (args.output or series.parent / "snapshot_figures").resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    frames = []
    for entry in entries:
        source = series.parent / entry.get("file")
        frame = read_snapshot(source)
        frame.update(source=entry.get("file"), time=float(entry.get("timestep")),
                     step=int(source.stem.split("_")[-1]))
        frames.append(frame)
    vmax = args.vmax if args.vmax is not None else float(
        np.percentile(np.concatenate([f["point_speed"] for f in frames]), 99))
    norm = Normalize(0, vmax if vmax > 0 else 1)
    scalar = ScalarMappable(norm=norm, cmap="viridis")
    upper_limit = ("explicit --vmax" if args.vmax is not None else
                   "99th percentile of saved point speeds across all snapshots")
    cap_note = (f"colours capped at |vs| = {vmax:.3f}." if args.vmax is not None else
                "colours capped at global 99th percentile.")
    note = "Fixed camera and scale; periodic line breaks preserved; " + cap_note

    columns = 2 if len(frames) == 4 else min(3, len(frames))
    rows = math.ceil(len(frames) / columns)
    overview_height = 4.45 * rows + 1.2
    overview = None
    if not args.frames_only:
        overview = plt.figure(figsize=(5 * columns + 0.8, overview_height), facecolor="white")
        # Keep title spacing in physical units for both short and long overviews.
        overview.suptitle("Vortex tangle evolution", fontsize=22, y=1 - 0.18 / overview_height)
        overview.text(0.46, 1 - 0.64 / overview_height,
                      "Colour: superfluid speed sampled along the filaments",
                      ha="center", va="top", fontsize=12, color="0.3")
        overview.subplots_adjust(left=0.01, right=0.89, bottom=0.055,
                                 top=1 - 1.25 / overview_height, wspace=0.00, hspace=0.08)
    records = []

    for index, frame in enumerate(frames):
        filename = f"snapshot_{index:02d}_step_{frame['step']:05d}.png"
        fig = plt.figure(figsize=(10.4, 8), facecolor="white")
        ax = fig.add_subplot(111, projection="3d")
        draw_snapshot(ax, frame, norm)
        fig.suptitle(f"Vortex tangle at t = {frame['time']:.5f}", x=0.46, y=0.97, fontsize=18)
        fig.text(0.46, 0.927, f"Superfluid speed along the filaments  |  step {frame['step']}", ha="center", fontsize=11, color="0.3")
        cbar = fig.colorbar(scalar, ax=ax, shrink=0.65, pad=0.03, extend="max")
        cbar.set_label(r"$|v_s|$ (simulation units)", fontsize=11)
        fig.text(0.5, 0.035, note, ha="center", fontsize=8.5, color="0.4")
        fig.subplots_adjust(left=0.015, right=0.93, bottom=0.08, top=0.89)
        fig.savefig(outdir / filename, dpi=args.dpi)
        plt.close(fig)

        if overview is not None:
            ax_overview = overview.add_subplot(rows, columns, index + 1, projection="3d")
            draw_snapshot(ax_overview, frame, norm, compact=True)
            ax_overview.set_title(f"t = {frame['time']:.5f}  |  step {frame['step']}", fontsize=11, pad=0)
        records.append({"index": index, "time": frame["time"], "step": frame["step"],
                        "source": frame["source"], "figure": filename,
                        "saved_points": frame["points"], "line_pieces": frame["line_pieces"]})
        print(f"Rendered {index + 1}/{len(frames)}: {filename}", flush=True)

    if overview is not None:
        colour_axis = overview.add_axes([0.925, 0.24, 0.014, 0.50])
        cbar = overview.colorbar(scalar, cax=colour_axis, extend="max")
        cbar.set_label(r"$|v_s|$ (simulation units)", fontsize=12)
        overview.text(0.5, 0.018, note, ha="center", fontsize=10, color="0.4")
        overview.savefig(outdir / "all_snapshots.png", dpi=args.dpi)
        plt.close(overview)
    manifest = {
        "source_series": str(series), "field": "vs", "quantity": "magnitude",
        "colour_range": [0, vmax], "upper_limit": upper_limit,
        "camera": {"elevation": 23, "azimuth": -55}, "domain": [0, 2 * math.pi],
        "dpi": args.dpi, "overview": None if args.frames_only else "all_snapshots.png", "snapshots": records,
    }
    (outdir / "figures.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if args.frames_only:
        print(f"Frames and manifest: {outdir}")
        return
    archive = outdir / "snapshot_figures.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as zip_file:
        for filename in [r["figure"] for r in records] + ["all_snapshots.png", "figures.json"]:
            zip_file.write(outdir / filename, arcname=filename)
    print(f"Overview: {outdir / 'all_snapshots.png'}\nArchive: {archive}")


if __name__ == "__main__":
    main()
