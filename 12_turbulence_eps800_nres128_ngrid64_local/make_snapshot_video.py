#!/usr/bin/env python3
"""Encode the chronological PNG snapshots in figures.json as an MP4.

Uses ffmpeg/ffprobe and existing rendered figures only; never runs the simulation.
"""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess

from PIL import Image


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="figures.json from render_snapshots.py")
    parser.add_argument("--output", type=Path, help="Default: vortex_tangle_all_snapshots.mp4 beside figures.json")
    parser.add_argument("--seconds-per-snapshot", type=float, default=1.0)
    args = parser.parse_args()
    fps = 30
    hold = args.seconds_per_snapshot
    if not math.isfinite(hold) or hold <= 0 or not math.isclose(hold * fps, round(hold * fps)):
        parser.error("--seconds-per-snapshot must be positive and a multiple of 1/30 second")

    manifest_path = args.manifest.resolve()
    figures = json.loads(manifest_path.read_text())
    frames = sorted(figures["snapshots"], key=lambda frame: frame["time"])
    if not frames or len({frame["time"] for frame in frames}) != len(frames):
        parser.error("The manifest must contain snapshots with unique times")
    dimensions = None
    lines = ["ffconcat version 1.0"]
    for frame in frames:
        name = frame["figure"]
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
            parser.error("Figure names must be simple filenames beside the manifest")
        with Image.open(manifest_path.parent / name) as im:
            if dimensions is None:
                dimensions = im.size
            if im.size != dimensions:
                parser.error("All figures must have the same dimensions")
            im.verify()
        # Build a one-second source timeline, then scale timestamps in the filter.
        # This avoids rounding fractional holds to the PNG demuxer's time base.
        lines.extend([f"file '{name}'", "duration 1.0"])
    # The extra final entry makes the demuxer honour the last image's duration.
    lines.append(f"file '{frames[-1]['figure']}'")
    output = (args.output or manifest_path.parent / "vortex_tangle_all_snapshots.mp4").resolve()
    if output.exists():
        parser.error(f"Video already exists: {output}; choose another --output")
    if output.suffix.lower() != ".mp4":
        parser.error("--output must have an .mp4 extension")
    output.parent.mkdir(parents=True, exist_ok=True)
    # Store the playlist beside its validated source PNG filenames.
    playlist = manifest_path.parent / (output.stem + ".ffconcat")
    playlist.write_text("\n".join(lines) + "\n")
    height = 1080
    width = 2 * round(dimensions[0] / dimensions[1] * height / 2)
    duration = len(frames) * hold
    command = [
        "ffmpeg", "-hide_banner", "-loglevel", "warning", "-nostdin", "-n",
        "-f", "concat", "-safe", "1", "-i", playlist.name,
        "-vf", f"settb=AVTB,setpts={hold:.17g}*PTS,scale={width}:{height}:flags=lanczos,setsar=1,fps={fps}",
        "-t", f"{duration:.12g}", "-an", "-c:v", "libx264", "-threads", "4",
        "-preset", "medium", "-tune", "stillimage", "-crf", "17",
        "-pix_fmt", "yuv420p", "-movflags", "+faststart",
        "-metadata", "title=" + figures.get("title", f"Vortex tangle evolution: all {len(frames)} snapshots"),
        "-metadata", "comment=" + figures.get("description", f"Saved simulation snapshots, t={frames[0]['time']:g} to {frames[-1]['time']:g}; fixed camera and colour scale; no temporal interpolation."),
        str(output),
    ]
    subprocess.run(command, cwd=manifest_path.parent, check=True)
    probe = json.loads(subprocess.check_output([
        "ffprobe", "-v", "error", "-count_frames", "-select_streams", "v:0",
        "-show_entries", "stream=codec_name,width,height,pix_fmt,avg_frame_rate,nb_read_frames:format=duration,size",
        "-of", "json", str(output),
    ], text=True))
    stream = probe["streams"][0]
    assert stream["codec_name"] == "h264" and stream["pix_fmt"] == "yuv420p"
    assert (stream["width"], stream["height"]) == (width, height)
    assert stream["avg_frame_rate"] == f"{fps}/1"
    assert int(stream["nb_read_frames"]) == len(frames) * round(hold * fps)
    assert abs(float(probe["format"]["duration"]) - duration) < 0.002
    record = {
        "source_figures": str(manifest_path), "video": str(output),
        "field": figures.get("field"), "quantity": figures.get("quantity"),
        "components": figures.get("components"), "colormap": figures.get("colormap", "viridis"),
        "duration_seconds": duration, "seconds_per_snapshot": hold,
        "frames_per_second": fps, "size_pixels": [width, height],
        "codec": "H.264", "pixel_format": "yuv420p", "temporal_interpolation": False,
        "colour_range": figures.get("colour_range"), "camera": figures.get("camera"),
        "snapshots": [dict(video_time_seconds=index * hold, simulation_time=frame["time"],
                           step=frame["step"], figure=frame["figure"])
                      for index, frame in enumerate(frames)],
        "command": command, "command_working_directory": str(manifest_path.parent),
        "validation": probe,
    }
    output.with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"Video: {output}\nVerified: {len(frames)} snapshots, {duration:g} seconds, {width} x {height} pixels.")


if __name__ == "__main__":
    main()
