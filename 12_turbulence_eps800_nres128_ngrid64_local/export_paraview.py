#!/usr/bin/env python3
"""Export saved VortexPasta checkpoints to VTP/PVD for older ParaView versions.

Uses Python's standard library and the existing Julia project. Does not run the
simulation or reconstruct a volume field. Preserves saved periodic line breaks.
"""
import argparse
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET


PROJECT = Path(__file__).resolve().parent
EXPORT_JULIA = r'''
using VortexPasta
const H5 = VortexPasta.FilamentIO.HDF5
xml(s) = replace(string(s), '&' => "&amp;", '"' => "&quot;", '<' => "&lt;", '>' => "&gt;")

function array_xml(io, name, data; components = 1)
    vtk_type = eltype(data) <: Integer ? "Int64" : "Float64"
    println(io, "<DataArray type=\"", vtk_type, "\" Name=\"", xml(name),
        "\" NumberOfComponents=\"", components, "\" format=\"ascii\">")
    join(io, vec(data), ' ')
    println(io, "\n</DataArray>")
end

outdir = ARGS[1]
for i in 2:2:length(ARGS)
    filename, time_text = ARGS[i], ARGS[i+1]
    output = joinpath(outdir, splitext(basename(filename))[1] * ".vtp")
    H5.h5open(filename, "r") do f
        g = f["VTKHDF"]
        @assert read(H5.attributes(g)["Type"]) == "PolyData"
        points = read(g["Points"])
        offsets = read(g["Lines/Offsets"])
        connectivity = read(g["Lines/Connectivity"])
        np = size(points, 2)
        nc = length(offsets) - 1
        @assert size(points, 1) == 3
        @assert first(offsets) == 0 && last(offsets) == length(connectivity)
        @assert all(x -> 0 <= x < np, connectivity)
        open(output, "w") do io
            println(io, "<?xml version=\"1.0\"?>")
            println(io, "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\"><PolyData>")
            println(io, "<FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">", time_text, "</DataArray></FieldData>")
            println(io, "<Piece NumberOfPoints=\"", np, "\" NumberOfVerts=\"0\" NumberOfLines=\"", nc, "\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">")
            println(io, "<PointData Vectors=\"vs\">")
            for name in keys(g["PointData"])
                data = read(g["PointData/" * name])
                components = ndims(data) == 1 ? 1 : size(data, 1)
                @assert length(data) == np * components
                array_xml(io, name, data; components)
            end
            println(io, "</PointData><CellData Scalars=\"FilamentIds\">")
            for name in keys(g["CellData"])
                data = read(g["CellData/" * name])
                @assert length(data) == nc
                array_xml(io, name, data)
            end
            println(io, "</CellData><Points>")
            array_xml(io, "Points", points; components = 3)
            println(io, "</Points><Lines>")
            array_xml(io, "connectivity", connectivity)
            array_xml(io, "offsets", offsets[2:end])
            println(io, "</Lines></Piece></PolyData></VTKFile>")
        end
        println(basename(output), ": ", np, " points, ", nc, " line pieces, t=", time_text)
    end
end
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", type=Path, help="simulation_run1.vtkhdf.series")
    parser.add_argument("--output", type=Path, help="Default: run directory / visualization")
    parser.add_argument("--julia", default="julia")
    args = parser.parse_args()
    series = args.series.resolve()
    entries = sorted(json.loads(series.read_text())["files"], key=lambda e: e["time"])
    if not entries:
        parser.error("The series contains no checkpoints.")
    sources = [series.parent / e["name"] for e in entries]
    outdir = (args.output or series.parent.parent / "visualization").resolve()
    for source in sources:
        if not source.is_file():
            parser.error(f"Missing checkpoint: {source}")
        if (outdir / (source.stem + ".vtp")).exists():
            parser.error(f"Visualization already exists in {outdir}; choose a new --output directory.")
    outdir.mkdir(parents=True, exist_ok=True)
    command = [args.julia, "--startup-file=no", "--compiled-modules=existing",
               f"--project={PROJECT}", "--threads=1", "-e", EXPORT_JULIA, str(outdir)]
    for source, entry in zip(sources, entries):
        command.extend([str(source), str(entry["time"])])
    subprocess.run(command, check=True)
    root = ET.Element("VTKFile", type="Collection", version="0.1", byte_order="LittleEndian")
    collection = ET.SubElement(root, "Collection")
    for source, entry in zip(sources, entries):
        ET.SubElement(collection, "DataSet", timestep=str(entry["time"]), group="", part="0",
                      file=source.stem + ".vtp")
    ET.indent(root)
    target = outdir / "vortex_tangle.pvd"
    ET.ElementTree(root).write(target, encoding="utf-8", xml_declaration=True)
    print(f"Open in ParaView: {target}")


if __name__ == "__main__":
    main()
