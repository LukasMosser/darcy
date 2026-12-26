"""Paired serial OPM Flow builds differing only in the tracer linear tolerance."""

import hashlib
import json
import runpy
import subprocess
import tempfile
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-flow-tracer-control")
image = modal.Image.from_dockerfile("bench/flow/Dockerfile").run_commands(
    "apt-get update && apt-get install -y --no-install-recommends libopm-simulators-dev g++ pkg-config"
)


def build(folder, tol):
    if tol not in ("1e-2", "1e-9"):
        raise ValueError("unrecognized tolerance")
    header = Path("/usr/include/opm/simulators/flow/GenericTracerModel_impl.hpp")
    original = header.read_text()
    pos = original.index("linearSolveBatchwise_(")
    if original[pos:].count("Scalar tolerance = 1e-2;") != 1:
        raise ValueError("unexpected OPM tracer solver defaults")
    src = original[:pos] + original[pos:].replace(
        "Scalar tolerance = 1e-2;", f"Scalar tolerance = {tol};", 1
    )
    invocation = "solver.apply(x[nrhs], b[nrhs], result);"
    start = src.rindex(invocation)
    src = (
        src[:start]
        + """
            auto defect = b[nrhs];
            """
        + invocation
        + """
            M.mmv(x[nrhs], defect);
            double sum = 0.;
            for (const auto& row : defect) sum += row[0];
            auto *file = std::fopen("residuals.tsv", "a");
            if (!file) throw std::runtime_error("cannot log tracer residuals");
            std::fprintf(file, "%.12g %zu %zu %.17g %d %d\\n", double(tolerance), nrhs,
                         M.N(), sum, int(result.iterations), int(result.converged));
            std::fclose(file);
"""
        + src[start + len(invocation) :]
    )
    (folder / "control.hpp").write_text(src)
    (folder / "control.cpp").write_text("""
#include <cstdio>
#include "control.hpp"
#include <opm/material/fluidsystems/BlackOilFluidSystem.hpp>
using Grid = Dune::CpGrid;
using View = Dune::GridView<Dune::DefaultLeafGridViewTraits<Grid>>;
using Map = Dune::MultipleCodimMultipleGeomTypeMapper<View>;
using Model = Opm::GenericTracerModel<Grid, View, Map, Opm::EcfvStencil<double,View,false,false>,
    Opm::BlackOilFluidSystem<double,Opm::BlackOilDefaultIndexTraits>,double>;
template bool Model::linearSolveBatchwise_(const Model::TracerMatrix&,
    std::vector<Model::TracerVector>&,std::vector<Model::TracerVector>&);
""")
    cmd = [
        "g++",
        "-std=c++20",
        "-O2",
        "-DNDEBUG",
        "-fPIC",
        "-shared",
        "control.cpp",
        "-o",
        "control.so",
        "-lopmsimulators",
        "-lopmgrid",
        "-lopmcommon",
        "-ldunecommon",
        "-lfmt",
    ]
    for module in ("grid", "istl", "common"):
        version = (
            subprocess.check_output(
                ["pkg-config", "--modversion", "dune-" + module], text=True
            )
            .strip()
            .split(".")
        )
        for key, value in zip(("MAJOR", "MINOR", "REVISION"), version):
            cmd.append(f"-DDUNE_{module.upper()}_VERSION_{key}={int(value)}")
    q = subprocess.run(
        cmd,
        check=False,
        cwd=folder,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if q.returncode:
        raise ValueError(q.stdout[-2200:])
    nm = lambda target: subprocess.check_output(
        ["nm", "-D", target], cwd=folder, text=True
    ).splitlines()

    def symbols(target):
        return {
            line.split()[-1] for line in nm(target) if "linearSolveBatchwise_" in line
        }

    if not symbols("control.so") == symbols("/usr/bin/flow") or not symbols(
        "control.so"
    ):
        raise ValueError("mismatched Flow template")
    return {
        "build": cmd,
        "installed_header_sha256": hashlib.sha256(header.read_bytes()).hexdigest(),
        "configured_header_sha256": hashlib.sha256(src.encode()).hexdigest(),
    }


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(6144, 6144),
    timeout=3600,
    retries=0,
    max_containers=2,
    single_use_containers=True,
)
def run(tol, files, options):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        build_info = build(root, tol)
        for name, chunk in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(chunk))
        trial = runpy.run_path(str(root / "bench/norne/history_flow.py"))
        last = runpy.run_path(str(root / "bench/norne/refined_flow.py"))[
            "final_restart"
        ]
        # Use the private build of the serial tracer template in this child
        # process only. No files in the distro installation are modified.
        trial["FLOW"][:1] = [
            "/lib64/ld-linux-x86-64.so.2",
            "--preload",
            "./control.so",
            "/usr/bin/flow",
        ]
        stats, log = trial["trial"](root, options)
        stats.update(
            build_info,
            command=trial["FLOW"] + options,
            tolerance=tol,
            cpu=Path("/proc/cpuinfo").read_text().split("\n")[:6],
            package=subprocess.check_output(
                ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"],
                text=True,
            ).strip(),
        )
        base = root / "NORNE_ATW2013.DATA"
        outputs = {
            ext: zlib.compress(base.with_suffix(ext).read_bytes(), 1)
            for ext in (".SMSPEC", ".UNSMRY", ".EGRID")
        }
        outputs[".UNRST"] = zlib.compress(last(base.with_suffix(".UNRST")), 1)
        outputs[".tsv"] = zlib.compress((root / "residuals.tsv").read_bytes(), 1)
        outputs[".log"] = zlib.compress(log.encode(), 1)
        return tol, stats, outputs


@app.local_entrypoint()
def main():
    files, options, _ = runpy.run_path("bench/norne/full_flow.py")["prepare"](
        event_check=True
    )
    hashes = {
        k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
        for k in ("NORNE_ATW2013.DATA", "INCLUDE/BC0407_HIST01122006.SCH")
    }
    ref = json.loads(Path("results/norne/crossflow/flow-events.json").read_text())[
        "metadata"
    ]
    if hashes != ref["input_sha256"] or options != ref["command"][3:]:
        raise ValueError("changed reference inputs")
    for tol, stats, outputs in run.map(
        ["1e-2", "1e-9"],
        kwargs={"files": files, "options": options},
        order_outputs=False,
    ):
        out = Path(".data") / ("flow-linear-" + tol)
        out.mkdir(parents=True, exist_ok=True)
        for ext, blob in outputs.items():
            (out / ("NORNE_ATW2013" + ext)).write_bytes(zlib.decompress(blob))
        stats["input_sha256"] = hashes
        (out / "timing.json").write_text(json.dumps(stats, indent=2) + "\n")
        print(tol, stats["steps"], stats["simulation_s"], flush=True)
