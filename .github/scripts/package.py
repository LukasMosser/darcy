"""Build, package and exercise native CLI binaries. Requires Python 3.11+."""

import hashlib
import json
import os
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path
from tempfile import TemporaryDirectory


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def output(*args, cwd=None):
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def encoded(data):
    return (json.dumps(data, indent=2, sort_keys=True) + "\n").encode()


def digest(data):
    return [{"alg": "SHA-256", "content": hashlib.sha256(data).hexdigest()}]


def history_example():
    # Use the same two-day producing well as the integration tests.
    deck = Path("tests/corner.DATA").read_text()
    deck = deck.replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
    deck = deck.replace("PROPS", "PROPS\nSCALECRS\n YES /")
    deck = deck.replace("50 0 /", "50 0.001 /")
    return deck.replace(
        "SCHEDULE\nEND",
        """SCHEDULE
WELSPECS
 'P' 'FIELD' 1 1 1* 'OIL' /
/
COMPDAT
 'P' 1 1 2 2 OPEN 1* 1.5 /
/
WCONHIST
 'P' OPEN RESV 0.1 0.01 1 /
/
DATES
 8 NOV 1997 /
/
END""",
    ).encode()


def exercise(archive, files, binaries):
    with TemporaryDirectory() as temp:
        with zipfile.ZipFile(archive) as source:
            require(
                sorted(source.namelist()) == sorted(files), "Unexpected ZIP content"
            )
            source.extractall(temp)
        for name, data in files.items():
            path = Path(temp, name)
            require(path.read_bytes() == data, f"Invalid extracted file {name}")
            if name in binaries:
                path.chmod(0o755)
        cpu, init, history = [Path(temp, name) for name in binaries]
        csv = output(cpu, "small.DATA", cwd=temp)
        require(len(csv.splitlines()) == 7, "Expected six FIELD reports")
        initial = json.loads(output(init, "corner.DATA", cwd=temp))
        require(initial["active_cells"] == 6, "Expected six active cells")
        report = json.loads(
            output(history, "history.DATA", "--max-dt", "0.5", cwd=temp)
        )
        end = report["reports"][-1]
        require(end["TIME"] == 2 and end["FOPT"] > 0, "Invalid METRIC history")


def sbom(archive, build, package, binaries):
    """Inventory the shipped files, Rust standard library and Cargo packages."""
    components = [
        {"type": "file", "name": name, "hashes": digest(data)}
        for name, data in binaries.items()
    ]
    components.append(
        {
            "type": "library",
            "name": "rust-std",
            "version": build["rustc"].split()[1],
        }
    )
    lock = tomllib.loads(Path("Cargo.lock").read_text())
    for dep in lock["package"]:
        if dep["name"] == package["name"] and "source" not in dep:
            continue
        item = {"type": "library", "name": dep["name"], "version": dep["version"]}
        if "checksum" in dep:
            item["hashes"] = [{"alg": "SHA-256", "content": dep["checksum"]}]
        components.append(item)
    return {
        "bomFormat": "CycloneDX",
        "specVersion": "1.6",
        "version": 1,
        "metadata": {
            "component": {
                "type": "application",
                "name": package["name"],
                "version": package["version"],
                "licenses": [{"expression": package["license"]}],
                "hashes": digest(archive.read_bytes()),
                "properties": [
                    {"name": f"darcy:{key}", "value": value}
                    for key, value in sorted(build.items())
                ],
            }
        },
        "components": components,
    }


def main(tag, commit, target):
    package = tomllib.loads(Path("Cargo.toml").read_text())["package"]
    require(tag == f"v{package['version']}", "Version mismatch")
    require(commit == output("git", "rev-parse", "HEAD"), "Revision mismatch")
    require(f"host: {target}" in output("rustc", "-vV").splitlines(), "Wrong host")
    build = {
        "commit": commit,
        "tag": tag,
        "target": target,
        "rustc": output("rustc", "--version"),
        "profile": "release",
        "backend": "cpu",
    }
    flags = [f"--remap-path-prefix={Path.cwd()}=."]
    if target.endswith("-msvc"):
        flags.append("-Clink-arg=/Brepro")
    os.environ["CARGO_ENCODED_RUSTFLAGS"] = "\x1f".join(flags)
    os.environ["SOURCE_DATE_EPOCH"] = output(
        "git", "show", "-s", "--format=%ct", commit
    )
    subprocess.run(["cargo", "build", "--locked", "--release", "--bins"], check=True)
    suffix = ".exe" if os.name == "nt" else ""
    binaries = {
        name + suffix: Path("target/release", name + suffix).read_bytes()
        for name in ("darcy", "darcy-init", "darcy-history")
    }
    files = {
        **binaries,
        "BUILD.json": encoded(build),
        "LICENSE": Path("LICENSE").read_bytes(),
        "README.md": Path("README.md").read_bytes(),
        "small.DATA": Path("tests/small.DATA").read_bytes(),
        "corner.DATA": Path("tests/corner.DATA").read_bytes(),
        "history.DATA": history_example(),
    }
    dest = Path("dist")
    dest.mkdir(exist_ok=True)
    stem = f"darcy-{tag}-{target}"
    archive = dest / f"{stem}.zip"
    # Fixed order, ZIP timestamp and Unix mode even on Windows runners.
    with zipfile.ZipFile(archive, "w") as z:
        for name, data in sorted(files.items()):
            entry = zipfile.ZipInfo(name)
            entry.create_system = 3
            entry.external_attr = (0o100755 if name in binaries else 0o100644) << 16
            z.writestr(entry, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    exercise(archive, files, binaries)
    bill = sbom(archive, build, package, binaries)
    (dest / f"{stem}.cdx.json").write_bytes(encoded(bill))


if __name__ == "__main__":
    main(*sys.argv[1:])
