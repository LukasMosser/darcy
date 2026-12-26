"""Optional bounded CPU reference. Launch from the repository root with Modal."""

from pathlib import Path

import modal

app = modal.App("darcy-scale-flow")


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(2048, 2048),
    timeout=420,
    retries=0,
    max_containers=1,
    single_use_containers=True,
)
def reference(files: dict[str, bytes], repeats: int):
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as directory:
        for name, data in files.items():
            target = Path(directory, name)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        cmd = ["python3", "-u", "bench/flow/run.py", "--repeats", str(repeats)]
        cmd.extend(name for name in files if name.endswith(".DATA"))
        subprocess.run(cmd, cwd=directory, check=True)
        return {
            file.name: file.read_bytes()
            for file in Path(directory, "results/flow").iterdir()
        }


@app.local_entrypoint()
def main(repeats: int = 3):
    if repeats not in range(1, 4):
        raise ValueError("use between 1 and 3 fresh process timings")
    paths = ["bench/flow/run.py", ".data/scale/TARBERT.DATA", ".data/scale/NESS.DATA"]
    outputs = reference.remote({p: Path(p).read_bytes() for p in paths}, repeats)
    target = Path("results/scale/flow")
    target.mkdir(parents=True, exist_ok=True)
    for name, data in outputs.items():
        (target / name).write_bytes(data)
        print(name, len(data))
