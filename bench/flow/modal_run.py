"""Optional CPU-only Modal runner. Run with 'modal run bench/flow/modal_run.py'."""
from pathlib import Path
import modal

app = modal.App("darcy-flow-comparison")
image = modal.Image.from_dockerfile("bench/flow/Dockerfile")


@app.function(image=image, cpu=1, memory=2048, timeout=1800, retries=0)
def benchmark(files: dict[str, bytes], decks: list[str], repeats: int, compare: bool):
    import os
    import subprocess
    import tempfile
    with tempfile.TemporaryDirectory() as directory:
        os.chdir(directory)
        for name, data in files.items():
            path = Path(name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        command = ["python3", "-u", "bench/flow/run.py", "--repeats", str(repeats)]
        if compare:
            command += ["--compare"]
        subprocess.run(command + decks, check=True)
        return {str(path): path.read_bytes() for path in Path("results").glob("*/*") if path.is_file()}


@app.local_entrypoint()
def main(repeats: int = 3, compare: bool = False,
         cases: str = "SPE1CASE1,SPE1CASE2,SPE1CASE2_FAMII,SPE1CASE2_SLGOF,SPE1CASE2_ACTNUM,"
                      "SPE1CASE2_OILGAS,SPE1CASE2_NOWELLS,SPE3CASE1,SPE3CASE2,SPE9,SPE10-MOD01-01"):
    paths = [Path("bench/flow/run.py")]
    decks = []
    for case in cases.split(","):
        directory = {"SPE9": "spe9", "SPE10-MOD01-01": "spe10", "SPE3CASE1": "spe3", "SPE3CASE2": "spe3"}
        deck = Path(".data", directory.get(case, "spe1"), case + ".DATA")
        paths.append(deck)
        decks.append(str(deck))
        if case == "SPE9":
            paths.extend(deck.parent / inc for inc in ["TOPSVALUES.DATA", "PERMVALUES.DATA"])
        if case == "SPE10-MOD01-01":
            paths.append(deck.parent / "include" / "SPE10-MOD01-PERM.inc")
    if compare:
        paths.extend(Path("src").rglob("*.rs"))
    outputs = benchmark.remote({str(p): p.read_bytes() for p in paths}, decks, repeats, compare)
    for name, data in outputs.items():
        path = Path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
