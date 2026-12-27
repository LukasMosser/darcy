"""Build a separate source tree for the Volve oil-entry sensitivity study."""
import argparse
from pathlib import Path
import shutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HISTORY = Path("src/corner/history.rs")


def replace_once(text, marker, replacement):
    if text.count(marker) != 1:
        raise ValueError("METRIC solver has changed. Review the experiment before replay.")
    return text.replace(marker, replacement)


def instrument(text, mode):
    """Probe once after the full equation passes, then require a new assembly."""
    if mode not in ("all", "retry"):
        raise ValueError("Expected all or retry")
    loop = "        for it in 0..=max_newton {"
    text = replace_once(text, loop, "        let mut probed = false;\n" + loop)
    accept = "                self.stats.max_cnv ="
    guard = "predict && " if mode == "retry" else ""
    probe = """                if GUARD!probed && it < max_newton && self.incoming_oil_guess(old, dt, opt) > 0 {
                    probed = true;
                    damping = 1.;
                    last = f64::INFINITY;
                    previous = last;
                    continue;
                }
"""
    return replace_once(text, accept, probe.replace("GUARD", guard) + accept) + '\ninclude!("incoming.rs");\n'


def prepare(dest, mode):
    text = instrument((ROOT / HISTORY).read_text(encoding="utf8"), mode)
    dest = dest.resolve()
    if any(dest.is_relative_to(ROOT / name) for name in ("src", "metal")):
        raise ValueError("Choose a scratch directory outside the source tree")
    dest.mkdir(parents=True, exist_ok=False)
    for directory in ("src", "metal"):
        shutil.copytree(ROOT / directory, dest / directory)
    for name in ("Cargo.toml", "Cargo.lock", "build.rs", "LICENSE"):
        shutil.copyfile(ROOT / name, dest / name)
    shutil.copyfile(HERE / "incoming.rs", (dest / HISTORY).with_name("incoming.rs"))
    (dest / HISTORY).write_text(text, encoding="utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("all", "retry"))
    cli.add_argument("destination", type=Path, help="New directory for an experimental build")
    args = cli.parse_args()
    prepare(args.destination, args.mode)
