"""Check both phases with the existing Lean toolchain in one temporary unit."""

from argparse import ArgumentParser, REMAINDER
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


def main() -> int:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("runner", nargs=REMAINDER, help="override Lean with a command after --")
    args = parser.parse_args()
    runner = args.runner
    if runner and runner[0] == "--":
        runner = runner[1:]

    phase_dir = Path(__file__).resolve().parent
    project = phase_dir.parent
    previous = (project / "formal" / "Phase1.lean").read_text(encoding="utf-8")
    phase2 = (phase_dir / "Phase2.lean").read_text(encoding="utf-8")
    dependency, separator, statements = phase2.partition("\n")
    if dependency != "import Phase1" or not separator:
        raise ValueError("Phase2.lean must begin with its Phase1 import")

    # The source of the imported module is already supplied in this compilation unit.
    with TemporaryDirectory(prefix="qtep-lean-", dir=project) as directory:
        combined = Path(directory) / "Combined.lean"
        combined.write_text(previous + "\n" + statements, encoding="utf-8")
        command = runner or ["lean"]
        result = run([*command, "-R", directory, str(combined)],
                     cwd=None if runner else project, check=False)
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
