"""Check the Phase 1–5 Lean sources with the pinned project toolchain."""

from argparse import ArgumentParser, REMAINDER
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


def main() -> int:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("runner", nargs=REMAINDER, help="override Lean with a command after --")
    overrides = parser.parse_args().runner
    if overrides and overrides[0] == "--":
        overrides = overrides[1:]

    project = Path(__file__).resolve().parents[1]
    sources = (project / "formal" / "Phase1.lean").read_text(encoding="utf-8")
    for folder, filename, dependency in (
        ("phase2", "Phase2.lean", "Phase1"),
        ("phase3", "Phase3.lean", "Phase2"),
        ("phase4", "Phase4.lean", "Phase3"),
        ("phase5", "Phase5.lean", "Phase4"),
    ):
        source = (project / folder / filename).read_text(encoding="utf-8")
        header, separator, statements = source.partition("\n")
        if header != f"import {dependency}" or not separator:
            raise ValueError(f"{filename} must begin with its {dependency} import")
        sources += "\n" + statements

    # Earlier sources supply their imported declarations in the same unit.
    with TemporaryDirectory(prefix="qtep-lean-", dir=project) as directory:
        combined = Path(directory) / "Combined.lean"
        combined.write_text(sources, encoding="utf-8")
        command = [*(overrides or ["lean"]), "-R", directory, str(combined)]
        return run(command, cwd=None if overrides else project, check=False).returncode


if __name__ == "__main__":
    raise SystemExit(main())
