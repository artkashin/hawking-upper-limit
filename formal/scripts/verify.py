"""Build the Lean project and verify deterministic theorem and axiom records."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile


FORMAL = Path(__file__).resolve().parents[1]
PREFIX = "SubcriticalDM."
AXIOM_LINE = re.compile(
    r"^'([^'\n]+)'\s+(?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)$",
    re.MULTILINE,
)


def run(*arguments):
    result = subprocess.run(arguments, cwd=FORMAL, text=True, stdout=subprocess.PIPE)
    if result.returncode:
        raise RuntimeError(f"{' '.join(arguments)} exited {result.returncode}\n{result.stdout}")
    return result.stdout


def load(name):
    return json.loads((FORMAL / name).read_text())


def theorem_metadata(assumptions):
    metadata = {}
    groups = load("theorem-topics.json")
    for group, entry in groups.items():
        overrides = entry.get("assumptionOverrides", {})
        for theorem in entry["theorems"]:
            name = PREFIX + theorem
            ids = overrides.get(theorem, entry["assumptions"])
            if name in metadata or any(identifier not in assumptions for identifier in ids):
                raise ValueError(f"Invalid theorem annotation for {name}")
            metadata[name] = {
                "group": group,
                "phaseSources": entry["phases"],
                "physicalInterpretation": entry["interpretation"],
                "modelAssumptionIds": ids,
                "limitations": entry["limitations"],
            }
    return groups, metadata


def verify_printed_axioms(declarations, allowed):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "PrintAxioms.lean"
        commands = ["import SubcriticalDM", ""]
        commands.extend(f"#print axioms {name}" for name in sorted(declarations))
        path.write_text("\n".join(commands) + "\n")
        response = run("lake", "env", "lean", str(path))
    seen = {
        name: sorted(axis.strip() for axis in axes.split(",")) if axes else []
        for name, axes in AXIOM_LINE.findall(response)
    }
    expected = {name: sorted(row["axioms"]) for name, row in declarations.items()}
    if seen != expected or any(set(axes) - allowed for axes in seen.values()):
        conflicts = {name: (seen.get(name), expected.get(name)) for name in seen.keys() | expected.keys()
                     if seen.get(name) != expected.get(name)}
        sample = list(sorted(conflicts.items()))[:5]
        raise ValueError(f"#print axioms disagrees with environment audit ({len(seen)} printed, "
                         f"{len(expected)} expected): {sample}")
    return "\n".join(f"{name}: {', '.join(axes) or 'none'}" for name, axes in seen.items()) + "\n"


def dependency_graph(groups, theorems):
    mermaid = [
        "# Theorem and assumption dependencies",
        "",
        "An arrow runs from an input to a consequence. The group diagram uses",
        "model labels. The per-theorem list shows direct references to named",
        "project theorems in the checked Lean type or proof term.",
        "",
        "```mermaid", "flowchart TD",
        '    gap["Conditional geometric gap"] --> support["Geometric support"]',
        '    support --> over["Overshoot"]',
        '    gate["All-channel gate"] --> stable["Stable interval and reactivation"]',
        '    floor["Uniform necessary resource floor"] --> exclusion["All-history exclusion"]',
        '    kernel["Specified uniform kernel"] --> entry["Terminal CDFs"]',
        '    marks["Mass support"] --> moments["Moment bounds"]',
        '```',
        "",
        "The axiom audit is separate from the model assumptions. Theorem binders",
        "and all direct project definitions are in [theorem-inventory.json](theorem-inventory.json).",
        "The inventory retains the standard Lean foundational dependencies for each theorem.",
    ]
    for group in groups:
        mermaid.extend(["", f"## {group.title()}", ""])
        for name, row in theorems.items():
            if row["group"] != group:
                continue
            deps = ", ".join(f"`{dep.removeprefix(PREFIX)}`" for dep in row["directTheoremDependencies"])
            model = ", ".join(f"`{item}`" for item in row["modelAssumptionIds"])
            mermaid.append(
                f"- `{name.removeprefix(PREFIX)}` ← {deps or 'no named project theorem'}"
                f" · Model labels {model or 'none'}"
            )
    return "\n".join(mermaid) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update", action="store_true", help="Regenerate checked-in proof records")
    options = parser.parse_args()
    print(run("lake", "build").strip())
    inputs = load("assumption-inventory.json")
    allowed = set(inputs["allowedFoundationalAxioms"])
    groups, metadata = theorem_metadata(inputs["assumptions"])
    audit = run("lake", "env", "lean", "Audit.lean")
    declarations = {}
    for line in audit.splitlines():
        if line.startswith("AUDIT "):
            row = json.loads(line.removeprefix("AUDIT "))
            declarations[row.pop("identifier")] = row
    if not metadata.keys() <= declarations.keys():
        raise ValueError(f"Theorems missing from the Lean environment: {metadata.keys() - declarations.keys()}")
    written_theorems = set()
    for path in (FORMAL / "SubcriticalDM").glob("*.lean"):
        source = path.read_text()
        if re.search(r"^\s*(?:private\s+)?axiom\b|\b(?:sorry|admit|sorryAx)\b", source, re.MULTILINE):
            raise ValueError(f"Forbidden proof placeholder or axiom in {path.name}")
        written_theorems.update(PREFIX + name for name in re.findall(r"^theorem (\w+)", source, re.MULTILINE))
    if written_theorems != metadata.keys():
        raise ValueError(f"Authored theorem annotations differ: {written_theorems ^ metadata.keys()}")
    axioms = verify_printed_axioms(declarations, allowed)
    theorems = {}
    for name in sorted(metadata):
        row = declarations[name]
        references = sorted(row["leanDependencies"])
        theorems[name] = {
            "statement": row["statement"],
            "mathematicalAssumptions": "Explicit binders in the checked Lean statement.",
            **metadata[name],
            "directTheoremDependencies": [dependency for dependency in references if dependency in metadata],
            "directProjectReferences": references,
            "foundationalAxioms": sorted(row["axioms"]),
            "verificationStatus": "kernel-verified",
        }
    inventory = {"authoredTheoremCount": len(theorems), "auditedTheoremDeclarations": len(declarations),
                 "globalPhysicalAxioms": inputs["globalPhysicalAxioms"], "theorems": theorems}
    outputs = {
        "theorem-inventory.json": json.dumps(inventory, ensure_ascii=False, indent=2) + "\n",
        "dependency-graph.md": dependency_graph(groups, theorems),
        "proof-axioms.txt": axioms,
    }
    for name, content in outputs.items():
        target = FORMAL / name
        if options.update:
            target.write_text(content)
        elif not target.exists() or target.read_text() != content:
            raise ValueError(f"{name} differs from the checked proofs. Run scripts/verify.py --update.")
    print(f"{len(theorems)} authored theorems and {len(declarations)} theorem declarations verified.")
    print(f"Foundational axioms used: {', '.join(sorted(set().union(*(row['axioms'] for row in declarations.values()))))}")


if __name__ == "__main__":
    main()
