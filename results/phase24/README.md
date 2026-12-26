# Phase 24 run record

Read the [failure report and equation derivation](../../research/68-phase24-reproduction.md) first. Use the repository root. Runs used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, Matplotlib 3.10.8, GCC 14.2.0 and Lean 4.19.0. No GPU or author solver is needed.

```sh
python -m pip install -r requirements.txt
python -m experiments.phase24.batch
python -m experiments.phase24.analyze
python -m unittest discover -s tests
python -m experiments.phase24_local_control --self-test
lean formal/Phase24.lean
```

The batch generates rhs.inc from the Lagrangian, compiles C++17 in a temporary directory and runs four jobs at a time. It records solver failures intentionally. A batch exit of zero means the experiments ran, including negative outcomes. Event locations after large coordinate amplification are sensitive even to roundoff and compiler choices. For the optional vector-figure audit use PyMuPDF 1.26.6 and the original v1 archive. No PDF text or graphics need to be committed.

```sh
curl -fLsS https://arxiv.org/src/2612.39598v1 -o phase24-source.tar
python -m experiments.phase24.digitize phase24-source.tar
```

SHA-256 of that download was `0b78a334fc1379f303f25bdab55ff22b3c852cea9bf8ac169dd0fda809e2dc6d`. The `figure_*` outputs are plotted vertices from this source, separate from the independent integrations. Values in [inputs.csv](../../experiments/phase24/inputs.csv) are source transcriptions.

## File conventions

- Each solver CSV is gzip compressed with a header. Its JSON sidecar supplies positional arguments M, step, final w, Q/M, pₛ, D₀, a, b, c, f and optional scheme. Exit 1 denotes solver failure (−1 means nonfinite update or nonpositive stage radius, −2 means 30 sweeps without convergence). Exit 3 denotes a step below coordinate resolution or a terminal radius below 5. Exit 0 denotes reaching the configured domain limit. A trailing partial row must be excluded in endpoint analyses.
- Fields are in u,w coordinates. h is the log conformal factor, phi and chi are offsets. The affine column integrates exp(2h) dw by trapezoids along the outgoing generator. The two expansions normalize each family separately. They do not share a unit cross-normalization. The solver outputs 14 significant digits. Identify successive adaptive rays by the terminal w record, **never** by uniqueness of the printed u. Use the JSON stop logs for last-step diagnostics.
- `mM_step` runs and named perturbations save every two units of u, keeping the initial ray, last 65 units of shell label relative to 2Q, terminal w and near-marginal samples. Step is the nominal spacing in both directions. Each stage integrates the second derivative against the three Lagrange basis functions once for slopes and twice for values. The relative Picard update tolerance is 10⁻⁷ with additive scale 10⁻⁷. The update is on mixed fourth derivatives. The affine quadrature has lower order.
- `long*` adapts Δu to min(step,0.3 step/max|rᵤ|) on each completed row. `scaled*` changes the additive scale to 10⁻⁷/Δu². These save every endpoint and samples with |r_w| below 0.003. `increment*` also keeps taking steps when u rounds to the same number. Only endpoint and every twentieth row's |r_w| below 0.0001 are retained there. All schemes store physical derivatives in binary64.
- `front.csv` compares the initial ray at w=40000 across steps. The refined variant uses nominal spacing 0.25 until w=100. `target10` is the coarse direct attempt. `refinedTarget*` probes that long w domain with the improved front. Both `refinedTarget*` and `refined500/1000/2000` are early exterior checks stopping when u reaches 401 or on failure. They do not evolve to a specified Bondi time.
- `cutsN_alpha.csv` uses extraction endpoints (500,1000), (1000,2000), or all three for N=0,1,2. N=3,4,5 repeats those choices with refined runs. Columns are u, estimated U, F∞−1+j′, B, direct charge, luminosity, integrated energy and surface correction. Five samples per end are omitted for summary errors. All luminosities here are estimates with finite extraction error.
- [checks.json](checks.json) contains diagnostics, interpolation brackets, shell shooting and mode results. [diagnostics.png](diagnostics.png) shows early results. [tests.txt](tests.txt), [local.txt](local.txt) and [lean.txt](lean.txt) are separate verification records. The standalone [Phase24.lean](../../formal/Phase24.lean) inventories four declarations through its own axiom printouts. It does not change the existing SubcriticalDM library inventory.
