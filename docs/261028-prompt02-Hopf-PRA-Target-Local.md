Create and test a new local Hopf-link case that approaches the published helicity evolution as closely as the validated VFM model and workstation budget permit. Build on the completed Kaiser–Bessel study, identify the most defensible candidate, and deliver a runnable case with measured uncertainty and a comparison to PRA 94, 043605 (2016). Implement and execute this bounded campaign when assigned this prompt; do not stop at a plan. Preparing this prompt did not launch the campaign.

The user has chosen to retain VortexPasta 0.34.19. Use Julia 1.13.1 and the existing pinned environment. This prompt defines the next campaign; preserve the previous campaign, its clock, and all its results. Proceed autonomously with routine implementation and local tests within the limits below.

1. **Use the completed study as the starting evidence.**

   Work under `/home/yuninw/codes/simulations/vortexPasta`. Read applicable `AGENTS.md` files, then:

   - [Latest report](../05_hopf_kaiser_bessel_local/REPORT.txt) and [reproduction notes](../05_hopf_kaiser_bessel_local/REPRODUCE.txt).
   - [Selected parameters](../05_hopf_kaiser_bessel_local/analysis/selected_full.toml), `analysis/trajectory_summary.json`, `history_differences.json`, `diagnostic_checks.csv`, `geometric_checks.json`, and `corrected_configuration.json` in that study.
   - Its `common.jl`, `dynamics.jl`, `instrumentation.jl`, `monitor.py`, checkpoint handling, and geometric checks. Reuse verified components, but review their assumptions and hard-coded paths/endpoints before adapting them.
   - [Original Hopf case](../04_helicity_64_three_cases/hopf_link.jl) and its shared solver/environment.
   - [Earlier convergence study](../03_topology_validation_20261014/REPORT.txt), including previous threshold and wide-core experiments.
   - `/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016/`, containing the paper, figure, digitization, uncertainty, and event-arrow calibration; read the comparison project's current parameter and time-convention reports too.

   The latest study established:

   | Existing case | End time | Final signed H/Γ² | Event time, first accepted post-cut step |
   | --- | --- | --- | --- |
   | 64 nodes/ring | 1.2 | -2.09194977 | 0.61659901 |
   | 128 nodes/ring | 1.2 | -2.28623778 | 0.62179245 |
   | 128 nodes/ring, all timestep caps halved | 1.2 | -2.28582636 | 0.62183345 |

   Every configuration reconnected from two loops to one, with no loop removal. The spatial endpoint difference is about 0.1943; the timestep endpoint difference is about 0.000411. Do not infer uniform-in-time convergence from that endpoint. Dense diagnostic output reduced the apparent Gaussian/KB discrepancy from about 0.01 to 2.3e-6. The maximum post-event curvature-spacing product remained above 2. The local-induction contribution to the interpolated helicity diagnostic was nonzero, although its nodal tangent projection vanished. Independent geometric helicity confirms that the late spatial discrepancy is not solely that diagnostic effect.

2. **Create an isolated campaign and respect workstation limits.**

   Create `06_hopf_pra_target_local`, choosing the next unused prefix if necessary. New source, configurations, outputs, and reports belong there. Existing studies and reference material remain read-only. The earlier reproduction helper is a starting convenience, not a finished driver for this new objective: it copies an old task description, while the old dynamics driver hard-codes `tend=1.2`. Replace these in the new directory, retain provenance, and make case settings and requested endpoint explicit configuration fields. Do not reset or extend the old campaign clock.

   Keep this campaign within the following conservative budget. It begins with implementation/preflight, not the first trajectory:

   | Resource | Limit or policy |
   | --- | --- |
   | Total initial campaign | 60 minutes wall time, including implementation, runs, and analysis |
   | Heavy computation | Stop by minute 50; reserve 10 minutes for final checks/reporting |
   | Individual dynamics invocation | At most 20 minutes, with restartable checkpoints |
   | Concurrent simulations/benchmarks | One CPU process; no cluster, remote compute, GPU migration, or parallel agents |
   | Threads | Four Julia workers and four effective FFTW threads; BLAS/OpenMP/MKL each one |
   | Process resident memory | Cooperative stop before 8 GiB; monitor native allocations too |
   | Available host RAM / project disk | Retain at least 8 GiB RAM and 10 GiB disk |
   | New output | At most 2 GiB |
   | Initial discretization | At most 256 nodes per ring |
   | Evolving discretization | Guard at 1024 total nodes |
   | Fourier mesh | Start at 32³; 48³/64³ only for justified timing/accuracy checks |
   | New physical variants | At most four, plus one selected-case validation and a continuation |

   Recheck actual capacity. The previous campaign used approximately 1.03 GiB peak Julia RSS and 20 MiB output; the workstation had 14 logical CPUs, about 30 GiB RAM, and 21 GiB free project disk. `/tmp` is memory-backed. These observations do not guarantee the cost of finer/adaptive cases. Measure pilot step cost and timestep after approach/reconnection, include compilation and output costs, and retain headroom. Enforce the aggregate campaign deadline across invocations, including resumptions. If the budget binds, preserve the current checkpoint and finalize the candidate and report with explicit limits. Do not exhaust the budget on exploratory runs and omit the deliverable.

3. **Retain the verified computational and physical baseline.**

   Launch with `--startup-file=no --project=/home/yuninw/codes/simulations/vortexPasta/04_helicity_64_three_cases`. Verify Julia 1.13.1, VortexPasta 0.34.19, and manifest SHA256 `5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d`. Do not resolve, upgrade, or downgrade packages or edit installed package files.

   Reuse `KaiserBesselSplitting(; Ls=(2π,2π,2π), Ns=(32,32,32), rtol=1e-8)`, CPU cell lists with subdivision 2, NUFFT oversampling 1.5/support 6, source and near-singularity Gauss–Legendre order 10, and `lia_segment_fraction=0.2`. The selected β is 17.960163725353556 and rcut is 1.197344248356904. Retain full periodic Biot–Savart, quintic splines, RK4, and explicit diagnostic quadrature. Verify effective FFTW threads after NUFFT planning; initial pre-planning metadata was misleading in the previous study.

   The initial control physics is radius R=1, side L=2π, Γ=2.0826013772617338, core a=0.001, Δ=0.615, and the original two perpendicular linked circles with native H/Γ² near -2. No imposed flow, forcing, or explicit dissipation. Keep these fixed while testing numerical/reconnection choices. Reuse the existing 64/128 histories as controls; repeat a whole baseline only if a concrete validation issue requires it.

   Do not repeat the full tuning sweep. Check the selected field settings on a new difficult state against the retained tighter periodic reference, with identical diagnostic integration: relative velocity L2 <=1e-7, absolute H/Γ² difference <=1e-5, and relative energy difference <=1e-6. Record reference uncertainty. If a finer case materially changes cost, compare only 32³ and 48³ briefly on the same geometry. There is no `BiotSavart.autotune` in this version. Fix the chosen field settings within a trajectory.

4. **Define what matching the paper can establish before selecting a candidate.**

   Read the paper and existing digitization, and briefly check whether the original ring geometry, core scale, circulation, and time units can be established from available primary material. Cite established parameters and list unknowns. Do not assume the local GPE parameters or a 256³ GPE mesh determine the original paper's physical scales. If missing details remain unavailable, continue the numerical study and explicitly limit the physical comparison.

   Use the original signed H/Γ² in data. A fixed sign reversal may align handedness for figures; do not normalize each run by its initial value or apply amplitude offsets. Record native t and t*=Γt/R². The published Hopf curve has a temporary dip followed by recovery toward 2; its regularized GPE helicity during overlap is not identical to the VFM line-integral observable.

   Preserve a figure with separate native-VFM and published-time axes. Also permit a secondary event-normalized shape comparison using τ=t/t_rec, where each event time comes from independently detected reconnection, and the paper arrow comes from its retained calibration. Use one predeclared event definition for all candidates and propagate the event brackets/digitization uncertainty. This removes one timing scale for a shape diagnostic; it does not establish matching physical clocks. No fitted time dilation, translation, nonlinear warping, smoothing, or selective removal of spikes is allowed.

   Before running variants, record comparison metrics and their windows: initial helicity, reconnection time, trough depth and τ location, recovery, late mean/deviation from 2, and geometric/native agreement. Report event-normalized RMSE against digitized samples only over actually overlapping support, with coverage and uncertainty; never rank a shorter run on an easier interval. Use a common window for all candidates being compared. Separate the GPE transient-dip mismatch from late helicity retention. The dip is an observable feature to report, not a reason to introduce artificial VFM dissipation.

   Paper agreement may help rank physically defensible, numerically checked candidates. If a threshold/model choice is selected using that agreement, label it calibrated and validate the frozen choice at a second numerical setting and on a subsequent time interval. Do not present calibration as independent prediction. Prefer robust improvement over an isolated curve that happens to sit near 2. If exact paper inputs are recovered, document a separate matched-input case; do not silently change the baseline or invent a core/radius value to fix timing.

5. **Execute a small, adaptive sequence of experiments.**

   First make a short cost/accuracy pilot for **256 nodes per ring, drec=0.08**, retaining the existing refinement ratios and timestep factors. Aim to complete native t=1.2 and compare with the retained 128-node result. This isolates the next spatial level. Keep its requested endpoint recorded if stopped early. If a pilot shows that this would prevent the remaining useful checks and final deliverable within budget, record the estimate and use a bounded local-refinement experiment instead; do not claim the missing spatial test was completed.

   Next test **drec=0.06 and, if informative and affordable, 0.04** at one fixed affordable resolution/refinement policy, preferably the established 128-node baseline. Compare with the existing drec=0.08 case under the same policy. Choose the next experiment from the actual cut geometry and helicity budget; do not run a full grid of spacing, distance, angle, and timestep combinations. The interval 0.04–0.08 is a limited sensitivity exploration, not a known physical reconnection scale. Account for any change in the active displacement cap when drec changes; keep it no less restrictive and document whether the cap differs.

   If post-cut κΔs remains large, prioritize **one controlled curvature-aware refinement variant** at fixed drec over more threshold points. Use the installed implementation carefully:

   - `RefineBasedOnCurvature(ρℓ_max, ρℓ_min; ℓ_min, ℓ_max)` inserts nodes where curvature-spacing is too large and can remove them elsewhere. An initial engineering target around κΔs=0.5 with hysteresis is a candidate, not an established convergence threshold. Choose finite spacing bounds and measure achieved values, including between nodes.
   - `RefineBasedOnSegmentLength(...; ρℓ_max=...)` instead removes highly curved nodes to smooth the curve. Do not describe that setting as adding geometric resolution.
   - Inspect actual enforcement of spacing bounds and refine/coarsen behavior; do not assume the curvature criterion strictly enforces all segment-length limits or that refinement criteria support the adaptivity `|` syntax. If additional logic is necessary, keep it local, minimal, and independently checked.

   Track the actual local integration scale/core ratio, aκ, minimum segment spacing, and Kelvin-period validity. Refining indefinitely near a reconnection cusp can violate the thin-core assumptions or collapse the timestep. A single insertion pass may not meet the target; record residual violations and any floor/node-cap limitation. Test whether repeated insertion preserves the stored spline shape, and budget coarsening effects separately. The goal is improved dynamics and error control, not enforcing constant helicity by smoothing, projection, or global rescaling.

   Preserve `ReconnectFast` velocity/decreasing-length tests and serial ordering for the first experiments. Record actual accepted distance and tangent angle, not only drec. Its negative-dot-product branch bypasses `cos_max`, so changing that parameter alone cannot impose near-antiparallel cuts. A different reconnection rule is a distinct model experiment: undertake one only if the measured evidence and remaining budget justify it, with explicit geometry-based motivation and preserved controls. Avoid an unbounded custom reconnection-method development effort.

6. **Select a candidate, validate it, and examine recovery beyond the old endpoint.**

   Reserve compute for one independent check of the strongest candidate. Prefer a second spatial/refinement setting when the dominant uncertainty remains geometric; use a timestep-halving check when a changed stiffness or cut timing warrants it. Reuse the already completed halfdt128 control for unchanged settings. Separate same-native-time differences from event-aligned differences and report both the jump and the later history. State an empirical numerical uncertainty; a good endpoint alone is insufficient.

   Rank candidates using field accuracy, resolved geometry/core separation, topology and operation budgets, numerical stability, then the declared paper-comparison metrics. Do not choose the 64-node curve merely because its endpoint is closer to 2 than the finer result. If no new candidate is demonstrably improved, deliver the best-supported runnable candidate with a provisional status and the evidence preventing a stronger claim.

   Freeze the selected configuration before extending it. Aim for native **t=3** (roughly τ≈4–5 for the present event), so that recovery can be assessed beyond t=1.2; this is a budget-gated target, not a compulsory long run. Record a shorter declared endpoint if the forecast requires it. This continuation is a useful check beyond the selection interval, not another opportunity to retune the configuration. Do not launch a t=10 production run in this campaign.

   Implement exact checkpoint continuation into a new segment directory, preserving clock, solver counters, parameters, and spline representation. Reapply the selected scheme, refinement, and adaptivity settings; verify loaded state and first diagnostic continuity. Never resume with a changed model or discretization policy while labeling it the same trajectory. A remeshed/reconfigured restart must be a separately named experiment with its intervention measured.

7. **Retain enough diagnostics to explain improvement or failure.**

   Save scalar diagnostics every accepted step, especially near the event. Retain sparse exact spline serializations and restart checkpoints; avoid movies and large field/spectrum outputs. Expensive all-pairs strand separation and geometric Gauss calculations can be sampled at selected states rather than every step. Use and validate a reliable periodic segment-distance calculation and a physical arclength exclusion; the previous node-count exclusion is only a proxy and becomes inappropriate under strongly nonuniform refinement.

   Keep native H/Γ² with explicit quadrature, geometric `sum(Wr)+2sum(Lk)` on selected original splines, and the LIA-only nodal/interpolated audit separate. Do not subtract the measured LIA interpolation contribution from the reported history as an assumed correction. Tighten quadrature/geometry sampling at selected pre-event, post-event, and late states to measure diagnostic uncertainty; increasing quadrature alone does not repair interpolation or unresolved geometry. Check periodic winding, lifts, and image linking before interpreting a Euclidean geometric integral.

   Log helicity, energy, integrated spline length, polygon length counters, loop count, and geometry before the cut, after it, and after refinement using freshly evaluated fields. Track any changes from coarsening, smoothing, loop deletion, or a model intervention. Distinguish the accepted-step event bracket from physical uncertainty. No numerical loss is to be labeled sound radiation, and no Kelvin-wave cascade is established by visible oscillations alone.

8. **Deliver a concrete case and a candid comparison.**

   Provide a named runnable case such as `cases/hopf_pra_candidate.toml`, a launcher with an explicit pinned project, exact reproduction/resume commands, and a selection record connecting the case to its completed trajectory/checkpoints. The configuration must include geometry, physical parameters, splitting/backends, effective threads, timestep controls, refinement/reconnection policy, output cadence, and resource guards. Use status labels such as validated within the tested range or provisional; do not name an unconverged result a paper reproduction.

   Include a concise report, candidate comparison table, all declared agreement/uncertainty metrics, separate-clock and event-normalized figures, and resource totals. Identify the fixed selected parameters before continuation, any paper-informed calibration, and the outcome on the continuation interval. Preserve the old baseline curves and all new signed data. Report exactly which planned experiments ran, which did not, and which measured limitations remain. A demonstrably closer and stable curve is the desired outcome; a documented model/resolution limit is an acceptable scientific result, provided the runnable candidate and evidence are delivered.

Technical references: [BiotSavart API](https://jipolanco.github.io/VortexPasta.jl/dev/modules/BiotSavart), [filament refinement API](https://jipolanco.github.io/VortexPasta.jl/dev/modules/Filaments), and [PRA paper](https://doi.org/10.1103/PhysRevA.94.043605). The installed package source governs this pinned-version study. In particular, inspect `src/Filaments/refinement.jl` before implementing curvature controls. This prompt builds on [prompt01](261028-prompt01-Hopf-Helicity-KaiserBessel-Local.md) and supersedes its experiment sequence and five-minute reporting reserve for this new campaign only.
