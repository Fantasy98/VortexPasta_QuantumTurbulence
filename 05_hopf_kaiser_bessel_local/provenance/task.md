Implement and evaluate a bounded, local CPU study of Hopf-link helicity using VortexPasta and `KaiserBesselSplitting`. Improve the numerical reliability of the helicity history and assess its correspondence with Clark di Leoni, Mininni & Brachet, PRA 94, 043605 (2016). Select computational parameters by measured speed subject to accuracy checks. Agreement with the published curve must follow from controlled physics and numerics; do not fit the core, reconnection threshold, or clock to that curve.

Finalized on 2026-10-28 for handoff. When assigned this prompt, implement and execute the bounded study below, then deliver its results; do not stop at proposing another plan. Work within the stated limits without requesting repeated confirmation for routine implementation or local tests. This document's preparation did not launch a simulation campaign. A small constructor-only Julia check confirmed the installed API and the parameter examples below; no velocity benchmarks or trajectories were run for that check.

1. **Read the existing work and preserve its provenance.**

   Work under `/home/yuninw/codes/simulations/vortexPasta`. Read applicable `AGENTS.md` files before implementation. Use these sources:

   - [Current Hopf geometry](../04_helicity_64_three_cases/hopf_link.jl), [shared solver](../04_helicity_64_three_cases/simulation_common.jl), and their pinned `Project.toml` / `Manifest.toml`.
   - Existing Hopf outputs under `04_helicity_64_three_cases/results/hopf_link/`.
   - [Previous convergence study](../03_topology_validation_20261014/REPORT.txt), especially `analysis/convergence.json`, `evolved_accuracy.csv`, `operation_budgets.json`, and `writhe_crosscheck.json`.
   - [Supplied turbulence example](../inbox/run_eps800_d8.jl).
   - `/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016/` and that project's current comparison and parameter reports.
   - [BiotSavart API](https://jipolanco.github.io/VortexPasta.jl/dev/modules/BiotSavart), [Ewald explanation](https://jipolanco.github.io/VortexPasta.jl/dev/methods/Ewald), and the installed package source.

   Create a separate study directory, initially `05_hopf_kaiser_bessel_local`; choose the next unused directory if that name exists. Preserve previous source, results, checkpoints, reference data, and environments. Retain **VortexPasta 0.34.19 and the existing Julia 1.13.1 environment**. Launch with the explicit project path `--project=/home/yuninw/codes/simulations/vortexPasta/04_helicity_64_three_cases` and verify the active package version, runtime, and manifest identity. Do not downgrade to 0.33 or 0.32, upgrade packages, resolve a different dependency set, or modify the installed package. Keep any new instrumentation in the study. Run simulation processes sequentially on this machine. No cluster jobs, remote compute, GPU migration, or parallel agent execution is part of this task.

2. **Apply explicit local resource limits before benchmarking.**

   The 2026-10-28 inspection found an Intel Core Ultra 5 235, 14 logical CPUs, approximately 30 GiB RAM with 23 GiB available, and only 21 GiB available on the project filesystem. Swap already contained approximately 6.3 GiB; this alone does not establish active swapping. `/tmp` is a memory-backed filesystem. Recheck current availability and any process/container limits before running.

   These are conservative study defaults chosen for this workstation, not measured capacity limits:

   | Resource | Default boundary |
   | --- | --- |
   | Concurrent Julia simulations/benchmarks | One |
   | Julia worker threads | Start at 4; compare 4 and 8 briefly; maximum 10 |
   | BLAS/OpenMP threads | One; avoid nested oversubscription |
   | Process resident memory | Stop/checkpoint before approximately 8 GiB |
   | Available host memory | Retain at least 8 GiB; reduce work if pressure develops |
   | New study output | At most 2 GiB; retain at least 10 GiB free project disk |
   | Tuning phase | At most 15 minutes, included in campaign time |
   | Individual dynamics invocation | At most 20 minutes, checkpointed |
   | Initial campaign | At most 60 minutes cumulative wall time, including setup |
   | Initial nodes | 64, then 128 per ring; 256 only after a favorable measured estimate |
   | Evolving filament nodes | Guard at 1024 total nodes |
   | Fourier candidates | Start with 32³, 48³, 64³; 96³ only if justified within budget |

   Implement resource and elapsed-time monitoring with graceful checkpoint/stop behavior. A Julia heap hint is not a hard RSS limit. Record actual peak RSS, output size, thread settings, and wall time. Account for NUFFT oversampling, work arrays, and FFT planning rather than estimating memory from `Ns³` alone. Record/control FFTW threading through the available API; do not assume an OpenMP environment variable controls FFTW.

   Predict cost from a short pilot and observed adaptive timesteps before each longer/finer run. Compilation and FFT planning costs must be reported separately from warmed timing and still count toward the campaign budget. Reserve at least the final five minutes for checkpoints, analysis, and reporting. If a stage will not fit, finish the feasible analyses and report the remaining work explicitly. Do not repeatedly resume to evade the time limit, silently reduce physical end times while claiming completion, or delete old data to make space. No 400³ mesh, 256-random-ring turbulence run, or 512-node-per-ring production run belongs in this initial campaign.

3. **Use the actual Kaiser–Bessel API and distinguish parameter derivation from performance tuning.**

   The inspected installation is VortexPasta 0.34.19. Its changelog records removal of `BiotSavart.autotune` in v0.33.0 because the routine was not robust. The runtime check returned `isdefined(BiotSavart, :autotune) == false`. Do not call this removed function or downgrade the package to obtain it.

   The user has explicitly chosen to retain the current version. Kaiser–Bessel was introduced in v0.33.0, when `autotune` was removed; switching to 0.33 would therefore not restore it. Version 0.34 added the `rtol` constructor option and Julia 1.13 support. Later 0.34 releases changed diagnostic quadrature defaults, added `refinement_length_loss`, and fixed adaptive-step and Julia 1.13 iteration issues. The current driver uses these newer behaviors. A version-comparison experiment is outside this study.

   `KaiserBesselSplitting` accepts the domain, either `rtol` or `β`, and either `Ns` or `rcut`; it derives the dependent parameters. This does not benchmark the machine or choose a globally fastest configuration. Implement a small bounded timing search around this constructor, choosing the fastest verified candidate among those tested. Keep its settings fixed within each trajectory and record them.

   The following construction was checked against the installed version:

   ```julia
   using VortexPasta
   using VortexPasta.BiotSavart

   Ls = (2π, 2π, 2π)
   Ns = (48, 48, 48)  # candidate, not an assumed optimum
   splitting = KaiserBesselSplitting(; Ls, Ns, rtol = 1e-8)
   params = ParamsBiotSavart(;
       Γ = 4π * 2 * 0.1171875 / sqrt(2),
       a = 0.001,
       Δ = 0.615,
       splitting,
       backend_short = CellListsBackend(CPU(), 2),
       backend_long = NonuniformFFTsBackend(CPU(); σ = 1.5, m = HalfSupport(6)),
       quadrature = GaussLegendre(10),
       quadrature_near_singularity = GaussLegendre(10),
       lia_segment_fraction = 0.2,
   )
   ```

   The installed constructor gives `β = 17.960163725353556` at `rtol=1e-8`:

   | Cubic Fourier grid | Derived `rcut` |
   | --- | --- |
   | 32³ | 1.197344248356904 |
   | 48³ | 0.7808766837110241 |
   | 64³ | 0.5793601201726953 |

   All three satisfy the checked `CellListsBackend(CPU(), 2)` cutoff limit of approximately 2.51327 for this box. Query the backend limit for any new candidate. A larger mesh at fixed tolerance reduces near-field work but increases Fourier work; measure their combined cost. Small, sparse Hopf geometries may favor a small mesh.

   Kaiser–Bessel has no Gaussian `α` parameter. Do not carry over `α=(N-1)/(4β)` or Gaussian `rcut=β/α`. Its `β` is also different from Gaussian `β`: approximately 14 gives six-digit splitting accuracy and 18 gives eight-digit accuracy. Use `rtol` to avoid confusing conventions. Splitting tolerance is an estimate for that part of the computation, not a guarantee for total velocity, helicity, or trajectory error. NUFFT support and quadrature require their own checks. Retain support 6 and quadrature 10 initially to avoid changing several accuracy controls at once.

4. **Benchmark accuracy and runtime on fixed geometries before evolving new trajectories.**

   Reuse the initial Hopf geometry and a few existing pre-event, immediate post-event, and later saved states. Include the proposed finer initial geometry when testing its cost. Preserve identical coordinates, spline representation, and physical parameters across each comparison. Use fresh caches and separate solver objects; a benchmark must not advance or alter a saved state.

   Start with the three mesh candidates above at 4 threads. Warm each candidate, then measure a small number of repeated complete velocity evaluations. Record setup cost and the median warmed time, including near-field and far-field work. Check velocity-plus-streamfunction cost where relevant to diagnostics. Repeat only the leading candidates at 8 threads. Minimize measured total cost; exact equality between near-field and far-field timings is not a requirement. Avoid a large Cartesian sweep of meshes, supports, quadratures, and thread counts.

   Compare against a tighter periodic calculation on the same geometry: for example Kaiser–Bessel with `rtol=1e-10`, support 6, quadrature 12, and a bounded mesh. Check that reference itself by one further tightening on a small representative subset. Reuse the existing high-accuracy Gaussian configuration as an independent cross-kernel check. Keep the periodic domain and physical core identical; `NoSplitting()` would change the boundary conditions and is unsuitable as the periodic reference.

   Initial numerical acceptance targets are relative velocity L2 error at most `1e-7`, absolute difference in `H/Γ²` at most `1e-5`, and relative energy difference at most `1e-6` on the tested fixed geometries. Report maximum nodal velocity error as well. These are proposed engineering tolerances, not established convergence results or paper uncertainties. If a candidate fails, identify whether splitting, quadrature, or velocity interpolation dominates; tighten within the resource envelope. If none passes, report that outcome rather than silently relaxing the targets. Account for the reference's own uncertainty.

   Store all candidates, errors, costs, and the selection rule. Claim only the fastest tested candidate passing the checks. Save the full selected parameters, library versions, and thread configuration. Recheck on a newly evolved post-event state if its geometry falls outside the saved-state tests; do not silently change splitting settings mid-run.

5. **Keep the Hopf physics fixed for the initial numerical study.**

   Retain the two analytic perpendicular circles, radius 1, box side `2π`, circulation approximately 2.0826013773, `a=0.001`, `Δ=0.615`, full periodic Biot–Savart, quintic splines, RK4, no imposed flow, no forcing, and no explicit dissipation. Preserve orientation and report signed helicity. In the first Kaiser–Bessel control, retain the baseline timestep, refinement, and reconnection settings so that changing the splitting is isolated.

   The turbulence example has about 629 nodes per ring, spacing approximately 0.01047, an extremely small core `a=1e-7`, and forced dynamics. Its 400³ mesh and energy injection are inappropriate defaults for this two-ring study. Its use of `l_min` before local assignment must be corrected if adapting that portion into new code; leave the original supplied file unchanged.

   The current Hopf event occurs near native `t=0.6166`. Immediately afterward its curvature radius is about 0.0373 while its shortest segment is about 0.0727. Previous tests show substantial post-event sensitivity to filament resolution and reconnection choices. Better Fourier accuracy alone cannot resolve that geometric issue.

6. **Run a short, staged dynamics comparison rather than an exhaustive sweep.**

   Begin with 64 and then 128 initial nodes per ring through native `t=1.2`, contingent on the measured budget. This covers approach, reconnection, and early recovery. Keep `drec=0.08` fixed in this pair; scale the original refinement spacing bounds with initial node spacing and retain the original adaptive-step factors. Compare the Kaiser–Bessel control with the retained Gaussian history, including topology and event brackets. Do not infer instability merely from small shifts in a discrete reconnection time.

   Next choose the most informative affordable check from the observed uncertainty: a timestep check that halves all active timestep/displacement caps; a reconnection-distance check at 0.06 or 0.10 at fixed spatial resolution; or 256 initial nodes per ring if its predicted cost fits. Do not automatically execute all combinations. Only extend selected cases toward `t=2` or beyond when the short tests justify it and the campaign budget allows it. A long `t=10` campaign is not required by this prompt.

   Inspect local `κ Δs`, minimum strand separation, `a κ`, and the local integration cutoff relative to the core. Smaller spacing must retain the assumptions used in the thin-core and Kelvin-period formulas. If curvature-aware or approach-aware refinement is needed, implement it as a separate labeled variant, subject to the same node/resource guards, rather than mixing it into the splitting control.

   Study joint spacing/threshold refinement only after the isolated checks establish what needs improvement. The reconnection algorithm's node screening, straight-segment approximation, velocity test, and decreasing-length condition also affect the accepted cut; nominal `drec` alone does not characterize it. Record the accepted tangent angle. In the installed `ReconnectFast`, negative tangent dot products are accepted before the `cos_max` branch, so lowering `cos_max` alone cannot enforce near-antiparallel alignment. Preserve the baseline criterion first; any change is a separate reconnection-model experiment.

7. **Measure helicity changes and preserve the physical comparison.**

   Record native time, `t*=Γt/R²`, `H/Γ²`, length, energy, loop and node counts, segment statistics, curvature, timestep, reconnection counts, and separate numerical loss counters. Near reconnection, save accepted-step diagnostics and before/after geometry; use sparse curve output elsewhere. Where practical, evaluate helicity before and after reconnection and then refinement on the same advected state, with freshly recomputed velocities. Never attribute an operation's helicity change using stale velocity caches.

   Make diagnostic quadrature explicit in the new driver, for example `Diagnostics.helicity(iter; quad=iter.prob.p.quad) / Γ^2`, and record its order. Apply the same policy to supported length, energy, and impulse diagnostics. Use an identical diagnostic quadrature rule when comparing candidates on the same frozen geometry, and check its adequacy separately. This prevents a change in line-integration defaults from being mistaken for a change in helicity dynamics. Retain and report `iter.stats.refinement_length_loss`; its availability is another reason to keep the pinned 0.34.19 environment.

   Cross-check selected states with `sum(Wr)+2sum(Lk)` using adequate geometric quadrature and verified periodic-lift/image assumptions. Record when those assumptions fail. Compute local tangent alignment and curvature-spacing products at the actual cut. Log numerical loop removal separately. Do not equate removed length with phonon radiation or infer a Kelvin-wave cascade from visible waviness.

   PRA Figure 2's Hopf case starts near `H/Γ²=2`, dips temporarily, and recovers toward 2 after linking becomes writhe. The precise transient is associated with a regularized GPE diagnostic during core overlap. Distinguish this from the filament line-integral diagnostic. Both the current core scale and the ideal-circle initialization differ from the local prepared GPE realization. Existing wide-core tests already expose limitations of simply setting `a=0.1171875`; do not repeat that change as an assumed cure.

   The paper's exact physical time conversion remains unverified. Preserve native and dimensionless VFM clocks. Show the published curve on a clearly labeled published-time axis; any event-aligned view must be secondary and explicitly described as a shape comparison. Keep the original signed data if a fixed handedness change is used for display. Do not optimize parameters against the depth of the published dip or call a closer-looking unconverged curve an improvement.

8. **Deliver a reproducible, resource-accounted result.**

   Provide the isolated driver and bounded tuning script, exact launch commands, pinned-environment identity, per-run configurations and completion states, benchmark/error tables, resource measurements, and a compact helicity comparison plot with reconnection times. Include native and geometric helicity checks on selected states and an explanation of which discrepancies changed under each controlled test. Save restart checkpoints at useful boundaries; avoid large movies and frequent full-field/spectral outputs for this first campaign.

   Report what ran, what passed, what remained unresolved, and why any stage was deferred. Distinguish improved runtime, verified field accuracy, trajectory convergence, and correspondence with the paper. A complete bounded study can legitimately establish that post-reconnection helicity remains unconverged; it must not claim that the full paper trajectory has been reproduced.

The installed API facts above were checked in `/home/yuninw/.julia/packages/VortexPasta/3Josz/CHANGELOG.md`, `src/BiotSavart/splitting/kaiser_bessel.jl`, `src/BiotSavart/longrange/backends/nonuniformffts.jl`, and `src/Timestepping/diagnostics.jl`. If the active environment differs, inspect the existing pinned project before execution and report any unresolved mismatch. The external `/dev/` documentation can change independently of the pinned environment; the installed 0.34.19 source governs this study.
