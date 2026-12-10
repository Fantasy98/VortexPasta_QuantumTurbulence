Implement and validate a targeted improvement to the local Biot–Savart treatment of the Hopf-link reconnection cusp, then address reconnection geometry if the evidence and remaining budget permit. The objective is a short trajectory whose physical evolution is substantially less sensitive to knot placement, as a prerequisite to matching PRA 94, 043605 (2016).

Execute this campaign only when the user assigns this prompt. Creating this document does not authorize or start execution. On assignment, carry out the bounded work and deliver the findings without further routine approval requests. Preserve previous studies and the installed environment. Work sequentially without subagents, remote computation, or GPU runs.

1. **Read and reuse the completed diagnosis.**

   Read [Stage 08 report](../08_hopf_reconnection_consistency_local/REPORT.txt), [decision record](../08_hopf_reconnection_consistency_local/analysis/decision.json), [reproduction instructions](../08_hopf_reconnection_consistency_local/REPRODUCE.txt), [interpolation decomposition](../08_hopf_reconnection_consistency_local/analysis/interpolation_decomposition.csv), [trajectory summary](../08_hopf_reconnection_consistency_local/analysis/trajectory_summary.csv), and the source behind those checks. Consult `analysis/gate_summary.toml`, `history_differences.json`, `independent_geometry.json`, `restart_comparison.json`, and `celllist_threads.toml` in that study. Read [prompt03](261104-prompt03-Hopf-Reconnection-Consistency.md) for background, not as a command to repeat its campaign. Stage 07 is stopped; its completed saved-state checks were reused by Stage 08. Preserve both clocks and results.

   Established results:

   | Branch, shared initial physical curve | Reconnection time | Independently checked curved separation | Sign-aligned H/Gamma^2 at t=0.8 |
   | --- | ---: | ---: | ---: |
   | Original representation, fast rule | 0.622482 | 0.0580824 | 2.235896 |
   | Original representation, curved-distance rule | 0.621965 | 0.0597624 | 2.233432 |
   | Midpoint insertion, curved-distance rule | 0.629067 | 0.0334220 | 2.375267 |

   Original and inserted starting splines agree to roundoff. Representation changes produce post-cut history differences around 0.15, independently confirmed by geometric helicity. Switching the two installed reconnection methods alone did not resolve this dependence. The unchanged restart reproduced 2502 previous steps with maximum helicity difference about 2e-12.

   On the identical immediate post-cut curve, insertion with local fraction 0.2 changes normal velocity by 1.0815% in relative L2. Doubling the inserted representation's fraction to 0.4 restores the physical local integration length at shared original nodes and reduces that velocity difference to about 2.26e-9. Native H still changes by about 0.00904. Source, near-singular, and diagnostic quadrature checks have already ruled out ordinary quadrature order as the dominant cause on those tested representations. Do not repeat a broad quadrature/FFT sweep.

   Matching a local length demonstrates representation consistency at common nodes; it does not prove accuracy of that length or of the evolving model. Globally changing the fraction to 0.4 is not the proposed fix. New nodes and adaptive changes require their own physically defined neighborhoods.

2. **Create a bounded, isolated campaign after assignment.**

   Use `09_hopf_physical_scale_consistency_local`, or the next unused numbered sibling if that directory exists. Record the actual start at the beginning of this agent's assigned reading/setup, not at the first simulation. Do not start a clock during prompt preparation. The Stage 08 preparation helper is a copying convenience only: replace inherited task/configuration/analysis assumptions, and ensure the actual start includes earlier setup. Never reset an existing campaign clock or overwrite an earlier run.

   | Resource | Limit |
   | --- | --- |
   | Total campaign, including setup, implementation, runs, analysis | 60 minutes |
   | Heavy computation | Stop by minute 50; reserve 10 minutes for reporting |
   | Each numerical invocation | At most 20 minutes |
   | Numerical processes | One at a time |
   | Threads | Four Julia/effective FFTW; BLAS/OpenMP/MKL one |
   | RSS / host available RAM | Below 8 GiB / above 8 GiB |
   | Disk free / new output | Above 10 GiB / below 2 GiB |
   | Evolving nodes | At most 1024 total |

   Recheck actual capacity. Stage 08 used about 1.1 GiB peak RSS and 8.5 minutes of monitored computation; these figures do not guarantee a new implementation's cost. Forecast from pilots with compilation/output included, checkpoint on cooperative stops, and record requested versus achieved endpoints. Do not allocate another campaign automatically. Prioritize one validated local-field change and its short trajectory over implementing every conditional item below.

   Retain Julia 1.13.1, VortexPasta 0.34.19, and the pinned project `../04_helicity_64_three_cases`. Manifest SHA256: `5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d`. No package upgrades/downgrades or edits to installed sources. Keep full periodic Biot–Savart, quintic splines, RK4, `KaiserBesselSplitting` 32^3, rtol=1e-8, NUFFT sigma=1.5/support6, and initial source/near/diagnostic quadrature10. Preserve R=1, L=2pi, Gamma=2.0826013772617338, a=0.001, Delta=0.615; no imposed flow, forcing, or added dissipation. Physical core size is not a fitting parameter.

3. **First isolate post-cut evolution on one identical curve.**

   Choose one exact saved immediate post-cut spline and its associated time from Stage 08, for example `runs/distance_shared/operation_00002960_reconnected.jls`; use its operation table to establish the physical time. Distinguish this pre-refinement spline from `operation_00002960_refined.jls`. Explicitly choose one, preserve it, and build every representation from that same physical curve. Do not initialize the pair from each branch's separately reconnected geometry.

   Construct the original and one exact midpoint-insertion representation, checking common-parameter positions, derivatives, coefficients/knots, and the node cap. Record any points below the existing refinement floor. Restore the exact spline after any solver initialization refit and recompute fields. A geometry-only operation snapshot is not a complete restart checkpoint: initialize and document new clock/timestep/counter state rather than claiming an exact continuation. Keep physical spacing floor/ceiling and displacement limits equal between representations. Recompute the Kelvin restriction after insertion, retaining every timestep safeguard.

   This controlled experiment should isolate evolution following a single prescribed cut. Further reconnections may be disabled for this short experiment only if separation/topology monitoring supports the assumption that no additional event is needed; stop and report if another event becomes relevant. Label this restriction explicitly and restore the normal event treatment in any subsequent full Hopf test. Do not manufacture matching reconnection times for the full comparison.

   Reuse Stage 08 frozen-state results as the baseline. If a new baseline short continuation is needed, keep it to the same short interval used for the corrected-field comparison, initially about 0.02–0.05 native time units after the shared state. Record exact endpoints before launch. The first goal is to distinguish the velocity approximation's effect from differences already introduced by the cut.

4. **Implement and validate a physical local integration region.**

   Inspect the installed local-integral implementation before coding. Define the self-interaction neighborhood by physical arclength, independently of the number and placement of knots. A fixed physical length, or a documented geometry-based length rule, must select the same region on identical curves. Handle boundaries within spline intervals and neighborhoods crossing several intervals. Do not silently clamp the physical region to whichever adjacent nodes are available.

   Retain the validated periodic Kaiser–Bessel field calculation and derive a consistent local correction. Account for the old local approximation, the explicit nearby Biot–Savart integrals, and the replacement region so that no contribution is omitted or counted twice. Merely changing the logarithmic binormal coefficient is insufficient if the explicitly integrated region remains inconsistent. Keep the physical core regularization and its Delta convention fixed. Maintain compatible velocity and streamfunction/energy treatment; if a prototype only supports velocity, state that limitation and do not claim energy validation with an uncorrected streamfunction.

   Important API distinction: the installed `integration_cutoff` keyword changes the core desingularization cutoff, and explicitly supplied values give velocity and streamfunction the same cutoff. It does not specify the outer physical arclength of the local region. Likewise, a fixed-length local-vector helper used by split timesteppers does not by itself replace the complete periodic near-field calculation. Do not substitute either facility without checking the full mathematical accounting.

   Validate the implementation on a smooth ring and the retained post-cut cusp before dynamics. Compare common-node and common-location normal/tangential velocities under shape-preserving insertion. Include independent verification of the local correction, a tightened integration check on the affected region, and a check that the retained periodic far-field contribution is consistent. Use meaningful tests of the changed operator, not a large unrelated test suite.

   Test a small predeclared set of physical neighborhood lengths, not a broad parameter search. Report local length/a and local length times curvature throughout the relevant region, including between nodes. Assess whether there is a useful range with adequate core separation, small local curvature variation, and stable predictions when that length changes. Stage 08 showed shrinking the fractional region can reduce representation sensitivity while approaching or falling below one core radius. Do not infer validity from a positive Kelvin period or matching one pair of velocities.

   Set engineering tolerances before selecting a setting, justify them against the intended trajectory accuracy, and show measured differences. A physical-length choice must not be selected by closeness to the paper's H=2. If no useful accuracy/scale-separation range can be demonstrated at the cusp, document the limitation and the evidence needed for a different finite-core treatment; do not claim that lack of an arbitrary scale ratio proves all VFM models incapable of matching the paper.

5. **Run the smallest informative validation pair.**

   With the corrected local operator, evolve the identical post-cut spline in its two representations over a shared short interval. Compare common-time helicity histories, geometric helicity, curve shape, curvature/spacing, normal-velocity differences, local physical scales, operation jumps, timestep restrictions, runtime, and peak nodes. Include one informative nearby physical-length or timestep check if needed to distinguish length sensitivity from integration error. Choose it from measured evidence; do not combine several unvalidated changes in one comparison.

   Retain an engineering target of absolute H/Gamma^2 sensitivity roughly 0.02 or less over the shared post-cut interval, rather than only at the endpoint. Require independent geometric and velocity evidence as well. This is a provisional tolerance, not a rigorous error bound or evidence of paper reproduction. If the corrected operator is representation consistent but inaccurate as the physical neighborhood changes, report both results separately.

   If the pair fails, prioritize explaining the failure and delivering the tested implementation. Do not extend a visibly inconsistent case to search for a crossing of H=2. If it passes and the remaining budget is sufficient, freeze its settings and proceed to the reconnection work below; otherwise deliver the validated post-cut result with the remaining work explicit.

6. **Conditionally make reconnection acceptance and construction geometric.**

   Stage 08 proved that the same pre-cut spline is accepted before knot insertion and rejected afterward by both installed rules. The inserted candidate would change the tested endpoint length from 0.062361 to 0.118306. Improving the distance estimator alone cannot remove that dependence. The installed clipped Newton search can also stagnate at a boundary; use the independent boundary checks from Stage 08 when validating closest points.

   If the local-field tests pass and time permits, prototype a reconnection neighborhood defined by physical arclength around the closest points. Evaluate the proposed cut/bridge using that same physical neighborhood across representations. Document its size, orientation, approach condition, geometric acceptance criterion, continuity, and resulting spline construction. Keep the curve outside the neighborhood unchanged to a measured tolerance. Check for unintended crossings, topology changes, orientation errors, and resolution-dependent reconstruction. Simply disabling the length test, coarsening both curves to a common crude mesh, or changing drec with node spacing is not a demonstrated physical fix.

   This is a model choice, not a verified GPE reconnection prescription. Record native/geometric helicity, polygon and spline length, energy where consistently available, and cusp shape before/after it. Do not impose exact helicity conservation, project H to 2, add an unvalidated twist term, or tune bridge geometry against the paper. Test at least the original and inserted versions of the same saved pre-cut curve; a meaningful pass requires the same acceptance decision and essentially the same physical output curve within declared numerical tolerances.

   Ensure deterministic candidate application. Stage 08 measured four callback threads inside the fast method despite configured reconnection nthreads=1. Do not assume the label guarantees serialization or attribute the previous discrepancy to that issue without evidence. A local implementation can collect/deduplicate candidates, order them deterministically, and apply/revalidate topology changes sequentially while leaving field computation at four threads. Check that repeated frozen-state trials agree and that instrumentation does not alter acceptance. Preserve installed sources.

   Before any full trajectory comparison, validate the new event treatment independently of the local-field change. If both pass, combine them in at most one short pre-cut-to-post-cut test plus its representation validation. A longer extension toward native t=1.2 is conditional on those results and the remaining original budget; predeclare its endpoint. Do not promise or launch t=3/10 in this campaign. If a longer run is unaffordable, retain a runnable case and exact checkpoint for later assignment.

7. **Keep three questions distinct: diagnostic accuracy, trajectory consistency, paper agreement.**

   Preserve signed native H/Gamma^2 in every table. Independently compute sum(Wr)+2sum(Lk) on the actual splines with converging physical sampling and the retained compact-lift/winding/periodic-image checks. Common-curve comparisons must use common physical sample locations. Continue native diagnostics without subtracting insertion jumps or interpolated LIA contributions. Report geometric sampling sensitivity, particularly near the cusp. Small native/geometric differences alone do not validate the dynamics.

   Read `../08_hopf_reconnection_consistency_local/analysis/paper_inputs.txt` and the retained published paper/digitization under `/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016/`. The exact prepared Hopf centerlines, R/xi, circulation, and physical clock conversion remain unknown. Local GPE inputs are not the paper's inputs. A new GPE simulation campaign is outside this task.

   Use a fixed handedness reversal only for display, native clocks separately, and tau=t/t_rec only as a secondary shape comparison based on independently measured events. A prescribed post-cut isolation experiment does not supply a newly predicted event time. No fitted clocks, amplitude offsets, normalization by each run's initial H, smoothing, or spike deletion. The paper trough near H/Gamma^2=1.522 at tau=1.392 and its later plateau are separate targets; short runs may cover neither. Report actual coverage and do not rank incomplete windows. Any future paper-selected physical/model parameters must be labeled calibration and independently checked.

8. **Deliver a concrete, reproducible outcome within the budget.**

   Supply the modified local implementation with its derivation/assumptions, configurations, monitored commands/resources, meaningful validation results, CSV/TOML/JSON metrics, comparison plots, and exact checkpoints for executed trajectories. Include `REPORT.txt`, `REPRODUCE.txt`, and a decision record listing executed, conditional, and deferred work. Provide a runnable short comparison even if no full candidate passes. Archive loaded source versions and hash prior inputs/installed sources; verify their preservation at completion.

   State explicitly whether the local operator passed representation and physical-length checks, whether the common post-cut trajectories passed the provisional 0.02 criterion, and whether any new reconnection model was independently validated. A successful campaign can deliver a validated local correction without completing a new reconnection model. If the scale separation or accuracy tests fail, give the measured limitation and a specific next experiment rather than claiming the paper was reproduced or consuming the budget on longer runs.

   Keep the user informed during assigned execution. End with the strongest measured result, links to the report and runnable comparison, resource use, and remaining physical/model uncertainty. Do not allocate a further campaign automatically.

Primary references: [VortexPasta Biot–Savart documentation](https://jipolanco.github.io/VortexPasta.jl/dev/modules/BiotSavart), [reconnection documentation](https://jipolanco.github.io/VortexPasta.jl/dev/modules/Reconnections), [PRA paper](https://doi.org/10.1103/PhysRevA.94.043605), [preprint](https://arxiv.org/abs/1602.06880). The retained published paper and installed 0.34.19 source govern differences from current online documentation. This prompt supersedes the experimental sequence of prompt03 for the newly assigned campaign only.
