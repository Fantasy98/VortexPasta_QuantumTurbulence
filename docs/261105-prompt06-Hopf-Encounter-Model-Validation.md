Validate the approaching Hopf-link encounter identified in Stage 10. Quantify uncertainty in its directly evaluated separation velocity, then investigate reconnection eligibility and a neighborhood defined by physical arclength on frozen curves. Deliver a reproducible decision about what must be validated before the next trajectory campaign toward PRA 94, 043605 (2016).

Execute only when the user assigns this prompt to an agent. Writing this document does not start or authorize a campaign. Upon assignment, perform the bounded study below, including implementation, checks, and reporting. Preserve earlier studies and installed packages. Work sequentially on this local CPU machine without subagents, remote computation, or GPUs.

1. **Read Stage 10 and retain its measured scope.**

   Read the [report](../10_hopf_cusp_advection_events_local/REPORT.txt), [decision record](../10_hopf_cusp_advection_events_local/analysis/decision.json), [reproduction instructions](../10_hopf_cusp_advection_events_local/REPRODUCE.txt), and [launcher](../10_hopf_cusp_advection_events_local/run_comparison.sh). Consult [prompt05](261104-prompt05-Hopf-Cusp-Advection-and-Events.md), the [Stage 09 local-operator derivation](../09_hopf_physical_scale_consistency_local/DERIVATION.txt), and the [Stage 08 report](../08_hopf_reconnection_consistency_local/REPORT.txt) for the relevant inherited assumptions. Inspect the Stage 10 field, checkpoint, event, and geometry helpers before adapting them. Read installed 0.34.19 source where behavior matters; do not rerun completed campaigns.

   Established evidence:

   - The two resolved representations have 328 and 324 nodes. Initial normal-velocity interpolation errors against the retained directly evaluated field are approximately 0.128% and 0.142%; encounter errors remain below 0.32%. This establishes numerical resolution of that field, not its physical accuracy.
   - Installed accepted-step knot recomputation/refitting moves the geometric curve even with unchanged nodes. Fixed-knot reconstruction preserves the frozen curve to roundoff and passes the short advection controls. Long-time parameterization management remains unvalidated.
   - The fixed-knot branches stop after elapsed 0.00015 at native time approximately 0.62211481087274. Their intended elapsed interval was 0.02: coverage is only 0.75%. Maximum common-history native H/Gamma^2 difference is approximately 1.99e-4; maximum geometric shape difference is 6.49e-6. The timestep-halving native-H difference at exact shared times is approximately 1.01e-8.
   - Both branches detect an approaching continuous minimum at distance approximately 0.0406265, or 40.63 core radii. Their direct separation dot products are approximately -0.0025922 and -0.0026177. The half-step control brackets the sign change at elapsed [0.000145, 0.00015]. This is a near-zero observable, not evidence of physical core overlap or a second reconnection.
   - Both installed reconnection methods accept zero cuts on the audited states. The closest distance-rule candidate increases endpoint-exchange length from approximately 0.033997 to 0.089227. Fast-method candidates have distinct rejection reasons; do not attribute all rejection to length.
   - The physical local half-length h=0.004 gives h/a=4. The local correction is representation consistent on tested curves, while its physical approximation remains unvalidated. The event's robustness to mesh and timestep does not establish robustness to that approximation.

   Stage 07 remains stopped. Stages 08–10 remain complete. Do not reset their clocks, overwrite their outputs, or interpret an exit-zero guarded run as a completed trajectory.

2. **Create one bounded study after assignment.**

   Use `11_hopf_encounter_model_validation_local`, or the next unused numbered sibling. Begin its clock at the start of the assigned agent's reading/setup. Copy only needed helpers and inputs; adapt inherited hard-coded paths, campaign tasks, and launch modes. The old `all` launcher executes a different experiment and must not be run unchanged.

   | Resource | Limit |
   | --- | --- |
   | Total campaign, including reading, implementation, and reporting | 60 minutes |
   | Computation deadline | Minute 50; reserve 10 minutes for reporting |
   | Numerical processes / invocation duration | One at a time / at most 20 minutes |
   | Julia and effective FFTW threads | Four; BLAS/OpenMP/MKL one |
   | Peak RSS / minimum host available RAM | Below 8 GiB / above 8 GiB |
   | Minimum disk free / new output | Above 10 GiB / below 2 GiB |
   | Total filament nodes per evaluated or evolved state | At most 1024, including inserted targets |

   Recheck actual machine capacity. Stage 10 used approximately 1.17 GiB peak RSS and 14.75 minutes of monitored numerical work; this is context, not a forecast for new implementation. Prioritize setup and predeclaration, frozen field checks, and frozen neighborhood/eligibility checks within the first 50 minutes. Use warmed costs before any optional evolution control. End computation in time to save evidence and report. No automatic budget extensions or follow-up campaigns.

   Retain Julia 1.13.1, VortexPasta 0.34.19, project `../04_helicity_64_three_cases`, and Manifest SHA256 `5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d`. No downgrade, package changes, or installed-source edits. Retain R=1, L=2pi, Gamma=2.0826013772617338, a=0.001, Delta=0.615, periodic `KaiserBesselSplitting` 32^3/rtol=1e-8, NUFFT sigma=1.5/support=6, baseline source/near/diagnostic quadrature 10, quintic splines, and RK4. No grid search or solver-autotuning campaign. Baseline h stays 0.004; its explicit sensitivity variants are described below.

3. **Select saved states and preserve exact geometry.**

   The common prescribed post-cut origin is native t0=0.6219648108727406. Use Stage 10 `inputs/resolved_a.jls`, `inputs/resolved_b.jls`, and the `runs/resolved_a_fixed_requested`, `runs/resolved_b_fixed_requested`, and `runs/resolved_a_fixed_requested_halfdt` checkpoints. Verify timestamps, configurations, source hashes, and checkpoint contents rather than inferring times from filenames alone.

   Select a small time stencil spanning the initial receding state, elapsed 0.0001, the last positive direct approach value, and the stopped negative value. Include the half-step elapsed 0.000145 state for the crossing bracket. Use one branch for the main matrix and the other for the most informative controls; avoid an unnecessary full Cartesian product.

   For each representation test, make exact local knot-inserted copies of ONE saved physical curve. Verify positions, derivatives, curvature, and geometric shape after initialization. Restore exact knots/coefficients if initialization refits them; recompute fields and restrictions. Comparisons between the separately evolved A and B branches are trajectory sensitivity checks, not identical-curve operator tests. Distinguish reparameterization from geometric motion using physical-arclength/closest-curve comparisons.

   Use retained continuous periodic closest-point checks, arclength exclusion, stationary/boundary tests, and candidate deduplication. Identify the same physical encounter across representations. Conservative Bernstein bounds and refined sampling improve detection but do not certify every minimum or continuous-time collision. Keep that limitation explicit.

4. **Quantify the uncertainty in direct approach before interpreting its sign.**

   At continuously minimizing locations x1 and x2, evaluate corrected velocities directly through exact target insertion, using a consistent periodic lift. Record r=x1-x2, d=|r|, D=r dot (v1-v2), and the separation rate D/d, together with tangent cosine, curvature, stationarity residual, and the local-minimum checks. Report D and D/d distinctly with their normalization. A small normal-velocity L2 error does not bound this nearly cancelled scalar; sparse velocity interpolation is insufficient for the event decision.

   First hold h=0.004, a, geometry, and the periodic field settings fixed. Compare baseline affected-region quadrature with the tightened Stage 09 recipe: Gauss-Legendre 20, at least eight panels, and the retained arclength panel control. Use one further tightening only if the observable is unresolved. Check exact-insertion sensitivity of D itself. Reuse the independent signed-shell/local-accounting check where applicable; agreement between two implementations of the same approximation is numerical validation, not a physical reference.

   Then perform a small frozen h comparison, provisionally h=0.004, 0.005, and 0.006, using the quadrature needed to resolve their differences. Predeclare the final set and its purpose before viewing outcomes. Keep a and Delta fixed and preserve both the velocity and streamfunction correction. Do not change the physical core cutoff through an `integration_cutoff` shortcut. Respect the correction's nonwrapping local-domain and short-range-cutoff assertions.

   Record h/a, maximum h*kappa, curvature-binormal variation, and the assumptions of the local expansion for each state and h. Larger h can violate the earlier h*kappa<=0.2 engineering screen; label those cases as stress tests outside that screen. Do not select h by helicity agreement, lower it toward/below the core to manufacture convergence, or interpret weak h sensitivity alone as proof of physical accuracy.

   Predeclare absolute numerical accuracy targets for D or D/d using the saved nonzero endpoint magnitude, plus geometry and quadrature checks. Report empirical uncertainty from tightening and representation controls separately from model sensitivity; do not call it a rigorous bound. Judge a sign only when it exceeds the observed numerical uncertainty. Near the crossing, retain an unresolved interval when appropriate instead of relying on relative error against a value near zero.

   Compare the time stencil, not just one endpoint sign. A change of sign at the original stopped state may indicate a shifted crossing. Evaluating alternative h on baseline trajectories does not produce trajectories for those h values or establish their true event times. State whether frozen evidence supports persistence, indicates sensitivity, or is inconclusive. If an independent physical reference is feasible within the budget, derive its core conventions explicitly; an arbitrary finite-core kernel is a model change, not ground truth. Otherwise identify the missing physical validation without improvising a replacement dynamics model.

5. **Separate physical eligibility from numerical reconnection construction.**

   On frozen copies, audit how the installed rule's actual gates change under exact local knot insertion. Reuse Stage 10 gate instrumentation and spot-check it against the installed finder. Keep candidate generation, approach, angle, endpoint exchange, and actual acceptance separate. Negative tangent products bypass `cos_max`; it is not a tunable near-antiparallel tolerance.

   Define candidate neighborhoods by physical arclength measured from the continuous closest locations, with explicit branch identities, periodic geometry, exclusion rules, and orientation. Choose a minimal, predeclared set of neighborhood lengths from geometry and the proposed model assumptions. Never choose them to make the length test accept, force H/Gamma^2 toward 2, or reproduce the paper's trough. Re-evaluate the same physical neighborhoods after exact insertion to expose dependence on spline interval boundaries.

   Address eligibility explicitly: what evidence would justify cutting at this separation, given a=0.001 and d approximately 0.04063? The inherited detection threshold 0.06 is a model setting. Approaching, being below that threshold, and having an anti-aligned tangent pair do not individually establish core overlap. Installed rejection also does not prove physically safe continuation. Consult the retained paper and relevant primary sources if proposing a physical prescription; distinguish a modeling assumption from independently supported applicability to these scales.

   If feasible, construct one declared physical-arclength patch on frozen copies as a geometry experiment. Construction can be tested even when physical eligibility remains unresolved, but label such outputs counterfactual and do not evolve them. Document bridge/neighborhood parameters, orientation and loop connectivity, continuity at patch boundaries, maximum curvature, self-intersections/near contacts, outside-patch shape change, total length, corrected-streamfunction energy, native H/Gamma^2, and geometric helicity with sampling uncertainty. Measure operation changes without subtracting them from diagnostics.

   Demand equivalent physical decisions and resulting curves under exact insertion; array indices or equal raw spline parameters are not the comparison. Predeclare tolerances before choosing a construction. Stage 10 provides starting engineering scales: shape difference <=1e-5, shape sampling uncertainty <=1e-6, and geometric-H sampling uncertainty <=2e-4. Preserve exact outside-patch geometry where the construction permits it and quantify any global refit contamination. An energy or length decrease alone does not validate reconnection physics.

   Apply candidate mutations deterministically on copies. Stage 08 showed that fast-method `nthreads=1` did not ensure serial callbacks; explicitly control mutation order if needed while keeping field computation at four threads. A numerically consistent bridge with unresolved eligibility must remain classified that way.

6. **Use a short evolution control only to resolve a specific uncertainty.**

   Frozen field and neighborhood results are the required work. An optional control may test whether a plausible local-approximation variation shifts the approach transition. Before launch, record the question, chosen model variant, exact starting curve, interval, comparison controls, unchanged stopping criteria, and warmed cost. A variant outside the earlier validity screens remains a stress test in dynamics as well.

   Restrict such work to the already resolved short interval, at most elapsed 0.00015 from the common prescribed origin, with the same conservative event guard and no reconnections. Use a common step cap no larger than 1e-5 and the necessary half-step/representation control within the budget. A case that stays receding through that window has only delayed or absent approach within that window; it has not established permanent disappearance. Record achieved coverage without redefining the target after results.

   Retain fixed-knot accepted updates only as the short diagnostic intervention validated in Stage 10, the installed RK4 stages, displacement/rejection protections, and the separate actual-chord Kelvin timestep restriction. Knot increments cannot silently stand for physical chord lengths after insertion or with fixed knots. Monitor geometry and direct normal interpolation resolution; retain the inherited 1% normal L2 and 3% maximum/peak screens. Stop if resolution or resource conditions fail. Do not restore adaptive coarsening/refinement or introduce remapping in this control.

   No evolution after a new bridge, relaxation of the encounter guard, elapsed 0.02 attempt, full Hopf run, or native t=1.2/3/10 extension is part of this stage. A later trajectory study needs separately justified event handling and a shape-controlled parameterization policy.

7. **Deliver evidence and a decision that enables the next stage.**

   Supply `REPORT.txt`, `REPRODUCE.txt`, `run_comparison.sh`, complete configurations, source/input hashes, archived loaded code, resource logs, frozen geometry outputs, and exact checkpoints for any executed controls. The launcher must reproduce this study in an unused assigned sibling with the same budget enforcement and decision logic. Report failed, skipped, and incomplete tests as such; distinguish successful execution from validation.

   Include a compact field-sensitivity table across saved times, quadratures, h values, and exact representations; a separation-rate plot marking the baseline crossing and numerical uncertainty; installed versus proposed eligibility/gate results; and a geometry view of the physical neighborhood/patch if constructed. Retain raw signed native H/Gamma^2 and independent sum(Wr)+2sum(Lk), with compact-lift/winding/image checks and converged sampling where applicable. Differences below diagnostic uncertainty are not resolved physical changes.

   The decision record must distinguish numerical field evaluation, sensitivity to the local approximation, approach-transition evidence, reconnection eligibility, construction invariance, and physical accuracy. Use these outcomes:

   | Evidence | Recommended next work |
   | --- | --- |
   | Direct approach is numerically unresolved | Improve field/event evaluation before model interpretation |
   | Approach behavior is sensitive to the local approximation | Independently validate or improve that approximation |
   | Approach is robust within tested assumptions, eligibility unsupported | Resolve the reconnection prescription before applying a cut |
   | Eligibility is supported, construction is representation dependent | Improve physical-neighborhood construction and retest frozen states |
   | Eligibility and construction have adequate support | Propose a separately assigned short trajectory comparison with declared event and parameterization policies |

   Report assumptions and the strongest measured conclusion even if no bridge or trajectory is justified. Preserve earlier inputs, outputs, clocks, and installed sources; verify their hashes. Do not allocate another campaign automatically.

   The paper reference directory remains `/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016/`. Exact prepared Hopf centerlines, R/xi, circulation, and physical time conversion remain unestablished. Local GPE parameters are not verified paper parameters. These post-cut tests predict no independent first reconnection time and cannot claim the paper's helicity trough/recovery. No fitted clocks, amplitude offsets, artificial dissipation, smoothing, twist correction, or helicity constraint. A later paper comparison must apply the validated choices from a common initial Hopf configuration, including the first reconnection. A new GPE campaign is outside this assignment.

   Keep the user informed during execution. Finish with links to the report and runnable comparison, measured resource use, and the next decision supported by evidence. This prompt defines only the newly assigned stage; it does not reopen earlier studies.
