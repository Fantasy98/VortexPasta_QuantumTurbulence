Investigate and improve the numerical evolution of the Hopf-link reconnection cusp, building on the physical-arclength local-field correction from Stage 09. Establish whether the cusp can be advanced consistently across spline representations, and whether its approaching close encounter survives that numerical validation. This is the next prerequisite to a defensible comparison with PRA 94, 043605 (2016).

Execute only when the user assigns this prompt to an agent. Writing this document does not start or authorize a campaign. Upon assignment, perform the bounded work and deliver a runnable comparison and report. Preserve earlier studies and installed packages. Work sequentially without subagents, remote computation, or GPU runs.

1. **Read the completed work and preserve its distinctions.**

   Read [Stage 09 report](../09_hopf_physical_scale_consistency_local/REPORT.txt), [derivation](../09_hopf_physical_scale_consistency_local/DERIVATION.txt), [decision](../09_hopf_physical_scale_consistency_local/analysis/decision.json), [reproduction instructions](../09_hopf_physical_scale_consistency_local/REPRODUCE.txt), and [comparison launcher](../09_hopf_physical_scale_consistency_local/run_comparison.sh). Inspect `physical_local.jl`, `dynamics.jl`, `refinement.jl`, `validate_local.jl`, `event_direct.jl`, `final_event_check.jl`, and the continuous-geometry checks in that directory. Consult [Stage 08 report](../08_hopf_reconnection_consistency_local/REPORT.txt) and [prompt04](261104-prompt04-Hopf-Physical-Scale-Consistency.md) for context; do not repeat their campaigns.

   Established results to retain:

   - With physical local half-length h=0.004, identical-curve common-node normal-velocity sensitivity falls from about 1.14% with the native operator to 2.48e-9 after exact knot insertion. Common added target points and independent local-accounting checks pass. The corrected streamfunction is included consistently with the fixed core conventions.
   - The two sparse velocity interpolants still differ by about 26% in the frozen cusp comparison. This is their mutual difference, not a measured 26% error against an exact physical solution. Later direct-versus-interpolated comparisons also show unresolved interpolation.
   - The initial cusp has kappa*spacing around 2.84. Refinement after a step leaves values around 1.5 because its 0.016 physical spacing floor prevents further insertion. The continuous initial maximum curvature is approximately 47.83383.
   - The intended elapsed interval 0.02 was not validated. Even the elapsed0.0001 diagnostic covers only 1–2 accepted steps and the inserted endpoint fails a finer event check. Native helicity sensitivity below 0.02 on that tiny interval is not a trajectory pass.
   - A continuous minimum at separation 0.0406461, with negative directly computed approach velocity, is confirmed on the inserted endpoint. It is an approaching encounter below the chosen distance threshold, not proof of physical core overlap or a reconnection accepted by the installed rule.
   - h/a=4 remains marginal; only h=0.004 passed the declared local-curvature screens. The corrected operator is representation consistent on the tested curves, but its physical accuracy at the cusp is unestablished.

   The final Stage 09 runnable guard uses denser screening than some archived runs and may stop earlier on reproduction. Inspect loaded-source archives when comparing results. Stage 07 remains stopped; Stages 08 and 09 are complete. Never reset their clocks or overwrite their output.

2. **Create one bounded local study after assignment.**

   Use `10_hopf_cusp_advection_events_local`, or the next unused numbered sibling. Start its clock at the beginning of the assigned agent's reading/setup, not the first numerical launch. This prompt-writing turn does not start that clock. A preparation helper may copy sources, but adapt inherited inputs, task text, limits, hard-coded floors, event assumptions, and output paths rather than blindly rerunning a prior launcher.

   | Resource | Limit |
   | --- | --- |
   | Total assigned campaign, including implementation and reporting | 60 minutes |
   | Heavy computation | Finish by minute50; reserve10 minutes for handoff |
   | Numerical processes / invocation length | One at a time / at most20 minutes |
   | Julia and effective FFTW threads | Four; BLAS/OpenMP/MKL one |
   | RSS / minimum host available RAM | Below8 GiB / above8 GiB |
   | Minimum disk free / new output | Above10 GiB / below2 GiB |
   | Evolving nodes | At most1024 total |

   Recheck actual capacity and forecast from warmed pilot costs including output and event monitoring. Stage 09 peaked below1 GiB, but smaller cusp spacing can greatly restrict the Kelvin timestep. Prefer local insertion to global doubling. Preserve checkpoints and report incomplete coverage if a limit binds. Do not extend or restart the budget automatically.

   Retain Julia1.13.1, VortexPasta0.34.19, the project in `../04_helicity_64_three_cases`, and manifest SHA256 `5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d`. No package changes or installed-source edits. Keep R=1, L=2pi, Gamma=2.0826013772617338, core a=0.001, Delta=0.615, periodic `KaiserBesselSplitting`32^3/rtol1e-8, NUFFT sigma1.5/support6, source/near/diagnostic quadrature10, quintic splines, and RK4. Reuse the validated Stage 09 correction and affected-region panel quadrature. Initially hold physical half-length h=0.004 fixed. No forcing, added dissipation, smoothing, core tuning, or helicity projection.

3. **Audit the reconstruction map before evolving.**

   The installed `src/Timestepping/advect.jl` recomputes knots and spline coefficients after an accepted timestep; RK substeps preserve the base knots. This suggests an additional representation effect to measure, not an already established bug or dominant cause.

   Use the exact common physical spline in `../09_hopf_physical_scale_consistency_local/inputs/shared_postcut.jls`, whose time is0.6219648108727406. It is the Stage 08 distance-rule post-cut curve before refinement. Construct copies and exact knot-inserted representations; do not substitute separately evolved or separately reconnected curves.

   On those copies, test zero-displacement reconstruction using the actual accepted-step update path, with refinement and topology operations excluded. Compare it with reconstruction that retains the original knots. Record unchanged node coordinates, changes in knots/coefficients, actual curve shape, derivatives/curvature, and native/geometric helicity. Distinguish a change of parameterization from a change of geometric shape: common-parameter differences alone are not a geometric distance when knots change. Use converging arclength samples and independent closest-curve/shape comparisons, with sampling uncertainty.

   Separate node advection, accepted-step reparameterization/refitting, knot insertion, and coarsening in the accounting. A nonzero zero-displacement shape change should be reported and checked under refinement; do not call it physical motion. If negligible, record that result and move on. A fixed-knot update is a controlled short diagnostic alternative, not automatically a validated replacement for long-time parameterization management.

4. **Resolve geometry and velocity before the first nonzero step.**

   Pre-refine the same saved curve using exact spline knot insertion around both cusp regions. Check shape and derivatives against the original curve before and after solver initialization. Restore exact coefficients/knots if initialization refits them; recompute corrected fields and all timestep restrictions.

   Start with a shared physical spacing floor0.008 for the comparison. If the achieved resolution is inadequate, consider0.004 within the same budget and node cap. The floor is a lower bound, not the achieved spacing: insertion rules and child-length constraints can still leave kappa*spacing above the target. Measure between nodes, reuse continuous-curvature checks where appropriate, and record violations. Aim initially for kappa*spacing<=0.5 in the cusp, with direct velocity interpolation checks deciding whether this is sufficient.

   Keep node spacing, local integration half-length h=0.004, and core a=0.001 separate. Reducing node spacing must not silently reduce h or a. The Stage 09 local correction handles boundaries spanning multiple spline intervals. Maintain the same physical ceiling, floor, and displacement restrictions for the representation pair; different refinement levels are explicit numerical comparisons. Do not assume that lowering the floor alone refines the curve or fixes an underresolved velocity peak.

   Form two independently resolved representations of the same physical spline, without exceeding1024 nodes; avoid complete doubling if that would exceed the cap. At common independent physical locations near the cusp, compare the velocity interpolant with directly recomputed corrected fields obtained through exact insertion of those target locations. Include off-node targets and peak regions, not just the old nodes. Report normal and tangential components, relative L2 and maximum errors, and target-sampling sensitivity. A provisional engineering target is roughly1% relative normal interpolation error in the cusp, justified and declared before choosing a representation. Use geometry-based and velocity-error-based insertion if necessary; do not fit the representation to H=2.

   Choose the smallest pair that provides meaningful resolution evidence. If the target cannot be met within the node/core/timestep constraints, deliver that measured limitation rather than launching underresolved dynamics and labeling it convergence.

5. **Run controlled one-step and short-interval comparisons.**

   Initially hold the mesh/refinement schedule fixed after adequate pre-refinement, so timestep changes do not also change when nodes are inserted or removed. Disable coarsening for that isolated check. Keep the motion and curvature monitored and stop if the fixed representation loses the required resolution. This temporary restriction is an explicit diagnostic configuration, not an unreported production policy.

   Compare one small RK4 step with two half steps from the same state. Use a common timestep no larger than either representation's allowable value; retain maximum-dt, Kelvin, velocity/displacement, and rejection protections. If an adaptive restriction forces different accepted steps, report it rather than calling the result a fixed-step comparison. Compare the ordinary accepted-step reconstruction with a fixed-knot diagnostic only if the preceding audit warrants that intervention. Do not combine several unexplained algorithm changes in one claimed improvement.

   Separate accumulated evolution from reconstruction and refinement jumps. Check common-location velocity, actual curve shape, geometric helicity, native helicity, energy using corrected streamfunction, and event minima. Restore adaptive refinement only after the fixed-schedule test is understood, and measure its additional effect. Cases with a changed floor, parameterization policy, or prescribed starting geometry are controlled interventions, not exact continuations of Stage 09.

   Declare interval targets before launch. Use short pilots to establish stable timestep/refinement behavior, then attempt the original elapsed0.02 only if event handling, accuracy, and cost support it. Intermediate one-step results can diagnose errors but cannot stand in for that trajectory. Retain the provisional absolute H/Gamma^2 history sensitivity target around0.02, together with direct interpolation and independent geometry evidence. Predeclare geometric/sampling tolerances appropriate to the core and achieved spacing. Report the full common interval, actual coverage, maxima and endpoints; do not shorten the acceptance window after seeing the results.

6. **Classify the encounter without a circular continuation gate.**

   An approaching minimum at distance about0.04065 is about41 core radii away at fixed a=0.001. The threshold0.06 is a model setting, not evidence of resolved GPE core overlap. Distinguish: a geometric close minimum; negative direct separation velocity; eligibility under a chosen reconnection criterion; an actual topology-changing event; and physical validity of that model.

   Track corresponding minima from the initial spline through the resolved short evolution, using physical arclength neighborhoods and periodic geometry. Confirm candidate minima continuously across interval boundaries, with stationarity/boundary checks and directly recomputed corrected velocities at the minimizing locations. Reuse the Stage 09 independent checks. Sparse per-interval sampling alone already missed an encounter; a denser screen still is not a certified global-minimum algorithm. Use conservative candidate bounds and adaptive refinement where feasible, and state residual detection limitations. Deduplicate neighboring detections of the same physical minimum.

   Evaluate installed reconnection rules on copies of the relevant frozen states, including approach, endpoint-length, angle and candidate-selection gates. Record actual acceptance/rejection reasons under both representations. Do not silently mutate an evolving case during this audit. Stage 08 demonstrated that endpoint-length acceptance itself depends on discretization; a rejection does not establish physical safety, and a guard trigger does not prove a physical reconnection. Negative tangent products bypass cos_max, which is not a tunable near-antiparallel tolerance.

   If the encounter disappears or shifts substantially as cusp advection converges, quantify that numerical dependence. If it persists robustly, investigate its reconnection neighborhood on frozen states before demanding a longer reconnection-free trajectory. Do not require passing the long isolation test as a prerequisite to investigating the event that prevents it. At an encounter, checkpoint and classify; do not repeatedly shrink the window or relax the distance/approach guard merely to finish.

   A conditional frozen-state reconnection prototype may use physical-arclength neighborhoods and geometric construction, with the same acceptance and resulting physical curve under knot insertion. Document any new neighborhood/bridge parameter, curvature/continuity, outside-patch shape change, topology, length, energy, and geometric/native helicity effects. This is an explicit model variant, not a verified GPE prescription. Do not force helicity conservation or select bridge geometry by paper agreement. Ensure deterministic candidate application; the fast method's nthreads=1 did not ensure serial callbacks in Stage 08. Keep field computation at four threads.

   A full trajectory with new event treatment requires independently validated construction and an explicitly declared model/configuration. The inherited Stage 09 driver enforces `NoReconnections` and is isolation-only; do not reuse it unchanged for a full Hopf run. A documented frozen-state diagnosis is an acceptable campaign result if safe, consistent continuation is not yet established. No automatic extension to native t=1.2/3/10 is requested in this stage.

7. **Preserve physical and diagnostic limitations.**

   Retain the Stage 09 correction as a numerically checked prototype; h/a=4 and its physical accuracy remain unresolved. Hold h fixed while separating advection errors. Only if those errors become controlled and budget remains, use one nearby physical-length comparison to measure model sensitivity. Do not reduce h toward/below the core to manufacture convergence, change a, or introduce an unvalidated finite-core/higher-order model in the same comparison.

   Keep raw signed native H/Gamma^2 and independent sum(Wr)+2sum(Lk) on the actual splines. Use converging physical samples and retained compact-lift, winding and image-link checks. Compare identical physical sampling locations on identical curves. Account for changing parameterizations in shape comparisons. Record interpolation/refinement jumps without subtracting them, and do not call the remaining change a physical helicity source. A matching diagnostic does not establish matching dynamics.

   The retained paper/reference directory is `/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016/`. Exact prepared Hopf centerlines, R/xi, circulation and physical clock conversion remain unestablished; local GPE parameters are not paper inputs. The paper's regularization during overlap and its later helicity retention are distinct targets. These prescribed-post-cut tests predict no independent reconnection time and cannot claim the paper's trough or recovery. Use native/elapsed clocks; only a fixed handedness reversal for display. No clock fit, amplitude offsets, smoothing, artificial dissipation, twist correction, or H=2 constraint. A new GPE campaign is outside scope.

8. **Deliver the tested implementation and a clear next decision.**

   Supply `REPORT.txt`, `REPRODUCE.txt`, a runnable comparison, complete configurations, source/input hashes, archived loaded source versions, monitored resources, exact checkpoints for executed trajectories, tables and plots. Include zero-displacement reconstruction results, pre-refinement and direct-velocity resolution evidence, timestep/refinement accounting, continuous event classification, and accepted versus achieved coverage. Verify preservation of earlier inputs and installed sources.

   The decision record must distinguish: local-field consistency (inherited and spot-checked where necessary), cusp interpolation resolution, reconstruction/time-integration sensitivity, encounter persistence, reconnection-model validation, and physical accuracy. State which criteria passed, failed, or were not reached. If no trajectory passes, deliver a reproducible cause/limitation and the smallest next justified experiment. Do not allocate a follow-up campaign automatically or spend the reporting reserve on additional trials.

   Keep the user informed during assigned execution and finish with links to the report/comparison, the strongest measured conclusion, resource use, and remaining uncertainty. This prompt supersedes prompt04's experimental sequence for the newly assigned campaign only; it does not reopen a completed or stopped study.

Primary references: [VortexPasta Filaments](https://jipolanco.github.io/VortexPasta.jl/dev/modules/Filaments), [Timestepping](https://jipolanco.github.io/VortexPasta.jl/dev/modules/Timestepping), [BiotSavart](https://jipolanco.github.io/VortexPasta.jl/dev/modules/BiotSavart), [Reconnections](https://jipolanco.github.io/VortexPasta.jl/dev/modules/Reconnections), and [PRA paper](https://doi.org/10.1103/PhysRevA.94.043605). Installed0.34.19 source and the retained published paper govern differences from current online documentation.
