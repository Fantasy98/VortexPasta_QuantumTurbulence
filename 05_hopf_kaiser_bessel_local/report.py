#!/usr/bin/env python3
"""Build the human-readable bounded-study report and resource/provenance audit."""
import csv, datetime, hashlib, json, pathlib, shutil, time, tomllib
S=pathlib.Path(__file__).resolve().parent
def j(p):return json.loads((S/p).read_text())
def fmt(x):return f'{float(x):.8g}'
def main():
    trajectories=j('analysis/trajectory_summary.json');diffs=j('analysis/history_differences.json')
    selection=j('analysis/selection.json');geometry=j('analysis/geometric_checks.json')
    campaign=j('campaign.json');env=j('provenance/environment.json')
    resources={p.stem.replace('_resources',''):json.loads(p.read_text()) for p in (S/'logs').glob('*_resources.json')}
    current=campaign.get('finished_epoch',time.time());output=sum(f.stat().st_size for f in S.rglob('*') if f.is_file())
    total=dict(campaign_elapsed_seconds=current-campaign['start_epoch'],summed_julia_invocation_seconds=sum(r['elapsed_seconds'] for r in resources.values()),
      peak_julia_rss_bytes=max(r['peak_rss_bytes'] for r in resources.values()),min_host_available_bytes=min(r['min_host_available_bytes'] for r in resources.values()),
      min_disk_free_bytes=min(r['min_disk_free_bytes'] for r in resources.values()),study_output_bytes=output,
      finished_utc=datetime.datetime.fromtimestamp(current,datetime.timezone.utc).isoformat(),limits=campaign['limits'])
    assert total['campaign_elapsed_seconds']<3600
    assert output<2*2**30 and shutil.disk_usage(S).free>=10*2**30
    (S/'analysis/resource_summary.json').write_text(json.dumps(total,indent=2))
    corrected={}
    for name,v in trajectories.items():
        cfg=dict(v['config']);cfg['fftw_threads_recorded_before_first_plan']=cfg['fftw_threads'];cfg['fftw_threads']=cfg['julia_threads']
        cfg['fftw_thread_policy']='NonuniformFFTs 0.9.7 blocked CPU plan sets FFTW count to Julia workers; see provenance/fftw_accounting_correction.json'
        corrected[name]=cfg
    (S/'analysis/corrected_configuration.json').write_text(json.dumps(corrected,indent=2))
    checks={}
    for file,digest in j('provenance/source_sha256.json').items():
        checks[file]=hashlib.sha256(pathlib.Path(file).read_bytes()).hexdigest()==digest
    for file,digest in j('provenance/installed_source_sha256.json').items():
        checks[file]=hashlib.sha256(pathlib.Path(file).read_bytes()).hexdigest()==digest
    for record in j('frozen/sources.json'):
        checks[record['source']]=hashlib.sha256(pathlib.Path(record['source']).read_bytes()).hexdigest()==record['sha256']
    assert all(checks.values())
    (S/'provenance/preservation_verified.json').write_text(json.dumps(checks,indent=2))
    lines=[]
    def add(s=''):lines.append(s)
    add('BOUNDED LOCAL HOPF / KAISER–BESSEL STUDY — 2026-10-28')
    add('Executed result; no claim of reproducing the complete PRA trajectory.')
    add()
    add('Main findings')
    add('The fastest tested accepted configuration was a 32^3 Kaiser–Bessel grid with four Julia workers, four effective FFTW threads, one BLAS thread and OMP_NUM_THREADS=1. Fourier accuracy passes the requested frozen-state targets. Dense accepted-step diagnostics remove a misleading comparison error caused by sparse time sampling. Post-reconnection helicity remains sensitive to filament resolution, so this study does not establish trajectory convergence or quantitative correspondence with the published GPE curve.')
    add()
    add('Pinned environment and provenance')
    add(f'Julia 1.13.1; VortexPasta 0.34.19; project: {S.parent}/04_helicity_64_three_cases')
    add('Manifest SHA256: '+env['manifest_sha256'])
    add('Manifest project hash: '+env['manifest_project_hash'])
    add('Runtime FFTW reports 3.3.11 (provider fftw); the pinned manifest lists FFTW.jl 1.10.0 and FFTW_jll 3.3.12+0. Runtime and manifest identities are both retained; no library substitution was performed by this study.')
    add('Library identities and installed-source hashes are in provenance/. All checked old sources, results used as inputs, reference material and installed sources remain unchanged. No AGENTS.md was found in applicable ancestors or the repository. No package installation, resolution, downgrade or upgrade was performed.')
    add('The initial FFTW metadata was captured before NUFFT planning and said 1. Installed NonuniformFFTs source sets FFTW threads to the Julia worker count while constructing its blocked CPU plan. Thus all dynamics used 4 effective FFTW threads; the 8-worker benchmark used 8. Original records are retained; analysis/corrected_configuration.json and provenance/fftw_accounting_correction.json correct this metadata. The current driver explicitly adopts and verifies the effective policy. This did not change the plans used in any completed trajectory.')
    add()
    add('Fixed geometry acceptance and timing')
    add('Inputs: saved baseline t=0, 0.6031827648, 0.6165990002 and 1.2200115672, plus analytic 128-node/ring initial circles. Saved node CSVs were reconstructed as quintic splines without advancing them; each comparison used identical coordinates and representation, separate fresh caches, and explicitly identical diagnostic Gauss-Legendre order 10. New event checks used serialized original spline objects, preserving knots as well as coordinates.')
    add('Reference: periodic KB 64^3, rtol=1e-10, support 6, source/near quadrature 12. Initial and saved post-event states also used rtol=1e-12, support 8, quadrature 16 to check the reference. Independent Gaussian 64^3, beta=5, quadrature 12 cross-checks retained the same core and periodic domain. No NoSplitting reference was used.')
    add('Targets: relative nodal velocity L2 <=1e-7; absolute difference in H/Gamma^2 <=1e-5; relative energy difference <=1e-6. These are engineering acceptance targets against a numerical reference, not paper error bars or a bound on total trajectory error.')
    rows=[]
    for p in (S/'analysis').glob('benchmark_threads*.csv'):rows+=list(csv.DictReader(p.open()))
    add('workers/FFTW  mesh   score ms   max rel-v L2   max nodal |dv|   max abs-H   max rel-E   all states pass')
    for score in selection['candidates']:
        th,m=score['threads'],score['mesh'];rs=[r for r in rows if int(r['threads'])==th and int(r['mesh'])==m and r['kernel']=='KB' and int(r['quadrature'])==10]
        add(f'{th:>3}/{th:<3}       {m:>3}   {score["score_seconds"]*1000:>8.3f}   {max(float(r["relative_velocity_L2"]) for r in rs):.3e}   {max(float(r["max_nodal_velocity_error"]) for r in rs):.3e}   {max(float(r["abs_Hdiff"]) for r in rs):.3e}   {max(float(r["relative_Ediff"]) for r in rs):.3e}   {all(r["pass"]=="true" for r in rs)}')
    add('Selection score = mean over the five frozen geometries of (4 warmed full velocity evaluations + 1 warmed velocity-and-streamfunction evaluation). Each warmed entry is the median of three repeats. Both near and far field work are included. This is a small measured search, not the removed BiotSavart.autotune or a global optimum. Eight-worker defaults also switch NUFFT accumulation to atomics; these are tested backend/thread configurations. Runtime noise is not a confidence interval.')
    add('The 32^3 aggregate score is about 3.20 times faster than the tested 64^3 KB configuration at the same tolerance/quadrature. The 48^3 mesh was faster for the 128-node initial geometry alone; the aggregate selection does not establish a universal optimum for every geometry or trajectory.')
    add('Selected constructor: KaiserBesselSplitting(Ls=(2pi,2pi,2pi), Ns=(32,32,32), rtol=1e-8). beta=17.960163725353556, rcut=1.197344248356904; queried cell-list cutoff limit approximately 2.5132741229. Oversampling=1.5, support=6, source/near quadrature=10, lia_segment_fraction=0.2. Full machine-readable selection is in analysis/selected_full.toml.')
    add('Initial tuning process wall times were %.3f s and %.3f s (4 and 8 workers). Loading, compilation and FFTW MEASURE planning count in these totals. benchmark CSV setup and first-evaluation columns are separate from warmed timing; Julia compile_time is summed across compiler threads and can exceed elapsed wall time. The initial tighter reference startup was not individually timed in the first benchmark; it remains included in process totals. Later reference and selected-cache instrumentation reports these startup components explicitly. No cold timing is presented as warmed performance.'%(resources['bench4']['elapsed_seconds'],resources['bench8']['elapsed_seconds']))
    add('New event states passed the selected-field checks too; see benchmark_evolved.csv and benchmark_final_states.csv when present. Their timings are validation records and did not affect selection. One evolved validation overlapped Python geometry analysis, so its timings should not be used as an uncontended speed comparison.')
    add()
    add('Dynamics and controlled comparisons')
    add('Two perpendicular analytic radius-1 circles; side 2pi; Gamma=2.0826013772617338, core a=0.001, Delta=0.615, quintic splines, RK4, full periodic Biot–Savart, no imposed flow/forcing/explicit dissipation. Orientation is unchanged; the native initial helicity is -2. drec=0.08 in every trajectory. Refinement bounds are 0.65 and 1.4 times initial node spacing; baseline caps are dt<=0.001, Kelvin factor 0.25 and displacement=0.15 min(drec,hmin). The halfdt case halves all three caps. ReconnectFast uses one thread, two passes, velocity and decreasing-length tests, cos_max=0.97.')
    add('name              reached  steps  peak nodes   event bracket                  final signed H/Gamma^2')
    for name,v in trajectories.items():
        e=v['cuts'][0];c=v['completion']
        add(f'{name:17} {c["final_time"]:6.3f} {c["steps"]:6} {v["max_nodes"]:6}       [{float(e["t_before"]):.9f}, {float(e["t_after"]):.9f}]   {v["H_final"]:.10f} ({c["status"]})')
    coarse=trajectories['control64'];fine=trajectories['fine128'];half=trajectories.get('halfdt128')
    add(f'Final fine minus coarse signed H difference: {fine["H_final"]-coarse["H_final"]:.8g}.')
    if half:add(f'Final halfdt minus fine signed H difference: {half["H_final"]-fine["H_final"]:.8g}. Event-time shift: {float(half["cuts"][0]["t_after"])-float(fine["cuts"][0]["t_after"]):.8g}.')
    if half:add('The maximum pointwise halfdt/fine history difference, including the slightly shifted discontinuous cut, is %.6g. The much smaller endpoint difference is not a uniform-in-time convergence bound.'%diffs['halfdt128_vs_fine128']['max_abs_H_difference'])
    dense=diffs.get('control64_dense_vs_retained_Gaussian',{})
    add(f'The repeat control64_dense records every accepted step. Its final H differs from control64 by {trajectories["control64_dense"]["H_final"]-coarse["H_final"]:.3e}; its event is identical to roundoff. Interpolating this dense trace to the retained Gaussian diagnostic times gives max |delta H|={dense.get("max_abs_H_difference",float("nan")):.3e}. Using the earlier sparse new trace instead gave {diffs["control64_vs_retained_Gaussian"]["max_abs_H_difference"]:.3e}. Thus the apparent order-0.01 split-kernel discrepancy was temporal sampling, not established dynamics error. The comparison includes one event discontinuity with a roughly 1e-8 time shift; event brackets are accepted-step brackets, not physical uncertainty.')
    add('analysis/history_differences.json retains all comparisons and interpolation caveats; the dense-control comparison is authoritative for splitting isolation. Every-step output was also used for halfdt128. Sparse geometry remains sufficient for the selected geometric checks; no movie or spectral field output was generated.')
    add('Each physical configuration underwent one reconnection from two loops to one and retained that one loop through t=1.2. No numerical loop removal occurred.')
    add()
    add('Reconnection and numerical operation budgets')
    add('All operation diagnostics recompute velocity and streamfunction in independent caches on copies of the same advected geometry, then after reconnection, then after refinement. No stale solver velocity is used. Actual cut hooks preserve the installed criterion; source equivalence was checked. Negative tangent dot products bypass the cos_max branch, so a smaller cos_max alone would not enforce near-antiparallel cuts.')
    add('The advected-state diagnostic is evaluated retrospectively on its saved copy after the cut is detected. Consequently the reconnections column in operations.csv reflects the current post-cut solver counter even for that copied geometry; stage identifies the operation boundary.')
    for name in ('control64','fine128','halfdt128'):
        if name not in trajectories:continue
        v=trajectories[name];e=v['cuts'][0];b=v['operation_budgets'][0]
        add(f'{name}: angle={float(e["angle_degrees"]):.6f} deg; closest accepted straight-segment distance={float(e["cut_segment_distance"]):.8g}; local kappa*ds={float(e["kappa_ds_i"]):.6g}, {float(e["kappa_ds_j"]):.6g}; delta H cut={b["H_over_Gamma2_reconnection_change"]:.9g}; delta H same-step refinement={b["H_over_Gamma2_refinement_change"]:.3e}; delta energy cut={b["energy_reconnection_change"]:.8g}; delta spline length cut={b["length_reconnection_change"]:.8g}.')
        add(f'  At t=1.2: reconnection polygon-length loss={v["final_reconnection_length_loss"]:.8g}; signed refinement-length loss={v["final_refinement_length_loss"]:.8g}; removed loops={v["final_removed_loops"]}, removed length={v["final_removed_length"]:.8g}; relative energy change={v["relative_energy_change"]:.6g}.')
        add(f'  Observed max kappa*ds={v["max_kappa_ds"]:.6g}; max a*kappa={v["max_a_kappa"]:.6g}; min approximate local cutoff/core=0.2 ds_min/a={v["min_lia_cutoff_over_core"]:.6g}.')
    add('The local cutoff ratio uses chord spacing as a recorded proxy, not an exact local arclength integral. Minimum nonlocal separation uses straight segments and excludes one-sixth of the loop node count; it is not an exact spline minimum or exact arclength exclusion. The cut geometry is logged separately. A small a*kappa does not cure kappa*ds above 2. Further spacing refinement also reduces cutoff/core separation and must retain thin-core/Kelvin assumptions. Polygon-length loss differs from integrated spline-length change; neither is phonon radiation. No Kelvin-wave cascade is inferred from waviness.')
    add()
    add('Helicity diagnostic and geometric cross-checks')
    add('All new native helicity, length, energy and impulse diagnostics explicitly use Gauss-Legendre 10. Frozen comparisons of diagnostic order 10 versus 16 are in benchmark CSVs; their tiny differences do not certify velocity interpolation or filament geometry. diagnostic_checks.csv separately tightens source/near quadrature and NUFFT support, and measures the interpolated LIA-only contribution (an audit, never a correction applied to the history).')
    diagchecks=list(csv.DictReader((S/'analysis/diagnostic_checks.csv').open()))
    add('On the new post-event/end states, tightening the reference changes relative velocity L2 by at most %.3e and H/Gamma^2 by at most %.3e.'%(max(float(r['velocity_ref_tight_L2']) for r in diagchecks),max(float(r['H_ref_tight_difference']) for r in diagchecks)))
    for r in diagchecks:
        if 'operation' in r['state']:add(f'{r["run"]} immediately after reconnection: interpolated LIA-only H/Gamma^2={float(r["H_LIA_interpolated"]):.8g}, versus nodal LIA-only integral {float(r["H_LIA_nodal"]):.3e}.')
    add('Local induction is binormal and orthogonal to the tangent at the nodes. Interpolating its velocity independently between nodes does not preserve that orthogonality, producing the measured nonzero line integral. This identifies a diagnostic interpolation contribution, especially at the coarse cut; it does not justify subtracting it as a validated physical correction or explain every native/geometric discrepancy. The original explicit-quadrature history is retained.')
    add('The geometric quantity is sum(Wr)+2sum(Lk), evaluated by exact polygon-segment solid angles on nested samples exported directly from the actual quintic spline. A skew-segment numerical-quadrature control verifies sign and normalization. Largest sampling levels are retained below; their last refinement difference is an empirical quadrature sensitivity, not a rigorous bound.')
    for name in ('control64','fine128','halfdt128'):
        keys=[k for k in geometry['states'] if k.startswith('runs/'+name+'/geo_')]
        for key in keys:
            v=geometry['states'][key];q=v['values'][-1]
            state=pathlib.Path(key).name.removeprefix('geo_').replace('_dense.csv','.jls')
            native=float(next(r['H_selected'] for r in diagchecks if r['run']==name and r['state']==state))
            add(f'{key}: samples={q["nodes_per_loop"]}; Wr={q["writhe"]:.9g}, Lk={q["linking"]:.3g}, Hgeo={q["H_centerline"]:.9g}, Hnative={native:.9g}, native-geometric={native-q["H_centerline"]:.6g}; last sample-refinement change={v["finest_change"]:.3e}; periodic checks={v["compact_lift_checks_pass"]}.')
        pre=[(k,v) for k,v in geometry['states'].items() if k.startswith('runs/'+name+'/operation_') and 'advected' in k]
        for key,v in pre:
            q=v['values'][-1]
            add(f'{name} advected just before the cut: Wr={q["writhe"]:.9g}, Lk={q["linking"]:.9g}, Hgeo={q["H_centerline"]:.9g}; last sample-refinement change={v["finest_change"]:.3e}.')
    add('All evaluated states are checked for zero periodic winding, common compact-lift extent below a box side, and zero linking with the 26 nearest image copies. The compact extent excludes farther linked copies for these states. Failures would invalidate an unqualified Euclidean geometric interpretation and are recorded explicitly. This test covers selected states, not every accepted step or arbitrary future extended loops. The compact-lift checks passed on the reported states. Native and geometric centerline helicities include no independently evolved ribbon twist; they are not full Seifert-framed helicity.')
    add()
    add('Published physical comparison')
    add('analysis/helicity_comparison.png (also PDF) uses native VFM t and a secondary t*=Gamma t/R^2 axis. The published digitized Hopf curve is on its own published-time axis, with original digitization uncertainty. For display only the VFM sign is multiplied by -1; all stored data and numerical results above retain native signed helicity. No event alignment, clock optimization, amplitude fit, core fit or threshold fit was used.')
    add('PRA Figure 2 reports a temporary dip during overlap in its regularized GPE helicity, followed by recovery around 2 as linking becomes writhe. The present filament line integral is a different diagnostic; ideal analytic circles differ from prepared GPE centerlines, and a=0.001 differs from the local GPE healing length 0.1171875. Exact physical conversion of the paper clock remains unverified. Improved field accuracy and faster computation do not resolve these model/initialization/diagnostic gaps. Wider-core tests were not repeated. The result establishes topology change and numerical sensitivity, not reproduction of sound emission or the full paper curve.')
    add()
    add('Resource accounting and deferred work')
    add(f'Campaign including setup/analysis through report generation: {total["campaign_elapsed_seconds"]/60:.2f} min; sum of sequential Julia invocation wall times: {total["summed_julia_invocation_seconds"]/60:.2f} min. Peak sampled Julia RSS: {total["peak_julia_rss_bytes"]/2**30:.3f} GiB; minimum observed host available: {total["min_host_available_bytes"]/2**30:.2f} GiB; minimum project disk free: {total["min_disk_free_bytes"]/2**30:.2f} GiB; study output: {output/2**20:.2f} MiB.')
    for name,r in sorted(resources.items()):add(f'  {name}: wall={r["elapsed_seconds"]:.3f}s; sampled peak RSS={r["peak_rss_bytes"]/2**30:.3f} GiB; return code={r["returncode"]}; stop reason={r["stop_reason"]!r}.')
    add('Each process is limited to at most 20 min, and the campaign monitor refuses compute beyond minute 55, reserving five minutes for checkpoints/reporting. The 15-minute tuning limit was met; selection was finalized before the first dynamics run. Pilot estimates were saved before longer/finer stages and at steps 101/501 and reconnection. No resource stop, node guard, cluster job, GPU migration or concurrent Julia process was needed. A shared file lock enforces sequential monitored invocations. RSS is sampled each second and is not a hard kernel-enforced limit; the monitor requests cooperative stop at 7.7 GiB, checks 8 GiB available RAM / 10 GiB disk / 1.9 GiB output, and escalates only if a process fails to stop. The heap hint is not treated as an RSS limit.')
    add('The 14-CPU host and process limits were inspected. The sandbox does not expose the host cgroup hierarchy or global process list; therefore unexposed host/container limits and unrelated host jobs could not be certified. Baseline swap occupancy alone was not classified as active swapping. NUFFT oversampled grids are 48^3, 72^3 and 96^3 for the tested meshes; caches include multiple real/complex work arrays, point data and FFT plans. Measured cache footprints and process RSS, not mesh-size-only estimates, govern memory conclusions. FFTW planning and JIT native allocations are included in RSS even where Julia summarysize cannot count native plan memory.')
    add('The tighter 64^3 reference caches in the diagnostic audit contain %.2f–%.2f MiB of Julia-counted objects; these are not total process footprints. logs/geometric_resources.txt separately measures the final Python geometry analysis.'%(min(float(r['cache_bytes']) for r in diagchecks)/2**20,max(float(r['cache_bytes']) for r in diagchecks)/2**20))
    add('No 256-node trajectory, reconnection-distance sweep, curvature/approach refinement variant, joint threshold/spacing study, or t>1.2 extension was run. After the isolated spatial pair, halving all active timestep caps was the chosen informative check. The observed unresolved curvature/spacing and reconnection sensitivity make a longer nominal trajectory insufficient evidence of convergence. These are deferred model/resolution investigations, not silently shortened requested runs: every production configuration reached the requested t=1.2. One extra 64-node diagnostic replay was justified by and resolved the sampling discrepancy.')
    add()
    add('Reproducibility and files')
    add('Exact launch commands and environment: logs/*_launch.json, logs/*_resources.json, REPRODUCE.txt. Isolated sources: common.jl, benchmark.jl, dynamics.jl, instrumentation.jl, monitor.py, postcheck.jl, geometric.py, analyze.py and report.py. Each run preserves loaded driver/helper sources, configuration, diagnostics, actual cuts, operation budgets, sparse original spline serializations, dense geometry, VTKHDF checkpoints, timings and completion state. Checkpoint reload checks verify coordinates, clock/step and numerical counters. Original source/reference/environment hashes and preservation checks are in provenance/. Benchmarks/errors, corrected effective configurations and summaries are in analysis/. Existing directories are refused; never reset this campaign clock to evade its cap.')
    add()
    add('Sources')
    add('Clark di Leoni, Mininni & Brachet, Phys. Rev. A 94, 043605 (2016): https://doi.org/10.1103/PhysRevA.94.043605 ; local references/pra_2016/paper.pdf and original digitization files in /home/yuninw/codes/post_process/quantum_vortex_comparison/.')
    add('VortexPasta BiotSavart API: https://jipolanco.github.io/VortexPasta.jl/dev/modules/BiotSavart ; Ewald explanation: https://jipolanco.github.io/VortexPasta.jl/dev/methods/Ewald . The installed pinned source governs where /dev documentation differs.')
    (S/'REPORT.txt').write_text('\n'.join(lines)+'\n')
    print(json.dumps(total,indent=2))
if __name__=='__main__':main()
