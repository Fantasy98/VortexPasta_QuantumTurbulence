#!/usr/bin/env python3
"""Finalize the bounded diagnosis after all monitored numerical work has exited."""
import pathlib,json,hashlib,csv,time,datetime,tomllib,re
S=pathlib.Path(__file__).resolve().parent;A=S/'analysis'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    campaign=json.loads((S/'campaign.json').read_text())
    assert campaign['status']=='active','Preserve a completed campaign; do not reset or refinalize its clock'
    inputs=json.loads((S/'provenance/input_hashes.json').read_text());changed=[]
    for f,h in inputs.items():
        p=pathlib.Path(f)
        if not p.exists() or digest(p)!=h:changed.append(f)
    preserve={'checked_files':len(inputs),'changed':changed,'all_unchanged':not changed,'checked_epoch':time.time()}
    (A/'preservation_check.json').write_text(json.dumps(preserve,indent=2));assert not changed,changed
    invocations={p.name.removesuffix('_resources.json'):json.loads(p.read_text()) for p in (S/'logs').glob('*_resources.json')}
    launches=list((S/'logs').glob('*_launch.json'));assert len(launches)==len(invocations),'A monitored process has not finished'
    source_errors=[]
    for p in launches:
        label=p.name.removesuffix('_launch.json');r=json.loads(p.read_text());archive=S/'provenance'/('sources_'+label)
        for name,h in r['source_sha256'].items():
            if not (archive/name).exists() or digest(archive/name)!=h:source_errors.append((label,name))
    assert not source_errors,source_errors
    (A/'source_archive_check.json').write_text(json.dumps({'invocations':len(launches),'all_recorded_source_hashes_match_archives':True},indent=2))
    m=json.loads((A/'trajectory_metrics.json').read_text());diff=json.loads((A/'history_differences.json').read_text());ops=json.loads((A/'operation_budgets.json').read_text());geo=json.loads((A/'independent_geometry.json').read_text());shapes=json.loads((A/'shape_comparison.json').read_text())
    names=['fast_shared','distance_shared','distance_inserted']
    finalgeo={}
    for n in names:
        values=[v for k,v in geo['states'].items() if k.startswith('runs/'+n+'/curve_')]
        assert len(values)==1;finalgeo[n]=values[0]
    now=time.time();endcompute=max(r['started_epoch']+r['elapsed_seconds'] for r in invocations.values())
    resources={'campaign_start_utc':campaign['start_utc'],'campaign_wall_minutes':(now-campaign['start_epoch'])/60,'last_monitored_computation_minute':(endcompute-campaign['start_epoch'])/60,'summed_monitored_wall_seconds':sum(r['elapsed_seconds'] for r in invocations.values()),'peak_sampled_rss_bytes':max(r['peak_rss_bytes'] for r in invocations.values()),'min_host_available_bytes':min(r['min_host_available_bytes'] for r in invocations.values()),'min_disk_free_bytes':min(r['min_disk_free_bytes'] for r in invocations.values()),'output_bytes_before_final_report':sum(p.stat().st_size for p in S.rglob('*') if p.is_file()),'max_invocation_seconds':max(r['elapsed_seconds'] for r in invocations.values()),'max_evolving_nodes':max(v['peak_nodes'] for v in m.values()),'invocations':{k:{q:v[q] for q in ['elapsed_seconds','returncode','peak_rss_bytes','stop_reason']} for k,v in invocations.items()},'limitations':'Sampled/cooperative guards, not hard kernel RSS limits. Very short processes can finish between RSS samples. No remote/GPU work or concurrent numerical processes.'}
    assert resources['campaign_wall_minutes']<60 and resources['last_monitored_computation_minute']<50
    assert resources['max_invocation_seconds']<1200 and resources['peak_sampled_rss_bytes']<8*2**30 and resources['min_host_available_bytes']>8*2**30 and resources['min_disk_free_bytes']>10*2**30
    assert resources['max_evolving_nodes']<=1024 and resources['output_bytes_before_final_report']<2*2**30
    (A/'resources.json').write_text(json.dumps(resources,indent=2))
    validation=diff['distance_inserted_minus_distance_shared'];pair=diff['distance_shared_minus_fast_shared']
    decision={'status':'Completed bounded failure diagnosis; no validated improved candidate','position_preservation_pass':True,'saved_curve_representation_invariance_pass':False,'event_acceptance_invariance_pass':False,'source_near_diagnostic_quadrature_checks_pass':True,'unchanged_restart_pass':True,'trajectory_sensitivity_target':.02,'trajectory_sensitivity_pass':False,'measured_postcut_max_native_sensitivity':validation['native_after_both_cuts']['max_abs'],'measured_postcut_max_tau_sensitivity':validation['event_normalized_postcut']['max_abs'],'paper_window_coverage_pass':False,'executed_endpoints':{n:v['end_time'] for n,v in m.items()},'runnable_comparison':'run_comparison.sh','case_files':['cases/'+n+'.toml' for n in names],'checkpoints':{n:{'file':'runs/'+n+'/final.jls','sha256':digest(S/'runs'/n/'final.jls')} for n in names},'deferred':['No extension to 1.2, 3 or 10: accuracy gate fails','No custom reconnection prescription','No fourth fast_inserted branch','No local-field-setting trajectory or matched-physical-local-length trajectory','No expensive GPE campaign or paper calibration'],'reason':'Same initial physical spline, fixed physical thresholds and refinement policy, but knot insertion changes acceptance and later geometry/helicity by far more than0.02.'}
    (A/'decision.json').write_text(json.dumps(decision,indent=2))
    columns=['case','end_time','final_H_signed','chord_distance','curved_distance_installed_tight','curved_distance_independent_confirmed','curved_angle_independent','peak_nodes','min_integrated_local_over_core','max_sampled_kappa_ds']
    with (A/'trajectory_summary.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=columns);w.writeheader()
        for n in names:w.writerow({'case':n,**{k:m[n][k] for k in columns[1:]}})
    table='\n'.join(f"{n:20s} {m[n]['event_bracket'][0]:.9f}..{m[n]['event_bracket'][1]:.9f}  {m[n]['final_H_signed']:.9f}  {m[n]['curved_distance_independent_confirmed']:.9f}  {m[n]['curved_angle_independent']:.5f}" for n in names)
    optable='\n'.join(f"{n:20s} {ops[n]['sums']['cut']['delta_H']:+.9f} {ops[n]['sums']['insertion']['delta_H']:+.9f} {ops[n]['sums']['coarsening']['delta_H']:+.9f} {ops[n]['remaining_evolution']:+.9f} {ops[n]['total_change']:+.9f}" for n in names)
    geotable='\n'.join(f"{n:20s} {finalgeo[n]['values'][-1]['H_centerline']:.9f} {finalgeo[n]['finest_change']:.7f} {m[n]['final_H_signed']-finalgeo[n]['values'][-1]['H_centerline']:+.7f}" for n in names)
    report=f'''HOPF RECONNECTION CONSISTENCY — EXECUTED BOUNDED DIAGNOSIS, 2026-11-04

Outcome: no validated improvement toward the published evolution. Three controlled
branches reached the declared endpoint t=0.80. Shape-preserving insertion changes
event acceptance and post-cut evolution; the observed sensitivity exceeds 0.02.
Runnable comparison: run_comparison.sh; exact commands: REPRODUCE.txt.
Decision/checkpoint hashes: analysis/decision.json. This is not a paper reproduction.

Scope and preservation
Stage 07 was stopped by the user. Its HANDOFF.txt was read and its completed fixed-
curve checks reused in place. Its clock and partial trajectory were not overwritten
or restarted. Stage 08 starts conservatively at 2026-11-04T16:57:20Z, including prompt
reading/setup, and ends after {resources['campaign_wall_minutes']:.2f}minutes. All {len(inputs)}
hashed prior input/reference/installed-source files are unchanged. Stage 05/06 reports,
the detailed audit, operation budgets, geometry checks, previous prompt and installed
source informed this investigation. Reused stage 07 work is not counted as new runs.

The pinned Julia 1.13.1 / VortexPasta 0.34.19 environment was asserted in every Julia
invocation; manifest SHA256: 5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d.
No packages, installed source or previous studies were changed. R=1,L=2pi,
Gamma=2.0826013772617338,a=0.001,Delta=0.615. Full periodic Biot-Savart, quintic splines,
RK4, KaiserBesselSplitting 32^3 / rtol 1e-8, sigma 1.5 / support 6, source/near/diagnostic q10,
local fraction 0.2 in all trajectories. Four Julia/effective FFTW threads; BLAS/OMP/MKL 1.
No Fourier tuning, smoothing, helicity projection, artificial dissipation or core fit.

Identical-curve saved-state audit
Stage 07 used approach, immediate pre-cut, immediate post-cut and evolved post-cut
original splines, with one exact midpoint-insertion level. Full coverage stays below
the cap:276->552,278->556,278->556,374->748nodes. Common original parameter samples
agree within 3.7e-15. Coefficients/knots were preserved using native spline insertion;
the curves were not silently refitted. Geometric integrals use the SAME physical
sample locations for both representations, with three nested sampling levels and
zero-winding/compact-lift/26-nearest-image-link checks. Those checks pass.

At the immediate post-cut state, native inserted-minus-original H/Gamma^2=+0.008858593,
relative normal velocity change=0.010815144, maximum normal difference=0.403644.
This is shape motion sensitivity, not merely a tangential parameterization change.
Pre-cut H sensitivity is 9.49e-6; evolved-state sensitivity 3.05e-4. Native invariance
does not follow from roundoff preservation of spline geometry.

New separate source-q16 and near-q24 checks change post-cut H by at most 3.56e-10;
normal velocities change by less than2.5e-9 relative. Diagnostic q10->q16 changes H
by less than 1e-15. These checks isolate quadrature on identical representations;
they do not certify thin-core or representation accuracy.

New interpolation decomposition: preserving the original velocity interpolant through
insertion preserves post-cut H to 8.3e-15. Recomputing velocity at common original nodes,
then using the original interpolation grid, changes H by -0.000270258. Additional
midpoint samples and interpolation contribute the remaining +0.009128851. This is an
accounting decomposition, not a unique physical/interpolation error bound.

At common original nodes, midpoint insertion with fraction 0.2 halves the physical
local integration length. Using fraction 0.4 on the inserted representation restores
that length and reduces post-cut normal-velocity sensitivity to 2.26e-9, but native
H still changes by +0.009038070. This strongly identifies local-integration-length
dependence in the nodal velocity and a separate diagnostic sampling/interpolation
dependence. It does not validate fraction 0.4 along a trajectory.

Fractional local checks include 0.1, 0.2, 0.4. Post-cut original minimum local length/a
is 7.036 at 0.2,3.518 at 0.1; its sampled maximum length*curvature is 0.591 at 0.2 and 1.147
at 0.4. Evolved inserted0.1 reaches 0.959 core radii. Smaller fractions improve some
representation comparisons while losing core separation. Frozen insertion may create
spacings below the evolving floor; it is explicitly a diagnostic intervention. A
positive Kelvin period does not validate the slender-core approximation.
See reused representation.csv/field_setting_sensitivity.csv/representation_geometry.json
and new interpolation_decomposition.csv,separate_quadrature.csv,cusp_velocity.png.

Accepted geometry and rejection gates
On the SAME saved pre-cut physical spline, both installed rules cut the original
representation and reject the inserted representation. Fast gate diagnostics were
cross-checked against the installed return for 191825 cross-loop node pairs across
the two states / two representations. The near approach state has no accepted cut.
At the saved pre-cut state, actual fast cell-candidate counts are: original one
accepted, one closer-endpoint rejection,16 node-distance rejections; inserted one
length rejection,two closer-endpoint rejections,64 node-distance rejections.
The inserted candidate is approaching (dot=-0.193630) and within node distance 0.06,
but endpoint exchange changes length 0.062361159 -> 0.118305942 and is rejected.
In the bounded distance-rule cross-segment scan, original candidates include one
accepted,two length rejections; inserted candidates have six length rejections and
no acceptance. The actual installed finder returns two duplicate original candidates
and performs one cut, versus zero inserted candidates. No close candidate surviving
the earlier gates was rejected on approach or angle in these saved-state tests.
Thus endpoint-length dependence is demonstrated here; distance screening and endpoint
selection also reject candidates and are not silently attributed to that one gate.
Negative tangent products bypass cos_max; it does not impose antiparallel tolerance.
Gate changes alter topology/geometry, unlike insertion alone. Saved fresh-field and
polygon/spline-length changes are in gate_summary.toml and the gates_* directories.

Short branches and restart validation
All start from stage 06 checkpoint 00002833 at t=0.600221180439728, before either rule
cuts. The first pair retains the curvature floor 0.016, target 0.5, ceiling 0.06871543986413674
and displacement cap. Fast uses configured max_passes 2 / nthreads 1; distance uses
max_passes 1 / use_velocity=true / decrease_length=true. The alternative API is actually
instrumented; event records do not depend on the fast-only hook.
Midpoint validation doubles 276 -> 552 nodes on the same starting spline (shape error
2.81e-15), retaining threshold,physical ceiling,floor,core and displacement cap.
Its initial H difference is 2.85e-6 and next dt changes 0.0001709322 -> 0.00007164895.
Initializer geometry is measured, restored from the exact spline and fields recomputed;
restart records separate initializer differences from restored-geometry differences.
This is a controlled representation intervention, not an exact continuation label.
The unchanged fast branch matches 2502 old accepted steps through t=0.799975739: maximum
H difference 2.02e-12, time 5.68e-14, node/reconnection counters identical. The forced final
endpoint is excluded from that step-by-step restart check.

case                 accepted-step bracket             signed H(t=0.8) curved d*   angle*
{table}
*Independent bounded segment minimization confirmed on the original saved spline.
Chord distances are 0.058885128, 0.060529942, 0.033546378 respectively. Chord and curved
angles are recorded separately. For the inserted case, even the installed tight
closest-point check returns 0.033534393 / 176.82079 deg; independent boundary optimization
finds 0.033421950 / 177.32649 deg. Direct original-spline evaluation confirms the latter
within 3.2e-15; nested 16/32/64/128 segment checks converge to it. The clipped Newton
iteration can stagnate at a segment boundary. This small distance error does not
explain the much larger endpoint-length/trajectory sensitivity or undo the cut.

All timestep restrictions remain active. The Kelvin restriction is the minimum in
all but one saved fast-state row; that row is velocity-limited. The dt<=0.001 cap and
displacement/rejection mechanism remain enabled. Maximum evolving nodes are 374, 368,
569; minimum integrated local length/core ratios 3.056, 3.044, 2.859. Sampled peak
kappa*spacing 1.451, 1.478, 2.381 still exceeds the target at the cut. Refinement is limited
by the fixed physical spacing floor, not unlimited convergence at the cusp.

History sensitivity and accounting
Fast versus distance: endpoint difference 0.002463602, maximum same-native-time history
difference 0.073267042 including the shifted event; after both cuts the maximum is
0.020177963, and for tau>=1.01 it is 0.023791219. This is near the provisional tolerance,
not a strong stability result. Distance original versus inserted: post-cut native
maximum{validation['native_after_both_cuts']['max_abs']:.9f}, endpoint difference
{validation['native_after_both_cuts']['endpoint_difference']:.9f}, post-cut event-normalized
maximum{validation['event_normalized_postcut']['max_abs']:.9f}. The 0.02 target clearly fails over
the shared interval, even after excluding 0.01 native-time units following both cuts.
The differences grow after the cut; the instantaneous cut jump is not the complete error.

Signed operation changes, measured from fresh fields; no corrections applied:
case                 cut          insertion     coarsening    remainder     total
{optable}
Insertion-only spline-length changes sum to about 4e-11 or less (5.3e-11 for inserted),
while native H jumps can have either sign. These are diagnostic/representation effects,
not demonstrated physical helicity losses. The remainder includes numerical evolution,
model and diagnostic effects; it is not identified as a physical helicity source.
No loop was removed. Full per-operation records and counts are retained.

Independent geometric H at t=0.8, finest change under sample refinement, native-minus-geo:
{geotable}
The geometric inserted-minus-original distance-rule discrepancy is
{finalgeo['distance_inserted']['values'][-1]['H_centerline']-finalgeo['distance_shared']['values'][-1]['H_centerline']:.9f}, confirming a trajectory/geometry discrepancy independently of native interpolation.
Every new selected lift/image/winding check passes. Finite sampling sensitivities are
reported, not treated as rigorous error bounds. The sampled symmetric Hausdorff distance
between those final splines is{shapes['distance_inserted_minus_distance_shared']['sampled_symmetric_Hausdorff']:.6f}.
Figures: short_trajectories,history_sensitivity,saved_state_representation,cusp_velocity,
postcut_cusps,final_spline_geometry (PNG/PDF in analysis). Post-cut cusp comparisons
label their different event times; common-node velocity comparisons use identical curves.

Published comparison and conditional work
The retained published paper's Eq.9 regularizes parallel quantum-vortex velocity;
ARGLE-prepared GPE centerlines and overlap dynamics are not specified by our analytic
thin-core initial rings. Exact paper prepared centerlines,R/xi,circulation and physical
clock conversion remain unestablished. Local GPE inputs are not paper inputs.
Primary references and the preparation/regularization audit: analysis/paper_inputs.txt.
No twist term,normalization,offset,clock fit,smoothing or H=2constraint was introduced.
Display uses only a fixed handedness reversal; raw signed data and native t,t*=Gamma*t/R^2
are preserved. tau=t/t_rec uses independent accepted-step brackets. Native clocks are
separate in separate_clocks.png; event_normalized.png is only a shape comparison.
The new predeclared transient window is tau[0.8,1.6], covering the paper nadir 1.522 at
tau 1.392; late window[3,4]. These short branches end at tau 1.272-1.286 and do not cover
the nadir or recovery/plateau. No paper ranking on unequal/incomplete windows is made.

No stable improved candidate is promoted. No extension to 1.2, 3 or 10,custom surgery,
fourth trajectory,core tuning,local-setting trajectory or new GPE campaign was run.
The task's conditional extension gate failed on accuracy, not a lack of available wall
time. The completed diagnosis and runnable short comparison are the deliverable.
Next justified work is to establish a physical local-integration scale independent of
knot placement and test a geometrically defined acceptance/surgery procedure on exact
shared curves, including proper boundary distance minimization. Those changes need a
separately authorized bounded campaign and independent trajectory validation. Only
after numerical sensitivity is controlled should matched prepared GPE/VFM centerlines,
R/xi,circulation and clocks be used to distinguish model/observable differences. The
paper overlap dip remains a separate target from its late recovery/plateau.

Implementation caveat and resources
The installed function named _reconnect_from_cache_serial! calls a CellLists iterator
whose CPU traversal is threaded. A read-only runtime check observed four callback
threads despite configured reconnection nthreads 1. Initial algorithms were retained;
no observed branch discrepancy is attributed to this unquantified concurrency risk.
The unchanged restart test and distance-only representation failure remain direct
evidence. The initial gate collector failed due to concurrent Set writes; adding a
collector lock fixed this diagnostic only. Both invocation logs/source versions remain.

One numerical process at a time, no subagents/remote/GPU work. Last monitored computation
ended at minute{resources['last_monitored_computation_minute']:.2f}, before 50. Summed monitored wall
{resources['summed_monitored_wall_seconds']/60:.2f}minutes; longest invocation {resources['max_invocation_seconds']:.2f}s;
peak sampled RSS{resources['peak_sampled_rss_bytes']/2**30:.3f}GiB; host available never below
{resources['min_host_available_bytes']/2**30:.2f}GiB; disk free never below {resources['min_disk_free_bytes']/2**30:.2f}GiB;
output before this report {resources['output_bytes_before_final_report']/2**20:.2f}MiB. Guards are sampled/cooperative,
not kernel memory guarantees. All requested short endpoints completed with exact final
checkpoints. No campaign clocks were reset and no follow-up was allocated automatically.
Source/input hashes, archived invocation sources, commands, CSV/TOML/JSON outputs,
checkpoint hashes, resource samples and preservation checks accompany this report.
'''
    report=re.sub(r'(?<=\d)(?=(?:minutes|seconds|nodes|GiB|MiB|core|deg)\b)',' ',report)
    report=re.sub(r',(?=[^\s])',', ',report)
    (S/'REPORT.txt').write_text(report)
    campaign.update(status='complete',completed_epoch=time.time(),outcome='Bounded diagnosis completed; no validated improved candidate',last_compute_epoch=endcompute)
    (S/'campaign.json').write_text(json.dumps(campaign,indent=2))
    outputs={str(p.relative_to(S)):digest(p) for p in S.rglob('*') if p.is_file() and p.name!='deliverable_hashes.json' and '__pycache__' not in p.parts}
    (S/'provenance/deliverable_hashes.json').write_text(json.dumps(outputs,indent=2))
    print(json.dumps({'campaign_minutes':resources['campaign_wall_minutes'],'input_files_unchanged':len(inputs),'deliverable_hashes':len(outputs),'decision':decision['status']},indent=2))
if __name__=='__main__':main()
