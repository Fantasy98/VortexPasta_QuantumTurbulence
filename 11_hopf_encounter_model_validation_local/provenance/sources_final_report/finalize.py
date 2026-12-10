#!/usr/bin/env python3
"""Report completed frozen evidence, verify preservation and close this clock."""
import csv,datetime,hashlib,json,pathlib,time,tomllib,shutil
S=pathlib.Path(__file__).resolve().parent;A=S/'analysis'
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def main():
    campaign=load(S/'campaign.json');assert campaign['status']=='active'
    assert time.time()<campaign['report_deadline_epoch'],'Report deadline exceeded; no clock reset'
    decision=load(A/'decision.json');geo=load(A/'independent_geometry.json')
    assert geo['complete'] and tomllib.loads((A/'frozen_complete.toml').read_text())['complete']
    lineage={}
    for launch in (S/'provenance').glob('stage10_*_launch.json'):
        label=launch.name[len('stage10_'):-len('_launch.json')];record=load(launch)
        checks={name:dict(recorded=h,archive=sha(S/'provenance'/('stage10_sources_'+label)/name)) for name,h in record['source_sha256'].items()}
        assert all(v['recorded']==v['archive'] for v in checks.values())
        lineage[label]=dict(command=record['command'],started_epoch=record['started_epoch'],source_checks=checks)
    assert len(lineage)==4
    dump(A/'source_lineage.json',lineage)
    for name,h in load(S/'provenance/input_sha256.json').items():assert sha(S/name)==h
    archive=S/'provenance/sources_final_report';archive.mkdir()
    for f in list(S.glob('*.py'))+list(S.glob('*.jl'))+list(S.glob('*.sh')):shutil.copy2(f,archive/f.name)
    prior=load(S/'provenance/prior_sha256.json');changed=[p for p,h in prior.items() if not pathlib.Path(p).is_file() or sha(pathlib.Path(p))!=h]
    preservation=dict(checked_files=len(prior),changed=changed,all_unchanged=not changed,physical_local_byte_identical=sha(S/'physical_local.jl')==sha(S.parent/'10_hopf_cusp_advection_events_local/physical_local.jl'))
    dump(A/'preservation_check.json',preservation);assert not changed
    resources=[load(f) for f in sorted((S/'logs').glob('*_resources.json'))]
    resource=dict(invocations=len(resources),monitored_wall_seconds=sum(r['elapsed_seconds'] for r in resources),longest_invocation_seconds=max(r['elapsed_seconds'] for r in resources),peak_rss_bytes=max(r['peak_rss_bytes'] for r in resources),min_host_available_bytes=min(r['min_host_available_bytes'] for r in resources),min_disk_free_bytes=min(r['min_disk_free_bytes'] for r in resources),last_computation_minute=(max(r['started_epoch']+r['elapsed_seconds'] for r in resources)-campaign['start_epoch'])/60,report_minute=(time.time()-campaign['start_epoch'])/60,output_bytes=sum(f.stat().st_size for f in S.rglob('*') if f.is_file()),failed_invocations=[dict(label=f.name,returncode=load(f)['returncode']) for f in sorted((S/'logs').glob('*_resources.json')) if load(f)['returncode']!=0])
    assert resource['last_computation_minute']<50 and resource['longest_invocation_seconds']<1200
    assert resource['peak_rss_bytes']<8*2**30 and resource['min_host_available_bytes']>8*2**30 and resource['min_disk_free_bytes']>10*2**30 and resource['output_bytes']<2*2**30
    dump(A/'resources.json',resource)
    states=tomllib.loads((A/'states.toml').read_text());summary=list(csv.DictReader((A/'field_sensitivity.csv').open()));raw=list(csv.DictReader((A/'fields.csv').open()));diags=load(A/'diagnostic_comparison.json');gates=load(A/'installed_gate_summary.json');neigh=load(A/'neighborhood_invariance.json')
    def row(s,h):return next(r for r in summary if r['state']==s and float(r['h'])==h)
    lines=[]
    for s in ['a_00','a_10','a_14','half_29','a_15','half_30','b_00','b_15']:
        rr=[row(s,h) for h in [.004,.005,.006]]
        lines.append(f"{s:8s} {float(rr[0]['elapsed']):.9f} "+' '.join(f"{float(r['D']):+.10f}" for r in rr)+'  '+ ' '.join(f"{float(r['rate']):+.8f}" for r in rr))
    field_table='\n'.join(lines)
    dtable='\n'.join(f"{r['state']:8s} {r['native_saved_H']:+.12f} {r['native_inserted_H']:+.12f} {r['geometric_H']:+.12f} {r['geometric_sampling_change']:.3g}" for r in sorted(diags,key=lambda x:x['state']))
    gate_table='\n'.join(f"{r['state_representation']:16s} {r['distance_accepts']:2d} {r['fast_actual_accepts']:2d} {r['closest_distance_candidate']['length_before']:>20s} -> {r['closest_distance_candidate']['length_after']}" for r in gates)
    selected=[r for r in neigh if r['state']=='a_15']
    ntable='\n'.join(f"{r['half_length']:.3f} {r['removed_arclength']:.9f} {r['old_chord']:.9f} {r['exchange_chord']:.9f} {r['endpoint_error']:.3g}" for r in selected)
    num=decision['numerical_field_evaluation'];sh=decision['geometry'];shells=[v['shell'] for v in states.values() if 'shell' in v]
    failure_text=('Two failed diagnostic invocations are retained: positive-Kelvin assertion wrongly\napplied to frozen inserted grids; strict stationarity failure on the inherited\nhalf-step endpoint. Both were repaired; completed matrix states were preserved and\nthe latter resumed.' if len(resource['failed_invocations'])==2 else f"Failed invocations in this execution: {len(resource['failed_invocations'])}; consult resource logs for details.")
    report=f'''HOPF ENCOUNTER MODEL VALIDATION — STAGE 11

The required frozen field and neighborhood audit is complete. The approaching
encounter is numerically resolved under the tested field-evaluation controls and
persists in sign for h=.004,.005,.006 on the saved baseline curves. Increasing h
from .004 to .006 changes endpoint D by +0.0002598593 (10.02% of its magnitude),
but does not reverse it. Both larger h values are stress tests outside h*kappa<=.2.
No physical reconnection eligibility or physical local-field accuracy is established.

NEXT DECISION: resolve the physical reconnection prescription before applying a
cut, and independently validate the local approximation before physical trajectory
claims. Numerical direct-event evaluation is not the limiting issue in this stencil.
There is resolved quantitative model sensitivity, even though the tested sign
transition persists. No bridge or alternative-h trajectory is promoted.

Deliverables
run_comparison.sh and REPRODUCE.txt reproduce this frozen study in an unused,
separately assigned sibling with the same budget/decision logic. Primary evidence:
analysis/field_sensitivity.csv, fields.csv, variant_quadrature.csv,
native_diagnostics.csv, states.toml, gates.toml, neighborhoods.csv,
independent_geometry.json, decision.json, source_lineage.json and resources.json.
Plots: analysis/separation_rate.png/pdf and physical_neighborhoods.png/pdf.
Inputs/checkpoints, full configuration, hashes and loaded-source archives are retained.

Scope, clock and environment
The clock starts conservatively at {campaign['start_utc']}, including reading/setup.
Total60minutes; compute deadline50minutes. Stage07 stays stopped; Stages08–10 stay
complete. Their reports, decision, reproduction/launcher, relevant helpers, prompt05,
Stage09 derivation, installed0.34.19 source and retained PRA paper were consulted.
No completed prior campaigns were rerun. No installed packages/source were edited.

Julia1.13.1/VortexPasta0.34.19; project ../04_helicity_64_three_cases; Manifest
SHA256 5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d.
R=1, L=2pi, Gamma=2.0826013772617338, a=.001, Delta=.615. Periodic
KaiserBesselSplitting32^3/rtol1e-8, NUFFT sigma1.5/support6, source/near/diagnostic
Gauss-Legendre10, quintic splines; RK4 only for initialization checks, no stepping.
Four Julia/effective FFTW threads, BLAS/OpenMP/MKL one; sequential local CPU.
physical_local.jl is byte-identical to Stage09/10. Both velocity and streamfunction
corrections retain distinct core conventions; no integration_cutoff shortcut.

Inherited evidence is retained at its measured scope: Stage10 stopped at elapsed
.00015 of requested.02 (0.75% coverage), separation40.63a, with zero installed
cuts. Its A/B trajectory shape difference6.49e-6 and normal interpolation errors
below.32% do not prove physical accuracy or bound this nearly cancelled scalar.
Fixed-knot reconstruction remains a short diagnostic intervention; long-time
parameterization management is still unvalidated. Stage11 performs no evolution.

Selected physical curves and exact representation controls
Eight checkpoint states: A at steps0/10/14/15, A half-step29/30 and B at0/15.
Native origin t0=.6219648108727406; input times and step counters are checked
against serialized contents and events, never inferred solely from filenames.
The full checkpoint configuration matches the copied config.toml; source hashes
match four archived Stage10 launch versions. Initial A/B match resolved inputs.

Each comparison inserts local midpoints in +/- .06 physical arclength around both
continuous minimizing branches of ONE saved curve. The initial A/B meshes have
328/324 nodes; evaluated target grids peak at{max(int(r['nodes']) for r in raw)} nodes, including both exact
velocity targets. Separately evolved A/B and half-step curves remain trajectory
controls, not identical-curve operator tests. No raw-parameter comparison is used
to infer geometric motion after a change of parameterization.

Maximum exact-insertion position/first-/second-derivative errors:
{sh['max_position_error']:.3g}, {sh['max_derivative_error']:.3g}, {sh['max_second_derivative_error']:.3g}; curvature error
{sh['max_curvature_error']:.3g}. Initialization errors are measured, exact coefficients/knots restored,
and corrected fields and both timestep restrictions recomputed. Restored errors
are zero. Frozen inserted grids can have nonpositive installed AND actual-chord
Kelvin estimates (about-6.68e-6 and-3.9e-6); their tiny spacings are diagnostic only.
No evolution, validity claim, or hidden replacement of chord length by knot width.

Independent physical-arclength samples2048/4096/8192 give endpoint same-curve
shape difference3.51e-15, sample change3.37e-15. Closest-quintic stationary-root
checks at256/512 arclength targets give2.61e-15. These meet shape1e-5 and sampling
1e-6 screens by a wide margin; they are empirical shape checks, not global proofs.

Direct approach and numerical uncertainty
At the continuous minimizing locations, exact target insertion and recomputation
give r=x1-x2 under a consistent nearest periodic lift, d=|r|, D=r dot(v1-v2), and
D/d. fields.csv retains all r/dv components, tangent cosine, curvature, stationarity
and positive Hessian checks. D is native length squared/native time; D/d is native
length/native time. Also recorded: dimensionless rate (R/Gamma)*(D/d). No clock fit.

Before observing outcomes, absolute D target2.6e-5 was set from 1% of the saved
nonzero endpoint magnitude. Positions/derivatives/curvature targets were1e-10,
1e-9,1e-7,1e-7; stationarity1e-10. Baseline q10/four affected-region panels was
compared with q20/at least eight panels, retaining mean panel-arclength control
<=2h. Source/near quadratures stay10. Alternative h values also have q10/q20
checks. No further tightening was triggered or needed by the declared target.

Maximum observed D quadrature change: {num['max_affected_quadrature_change']:.4g}.
Maximum identical-curve insertion D change: {num['max_exact_insertion_change']:.4g}.
Inherited-to-polished minimum localization change: 3.024e-9 at half_30.
The sum of these observed controls gives maximum empirical D uncertainty
{num['max_empirical_D_uncertainty']:.4g}, or about7.45e-8 in D/d. This is NOT a rigorous error bound,
a total periodic-field accuracy estimate, or a physical-model error estimate.
The inherited line search stagnated near stationarity on half_30; tiny positive-
Hessian Newton gradient polishing resolves that location without changing geometry.

The independent signed-shell versus full local-accounting check applies on all
328 original nodes at A0/A15: maximum velocity discrepancy
{max(r['max_velocity_difference'] for r in shells):.4g}, streamfunction discrepancy
{max(r['max_streamfunction_difference'] for r in shells):.4g}. It independently checks accounting of the SAME approximation, not physics.
Those nodal discrepancies are not asserted to bound D at different target locations.

Compact field table (q20/panels8, saved physical representation):
state    elapsed      D(h=.004)    D(h=.005)    D(h=.006)      rate(.004) rate(.005) rate(.006)
{field_table}

All sampled signs exceed observed numerical uncertainty. Last positive A coarse
state is elapsed.00014; the half-step state at.000145 remains positive for every h,
and half-step.00015 is negative for every h. Retain the baseline crossing bracket
[.000145,.00015]; no interpolated root is declared an exact event time. Alternative
h evaluations on these baseline curves do not establish their own trajectories,
true crossing times, or permanent encounter persistence/disappearance.

Local-expansion model sensitivity
Final h set .004/.005/.006 was predeclared with fixed a and Delta, h/a=4/5/6.
Global max h*kappa spans approximately .173–.191 for h=.004, .216–.239 for h=.005,
and .260–.287 for h=.006; independent polynomial curvature extrema corroborate
sampling. The latter two cases lie outside the inherited .2 engineering screen.
The local curvature-binormal variation is measured at65 physical-arclength offsets
on each +/-h target neighborhood; full values are in fields.csv. These screens
express local expansion assumptions, not a validation theorem. h/a=4 remains
marginal; curvature and binormal variation need an independent physical accuracy
assessment. Larger-h sign agreement cannot establish an asymptotic accuracy plateau.
No h was chosen by helicity, core reduction or agreement with the paper.

Endpoint A rate changes from-0.06380597 to-0.05740968; both signs remain negative.
The h sensitivity is much larger than the observed numerical controls. This is a
quantitative local-model effect, even though sampled approach-transition evidence
persists under the tested assumptions. No arbitrary finite-core kernel was introduced
as ground truth. Missing reference: a derivation/benchmark matching the velocity
and streamfunction core conventions, the cusp geometry and applicable scale range.

Continuous encounter and installed gates
Independent padded Bernstein boxes at4/8 subdivisions, periodic closest checks,
arclength exclusion .2, cross-boundary stationarity/positive Hessian and deduplication
identify one close minimum on A0, A15 and exact-inserted A15. At A15 d=.04062653238,
tangent cosine=-.98895566; independent stationarity residual about1.7e-15 and
Hessian minimum eigenvalue.97312. These floating bounds/refined sampling do not
certify all minima or continuous-time collisions. All other stencil states track
the same physical branches and enforce the same arclength exclusion.

Installed distance/fast acceptance audit (all frozen, no mutations):
state_rep        distance fast  closest distance-rule length before -> after
{gate_table}

All fast pair results are compared to the installed should_reconnect return;
actual cell-list candidates are counted separately. The actual installed distance
finder also returns zero. At A15, exact insertion changes distance-rule close
length rejections37->131, and creates one fast length rejection where the original
fast candidates instead fail approach, neighbor, node distance or closer endpoint.
These reasons remain separate. Negative tangent products bypass cos_max: it is
not an adjustable near-antiparallel tolerance. No callback or candidate mutation is
invoked, so no false serial guarantee is inferred from fast nthreads=1.

Physical-arclength neighborhoods and eligibility
Predeclared half-lengths ell=.004 and .020 use respectively the baseline local
length and rounded half of the measured separation. Branch A is the lower-parameter
minimum on the single oriented loop; both branches follow positive filament
orientation, remain separated by about6.684 in cyclic arclength, and satisfy the
.2 exclusion. A consistent periodic lift defines endpoints A-/A+,B-/B+.
The measured endpoint exchange is A- to B+, B- to A+, preserving oriented pairing.
No equal-index or equal raw-parameter neighborhood is substituted after insertion.

A15 neighborhood table:
ell  removed arc  old chord sum  exchange chord sum  inserted endpoint error
{ntable}

Both exchanges increase length relative to both old chords and removed arclength.
Across all states, maximum physical endpoint change under exact insertion is
{decision['construction_invariance']['max_physical_endpoint_error']:.3g}. Thus the declared neighborhoods and their length decisions are invariant to
the tested insertion, while installed candidate/gate counts depend on intervals.
This is a measurement/decision result, not a validated smooth bridge construction.

Physical eligibility remains unsupported at d/a=40.6265. The inherited threshold
.06 is a model setting. Approach, anti-alignment and being below that threshold
do not establish core overlap; installed rejection does not prove safe continuation.
A cut would need independently justified core-scale applicability or a derived
coarse-grained reconnection prescription, matched to this model's conventions.
An energy/length decrease by itself would not provide that justification.

No counterfactual patch was attempted. Neither declared exchange decreases length,
and a smooth surgery would add unvalidated bridge choices without resolving the
limiting eligibility question. This is an explicit optional omission, not failed
construction or evidence that all possible patches are impossible. Consequently
bridge continuity, peak curvature, intersections, outside-patch contamination,
loop connectivity and operation energy/helicity changes remain UNTESTED. The plot's
dashed connectors are length measurements only. No post-bridge evolution exists.

Raw diagnostics and independent geometry
All signed native H/Gamma^2, corrected-streamfunction energy and length are retained
on saved/local-inserted meshes and separately on the target-inserted field grids.
Independent sum(Wr)+2sum(Lk) uses physical-arclength samples2048/4096/8192. There
is one loop, so mutual linking terms are empty. All zero-winding, compact-lift,
26-nearest-image linking/extent checks pass. Maximum geometric sampling change
{sh['max_geometric_H_sampling_change']:.4g}<2e-4. No diagnostic jump is subtracted or called physical dissipation.

state    native saved       native inserted    geometric H        geo sample change
{dtable}

Identical-curve native H can change under insertion even with an invariant direct
D, because native diagnostics use different velocity interpolants. At A15 this
change is about+1.7411e-4, while geometric H is invariant to roundoff on the same
curve. A/B endpoint geometric H difference about2.40e-5 is below their roughly
3.0e-5 individual sampling changes; it is not a resolved physical helicity change.
These diagnostics neither choose h nor constrain H toward2.

Paper applicability and next required validations
The retained primary paper PRA94,043605(2016), SectionsIII/IV and Eq9, uses periodic
ARGLE-prepared GPE data and a regularized helicity during overlap. It does not supply
an applicable centerline cutting prescription at this study's40.6a separation.
The retained primary source is
/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016/paper.pdf
and paper.txt; DOI https://doi.org/10.1103/PhysRevA.94.043605.
Exact prepared Hopf centerlines, R/xi, circulation and physical time conversion
remain unestablished. Local GPE parameters are not verified paper parameters.
No independent first-reconnection time or paper trough/recovery is predicted here.
No fitted clocks, amplitude shifts, smoothing, artificial dissipation, twist term,
helicity projection, new GPE run, full Hopf run or t1.2/3/10 extension was used.

Before another trajectory campaign: independently assess the local approximation's
physical error at the cusp; justify event eligibility at the encountered separation;
if surgery is justified, predeclare and validate physical-neighborhood construction
including continuity/contact/outside-shape and energy/native/geometric-H accounting;
and establish a shape-controlled long-time parameterization policy. Only then propose
a separately assigned short trajectory comparison with declared event handling.
A paper comparison must start from a common matched Hopf configuration and include
the first reconnection. No follow-up is allocated by this report.

Execution failures, skipped tests and preservation
{failure_text}
Final matrix8states,64primary evaluations,32additional quadrature
pairs,48native diagnostic rows and32neighborhood rows are complete. Loaded versions
and source hashes distinguish all invocations. No failed run is labeled validation.
Optional evolution and counterfactual construction are explicitly skipped, not
incomplete attempted trajectories. No independent physical reference is claimed.
All{preservation['checked_files']} earlier input/output/reference/installed-source hashes are unchanged.

Measured resources
Monitored numerical/analysis wall total {resource['monitored_wall_seconds']/60:.2f} minutes;
longest invocation {resource['longest_invocation_seconds']:.2f}s; peak RSS {resource['peak_rss_bytes']/2**30:.3f} GiB;
host available minimum {resource['min_host_available_bytes']/2**30:.2f} GiB;
disk free minimum {resource['min_disk_free_bytes']/2**30:.2f} GiB; output before final report
{resource['output_bytes']/2**20:.2f} MiB. Last computation ended at campaign minute
{resource['last_computation_minute']:.2f}; reporting at minute{resource['report_minute']:.2f}, within the unchanged60-minute
budget. Limits are monitored/cooperative, not kernel-enforced memory bounds.
The frozen audit is complete; physical accuracy, reconnection eligibility and bridge
construction validation remain open. Successful execution does not validate dynamics.
'''
    (S/'REPORT.txt').write_text(report)
    decision['preservation']=preservation;decision['resources']=resource;dump(A/'decision.json',decision)
    campaign.update(status='complete',completed_epoch=time.time(),outcome='Frozen audit completed; no physical eligibility, bridge or trajectory validation')
    dump(S/'campaign.json',campaign)
    dump(S/'provenance/final_sha256.json',{str(p.relative_to(S)):sha(p) for p in S.rglob('*') if p.is_file() and p.name!='final_sha256.json'})
    print(json.dumps(dict(preservation=preservation,resources=resource,next=decision['recommended_next_work']),indent=2))
if __name__=='__main__':main()
