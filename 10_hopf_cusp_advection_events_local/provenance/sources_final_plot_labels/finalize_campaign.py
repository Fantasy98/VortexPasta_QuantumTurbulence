"""Finalize the assigned campaign without resetting its original clock."""
import csv,datetime,hashlib,json,pathlib,time,tomllib
S=pathlib.Path(__file__).resolve().parent;A=S/'analysis'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readj(p):return json.loads(p.read_text())
def readt(p):return tomllib.loads(p.read_text())
def main():
    campaign=readj(S/'campaign.json');assert campaign['status']=='active'
    records=[readj(p) for p in sorted((S/'logs').glob('*_resources.json'))]
    last_compute=max(r['started_epoch']+r['elapsed_seconds'] for r in records)
    prior=readj(S/'provenance/prior_sha256.json')
    changed=[name for name,h in prior.items() if not pathlib.Path(name).is_file() or sha(pathlib.Path(name))!=h]
    preservation=dict(checked_files=len(prior),changed=changed,all_unchanged=not changed,physical_local_byte_identical=sha(S/'physical_local.jl')==sha(S.parent/'09_hopf_physical_scale_consistency_local/physical_local.jl'))
    assert preservation['all_unchanged'] and preservation['physical_local_byte_identical']
    (A/'preservation_check.json').write_text(json.dumps(preservation,indent=2))
    checkpoints={};max_nodes=0;all_rejections=0
    for run in sorted((S/'runs').iterdir()):
        assert (run/'completion.toml').exists(),f'Incomplete run directory {run}'
        c=readt(run/'completion.toml');rows=list(csv.DictReader((run/'history.csv').open()))
        assert len(rows)==c['steps']+1
        for i in range(c['steps']+1):assert (run/f'checkpoint_{i:06d}.jls').exists()
        for file in ('initial.jls','final.jls'):assert (run/file).is_file()
        assert abs(float(rows[-1]['elapsed'])-c['achieved_elapsed'])<1e-12
        max_nodes=max(max_nodes,max(int(r['nodes']) for r in rows));all_rejections+=c['rejected']
        checkpoints[run.name]=dict(completion=c,initial_sha256=sha(run/'initial.jls'),final_sha256=sha(run/'final.jls'),final_path=str((run/'final.jls').relative_to(S)),accepted_checkpoints=c['steps']+1)
    (A/'checkpoint_index.json').write_text(json.dumps(checkpoints,indent=2))
    resource=dict(invocations=len(records),monitored_wall_seconds=sum(r['elapsed_seconds'] for r in records),longest_invocation_seconds=max(r['elapsed_seconds'] for r in records),peak_rss_gib=max(r['peak_rss_bytes'] for r in records)/2**30,min_available_gib=min(r['min_host_available_bytes'] for r in records)/2**30,min_disk_free_gib=min(r['min_disk_free_bytes'] for r in records)/2**30,last_compute_minute=(last_compute-campaign['started_epoch'])/60,maximum_evolving_nodes=max_nodes,rejected_steps=all_rejections,output_mib_before_index=sum(p.stat().st_size for p in S.rglob('*') if p.is_file())/2**20)
    assert resource['longest_invocation_seconds']<1200 and resource['peak_rss_gib']<8
    assert resource['min_available_gib']>8 and resource['min_disk_free_gib']>10
    assert resource['last_compute_minute']<50 and resource['maximum_evolving_nodes']<=1024 and resource['output_mib_before_index']<2048
    vr=readt(A/'velocity_refinement.toml');one=readj(A/'one_comparison.json');short=readj(A/'short_comparison.json');requested=readj(A/'requested_comparison.json');history=readj(A/'history_geometry.json');tc=readj(A/'timestep_control.json');fields=readt(A/'endpoint_field_metrics.toml');rules=readt(A/'installed_endpoint_event_audit.toml');instrumentation=readt(A/'instrumentation_check.toml')
    assert all(v['exact_nodes_knots_coefficients'] for v in instrumentation.values())
    assert all(v['rules'][method+'_actual_operation']['stats']['reconnection_count']==0 for v in rules.values() for method in ('fast','distance'))
    pair=requested['comparisons']['resolved_a_fixed_requested__resolved_b_fixed_requested'];hp=history['summary']
    decision=dict(
      local_field_consistency=dict(status='passed inherited and new spot checks',physical_local_unchanged=True,target_direct_relative={n:vr[n]['operator_direct_relative'] for n in ('resolved_a','resolved_b')}),
      cusp_interpolation=dict(status='passed declared engineering normal-velocity screens',initial_normal_relative_L2={n:vr[n]['validation_512']['normal_relative_L2'] for n in ('resolved_a','resolved_b')},encounter_normal_relative_L2={n:fields[n]['full']['normal_relative_L2'] for n in ('resolved_a_fixed_requested','resolved_b_fixed_requested')},scope='Two local exact representations; 128/256/512 target sensitivity. Not exact physical field accuracy.'),
      reconstruction=dict(native_status='failed declared one-step representation shape tolerance',native_shape=one['comparisons']['resolved_a_native_one__resolved_b_native_one']['shape_distances_2048_4096_8192'][-1],fixed_knots_status='passed short diagnostic numerical screens; long-time parameterization management unvalidated',instrumented_native_matches_installed=True),
      time_integration=dict(status='one-step and full achieved-interval halving checks passed',exact_common_step_H_sensitivity=tc['native_history_max_at_exact_common_steps'],endpoint_shape_sensitivity=tc['shape_distances'][-1],scope='Same fixed mesh and same requested0.02 target, both stopped at encounter'),
      short_pilot=dict(status='passed declared0.0001 engineering screens',comparison=short['comparisons']['resolved_a_fixed_short__resolved_b_fixed_short']),
      requested_trajectory=dict(status='not completed; stopped and classified approaching encounter',requested_elapsed=.02,achieved_elapsed=pair['common_elapsed'],coverage_fraction=pair['common_elapsed']/.02,trajectory_pass=False,common_history=hp,native_history_max=pair['native_H_history_max_absolute']),
      encounter=dict(status='persists across resolved representations and halved timestep',distance_a=rules['resolved_a_fixed_requested']['events']['minima'][0]['distance'],distance_b=rules['resolved_b_fixed_requested']['events']['minima'][0]['distance'],approach_a=rules['resolved_a_fixed_requested']['events']['minima'][0]['direct_approach_dot'],approach_b=rules['resolved_b_fixed_requested']['events']['minima'][0]['direct_approach_dot'],detection_limit='Independent conservative floating polynomial bounds plus stationary minima checks; not certified global all-minima or continuous-time detection.'),
      reconnection_model=dict(status='installed frozen-state audit complete; no new model validated',installed_fast_accepts=0,installed_distance_accepts=0,actual_topology_changes=0,physical_overlap_established=False),
      physical_accuracy=dict(status='unestablished',h_over_a=4,notes='Unchanged Stage09 local prototype; h curvature screen is not physical accuracy. No new finite-core model, matched paper inputs or physical clock.'),
      executed=sorted(checkpoints),deferred=['Native-policy short/long evolution after one-step shape failure','Adaptive refinement restoration: encounter arrived while fixed mesh still passed resolution screens','Physical-arclength bridge/neighborhood model construction','Nearby-h model sensitivity and finite-core validation','Full Hopf or native t1.2/3/10, GPE campaign and paper calibration'],
      next_experiment='Separately assigned frozen physical-arclength reconnection-neighborhood/acceptance/construction validation on saved resolved encounter states, including same-curve knot-insertion invariance; no allocation made here.',
      runnable='run_comparison.sh',preservation=preservation)
    (A/'decision.json').write_text(json.dumps(decision,indent=2))
    exact_commands=[]
    for p in sorted((S/'logs').glob('*_launch.json')):
        r=readj(p);exact_commands.append(dict(label=p.stem.removesuffix('_launch'),started_epoch=r['started_epoch'],command=r['command'],environment=r['env']))
    exact_commands.sort(key=lambda r:r['started_epoch']);(A/'executed_commands.json').write_text(json.dumps(exact_commands,indent=2))
    supplement='\nFINAL CONTROL, HISTORY, RESOURCE AND PRESERVATION AUDIT\n\n'
    supplement+=f"All16 accepted common times (including the initial and encounter states)\nwere independently checked on1024/2048/4096 physical samples. Maximum geometric\nH representation difference {hp['max_geometric_H_difference']:.10g}; maximum shape\ndistance {hp['max_shape_distance']:.10g}; maximum shape sampling change\n{hp['max_shape_sampling_change']:.10g}. Largest geometric sampling change\n{hp['max_geometric_sampling_change']:.10g} is below the declared0.0002. All compact\nlift, winding and periodic image-link checks pass. Endpoints separately use8192.\n\n"
    supplement+=f"The halved-step requested-interval control gives maximum native H difference\n{tc['native_history_max_at_exact_common_steps']:.10g} at exact shared accepted times,\nendpoint shape difference {tc['shape_distances'][-1]:.10g}, and geometric H difference\n{tc['geometric_H_endpoint_difference']:.10g}. The union-time linearly interpolated\nH comparison is {tc['native_history_max_absolute']:.10g}; this includes interpolation\nerror at half-step times and is not called pure RK4 truncation error. Both stop\nat elapsed0.00015. No0.02 trajectory pass is inferred.\n\n"
    for n in ('resolved_a_fixed_requested','resolved_b_fixed_requested'):
        m=fields[n]['full'];supplement+=f"{n}: endpoint512-target normal relative L2\n{m['normal_relative_L2']:.10g}; maximum normal/peak {m['normal_max_over_peak']:.10g};\ntangential relative L2 {m['tangent_relative_L2']:.10g}. Tangential error is reported\nseparately; the declared1% gate applies to normal L2.\n"
    supplement+='\nThe operation instrumentation was checked against the unmodified installed\naccepted-step path at nonzero displacement on both meshes. Nodes, knots and\ncoefficients match bitwise. Its intermediate fixed-knot audit does not alter\nthe native result.\n\n'
    ended=time.time();resource['total_campaign_minutes']=(ended-campaign['started_epoch'])/60
    assert ended<campaign['report_deadline_epoch']
    supplement+=f"Campaign including assigned reading, implementation and reporting: {resource['total_campaign_minutes']:.2f}min.\nLast monitored compute: minute{resource['last_compute_minute']:.2f}; monitored wall total\n{resource['monitored_wall_seconds']/60:.2f}min; longest invocation{resource['longest_invocation_seconds']:.2f}s.\nPeak RSS{resource['peak_rss_gib']:.3f}GiB; minimum host available\n{resource['min_available_gib']:.2f}GiB; minimum disk free{resource['min_disk_free_gib']:.2f}GiB.\nOutput before final hash index{resource['output_mib_before_index']:.2f}MiB; maximum evolving\nnodes{max_nodes}; zero rejected steps. No resource limit was hit. Earlier\ninvocations sampled RSS; later ones also retain child rusage peaks.\nAll{len(prior)} hashed previous-study/project/reference/installed files are unchanged.\nNo earlier clocks were reset and no follow-up campaign was allocated.\n"
    with (S/'REPORT.txt').open('a') as f:f.write(supplement)
    (A/'resources_summary.json').write_text(json.dumps(resource,indent=2))
    campaign.update(status='complete',ended_epoch=ended,end_utc=datetime.datetime.fromtimestamp(ended,datetime.timezone.utc).isoformat(),resources=resource,completion='Short cusp advection numerically resolved under fixed-knot diagnostic; approaching encounter persists; requested0.02 isolation incomplete; no new reconnection model or physical accuracy validation.')
    (S/'campaign.json').write_text(json.dumps(campaign,indent=2))
    final={str(p.relative_to(S)):sha(p) for p in S.rglob('*') if p.is_file() and p.name!='final_artifacts_sha256.json' and '__pycache__' not in p.parts}
    (S/'provenance/final_artifacts_sha256.json').write_text(json.dumps(final,indent=2))
    print(json.dumps(dict(resources=resource,preservation=preservation,report=str(S/'REPORT.txt'),decision=str(A/'decision.json')),indent=2))
if __name__=='__main__':main()
