"""Fail-closed comparison gates and pilot cost forecast for an active campaign."""
import csv,json,pathlib,sys,tomllib,time,statistics,shutil
S=pathlib.Path(__file__).resolve().parent
phase=sys.argv[1]
campaign=json.loads((S/'campaign.json').read_text())
assert campaign['status']=='active' and time.time()<campaign['compute_deadline_epoch']
v=tomllib.loads((S/'analysis/velocity_refinement.toml').read_text())
for name in ('resolved_a','resolved_b'):
 assert v[name]['validation_512']['normal_relative_L2']<.01
 assert v[name]['validation_512']['normal_max_over_peak']<.03
 assert v[name]['mesh']['kappa_arclength_max']<=.5
 assert v[name]['mesh']['nodes']<=1024
one=json.loads((S/'analysis/one_comparison.json').read_text())
c=one['comparisons']['resolved_a_fixed_one__resolved_b_fixed_one']
assert c['complete_common_interval'] and c['shape_distances_2048_4096_8192'][-1]<1e-5
assert c['native_H_history_max_absolute']<.02
if phase=='short':
 print('Fixed-knot pair meets declared one-step numerical screens; 0.0001 pilot allowed.')
elif phase=='requested':
 d=json.loads((S/'analysis/short_comparison.json').read_text())
 c=d['comparisons']['resolved_a_fixed_short__resolved_b_fixed_short']
 assert c['complete_common_interval'] and c['native_H_history_max_absolute']<.02
 assert c['shape_distances_2048_4096_8192'][-1]<1e-5
 assert c['shape_sampling_change']<1e-6
 field=tomllib.loads((S/'analysis/endpoint_field_metrics.toml').read_text())
 costs=[];outputs=[]
 for name in ('resolved_a_fixed_short','resolved_b_fixed_short'):
  st=d['states'][name];assert st['completion']['reason']=='complete'
  assert st['geometric']['finest_change']<.0002 and st['geometric']['compact_lift_checks_pass']
  assert st['minimum_direct_approach']>0
  assert field[name]['full']['normal_relative_L2']<.01 and field[name]['full']['normal_max_over_peak']<.03
  costs.extend(st['completion']['full_step_with_output_events_seconds'][1:])
  outputs.append(sum(p.stat().st_size for p in (S/'runs'/name).rglob('*') if p.is_file())/st['completion']['steps'])
 # Two requested branches, 2000 steps each if no guard binds. A factor two
 # margin includes cadence/output variation; compilation and analysis reserve
 # are added separately. This does not predict future refinement/node growth.
 step_cost=max(costs);estimate=4000*step_cost*2+120
 output=4000*max(outputs)*1.5
 current=sum(p.stat().st_size for p in S.rglob('*') if p.is_file())
 available=int(next(x.split()[1] for x in pathlib.Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
 forecast=dict(warmed_max_full_step_seconds=step_cost,warmed_mean_full_step_seconds=statistics.mean(costs),estimated_two_branch_wall_seconds=estimate,estimated_new_output_bytes=output,remaining_compute_seconds=campaign['compute_deadline_epoch']-time.time(),host_available_bytes=available,disk_free_bytes=shutil.disk_usage(S).free,interval=.02,step_cap=1e-5,assumption='Fixed node counts and sampled pilot timestep; stop/checkpoint if restrictions, resolution, encounter or cost changes.',native_policy='Not selected after one-step shape failure; fixed knots remain a diagnostic intervention.')
 assert estimate<forecast['remaining_compute_seconds']
 assert output+current<1.9*2**30 and available>8*2**30 and forecast['disk_free_bytes']>10*2**30
 (S/'analysis/requested_forecast.json').write_text(json.dumps(forecast,indent=2))
 print(json.dumps(forecast,indent=2))
else:raise ValueError(phase)
