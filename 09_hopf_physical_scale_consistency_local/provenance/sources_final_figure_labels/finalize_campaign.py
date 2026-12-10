#!/usr/bin/env python3
"""Verify preservation, summarize resources, and close this existing campaign."""
import datetime,fcntl,hashlib,json,pathlib,shlex,time
S=pathlib.Path(__file__).resolve().parent
lock=(S/'campaign.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
campaign=json.loads((S/'campaign.json').read_text());assert campaign['status']=='active'
prior=json.loads((S/'provenance/prior_sha256.json').read_text());changed=[]
for file,expected in prior.items():
    p=pathlib.Path(file)
    if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:changed.append(file)
assert not changed,changed
(S/'analysis/preservation_check.json').write_text(json.dumps(dict(files_checked=len(prior),changed_or_missing=changed,all_preserved=True),indent=2))
records=[json.loads(p.read_text()) for p in S.glob('logs/*_resources.json')]
now=time.time();last=max(r['started_epoch']+r['elapsed_seconds'] for r in records)
resources=dict(invocations=len(records),monitored_wall_seconds=sum(r['elapsed_seconds'] for r in records),longest_seconds=max(r['elapsed_seconds'] for r in records),peak_rss_gib=max(r['peak_rss_bytes'] for r in records)/2**30,min_available_gib=min(r['min_host_available_bytes'] for r in records)/2**30,min_disk_gib=min(r['min_disk_free_bytes'] for r in records)/2**30,last_compute_minute=(last-campaign['started_epoch'])/60,output_mib_before_final_index=sum(f.stat().st_size for f in S.rglob('*') if f.is_file())/2**20,total_campaign_minutes=(now-campaign['started_epoch'])/60)
assert resources['total_campaign_minutes']<60 and resources['last_compute_minute']<50
assert resources['peak_rss_gib']<8 and resources['min_available_gib']>8 and resources['min_disk_gib']>10
(S/'analysis/resources_summary.json').write_text(json.dumps(resources,indent=2))
commands=[]
for p in S.glob('logs/*_launch.json'):
    r=json.loads(p.read_text());commands.append((r['started_epoch'],p.stem,shlex.join(r['command'])))
(S/'analysis/executed_commands.txt').write_text('\n'.join(f'{t:.6f} {label}\n  {cmd}' for t,label,cmd in sorted(commands))+'\n')
campaign.update(status='complete',completion='Bounded campaign delivered; frozen operator representation checks pass, physical-length and post-cut trajectory validation not established; no new reconnection model',ended_epoch=now,end_utc=datetime.datetime.fromtimestamp(now,datetime.timezone.utc).isoformat(),resources=resources)
(S/'campaign.json').write_text(json.dumps(campaign,indent=2))
report=S/'REPORT.txt'
with report.open('a') as f:
    f.write(f'''\nFINAL RESOURCE AND PRESERVATION AUDIT\nCampaign completed in{resources['total_campaign_minutes']:.2f} minutes including assigned\nreading, implementation, checks and reporting. Last monitored computation ended\nat minute{resources['last_compute_minute']:.2f}, before50. Summed monitored wall time\n{resources['monitored_wall_seconds']/60:.2f} minutes; longest invocation{resources['longest_seconds']:.2f}s; peak sampled\nRSS{resources['peak_rss_gib']:.3f}GiB; host available never below{resources['min_available_gib']:.2f}GiB; disk free never\nbelow{resources['min_disk_gib']:.2f}GiB. Output before final index{resources['output_mib_before_final_index']:.2f}MiB, far below2GiB.\nOne numerical process at a time; every executed trajectory retained an exact\nfinal checkpoint. Resource guards are sampled/cooperative, not kernel limits.\nAll{len(prior)} hashed prior inputs/project/reference/installed files remain unchanged.\nNo prior clocks or runs were reset; no follow-up campaign was allocated.\n''')
files={str(f.relative_to(S)):hashlib.sha256(f.read_bytes()).hexdigest() for f in S.rglob('*') if f.is_file() and f.name not in ('final_artifacts_sha256.json','campaign.lock')}
(S/'provenance/final_artifacts_sha256.json').write_text(json.dumps(files,indent=2))
print(json.dumps(resources,indent=2))
