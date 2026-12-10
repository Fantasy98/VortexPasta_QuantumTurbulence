#!/usr/bin/env python3
"""Prepare a separate future campaign; never reset or overwrite this study."""
import argparse, json, pathlib, shutil, time
S=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--destination',required=True,type=pathlib.Path);a=p.parse_args()
dst=a.destination.resolve();assert dst.parent==S.parent and not dst.exists(), 'Use a new sibling directory'
started=time.time();dst.mkdir()
for d in ('logs','runs','analysis','provenance'): (dst/d).mkdir()
for pattern in ('*.py','*.jl'):
    for f in S.glob(pattern):shutil.copy2(f,dst/f.name)
shutil.copytree(S/'frozen',dst/'frozen')
for f in ('task.md','source_sha256.json','environment.json','installed_source_sha256.json'):
    shutil.copy2(S/'provenance'/f,dst/'provenance'/f)
campaign=json.loads((S/'campaign.json').read_text())
campaign.update(start_epoch=started,deadline_epoch=started+3600,compute_deadline_epoch=started+3300,
    start_note='New independent reproduction campaign, including directory preparation; original campaign preserved')
campaign.pop('initial_provisional_start_epoch',None)
campaign.pop('finished_epoch',None)
campaign['status']='active'
(dst/'campaign.json').write_text(json.dumps(campaign,indent=2))
print(dst)
