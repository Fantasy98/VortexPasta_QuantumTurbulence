#!/usr/bin/env python3
"""Prepare ONLY after a separately assigned campaign; never reset a clock."""
import argparse, datetime, json, pathlib, shutil, time
S=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('unused_sibling');p.add_argument('--start-utc',required=True,help='Actual assigned reading/setup start, e.g.2026-11-05T12:00:00Z')
a=p.parse_args();dest=S.parent/a.unused_sibling
assert dest.parent.resolve()==S.parent.resolve() and not dest.exists()
start=datetime.datetime.fromisoformat(a.start_utc.replace('Z','+00:00')).timestamp()
assert start<=time.time() and time.time()<start+3000,'Original compute budget must remain available'
dest.mkdir()
for sub in ('analysis','logs','provenance','runs'): (dest/sub).mkdir()
for sub in ('cases','inputs'):shutil.copytree(S/sub,dest/sub)
for pattern in ('*.jl','*.py','*.sh'):
    for f in S.glob(pattern):shutil.copy2(f,dest/f.name)
for name in ('DERIVATION.txt','predeclared.json','REPRODUCE.txt'):shutil.copy2(S/name,dest/name)
for name in ('prior_sha256.json','input_source.json'):shutil.copy2(S/'provenance'/name,dest/'provenance'/name)
(dest/'campaign.json').write_text(json.dumps(dict(status='active',started_epoch=start,start_utc=a.start_utc,compute_deadline_epoch=start+3000,report_deadline_epoch=start+3600,prepared_from=str(S),task='Separately assigned reproduction of physical-local correction; original studies preserved'),indent=2))
print(dest)
