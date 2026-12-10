#!/usr/bin/env python3
"""Prepare only an explicitly assigned unused numbered sibling; never start work."""
import argparse,datetime,hashlib,json,pathlib,shutil,time,re
S=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('sibling');p.add_argument('--start-utc',required=True,help='Actual start of assigned reading/setup, not solver launch');a=p.parse_args()
assert re.fullmatch(r'\d{2,}_[A-Za-z0-9_]+',a.sibling)
d=S.parent/a.sibling;assert not d.exists()
start=datetime.datetime.fromisoformat(a.start_utc.replace('Z','+00:00'));assert start.tzinfo is not None
stamp=start.timestamp();assert stamp<=time.time() and time.time()<stamp+3000,'No reset or extension of reading/setup budget'
assert hashlib.sha256((S.parent/'04_helicity_64_three_cases/Manifest.toml').read_bytes()).hexdigest()=='5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d'
d.mkdir()
for sub in ['inputs','analysis/geometry','logs','provenance']:(d/sub).mkdir(parents=True)
for f in list(S.glob('*.jl'))+list(S.glob('*.py'))+list(S.glob('*.sh')):shutil.copy2(f,d/f.name)
for name in ['predeclared.json','supplement_predeclared.json','states.json','REPRODUCE.txt']:shutil.copy2(S/name,d/name)
inputs=json.loads((S/'provenance/input_sha256.json').read_text())
for name,h in inputs.items():
 src=S/name;assert hashlib.sha256(src.read_bytes()).hexdigest()==h;shutil.copy2(src,d/name)
for f in (S/'provenance').iterdir():
 if f.name.startswith('sources_') or f.name in ['prior_sha256.json','final_sha256.json']:continue
 if f.is_dir():shutil.copytree(f,d/'provenance'/f.name)
 else:shutil.copy2(f,d/'provenance'/f.name)
# Include completed Stage11 itself in the preservation set; preserve all old clocks.
old=json.loads((S/'provenance/prior_sha256.json').read_text())
for f in S.rglob('*'):
 if f.is_file():old[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
(d/'provenance/prior_sha256.json').write_text(json.dumps(old,indent=2))
(d/'campaign.json').write_text(json.dumps(dict(status='active',start_epoch=stamp,start_utc=start.isoformat(),compute_deadline_epoch=stamp+3000,report_deadline_epoch=stamp+3600),indent=2))
print(d)
print('Prepared only. In this explicitly assigned sibling: bash run_comparison.sh all')
