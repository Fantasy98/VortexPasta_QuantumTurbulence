"""Prepare an explicitly assigned, unused sibling; never reset a completed clock."""
import argparse,datetime,hashlib,json,pathlib,shutil
S=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('destination',help='Unused numbered sibling, after a separate explicit assignment')
p.add_argument('--start-utc',required=True,help='Actual beginning of assigned reading/setup, ISO 8601 UTC')
a=p.parse_args();dest=S.parent/a.destination
assert dest.parent==S.parent and not dest.exists() and a.destination[:2].isdigit()
start=datetime.datetime.fromisoformat(a.start_utc.replace('Z','+00:00'))
assert start.tzinfo is not None
now=datetime.datetime.now(datetime.timezone.utc)
assert 0<=(now-start).total_seconds()<3000,'Use the actual active assignment clock; do not restart/extend it'
dest.mkdir()
for d in ('inputs','analysis','analysis/geometry','runs','logs','provenance','cases'):(dest/d).mkdir()
for pattern in ('*.jl','*.py','*.sh'):
 for f in S.glob(pattern):shutil.copy2(f,dest/f.name)
for f in (S/'cases').glob('*.toml'):shutil.copy2(f,dest/'cases'/f.name)
shutil.copy2(S/'inputs/shared_postcut.jls',dest/'inputs/shared_postcut.jls')
shutil.copy2(S/'predeclared.json',dest/'predeclared.json')
shutil.copy2(S/'provenance/assigned_prompt.md',dest/'provenance/assigned_prompt.md')
shutil.copytree(S/'provenance/installed_VortexPasta_src',dest/'provenance/installed_VortexPasta_src')
shutil.copytree(S/'provenance/retained_helpers',dest/'provenance/retained_helpers')
campaign=dict(status='active',started_epoch=start.timestamp(),start_utc=start.isoformat(),compute_deadline_epoch=start.timestamp()+3000,report_deadline_epoch=start.timestamp()+3600,task='Separately assigned reproduction of Stage 10 cusp reconstruction/advection/event diagnosis',source_campaign=str(S),start_note='Actual assigned reading/setup time supplied by user/agent; never reset')
(dest/'campaign.json').write_text(json.dumps(campaign,indent=2))
prior=json.loads((S/'provenance/prior_sha256.json').read_text())
for f in S.rglob('*'):
 if f.is_file() and '__pycache__' not in f.parts:prior[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
(dest/'provenance/prior_sha256.json').write_text(json.dumps(prior,indent=2))
print(dest)
