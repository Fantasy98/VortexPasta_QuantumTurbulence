#!/usr/bin/env python3
"""Prepare a fresh bounded campaign; never reset or extend an existing clock."""
import argparse,pathlib,shutil,json,time,hashlib
S=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--destination',required=True);a=p.parse_args()
dest=pathlib.Path(a.destination).resolve()
assert not dest.exists(), 'Refusing an existing destination or clock'
assert dest.parent==S.parent,'Use an unused sibling directory so retained reference paths remain valid'
started=time.time();dest.mkdir()
for d in ['cases','analysis','runs','logs','provenance']:(dest/d).mkdir()
files=list(S.glob('*.jl'))+list(S.glob('*.py'))+list(S.glob('*.sh'))
for f in files:shutil.copy2(f,dest/f.name)
for f in (S/'cases').glob('*.toml'):shutil.copy2(f,dest/'cases'/f.name)
for f in ['comparison_protocol.json','REPRODUCE.txt']:
    if (S/f).exists():shutil.copy2(S/f,dest/f)
c=dict(start_epoch=started,start_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime(started)),heavy_deadline_epoch=started+3000,compute_deadline_epoch=started+3000,deadline_epoch=started+3600,status='active')
(dest/'campaign.json').write_text(json.dumps(c,indent=2)+'\n');(dest/'campaign_clock.json').write_text(json.dumps(c,indent=2)+'\n')
(dest/'provenance/prepared_from.json').write_text(json.dumps(dict(source=str(S),source_files_sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files},purpose='Fresh bounded reproduction of frozen case; source results/clocks remain read-only'),indent=2)+'\n')
print(dest)
