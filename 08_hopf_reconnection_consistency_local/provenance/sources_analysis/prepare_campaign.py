#!/usr/bin/env python3
"""Explicitly prepare an unused sibling for a separately authorized bounded reproduction.
Does not run any simulation and never resets an existing campaign clock.
"""
import pathlib,argparse,json,time,datetime,shutil,hashlib
S=pathlib.Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination_name',help='Unused sibling study name, e.g. 09_hopf_consistency_reproduction')
    a=p.parse_args();start=time.time();dest=S.parent/a.destination_name
    if dest.parent!=S.parent or '/' in a.destination_name:raise SystemExit('Use a sibling directory name')
    dest.mkdir() # refuses existing directories
    for d in ['analysis','logs','runs','cases','provenance']:(dest/d).mkdir()
    for f in S.iterdir():
        if f.suffix in ['.jl','.py','.sh']:shutil.copy2(f,dest/f.name)
    for f in (S/'cases').glob('*.toml'):shutil.copy2(f,dest/'cases'/f.name)
    for name in ['comparison_protocol.json','REPRODUCE.txt']:shutil.copy2(S/name,dest/name)
    (dest/'campaign.json').write_text(json.dumps({'start_epoch':start,'start_utc':datetime.datetime.fromtimestamp(start,datetime.timezone.utc).isoformat(),'compute_deadline_epoch':start+3000,'heavy_deadline_epoch':start+3000,'deadline_epoch':start+3600,'status':'active','prepared_from':str(S),'requires_separate_authorization':'This explicit helper only prepares files; it does not authorize or launch a new scientific campaign.'},indent=2))
    (dest/'provenance/prepared_from.json').write_text(json.dumps({'source':str(S),'source_sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in S.iterdir() if f.is_file()},'reused_saved_state_inputs':str(S.parent/'07_hopf_reconnection_consistency_local/analysis')},indent=2))
    print(dest)
if __name__=='__main__':main()
