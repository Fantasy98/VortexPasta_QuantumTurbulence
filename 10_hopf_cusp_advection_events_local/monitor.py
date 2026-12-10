#!/usr/bin/env python3
"""Sequential launcher with sampled RSS/host/disk limits and cooperative stop file."""
import argparse, csv, fcntl, hashlib, json, os, pathlib, shutil, signal, subprocess, time, resource
S = pathlib.Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument('label'); p.add_argument('--threads', type=int, default=4)
p.add_argument('--seconds', type=float, default=1200); p.add_argument('command', nargs=argparse.REMAINDER)
a = p.parse_args()
assert a.threads == 4 and a.seconds <= 1200
lock = (S/'campaign.lock').open('w'); fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
campaign = json.loads((S/'campaign.json').read_text())
assert campaign.get('status') == 'active', 'Campaign is not active; preserve its clock and use a separately authorized campaign'
started = time.time(); deadline = min(started+a.seconds, campaign['compute_deadline_epoch'])
assert deadline > started, 'Campaign compute budget exhausted'
stop = S/'logs'/f'{a.label}.stop'; assert not stop.exists(); assert not (S/'logs'/f'{a.label}_launch.json').exists(), 'Preserving existing invocation'
env = os.environ.copy()
env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
           JULIA_NUM_THREADS=str(a.threads), STUDY_STOP_FILE=str(stop),
           STUDY_DEADLINE=str(deadline-20), JULIA_PKG_PRECOMPILE_AUTO='0')
cmd = ['julia','--startup-file=no',f'--threads={a.threads}', '--heap-size-hint=6G',
       '--project=/home/yuninw/codes/simulations/vortexPasta/04_helicity_64_three_cases'] + a.command
if a.command and a.command[0] == 'python3':
    cmd = a.command
record = dict(command=cmd,env={k:env[k] for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','JULIA_NUM_THREADS','STUDY_DEADLINE']}, started_epoch=started)
record['source_sha256']={str(f.name):hashlib.sha256(f.read_bytes()).hexdigest() for f in list(S.glob('*.jl'))+list(S.glob('*.py'))}
archive=S/'provenance'/('sources_'+a.label);archive.mkdir()
for f in list(S.glob('*.jl'))+list(S.glob('*.py'))+list(S.glob('*.sh')): shutil.copy2(f,archive/f.name)
record['env'].update({k:env[k] for k in ['EVENT_AUDIT_FILE','GEOMETRY_INPUT_STRIDE'] if k in env})
(S/'logs'/f'{a.label}_launch.json').write_text(json.dumps(record,indent=2))
peak=0; reason=''; requested=None; samples=[]
with (S/'logs'/f'{a.label}.log').open('w') as log:
    proc=subprocess.Popen(cmd,cwd=S,env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
    while proc.poll() is None:
        now=time.time()
        try:
            status=pathlib.Path(f'/proc/{proc.pid}/status').read_text()
            rss=int(next(x.split()[1] for x in status.splitlines() if x.startswith('VmRSS:')))*1024
        except (FileNotFoundError,StopIteration): rss=0
        peak=max(peak,rss)
        mem=int(next(x.split()[1] for x in pathlib.Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
        output=sum(f.stat().st_size for f in S.rglob('*') if f.is_file())
        free=shutil.disk_usage(S).free
        samples.append([now-started,rss,mem,free,output])
        limits=[(now>=deadline-20,'wall deadline'),(rss>7.7*2**30,'RSS approaching 8 GiB'),(mem<8*2**30,'host available below 8 GiB'),(free<10*2**30,'disk free below 10 GiB'),(output>1.9*2**30,'study output approaching 2 GiB')]
        if now >= deadline-2:
            reason=reason or 'hard wall deadline'
            stop.write_text(reason)
            proc.kill()  # keep shutdown inside the per-invocation/absolute budget
        elif requested is None:
            reason=next((v for hit,v in limits if hit),'')
            if reason: stop.write_text(reason);requested=now
        elif now-requested>15:
            proc.send_signal(signal.SIGINT)
            if now-requested>18: proc.terminate()
            if now-requested>19: proc.kill()
        time.sleep(1)
    child_peak=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024
    record.update(returncode=proc.returncode,elapsed_seconds=time.time()-started,peak_rss_bytes=max(peak,child_peak),sampled_peak_rss_bytes=peak,child_rusage_peak_rss_bytes=child_peak,stop_reason=reason,final_output_bytes=output,min_host_available_bytes=min(x[2] for x in samples),min_disk_free_bytes=min(x[3] for x in samples))
with (S/'logs'/f'{a.label}_resources.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['elapsed_seconds','rss_bytes','host_available_bytes','disk_free_bytes','study_output_bytes']);w.writerows(samples)
(S/'logs'/f'{a.label}_resources.json').write_text(json.dumps(record,indent=2))
print(json.dumps(record,indent=2))
raise SystemExit(proc.returncode)
