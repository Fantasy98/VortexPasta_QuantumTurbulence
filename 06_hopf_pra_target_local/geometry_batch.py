import os,sys,pathlib,json,time,csv,re
os.environ['OPENBLAS_NUM_THREADS']='1';sys.dont_write_bytecode=True
from geometric import check
from geometry_checks import separation,curves,controls
S=pathlib.Path(__file__).resolve().parent
controls()
dest=S/'analysis/geometric_checks.json';out=json.loads(dest.read_text()) if dest.exists() else {'states':{}}
for arg in sys.argv[1:]:
    if time.time()>float(os.environ.get('STUDY_DEADLINE','inf')) or pathlib.Path(os.environ.get('STUDY_STOP_FILE','/nonexistent')).exists():break
    f=pathlib.Path(arg).resolve();key=str(f.relative_to(S))
    if key in out['states']:continue
    r=check(f);qs=[q[::int(os.environ.get("GEOMETRY_INPUT_STRIDE","1"))] for q in curves(f)]
    matches=[]
    for audit in (S/'analysis').glob('field_*.csv'):
        for row in csv.DictReader(audit.open()):
            if row['mesh']=='32' and (f.name == 'geo_'+audit.stem.removeprefix('field_')+'_'+pathlib.Path(row['file']).name+'.csv' or (f.parent == (S/pathlib.Path(row['file'])).parent and f.name == pathlib.Path(row['file']).stem+'_dense.csv')):matches.append(float(row['H']))
    if not matches and (f.parent/'diagnostics.csv').exists():
        mm=re.match(r'curve_(\d+)_dense.csv',f.name)
        if mm:
            for row in csv.DictReader((f.parent/'diagnostics.csv').open()):
                if int(float(row['step']))==int(mm.group(1)):matches.append(float(row['H_over_Gamma2']))
    if matches:
        r['native_H']=matches[-1];r['native_minus_geometric']=matches[-1]-r['values'][-1]['H_centerline']
    ds=[separation([q[::k] for q in qs]) for k in (4,2)]
    r['nonlocal_distances']=ds;r['distance_sampling_change']=abs(ds[1]-ds[0]);r['physical_arclength_exclusion']=2*3.141592653589793/6
    out['states'][key]=r;dest.write_text(json.dumps(out,indent=2)+'\n');print(key,r['values'][-1],ds,flush=True)
