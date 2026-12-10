import pathlib,re,json,time,sys,csv
S=pathlib.Path(__file__).resolve().parent
name=sys.argv[1];label=sys.argv[2] if len(sys.argv)>2 else name
lines=(S/'logs'/f'{label}.log').read_text().splitlines()
pat=re.compile(r't=([0-9.]+) step=(\d+) nodes=(\d+) rec=(\d+) wall=([0-9.]+)s')
a=[tuple(float(v) for v in m.groups()) for line in lines if (m:=pat.search(line))]
if len(a)>=2:
    x,y=a[-2:];cost=(y[4]-x[4])/(y[0]-x[0]);clock=json.loads((S/'campaign.json').read_text())
    out=dict(at_time=y[0],nodes=y[2],recent_seconds_per_native_time=cost,recent_seconds_per_step=(y[4]-x[4])/(y[1]-x[1]),remaining_to_1p2_margin1p5=max(0,1.2-y[0])*cost*1.5,continuation_1p2_to_3_margin1p5=1.8*cost*1.5,heavy_seconds_remaining=clock['compute_deadline_epoch']-time.time(),note='Measured cycles include diagnostics/output/audits, using latest500-step log interval. Future stiffness is unknown.')
    (S/'analysis'/f'forecast_{name}.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
