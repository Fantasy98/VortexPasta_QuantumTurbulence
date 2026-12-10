#!/usr/bin/env python3
"""Derived metrics and figures; never advances numerical trajectories."""
import csv, hashlib, json, pathlib, sys, tomllib
sys.dont_write_bytecode=True
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=pathlib.Path(__file__).resolve().parent; A=S/'analysis'
def data(p):return np.atleast_1d(np.genfromtxt(p,delimiter=',',names=True,dtype=None,encoding='utf8'))
def dump(name,obj):(A/name).write_text(json.dumps(obj,indent=2)+'\n')
def save(fig,name):
    fig.tight_layout();fig.savefig(A/(name+'.png'),dpi=170);fig.savefig(A/(name+'.pdf'));plt.close(fig)
def history(a,b):
    lo=max(a['t'][0],b['t'][0]);hi=min(a['t'][-1],b['t'][-1])
    ts=np.unique(np.r_[a['t'],b['t']]);ts=ts[(ts>=lo)&(ts<=hi)]
    d=np.interp(ts,b['t'],b['H_over_Gamma2'])-np.interp(ts,a['t'],a['H_over_Gamma2'])
    return dict(interval=[float(lo),float(hi)],max_abs=float(abs(d).max()),endpoint_difference=float(d[-1]),sample_count=len(ts),method='union of accepted-step times; linear interpolation only for comparison, no smoothing or jump subtraction'),ts,d

def main():
    op=data(A/'operator.csv');sc=data(A/'postcut_scales.csv')
    lengths=data(A/'postcut_length_sensitivity.csv')
    geom=json.loads((A/'geometric_results.json').read_text()) if (A/'geometric_results.json').exists() else {'states':{},'shape':{}}
    runs={};summary=[]
    for directory in sorted((S/'runs').iterdir()):
        if not (directory/'completion.toml').exists():continue
        cfg=tomllib.loads((directory/'case.toml').read_text());co=tomllib.loads((directory/'completion.toml').read_text());d=data(directory/'diagnostics.csv');ev=data(directory/'event_monitor.csv')
        runs[directory.name]=d
        row=dict(case=directory.name,operator=cfg['operator'],requested_end=cfg['requested_end_time'],achieved_end=co['final_time'],status=co['status'],steps=co['steps'],peak_nodes=co['peak_nodes'],final_H_signed=float(d['H_over_Gamma2'][-1]),H_change=float(d['H_over_Gamma2'][-1]-d['H_over_Gamma2'][0]),energy_change=float(d['energy'][-1]-d['energy'][0]),minimum_spacing=float(d['ds_min'].min()),max_h_kappa=float(d['h_kappa_max'].max()),maximum_kappa_spacing=float(d['kappa_ds_max'].max()),min_distance=float(ev['nonlocal_distance'].min()),rejected_steps=int(d['rejected_steps'][-1]),reason=co['reason'])
        row['posthoc_isolation_status']='failed: finer monitor and direct field confirm approaching encounter at endpoint' if directory.name=='physical_inserted_common' else ('stopped on event relevance' if 'event relevant' in co['reason'] else 'no additional claim beyond sampled checks')
        summary.append(row)
    with (A/'trajectory_summary.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
    hist={};fig,axs=plt.subplots(1,2,figsize=(10,4))
    for label,na,nb,color in [('physical','physical_original_common','physical_inserted_common','C0'),('baseline','baseline_original_common','baseline_inserted_common','C1'),('timestep','physical_original_common','physical_original_halfdt_common','C2')]:
        if na not in runs or nb not in runs:continue
        a,b=runs[na],runs[nb];rec,ts,d=history(a,b);hist[label]=rec
        axs[1].plot(ts-.6219648108727406,d,'o-',label=label,color=color)
        if label!='timestep':
            for series,style,rep in [(a,'-','original'),(b,'--','inserted')]:axs[0].plot(series['elapsed_native'],-series['H_over_Gamma2'],style+'o',label=f'{label}, {rep}',color=color)
    axs[0].set(xlabel='Native time after prescribed cut',ylabel='Display −H/Γ²',title='Early common interval only (0.0001)');axs[0].legend(fontsize=8)
    axs[1].axhline(.02,color='k',ls=':');axs[1].axhline(-.02,color='k',ls=':');axs[1].set(xlabel='Native elapsed time',ylabel='Signed H/Γ² difference',title='Raw diagnostics; isolation guard fails');axs[1].legend()
    save(fig,'common_histories');dump('history_differences.json',hist)
    fig,axs=plt.subplots(1,3,figsize=(12,3.8))
    for state in ('ring','postcut'):
        z=op[(op['state']==state)&(op['h']<.1)]
        axs[0].loglog(z['h'],z['normal_relative'],'o-',label=state)
        axs[1].loglog(z['h'],np.maximum(z['tight_normal_relative'],1e-16),'o-',label=state)
    axs[0].axhline(1e-5,color='k',ls=':');axs[0].set(xlabel='Physical half-length h',ylabel='Common-node relative normal difference',title='Representation consistency');axs[0].legend()
    axs[1].axhline(1e-6,color='k',ls=':');axs[1].set(xlabel='Physical half-length h',ylabel='Relative normal difference',title='Tightened affected integration')
    scale_summary=[]
    for h in np.unique(sc['h']):
        z=sc[sc['h']==h];scale_summary.append(dict(h=float(h),h_over_a=float(h/.001),max_h_kappa=float(z['h_kappa'].max()),max_binormal_variation_h=float(z['binormal_variation_h'].max())))
    axs[2].plot([x['h_over_a'] for x in scale_summary],[x['max_h_kappa'] for x in scale_summary],'o-',label='max hκ')
    axs[2].plot([x['h_over_a'] for x in scale_summary],[x['max_binormal_variation_h'] for x in scale_summary],'s-',label='max h Δ(κb)')
    axs[2].axhline(.2,color='C0',ls=':');axs[2].axhline(.1,color='C1',ls=':');axs[2].set(xlabel='h/a',ylabel='Maximum across sampled spline',title='Local expansion scales');axs[2].legend(fontsize=8)
    save(fig,'operator_and_scales');dump('scale_summary.json',scale_summary)
    fig,axs=plt.subplots(1,2,figsize=(10,4))
    for name,style in [('physical_original','-'),('physical_inserted_safe','--'),('baseline_inserted_safe',':')]:
        ev=data(S/'runs'/name/'event_monitor.csv')
        axs[0].plot(ev['t']-.6219648108727406,ev['nonlocal_distance'],style+'o',label=name.replace('_',' '))
        axs[1].plot(ev['t']-.6219648108727406,ev['relevant_pairs'],style+'o')
    axs[0].axhline(.06,color='k',ls=':');axs[0].set(xlabel='Native elapsed time',ylabel='Nonlocal separation',title='Prescribed-cut isolation guard');axs[0].legend(fontsize=7)
    axs[1].set(xlabel='Native elapsed time',ylabel='Approaching local minima',title='New event becomes relevant; stop')
    save(fig,'event_guard')
    if geom['states']:
        fig,ax=plt.subplots(figsize=(9,4));labels=[]
        names=['shared_initial','physical_original_common','physical_inserted_common','baseline_original_common','baseline_inserted_common','physical_original_halfdt_common']
        for k,name in enumerate(names):
            if name not in geom['states']:continue
            r=geom['states'][name];v=[z['H_centerline'] for z in r['values']]
            ax.plot([k-.15,k,k+.15],v,'o-',color='C0')
            if name in runs:ax.plot(k,runs[name]['H_over_Gamma2'][-1],'x',color='C1')
            labels.append((k,name.replace('_','\n')))
        ax.set_xticks([x[0] for x in labels],[x[1] for x in labels],fontsize=7);ax.set(ylabel='Signed H/Γ²',title='Geometric sampling: 2048/4096/8192 (blue); native (orange)')
        save(fig,'native_geometric')
        fig=plt.figure(figsize=(10,4));ax=fig.add_subplot(121,projection='3d');bx=fig.add_subplot(122)
        fields=data(A/'final_fields.csv');fields=fields[fields['case']=='physical_original_common'];row=fields[np.argmax(fields['kappa'])];center=np.array([row[k] for k in ('x','y','z')])
        origin=data(A/'geometry/physical_original_common.csv');xyz=np.column_stack([origin[k] for k in ('x','y','z')]);local=xyz[np.linalg.norm(xyz-center,axis=1)<.1]-center;_,_,basis=np.linalg.svd(local,full_matrices=False)
        for name,color in [('physical_original_common','C0'),('physical_inserted_common','C1')]:
            x=data(A/'geometry'/f'{name}.csv');ax.plot(x['x'][::8],x['y'][::8],x['z'][::8],lw=.8,color=color,label=name.replace('_common',''))
            xyz=np.column_stack([x[k] for k in ('x','y','z')]);near=np.linalg.norm(xyz-center,axis=1)<.1;projected=(xyz[near]-center)@basis[:2].T/.001;bx.plot(projected[:,0],projected[:,1],'.',ms=2,color=color,label=name.replace('_common',''))
        ax.set(xlabel='x',ylabel='y',zlabel='z',title='Actual final splines, common endpoint');bx.set(xlabel='Local principal coordinate 1 / a',ylabel='Local principal coordinate 2 / a',title='Cusp at maximum sampled curvature');bx.axis('equal');bx.legend(fontsize=8)
        save(fig,'common_splines')
    budgets={}
    for name in runs:
        p=S/'runs'/name/'operations.csv';rows=list(csv.DictReader(p.open()));terms={}
        for before,after in zip(rows[::2],rows[1::2]):
            assert before['stage'].endswith('_before') and after['stage'].endswith('_after')
            kind=before['stage'].removesuffix('_before')
            terms[kind]=terms.get(kind,0)+float(after['H_over_Gamma2'])-float(before['H_over_Gamma2'])
        total=float(runs[name]['H_over_Gamma2'][-1]-runs[name]['H_over_Gamma2'][0]);terms.update(total=total,remainder=total-sum(terms.values()))
        budgets[name]=terms
    dump('operation_budgets.json',budgets)
    velocity={}
    vf=data(A/'final_common_location_velocities.csv')
    def vectors(z,prefix):return np.column_stack([z[prefix+c] for c in 'xyz'])
    for name in np.unique(vf['case']):
        z=vf[vf['case']==name];v=vectors(z,'v');t=vectors(z,'t');w=vectors(z,'native_interp_v')
        vn=v-np.sum(v*t,axis=1)[:,None]*t;dv=w-v;dn=dv-np.sum(dv*t,axis=1)[:,None]*t
        velocity[name]={'interpolated_minus_direct_normal_relative_at_cusp_targets':float(np.linalg.norm(dn)/np.linalg.norm(vn)),'target_count':len(z)}
    for label,na,nb in [('physical','physical_original_common','physical_inserted_common'),('baseline','baseline_original_common','baseline_inserted_common'),('timestep','physical_original_common','physical_original_halfdt_common')]:
        a=vf[vf['case']==na];b=vf[vf['case']==nb];v=vectors(a,'v');w=vectors(b,'v');t=vectors(a,'t')
        dv=w-v;dn=dv-np.sum(dv*t,axis=1)[:,None]*t;vn=v-np.sum(v*t,axis=1)[:,None]*t
        velocity[label]={'direct_normal_relative_between_different_final_curves':float(np.linalg.norm(dn)/np.linalg.norm(vn)),'tangent_difference_relative_total':float(np.linalg.norm(np.sum(dv*t,axis=1))/np.linalg.norm(v)),'max_normal_difference':float(np.linalg.norm(dn,axis=1).max()),'note':'32 corresponding physical arclength fractions around initial cusp intervals. Each field recomputed after exact insertion of target locations; physical curves differ after evolution.'}
    dump('final_velocity_metrics.json',velocity)
    decision=dict(local_operator_representation_pass=bool(np.all(op['normal_relative']<1e-5)),affected_quadrature_pass=bool(np.all(op['tight_normal_relative']<1e-6)),physical_length_validation_pass=False,physical_length_reason='Only h=0.004 passes declared curvature screens; h/a=4 is marginal, and h=0.008→0.016 changes normal velocity by2.03%. No useful validated scale range.',requested_postcut_duration=.02,requested_trajectory_completed=False,requested_trajectory_0p02_sensitivity_pass=False,requested_trajectory_status='Not established: additional approaching encounter stopped disabled-reconnection experiment',early_common_duration=.0001,early_common_history=hist,early_common_not_a_trajectory_validation=True,timestep_check_limitation='Halved timestep safeguard factors also change when adaptive refinement is applied; this is an integration/refinement timing check, not a pure RK4 truncation-error measurement.',new_reconnection_model_validated=False,paper_agreement_established=False,executed=[x['case'] for x in summary],deferred=['Physical-arclength reconnection acceptance/construction: conditional gate not met','Full pre-cut/post-cut comparison and extension to1.2','New GPE or paper calibration'],runnable='run_comparison.sh',checkpoints={name:dict(path=str((S/'runs'/name/'final.jls').relative_to(S)),sha256=hashlib.sha256((S/'runs'/name/'final.jls').read_bytes()).hexdigest()) for name in runs})
    decision['early_common_isolation_pass']=False
    decision['event_monitor_limitation']='Two-sample screening missed an approaching continuous minimum at the physical-inserted common endpoint. Dense sampling plus direct field confirmed it. Final runnable guard checks8 samples every step and confirms at16; executed source versions are archived. No additional evolution after this finding.'
    dump('decision.json',decision)
    print(json.dumps({'history':hist,'scales':scale_summary,'geometry_shape':geom['shape']},indent=2))
if __name__=='__main__':main()
