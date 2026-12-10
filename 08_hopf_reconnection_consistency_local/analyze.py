#!/usr/bin/env python3
"""Analyze retained signed data, without fitting clocks or subtracting operation jumps."""
import os,sys,pathlib,json,csv,tomllib,hashlib,time
os.environ['OPENBLAS_NUM_THREADS']='1';sys.dont_write_bytecode=True
os.environ.setdefault('MPLCONFIGDIR',str(pathlib.Path(__file__).resolve().parent/'logs/matplotlib'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
S=pathlib.Path(__file__).resolve().parent;A=S/'analysis';OLD=S.parent/'07_hopf_reconnection_consistency_local'
P=pathlib.Path('/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016')
NAMES=['fast_shared','distance_shared','distance_inserted']
COLORS=['#2c6ca2','#d16a23','#528039']
def read(file):return np.atleast_1d(np.genfromtxt(file,delimiter=',',names=True))
def savefig(fig,name):
    fig.tight_layout();fig.savefig(A/(name+'.png'),dpi=170);fig.savefig(A/(name+'.pdf'));plt.close(fig)
def compare(a,b,ta,tb,start=None,end=None):
    lo=max(ta[0],tb[0],start if start is not None else -np.inf);hi=min(ta[-1],tb[-1],end if end is not None else np.inf)
    if hi<=lo:return {'covered':False}
    ts=np.unique(np.r_[lo,ta[(ta>=lo)&(ta<=hi)],tb[(tb>=lo)&(tb<=hi)],hi]);d=np.interp(ts,tb,b['H_over_Gamma2'])-np.interp(ts,ta,a['H_over_Gamma2'])
    return {'covered':True,'interval':[lo,hi],'max_abs':float(np.max(abs(d))),'rms':float(np.sqrt(np.trapezoid(d*d,ts)/(hi-lo))),'endpoint_difference':float(d[-1]),'max_at':float(ts[np.argmax(abs(d))]),'sample_count':len(ts)}
def operation_budget(run,d):
    rows=list(csv.DictReader((run/'operations.csv').open()));sums={};events=[]
    for phase,left,right in [('cut','advected','reconnected'),('coarsening','coarsening_before','coarsening_after'),('insertion','insertion_before','insertion_after')]:
        vals=[]
        for k,r in enumerate(rows):
            if r['stage']!=left:continue
            matches=[q for q in rows[k+1:] if q['step']==r['step'] and q['stage']==right]
            if not matches:continue
            q=matches[0];e={'phase':phase,'step':int(r['step']),'t':float(r['t_after']),'delta_H':float(q['H_over_Gamma2'])-float(r['H_over_Gamma2']),'delta_spline_length':float(q['length'])-float(r['length']),'delta_energy':float(q['energy'])-float(r['energy'])};vals.append(e);events.append(e)
        sums[phase]={'count':len(vals),'delta_H':sum(v['delta_H'] for v in vals),'delta_spline_length':sum(v['delta_spline_length'] for v in vals),'max_abs_H':max([abs(v['delta_H']) for v in vals],default=0.)}
    total=float(d['H_over_Gamma2'][-1]-d['H_over_Gamma2'][0]);op=sum(v['delta_H'] for v in sums.values())
    return {'initial_H':float(d['H_over_Gamma2'][0]),'final_H':float(d['H_over_Gamma2'][-1]),'total_change':total,'sums':sums,'remaining_evolution':total-op,'interpretation':'Accounting identity of numerical diagnostics. Insertion jumps are representation effects; the remainder includes discretization/model/diagnostic effects and is not a physical helicity source. No subtraction from reported histories.','events':events}
def main():
    data={n:read(S/'runs'/n/'diagnostics.csv') for n in NAMES if (S/'runs'/n/'completion.toml').exists()}
    ev={n:read(S/'runs'/n/'cuts.csv') for n in data};te={n:float(e['t_after'][0]) for n,e in ev.items()}
    metrics={};budgets={}
    for n,d in data.items():
        run=S/'runs'/n;end=float(d['t'][-1]);t0=float(d['t'][0]);h=-d['H_over_Gamma2'];event=ev[n][0]
        comp=tomllib.loads((run/'completion.toml').read_text());geo=read(run/'accepted_geometry.csv')
        active={str(i):int(np.sum(d['active_dt_criterion']==i)) for i in [1,2,3]}
        metrics[n]={'status':comp['status'],'initial_time':t0,'end_time':end,'initial_H_signed':float(-h[0]),'final_H_signed':float(-h[-1]),'event_bracket':[float(event['t_before']),float(event['t_after'])],'chord_distance':float(event['cut_segment_distance']),'curved_distance_installed_tight':float(geo['curved_distance'][0]),'chord_angle_or_distance_rule_tangent_angle':float(event['angle_degrees']),'curved_tangent_angle':float(geo['angle_degrees'][0]),'sign_aligned_trough':float(h.min()),'trough_tau':float(d['t'][h.argmin()]/te[n]),'tau_support':[t0/te[n],end/te[n]],'peak_nodes':int(max(d['nodes'])),'min_integrated_local_over_core':float(min(d['lia_integrated_min_over_a'])),'max_sampled_kappa_ds':float(max(d['kappa_ds_between_max'])),'min_dt':float(min(d['dt'])),'active_dt_counts_velocity_max_kelvin':active,'native_tstar_factor':2.0826013772617338,'paper_transient_window_tau':[.8,1.6],'paper_nadir_covered':end/te[n]>=1.4409448818897639,'paper_transient_complete':t0/te[n]<=.8 and end/te[n]>=1.6,'paper_late_window_tau':[3,4],'paper_late_complete':False,'no_paper_ranking':'Short branches have incomplete transient/recovery coverage; endpoints are not paper-calibrated.'}
        if (A/'continuous_distance_exact_spline.csv').exists():
            rows=list(csv.DictReader((A/'continuous_distance_exact_spline.csv').open()));row=next(r for r in rows if r['run']==n)
            metrics[n]['curved_distance_independent_confirmed']=float(row['original_spline_distance']);metrics[n]['curved_angle_independent']=float(row['curved_angle_degrees'])
        budgets[n]=operation_budget(run,d)
    differences={}
    for a,b in [('fast_shared','distance_shared'),('distance_shared','distance_inserted')]:
        if b not in data:continue
        da,db=data[a],data[b];ta,tb=da['t'],db['t'];tpost=max(te[a],te[b]);taua,taub=ta/te[a],tb/te[b]
        differences[b+'_minus_'+a]={'native_all':compare(da,db,ta,tb),'native_after_both_cuts':compare(da,db,ta,tb,start=tpost),'native_after_both_cuts_plus_0p01':compare(da,db,ta,tb,start=tpost+.01),'event_normalized_all':compare(da,db,taua,taub),'event_normalized_postcut':compare(da,db,taua,taub,start=1.01),'engineering_target':.02}
    (A/'trajectory_metrics.json').write_text(json.dumps(metrics,indent=2));(A/'history_differences.json').write_text(json.dumps(differences,indent=2));(A/'operation_budgets.json').write_text(json.dumps(budgets,indent=2))
    with (A/'trajectory_summary.csv').open('w') as f:
        cols=['case','end_time','final_H_signed','chord_distance','curved_distance_installed_tight','curved_distance_independent_confirmed','curved_angle_independent','peak_nodes','min_integrated_local_over_core','max_sampled_kappa_ds'];w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        for n,m in metrics.items():w.writerow({'case':n,**{k:m[k] for k in cols[1:]}})
    fig,ax=plt.subplots(2,2,figsize=(11,7))
    for n,c in zip(NAMES,COLORS):
        if n not in data:continue
        d=data[n];ax[0,0].plot(d['t'],-d['H_over_Gamma2'],label=n,color=c,lw=1);ax[0,1].plot(d['t']/te[n],-d['H_over_Gamma2'],color=c,lw=1)
        ax[1,0].plot(d['t'],d['nodes'],color=c);ax[1,1].plot(d['t'],d['lia_integrated_min_over_a'],color=c)
    ax[0,0].set(xlabel='Native VFM time t',ylabel='Display −H / Γ²',title='Shared initial physical curve');ax[0,0].legend(fontsize=8)
    ax[0,1].set(xlabel='τ = t / measured reconnection time',ylabel='Display −H / Γ²',title='Secondary shape comparison; no clock fit')
    ax[1,0].set(xlabel='Native VFM time t',ylabel='Evolving nodes');ax[1,1].set(xlabel='Native VFM time t',ylabel='Minimum local integration length / a')
    for aa in ax.ravel():aa.grid(alpha=.2)
    savefig(fig,'short_trajectories')
    fig,axs=plt.subplots(1,2,figsize=(11,4))
    for (a,b),c in zip([('fast_shared','distance_shared'),('distance_shared','distance_inserted')],[COLORS[1],COLORS[2]]):
        if b not in data:continue
        da,db=data[a],data[b];ta,tb=da['t'],db['t'];lo=max(ta[0],tb[0]);hi=min(ta[-1],tb[-1]);tt=np.unique(np.r_[ta[(ta>=lo)&(ta<=hi)],tb[(tb>=lo)&(tb<=hi)]])
        dh=np.interp(tt,tb,db['H_over_Gamma2'])-np.interp(tt,ta,da['H_over_Gamma2']);axs[0].plot(tt,dh,label=b+' − '+a,color=c,lw=1)
        ta=ta/te[a];tb=tb/te[b];lo=max(ta[0],tb[0]);hi=min(ta[-1],tb[-1]);tt=np.unique(np.r_[ta[(ta>=lo)&(ta<=hi)],tb[(tb>=lo)&(tb<=hi)]])
        axs[1].plot(tt,np.interp(tt,tb,db['H_over_Gamma2'])-np.interp(tt,ta,da['H_over_Gamma2']),color=c,lw=1)
    for ax in axs:ax.axhspan(-.02,.02,color='grey',alpha=.16);ax.set_ylabel('Difference in signed H / Γ²');ax.grid(alpha=.2)
    axs[0].set_xlabel('Native VFM time t');axs[1].set_xlabel('Secondary τ');axs[0].legend(fontsize=8);savefig(fig,'history_sensitivity')
    # Reused fixed-curve results retain provenance and never compare separate sparse polygons.
    rep=list(csv.DictReader((OLD/'analysis/representation.csv').open()));base={r['state']:r for r in rep if r['setting']=='base'}
    fig,axs=plt.subplots(1,3,figsize=(12,3.8));labels=['precut','postcut','evolved'];xs=np.arange(3)
    axs[0].bar(xs,[float(base[n]['delta_H']) for n in labels]);axs[0].set_xticks(xs,labels);axs[0].set_ylabel('Inserted − original signed H / Γ²')
    axs[1].bar(xs,[100*float(base[n]['normal_velocity_relative']) for n in labels]);axs[1].set_xticks(xs,labels);axs[1].set_ylabel('Normal velocity difference (%)')
    ng=json.loads((OLD/'analysis/representation_geometry.json').read_text())
    for n,c in zip(labels,COLORS):
        g=ng[n];lev=[sum(x['nodes_per_loop']) for x in g['values']];hs=[x['H_centerline'] for x in g['values']];axs[2].plot(lev,hs,'o-',label=n,color=c)
    axs[2].set(xlabel='Identical physical sample locations',ylabel='Geometric H / Γ²');axs[2].legend();savefig(fig,'saved_state_representation')
    paper=read(P/'linked_rings_digitized.csv');cal=json.loads((P/'calibration.json').read_text())['event_arrow_estimates']['linked_rings'];tp=paper['t_paper']/cal['t']
    fig,axs=plt.subplots(1,2,figsize=(11,4))
    for n,c in zip(NAMES,COLORS):
        if n in data:axs[0].plot(data[n]['t'],-data[n]['H_over_Gamma2'],label=n,color=c)
    axs[1].errorbar(paper['t_paper'],paper['H_over_Gamma2'],yerr=paper['H_uncertainty'],xerr=paper['t_uncertainty'],lw=.7,color='black',alpha=.6)
    axs[0].set(xlabel='Native VFM t (t* = Γt/R²)',ylabel='Display −H / Γ²',title='Short branches, fixed handedness reversal');axs[0].legend(fontsize=8)
    axs[1].set(xlabel='Published time (unmatched physical units)',ylabel='Published H / Γ²',title='PRA 94, 043605 (2016), retained digitization');savefig(fig,'separate_clocks')
    plo=(paper['t_paper']-paper['t_uncertainty'])/cal['t_upper'];phi=(paper['t_paper']+paper['t_uncertainty'])/cal['t_lower']
    fig,ax=plt.subplots(figsize=(8,4.5));ax.errorbar(tp,paper['H_over_Gamma2'],xerr=np.vstack([tp-plo,phi-tp]),yerr=paper['H_uncertainty'],color='black',alpha=.55,lw=.6,label='Paper digitization + event bracket')
    for n,c in zip(NAMES,COLORS):
        if n in data:ax.plot(data[n]['t']/te[n],-data[n]['H_over_Gamma2'],color=c,label=n)
    ax.axvspan(.8,1.6,color='grey',alpha=.10,label='Declared transient window');ax.axvline(tp[paper['H_over_Gamma2'].argmin()],ls=':',color='black');ax.set(xlim=(.8,2.0),xlabel='τ = native time / independently measured event',ylabel='Sign-aligned H / Γ²',title='Incomplete transient coverage: no paper ranking');ax.legend(fontsize=8);savefig(fig,'event_normalized')
    # Cusp field difference on exactly the same physical curve and at original nodes.
    f=read(A/'postcut_common_velocity.csv');fig,axs=plt.subplots(1,2,figsize=(11,4))
    axs[0].scatter(f['curvature'],f['normal_difference'],s=8);axs[0].set(xlabel='Curvature at common original node',ylabel='Absolute normal velocity difference')
    axs[1].plot(f['node'],f['normal_difference'],label='Normal');axs[1].plot(f['node'],abs(f['tangential_difference']),label='Tangential');axs[1].set(xlabel='Original post-cut node index',ylabel='Absolute velocity difference');axs[1].legend();savefig(fig,'cusp_velocity')
    shape={};fig,axs=plt.subplots(1,2,figsize=(11,4.5))
    xyz={}
    for n,c in zip(NAMES,COLORS):
        if n not in data:continue
        file=sorted((S/'runs'/n).glob('curve_*_dense.csv'))[-1];r=read(file);xyz[n]=np.column_stack([r[k] for k in ('x','y','z')]);axs[0].plot(r['x'],r['y'],lw=.8,color=c,label=n);axs[1].plot(r['x'],r['z'],lw=.8,color=c)
    for a,b in [('fast_shared','distance_shared'),('distance_shared','distance_inserted')]:
        if b not in xyz:continue
        da=cKDTree(xyz[a]).query(xyz[b])[0];db=cKDTree(xyz[b]).query(xyz[a])[0]
        shape[b+'_minus_'+a]={'sampled_symmetric_Hausdorff':float(max(da.max(),db.max())),'sampled_symmetric_rms_nearest':float(np.sqrt((np.mean(da**2)+np.mean(db**2))/2)),'note':'Dense spline samples at shared t0.8; finite sampling and nearest-point correspondence, not a rigorous continuous shape bound.'}
    for ax in axs:ax.set_aspect('equal');ax.set_xlabel('x')
    axs[0].set_ylabel('y');axs[1].set_ylabel('z');axs[0].legend(fontsize=8);savefig(fig,'final_spline_geometry');(A/'shape_comparison.json').write_text(json.dumps(shape,indent=2))
    fig,axs=plt.subplots(1,2,figsize=(11,4))
    for n,c in zip(NAMES,COLORS):
        if n not in data:continue
        fs=sorted((S/'runs'/n).glob('operation_*_refined_fields.csv'))
        if not fs:continue
        r=read(fs[0]);axs[0].plot(r['x'],(r['y']+r['z'])/np.sqrt(2),lw=.8,color=c,label=n)
        axs[1].scatter(r['curvature'],r['normal_speed'],s=8,color=c,label=n)
    axs[0].set(xlabel='x',ylabel='(y + z) / √2',title='Spline nodes after each accepted cut + refinement');axs[0].set_aspect('equal');axs[0].legend(fontsize=8)
    axs[1].set(xlabel='Nodal curvature',ylabel='Normal velocity magnitude',title='Each actual cusp; different event times');savefig(fig,'postcut_cusps')
    print(json.dumps({'metrics':metrics,'differences':differences},indent=2))
if __name__=='__main__':main()
