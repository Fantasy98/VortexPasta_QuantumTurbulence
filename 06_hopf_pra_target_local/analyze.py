#!/usr/bin/env python3
"""Declared common-window metrics; native signed data remain untouched."""
import csv,json,pathlib,tomllib,itertools,os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ.setdefault('MPLCONFIGDIR',str(pathlib.Path(__file__).resolve().parent/'analysis/mplconfig'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=pathlib.Path(__file__).resolve().parent
OLD=S.parent/'05_hopf_kaiser_bessel_local'
P=pathlib.Path('/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016')
A=S/'analysis'; A.mkdir(exist_ok=True)
G=2.0826013772617338
paper=np.genfromtxt(P/'linked_rings_digitized.csv',delimiter=',',names=True)
pe=4.193548387096774;pe_lo=4.096774193548387;pe_hi=4.290322580645161

def readrun(p):
    h=np.genfromtxt(p/'diagnostics.csv',delimiter=',',names=True)
    h=np.atleast_1d(h)
    if not len(h):return None
    cuts=list(csv.DictReader((p/'cuts.csv').open()))
    cfg=tomllib.loads((p/'config.toml').read_text())
    done=tomllib.loads((p/'completion.toml').read_text()) if (p/'completion.toml').exists() else {'status':'running'}
    return dict(path=str(p),h=h,cuts=cuts,config=cfg,completion=done)

def vals(h,a,b,col='H_over_Gamma2',scale=-1):
    t=h['t'];y=h[col]*scale
    m=(t>a)&(t<b)
    x=np.r_[a,t[m],b];v=np.r_[np.interp(a,t,y),y[m],np.interp(b,t,y)]
    return x,v

def metric(r):
    h=r['h'];c=r['cuts']
    o=dict(requested_end_time=float(r['completion'].get('requested_final_time',r['config']['requested_end_time'])),H_initial=float(h['H_over_Gamma2'][0]),H_final=float(h['H_over_Gamma2'][-1]),end_time=float(h['t'][-1]),status=r['completion']['status'],peak_nodes=int(max(h['nodes'])),max_kappa_ds=float(max(h['kappa_ds_max'])),max_a_kappa=float(max(h['a_kappa_max'])),min_ds=float(min(h['ds_min'])),relative_energy_change=float(h['energy'][-1]/h['energy'][0]-1),reconnections=int(h['reconnections'][-1]),removed_loops=int(h['removed_loops'][-1]),refinement_polygon_loss=float(h['refinement_length_loss'][-1]),cut_polygon_loss=float(h['reconnection_length_loss'][-1]))
    for field in ['kappa_ds_between_max','lia_integrated_min_over_a','kelvin_period_at_min_spacing']:
        if field in h.dtype.names:o[field]=float(max(h[field]) if 'max' in field else min(h[field]))
    if not c:return o
    e=float(c[0]['t_after']);elo=float(c[0]['t_before']);o.update(event=e,event_lower=elo,event_upper=e,cut_distance=float(c[0]['cut_segment_distance']),cut_angle=float(c[0]['angle_degrees']),tau_end=float(h['t'][-1]/e))
    complete=h['t'][0]<=0 and h['t'][-1]>=1.8*e
    o['common_window_complete']=bool(complete)
    if not complete:return o
    x,y=vals(h,0.8*e,1.3*e);i=np.argmin(y)
    o.update(trough=float(y[i]),trough_depth_from_2=float(2-y[i]),trough_tau=float(x[i]/e),trough_tau_event_bounds=[float(x[i]/e),float(x[i]/elo)])
    xc,yc=vals(h,0.,1.8*e);ic=np.argmin(yc)
    o['common_window_trough']=float(yc[ic]);o['common_window_trough_tau']=float(xc[ic]/e)
    x,y=vals(h,1.5*e,1.8*e);span=x[-1]-x[0]
    mean=np.trapezoid(y,x)/span
    o.update(late_mean=float(mean),late_deviation_from_2=float(mean-2),late_rms_from_2=float(np.sqrt(np.trapezoid((y-2)**2,x)/span)),late_min=float(min(y)),late_max=float(max(y)),recovery=float(mean-o['trough']))
    # Common paper samples, with support valid even at uncertainty extremes.
    tau=paper['t_paper']/pe
    eligible=(tau>=0)&(tau<=1.8)
    support=(paper["t_paper"]-paper["t_uncertainty"])/pe_hi>=0
    support &= (paper["t_paper"]+paper["t_uncertainty"])/pe_lo<=1.8
    tlo=(paper['t_paper']-paper['t_uncertainty'])/pe_hi*elo
    thi=(paper['t_paper']+paper['t_uncertainty'])/pe_lo*e
    use=eligible&support&(tlo>=h['t'][0])&(thi<=h['t'][-1])
    pred=np.interp(tau[use]*e,h['t'],-h['H_over_Gamma2']);obs=paper['H_over_Gamma2'][use]
    lowerr=[];uppererr=[]
    for lo,hi,obs_i,sig in zip(tlo[use],thi[use],obs,paper['H_uncertainty'][use]):
        xx,yy=vals(h,float(lo),float(hi))
        dmin=max(0.,min(yy)-(obs_i+sig),(obs_i-sig)-max(yy))
        dmax=max(abs(min(yy)-(obs_i+sig)),abs(max(yy)-(obs_i-sig)))
        lowerr.append(dmin);uppererr.append(dmax)
    o.update(paper_rmse=float(np.sqrt(np.mean((pred-obs)**2))),paper_rmse_uncertainty_envelope=[float(np.sqrt(np.mean(np.square(lowerr)))),float(np.sqrt(np.mean(np.square(uppererr))))],paper_samples=int(sum(use)),paper_samples_in_declared_window=int(sum(eligible)),paper_total_samples=len(paper),paper_coverage_tau=[float(min(tau[use])),float(max(tau[use]))],paper_sample_fraction_full=float(sum(use)/len(paper)))
    # Separate dip and late behavior; never remove event spikes.
    for label,lo,hi in [('transient',.8,1.3),('late',1.5,1.8)]:
        m=use&(tau>=lo)&(tau<=hi)
        o[label+'_paper_samples']=int(sum(m))
        o[label+'_paper_rmse']=float(np.sqrt(np.mean((np.interp(tau[m]*e,h['t'],-h['H_over_Gamma2'])-paper['H_over_Gamma2'][m])**2))) if any(m) else None
    return o

def compare(a,b):
    ha,hb=a['h'],b['h'];end=min(ha['t'][-1],hb['t'][-1],1.2)
    start=max(ha['t'][0],hb['t'][0]);t=np.unique(np.r_[ha['t'],hb['t']]);t=t[(t>=start)&(t<=end)]
    d=np.interp(t,ha['t'],ha['H_over_Gamma2'])-np.interp(t,hb['t'],hb['H_over_Gamma2'])
    out=dict(native_common_end=float(end),native_max_abs=float(max(abs(d))),native_endpoint_difference=float(d[-1]),native_rms=float(np.sqrt(np.trapezoid(d*d,t)/(end-start))))
    if a['cuts'] and b['cuts']:
        ea=float(a['cuts'][0]['t_after']);eb=float(b['cuts'][0]['t_after'])
        tau=np.unique(np.r_[ha['t']/ea,hb['t']/eb]);tau=tau[(tau>=0)&(tau<=min(end/ea,end/eb,1.8))]
        dd=np.interp(tau*ea,ha['t'],ha['H_over_Gamma2'])-np.interp(tau*eb,hb['t'],hb['H_over_Gamma2'])
        out.update(event_aligned_tau_end=float(tau[-1]),event_shift=ea-eb,event_aligned_max_abs=float(max(abs(dd))),event_aligned_rms=float(np.sqrt(np.trapezoid(dd*dd,tau)/(tau[-1]-tau[0]))))
        for label,lo,hi in [('before',0,.95),('cut',.95,1.05),('later',1.05,1.8)]:
            m=(tau>=lo)&(tau<=hi)
            out[label+'_event_aligned_max_abs']=float(max(abs(dd[m]))) if any(m) else None
    return out

def main():
    runs={}
    for name in ['control64_dense','fine128','halfdt128']:
        runs['old_'+name]=readrun(OLD/'runs'/name)
    for p in sorted((S/'runs').iterdir()):
        if (p/'diagnostics.csv').exists() and (p/'completion.toml').exists():
            r=readrun(p)
            if r is not None:runs[p.name]=r
    selection=json.loads((A/'selection.json').read_text()) if (A/'selection.json').exists() else {}
    base=selection.get('selected_run')
    if base in runs and 'candidate_continuation' in runs:
        first=runs[base];second=runs['candidate_continuation']
        hh=np.r_[first['h'],second['h'][second['h']['t']>first['h']['t'][-1]]]
        runs['selected_with_continuation']={**first,'h':hh,'completion':second['completion']}
    metrics={k:metric(v) for k,v in runs.items()}
    it=np.argmin(paper['H_over_Gamma2'])
    paperinfo=dict(initial_sample=float(paper['H_over_Gamma2'][0]),trough=float(paper['H_over_Gamma2'][it]),trough_time=float(paper['t_paper'][it]),trough_tau=float(paper['t_paper'][it]/pe),trough_H_uncertainty=float(paper['H_uncertainty'][it]),trough_tau_bounds=[float((paper['t_paper'][it]-paper['t_uncertainty'][it])/pe_hi),float((paper['t_paper'][it]+paper['t_uncertainty'][it])/pe_lo)],note='Paper nadir lies outside predeclared early transient window0.8-1.3; full-common-window trough is also reported. Late selection interval1.5-1.8 still samples paper recovery, not its plateau.')
    (A/'paper_metrics.json').write_text(json.dumps(paperinfo,indent=2)+'\n')
    if 'selected_with_continuation' in runs:
        rr=runs['selected_with_continuation'];hh=rr['h'];ee=float(rr['cuts'][0]['t_after']);stop=float(hh['t'][-1]);start=1.2
        xx,yy=vals(hh,start,stop);m=(paper['t_paper']/pe>=start/ee)&(paper['t_paper']/pe<=stop/ee)
        hold=dict(native_interval=[start,stop],tau_interval=[start/ee,stop/ee],declared_tau_window=[1.8,4.0],declared_window_completed=bool(stop/ee>=4),signed_endpoint=float(hh['H_over_Gamma2'][-1]),sign_aligned_mean=float(np.trapezoid(yy,xx)/(stop-start)),sign_aligned_min=float(min(yy)),sign_aligned_max=float(max(yy)),rms_from_2=float(np.sqrt(np.trapezoid((yy-2)**2,xx)/(stop-start))),paper_samples=int(sum(m)),paper_total_samples=len(paper),paper_rmse=float(np.sqrt(np.mean((np.interp(paper['t_paper'][m]/pe*ee,hh['t'],-hh['H_over_Gamma2'])-paper['H_over_Gamma2'][m])**2))) if any(m) else None,note='Frozen-config continuation, not used for selection. Paper RMSE only over actual overlap; partial interval is not compared against a longer run.')
        elo=float(rr['cuts'][0]['t_before']);lower=[];upper=[];used=[]
        for row in paper[m]:
            lo=(row['t_paper']-row['t_uncertainty'])/pe_hi*elo
            hi=(row['t_paper']+row['t_uncertainty'])/pe_lo*ee
            if lo<start or hi>stop:continue
            _,yh=vals(hh,float(lo),float(hi));obs=row['H_over_Gamma2'];sig=row['H_uncertainty']
            lower.append(max(0.,min(yh)-obs-sig,obs-sig-max(yh)))
            upper.append(max(abs(min(yh)-obs-sig),abs(max(yh)-obs+sig)))
            used.append((np.interp(row['t_paper']/pe*ee,hh['t'],-hh['H_over_Gamma2'])-obs)**2)
        hold['uncertainty_supported_samples']=len(used)
        hold['uncertainty_supported_rmse']=float(np.sqrt(np.mean(used))) if used else None
        hold['uncertainty_supported_rmse_envelope']=[float(np.sqrt(np.mean(np.square(lower)))),float(np.sqrt(np.mean(np.square(upper))))] if used else None
        (A/'continuation_metrics.json').write_text(json.dumps(hold,indent=2)+'\n')
    (A/'metrics.json').write_text(json.dumps(metrics,indent=2)+'\n')
    keys=sorted(set(k for m in metrics.values() for k,v in m.items() if not isinstance(v,(list,dict))))
    with (A/'candidate_comparison.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['case']+keys);w.writeheader()
        for name,m in metrics.items():w.writerow({'case':name,**{k:v for k,v in m.items() if k in keys}})
    dif={}
    for a,b in [('fine256','old_fine128'),('old_halfdt128','old_fine128'),('drec06_128','old_fine128'),('curvature128','drec06_128'),('curvature_floor128','drec06_128'),('curvature_floor128','curvature128'),('curvature_validate','curvature_floor128'),('drec06_validate','drec06_128')]:
        if a in runs and b in runs:dif[a+'_minus_'+b]=compare(runs[a],runs[b])
    (A/'history_differences.json').write_text(json.dumps(dif,indent=2)+'\n')
    labelmap={'old_control64_dense':'Retained 64/ring','old_fine128':'Retained 128/ring','old_halfdt128':'Retained 128, half dt','fine256':'256/ring, drec=0.08','drec06_128':'128/ring, drec=0.06','curvature128':'Curvature, coarsening cycles','curvature_floor128':'Selected curvature','curvature_validate':'Tighter ceiling (incomplete)','selected_with_continuation':'Selected + frozen continuation'}
    plotruns={k:v for k,v in runs.items() if not ('selected_with_continuation' in runs and k in ['candidate_continuation','curvature_floor128'])}
    plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.2})
    fig,axs=plt.subplots(2,1,figsize=(10,8),layout='constrained')
    for name,r in plotruns.items():
        h=r['h'];axs[0].plot(h['t'],-h['H_over_Gamma2'],lw=2 if name=='selected_with_continuation' else 1,label=labelmap.get(name,name))
    axs[0].set(xlabel='Native VFM t',ylabel='−H/Γ² (display sign only)',title='Local VFM: distinct native clock')
    sec=axs[0].secondary_xaxis('top',functions=(lambda t:G*t,lambda t:t/G));sec.set_xlabel('VFM t* = Γt/R²')
    axs[0].legend(fontsize=7,ncol=1,loc='upper left')
    axs[1].errorbar(paper['t_paper'],paper['H_over_Gamma2'],xerr=paper['t_uncertainty'],yerr=paper['H_uncertainty'],fmt='o-',ms=3,lw=1,color='black',label='PRA Fig. 2 digitization')
    axs[1].axvspan(pe_lo,pe_hi,color='orange',alpha=.25,label='Paper event-arrow bracket')
    axs[1].set(xlabel='Published paper time (conversion unestablished)',ylabel='Published H/Γ²',title='Regularized GPE observable; no fitted physical clock')
    axs[1].legend(fontsize=8)
    for ext in ['png','pdf']:fig.savefig(A/('separate_clocks.'+ext),dpi=160)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5),layout='constrained')
    for name,r in plotruns.items():
        m=metrics[name]
        if 'event' not in m:continue
        h=r['h'];ax.plot(h['t']/m['event'],-h['H_over_Gamma2'],lw=2 if name=='selected_with_continuation' else 1,label=labelmap.get(name,name))
        ax.axvspan(m['event_lower']/m['event'],1.,alpha=.08,color='grey')
    ax.errorbar(paper['t_paper']/pe,paper['H_over_Gamma2'],xerr=np.vstack([paper['t_paper']/pe-(paper['t_paper']-paper['t_uncertainty'])/pe_hi,(paper['t_paper']+paper['t_uncertainty'])/pe_lo-paper['t_paper']/pe]),yerr=paper['H_uncertainty'],fmt='o-',ms=3,lw=.8,color='black',label='Paper, arrow-normalized')
    ax.axvspan(1.5,1.8,alpha=.12,color='green',label='Declared late selection window')
    ax.axvline(1.,color='grey',lw=.7);ax.axhline(2.,color='grey',lw=.7)
    ax.set(xlabel='τ = t / independently detected reconnection time',ylabel='Sign-aligned H/Γ²',title='Shape diagnostic only; no clock or amplitude fit',xlim=(0,5.))
    ax.legend(fontsize=7,ncol=3)
    for ext in ['png','pdf']:fig.savefig(A/('event_normalized.'+ext),dpi=160)
    plt.close(fig)
    print(json.dumps({k:{p:v for p,v in m.items() if p in ['status','end_time','H_final','event','trough','late_mean','paper_rmse','common_window_complete','kappa_ds_between_max']} for k,m in metrics.items()},indent=2))
if __name__=='__main__':main()
