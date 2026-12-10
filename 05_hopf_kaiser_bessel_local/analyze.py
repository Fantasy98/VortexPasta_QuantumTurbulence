#!/usr/bin/env python3
"""Rebuild numerical summaries and comparison figure from retained CSV records."""
import csv, json, pathlib, tomllib, os
os.environ.setdefault('MPLCONFIGDIR',str(pathlib.Path(__file__).resolve().parent/'analysis/.mplconfig'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=pathlib.Path(__file__).resolve().parent
G=4*np.pi*2*.1171875/np.sqrt(2)
def load(p): return np.atleast_1d(np.genfromtxt(p,delimiter=',',names=True))
def main():
    runs={};summary={}
    for p in sorted((S/'runs').iterdir()):
        if not (p/'completion.toml').exists():continue
        a=load(p/'diagnostics.csv');runs[p.name]=a
        cfg=tomllib.loads((p/'config.toml').read_text());end=tomllib.loads((p/'completion.toml').read_text())
        cuts=list(csv.DictReader((p/'cuts.csv').open()));ops=list(csv.DictReader((p/'operations.csv').open()))
        budgets=[]
        for step in sorted(set(r['step'] for r in ops),key=int):
            x={r['stage']:r for r in ops if r['step']==step}
            if len(x)!=3:continue
            changes={}
            for key in ['H_over_Gamma2','energy','length']:
                changes[key+'_reconnection_change']=float(x['reconnected'][key])-float(x['advected'][key])
                changes[key+'_refinement_change']=float(x['refined'][key])-float(x['reconnected'][key])
            budgets.append(dict(step=int(step),t=float(x['advected']['t_after']),**changes))
        summary[p.name]=dict(config=cfg,completion=end,cuts=cuts,operation_budgets=budgets,
            H_initial=float(a['H_over_Gamma2'][0]),H_final=float(a['H_over_Gamma2'][-1]),
            H_min=float(min(a['H_over_Gamma2'])),H_max=float(max(a['H_over_Gamma2'])),
            max_nodes=int(max(a['nodes'])),max_kappa_ds=float(max(a['kappa_ds_max'])),
            max_a_kappa=float(max(a['a_kappa_max'])),min_lia_cutoff_over_core=float(min(a['lia_cutoff_over_a'])),
            min_nonlocal_distance=float(min(a['min_nonlocal_segment_distance'])),
            final_reconnection_length_loss=float(a['reconnection_length_loss'][-1]),
            final_refinement_length_loss=float(a['refinement_length_loss'][-1]),
            final_removed_loops=int(a['removed_loops'][-1]),final_removed_length=float(a['removed_length'][-1]),
            relative_energy_change=float(a['energy'][-1]/a['energy'][0]-1))
    baseline=load(S.parent/'04_helicity_64_three_cases/results/hopf_link/segments/001/diagnostics.csv')
    comparisons={}
    def compare(name,a,b):
        mask=(b['t']>=a['t'][0])&(b['t']<=a['t'][-1]);t=b['t'][mask]
        dif=np.interp(t,a['t'],a['H_over_Gamma2'])-b['H_over_Gamma2'][mask]
        pre=t<.55
        comparisons[name]=dict(max_abs_H_difference=float(max(abs(dif))),pre_0p55_max_abs=float(max(abs(dif[pre]))),
           H_difference_at_common_end=float(dif[-1]),common_end=float(t[-1]),
           limitation='Linear interpolation of saved diagnostic samples; oscillatory post-event histories can be undersampled. Native end values are separate.')
    if 'control64' in runs:
        compare('control64_vs_retained_Gaussian',runs['control64'],baseline)
        for name,a in runs.items():
            if name!='control64':compare(name+'_vs_control64',a,runs['control64'])
    if 'control64_dense' in runs:
        compare('control64_dense_vs_retained_Gaussian',runs['control64_dense'],baseline)
        # Compare fine saved times against the dense coarse trace to avoid adding
        # coarse interpolation error to the spatial-resolution discrepancy.
        if 'fine128' in runs:compare('dense_coarse_minus_fine_at_fine_times',runs['control64_dense'],runs['fine128'])
    if 'fine128' in runs:
        for name,a in runs.items():
            if name.startswith('halfdt') or name.startswith('d060'):compare(name+'_vs_fine128',a,runs['fine128'])
    (S/'analysis/trajectory_summary.json').write_text(json.dumps(summary,indent=2))
    (S/'analysis/history_differences.json').write_text(json.dumps(comparisons,indent=2))
    fig,axes=plt.subplots(1,3,figsize=(14,4.3),layout='constrained')
    colors={'control64':'#0072B2','fine128':'#D55E00','halfdt128':'#009E73','d060_128':'#009E73','control64_dense':'#0072B2'}
    for name,a in runs.items():
        if name=='control64' and 'control64_dense' in runs:continue
        label={'control64_dense':'KB: 64/ring, every step','fine128':'KB: 128/ring','halfdt128':'KB: 128/ring, half dt'}.get(name,name)
        for ax in axes[:2]:ax.plot(a['t'],-a['H_over_Gamma2'],label=label,lw=1.2,color=colors.get(name))
        for r in summary[name]['cuts']:
            for ax in axes[:2]:ax.axvline(float(r['t_after']),color=colors.get(name,'gray'),lw=.8,ls=':',alpha=.8)
    for ax in axes[:2]:
        ax.plot(baseline['t'],-baseline['H_over_Gamma2'],color='0.4',lw=.8,ls='--',marker='.',ms=2,label='Gaussian 64/ring (sparse)')
        ax.axhline(2,color='0.7',lw=.6);ax.set_xlabel('Native VFM time t');ax.grid(alpha=.2)
    axes[0].set(xlim=(0,1.2),ylabel=r'Display $-H/\Gamma^2$ (native sign reversed)',title='Controlled filament runs')
    sec=axes[0].secondary_xaxis('top',functions=(lambda t:G*t,lambda t:t/G));sec.set_xlabel(r'$t^*=\Gamma t/R^2$')
    axes[0].legend(fontsize=7,loc='best')
    axes[1].set(xlim=(.56,.70),title='Reconnection interval (dotted lines)')
    pap=load(pathlib.Path('/home/yuninw/codes/post_process/quantum_vortex_comparison/references/pra_2016/linked_rings_digitized.csv'))
    axes[2].plot(pap['t_paper'],pap['H_over_Gamma2'],color='#228833',lw=1.3)
    axes[2].fill_between(pap['t_paper'],pap['H_over_Gamma2']-pap['H_uncertainty'],pap['H_over_Gamma2']+pap['H_uncertainty'],color='#228833',alpha=.2)
    axes[2].set(xlabel='Published time (conversion unverified)',ylabel=r'Published $H/\Gamma^2$',title='PRA 94, 043605, Fig. 2 Hopf curve')
    axes[2].grid(alpha=.2)
    fig.suptitle('Separate clocks; no time shift, core fit, or reconnection fit. Native signed CSV data retained.',fontsize=10)
    fig.savefig(S/'analysis/helicity_comparison.png',dpi=180);fig.savefig(S/'analysis/helicity_comparison.pdf')
    plt.close(fig)
    print(json.dumps({k:{'H_final':v['H_final'],'completion':v['completion']['status'],'events':[r['t_after'] for r in v['cuts']]} for k,v in summary.items()},indent=2))
if __name__=='__main__':main()
