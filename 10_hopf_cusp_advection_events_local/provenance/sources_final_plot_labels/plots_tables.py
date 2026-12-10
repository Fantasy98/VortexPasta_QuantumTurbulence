"""Produce reviewable tables/plots from retained outputs, without evolving curves."""
import sys,json,csv,pathlib,tomllib
sys.dont_write_bytecode=True
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=pathlib.Path(__file__).resolve().parent;A=S/'analysis'
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.25,'figure.constrained_layout.use':True})
def save(fig,name):
    fig.savefig(A/f'{name}.png',dpi=170);fig.savefig(A/f'{name}.pdf');plt.close(fig)
def main():
    resolution=tomllib.loads((A/'resolution.toml').read_text());refined=tomllib.loads((A/'velocity_refinement.toml').read_text())
    rows=[]
    for name,v in resolution.items():rows.append([name,v['mesh']['nodes'],v['mesh']['ds_min'],v['mesh']['kappa_arclength_max'],v['full']['normal_relative_L2'],v['full']['normal_max_over_peak'],v['full']['tangent_relative_L2']])
    for name in ('resolved_a','resolved_b'):
        v=refined[name];m=v['validation_512'];rows.append([name,v['mesh']['nodes'],v['mesh']['ds_min'],v['mesh']['kappa_arclength_max'],m['normal_relative_L2'],m['normal_max_over_peak'],m['tangent_relative_L2']])
    with (A/'resolution_summary.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['representation','nodes','min_chord','max_kappa_arclength','normal_relative_L2','max_normal_over_peak','tangent_relative_L2']);w.writerows(rows)
    fig,ax=plt.subplots(1,2,figsize=(11,4))
    for letter,color in [('a','tab:blue'),('b','tab:orange')]:
        rr=[next(r for r in rows if r[0]==n) for n in (f'floor0p008_{letter}',f'floor0p004_{letter}',f'resolved_{letter}')]
        ax[0].plot(range(3),[100*r[4] for r in rr],'o-',label=f'Representation {letter.upper()}',color=color)
        ax[1].plot(range(3),[r[3] for r in rr],'o-',label=f'Representation {letter.upper()}',color=color)
    for a in ax:a.set_xticks(range(3),['Floor 0.008','Floor 0.004','Velocity-guided']);a.legend()
    ax[0].axhline(1,c='k',ls='--');ax[0].set_ylabel('Direct normal interpolation error (%)');ax[0].set_yscale('log')
    ax[1].axhline(.5,c='k',ls='--');ax[1].set_ylabel('Maximum curvature × interval arclength')
    save(fig,'resolution')
    geom=json.loads((A/'frozen_geometry.json').read_text());peaks=json.loads((A/'continuous_shape_peaks.json').read_text())
    names=['midpoint_zero_native','floor0p004_a_zero_native','floor0p004_b_zero_native','resolved_a_zero_native','resolved_b_zero_native']
    fig,ax=plt.subplots(figsize=(9,4));vals=[peaks[n]['symmetric_continuous_peak']/.001 for n in names]
    ax.bar(range(len(names)),vals);ax.set_xticks(range(len(names)),['Global midpoint','Geometry A','Geometry B','Resolved A','Resolved B']);ax.set_ylabel('Zero-displacement shape change / core radius');ax.set_yscale('log');ax.axhline(.01,c='k',ls='--',label='Declared shape tolerance');ax.legend();save(fig,'zero_displacement')
    fig,ax=plt.subplots(2,1,figsize=(10,6),sharex=True)
    for name in ('floor0p004_a','floor0p004_b','resolved_a','resolved_b'):
        q=np.genfromtxt(A/f'{name}_velocity.csv',delimiter=',',names=True);q=q[:len(q)//2]
        vv=np.column_stack([q[k] for k in ('vx','vy','vz')]);iv=np.column_stack([q[k] for k in ('ix','iy','iz')]);arc=q[q.dtype.names[1]]
        ax[0].plot(arc,np.linalg.norm(iv,axis=1),label=name.replace('_',' '))
        ax[1].plot(arc,np.linalg.norm(iv-vv,axis=1),label=name.replace('_',' '))
    ax[0].plot(arc,np.linalg.norm(vv,axis=1),'k--',label='Direct corrected field');ax[0].set_ylabel('Speed');ax[1].set_ylabel('Total interpolation error');ax[1].set_xlabel('Physical arclength from first curvature peak');ax[0].legend(ncol=2);save(fig,'cusp_velocity')
    runs=[];oprows=[];history={}
    for d in sorted((S/'runs').iterdir()):
        if not (d/'completion.toml').exists():continue
        c=tomllib.loads((d/'completion.toml').read_text());h=np.genfromtxt(d/'history.csv',delimiter=',',names=True);h=np.atleast_1d(h);history[d.name]=h
        runs.append([d.name,c['reason'],c['requested_elapsed'],c['achieved_elapsed'],c['steps'],c['rejected'],h['H_over_Gamma2'][0],h['H_over_Gamma2'][-1],float(h['interpolation_normal_L2'].max()),h['minimum_distance'][-1],h['minimum_direct_approach'][-1]])
        ops=list(csv.DictReader((d/'operations.csv').open()));advection={k:0. for k in ('H_over_Gamma2','energy','length')};reconstruction=advection.copy()
        for step in sorted(set(r['step'] for r in ops)):
            r={r['stage']:r for r in ops if r['step']==step}
            for k in advection:
                advection[k]+=float(r['advected_fixed_knots'][k])-float(r['before'][k]);reconstruction[k]+=float(r['accepted_reconstruction'][k])-float(r['advected_fixed_knots'][k])
        oprows.append([d.name,*advection.values(),*reconstruction.values(),0,0])
    with (A/'coverage.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['case','reason','requested_elapsed','achieved_elapsed','steps','rejections','H_initial','H_final','max_normal_interpolation_L2','final_minimum_distance','final_direct_approach_dot']);w.writerows(runs)
    with (A/'operation_accounting.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['case','node_advection_H','node_advection_energy','node_advection_length','reconstruction_H','reconstruction_energy','reconstruction_length','dynamic_insertions','dynamic_coarsenings']);w.writerows(oprows)
    for suffix in ('one','short','requested'):
        selected={k:h for k,h in history.items() if k.endswith('_'+suffix)}
        if not selected:continue
        fig,ax=plt.subplots(2,2,figsize=(11,7))
        if suffix=='requested':
            completion=[tomllib.loads((S/'runs'/n/'completion.toml').read_text()) for n in selected]
            declared=max(c['requested_elapsed'] for c in completion)
            achieved=max(c['achieved_elapsed'] for c in completion)
            reasons=', '.join(sorted(set(c['reason'].replace('_',' ') for c in completion)))
            fig.suptitle(f'Declared elapsed {declared:g}; achieved {achieved:.6g} ({reasons})')
        for name,h in selected.items():
            label=name.replace('resolved_','').replace('_'+suffix,'').replace('_',' ')
            x=h['elapsed'];ax[0,0].plot(x,h['H_over_Gamma2'],'.-',label=label)
            ax[0,1].plot(x,h['minimum_distance']/.001,'.-',label=label)
            ax[1,0].plot(x,h['minimum_direct_approach'],'.-',label=label)
            ax[1,1].plot(x,h['interpolation_normal_L2']*100,'.-',label=label)
        ax[0,0].set_ylabel('Raw signed native H / Γ²');ax[0,1].set_ylabel('Continuous minimum distance / a');ax[1,0].set_ylabel('Direct separation dot product');ax[1,1].set_ylabel('Normal interpolation error (%)');ax[1,0].axhline(0,c='k',ls='--');ax[1,1].axhline(1,c='k',ls='--')
        for a in ax.flat:a.set_xlabel('Elapsed native time');a.ticklabel_format(axis='x',style='sci',scilimits=(0,0));a.legend()
        save(fig,suffix+'_histories')
    # Direct normal velocity comparisons at corresponding physical arc fractions.
    fieldrows=[]
    for suffix in ('one','short','requested'):
        for policy in ('native','fixed'):
            paths=[A/f'resolved_{r}_{policy}_{suffix}_endpoint_fields.csv' for r in ('a','b')]
            if not all(p.exists() for p in paths):continue
            aa,bb=[np.genfromtxt(p,delimiter=',',names=True) for p in paths]
            v=np.column_stack([aa[k] for k in ('vx','vy','vz')]);w=np.column_stack([bb[k] for k in ('vx','vy','vz')]);t=np.column_stack([aa[k] for k in ('tx','ty','tz')]);d=w-v;dn=d-np.sum(d*t,axis=1)[:,None]*t;vn=v-np.sum(v*t,axis=1)[:,None]*t
            fieldrows.append([suffix,policy,np.linalg.norm(dn)/np.linalg.norm(vn),np.linalg.norm(np.sum(d*t,axis=1))/np.linalg.norm(v),np.linalg.norm(dn,axis=1).max()])
    with (A/'endpoint_representation_velocity.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['interval','policy','normal_relative_L2','tangent_relative_total','normal_max_absolute']);w.writerows(fieldrows)
    if (A/'geometric_history.csv').exists():
        g=np.genfromtxt(A/'geometric_history.csv',delimiter=',',names=True)
        ha=history['resolved_a_fixed_requested'];hb=history['resolved_b_fixed_requested']
        fig,ax=plt.subplots(1,3,figsize=(13,4))
        for letter,h in [('A',ha),('B',hb)]:
            ax[0].plot(h['elapsed'],h['H_over_Gamma2'],label=f'Native {letter}')
            ax[0].plot(g['elapsed'],g['geometric_H_'+letter.lower()],'--',label=f'Geometric {letter}')
        ax[0].set_ylabel('Raw signed H / Γ²');ax[0].legend()
        ax[1].plot(ha['elapsed'],hb['H_over_Gamma2']-ha['H_over_Gamma2'],label='Native B − A')
        ax[1].plot(g['elapsed'],g['geometric_difference'],label='Geometric B − A');ax[1].set_ylabel('Representation difference');ax[1].legend()
        ax[2].plot(g['elapsed'],g['shape_distance']/.001,'o-');ax[2].axhline(.01,c='k',ls='--',label='Declared tolerance');ax[2].set_ylabel('Shape distance / core radius');ax[2].legend()
        for a in ax:a.set_xlabel('Elapsed native time');a.ticklabel_format(axis='x',style='sci',scilimits=(0,0))
        save(fig,'common_geometry_helicity')
    paths=[A/'resolved_a_velocity.csv',A/'resolved_a_fixed_requested_endpoint_fields.csv',A/'resolved_b_fixed_requested_endpoint_fields.csv']
    if all(p.exists() for p in paths):
        fig=plt.figure(figsize=(8,6));ax=fig.add_subplot(projection='3d')
        for path,label in zip(paths,['Shared initial spline','Resolved A at encounter','Resolved B at encounter']):
            q=np.genfromtxt(path,delimiter=',',names=True);q=q[:len(q)//2]
            ax.plot(q['x'],q['y'],q['z'],label=label,ls='--' if label.startswith('Resolved B') else '-')
        ax.set_xlabel('x');ax.set_ylabel('y');ax.set_zlabel('z');ax.legend();ax.set_title('First cusp: fixed h = 0.004, a = 0.001');save(fig,'cusp_geometry')
if __name__=='__main__':main()
