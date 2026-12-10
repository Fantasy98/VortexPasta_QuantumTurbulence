"""Deterministic decision tables/plots from completed frozen measurements."""
import os,sys,json,csv,pathlib,tomllib
sys.dont_write_bytecode=True
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=pathlib.Path(__file__).resolve().parent
A=S/'analysis'
def read(name):return list(csv.DictReader((A/name).open()))
def dump(name,obj):(A/name).write_text(json.dumps(obj,indent=2)+'\n')
def main():
    fields=read('fields.csv');extra=read('variant_quadrature.csv');neigh=read('neighborhoods.csv');diags=read('native_diagnostics.csv')
    states=tomllib.loads((A/'states.toml').read_text());gates=tomllib.loads((A/'gates.toml').read_text());geo=json.loads((A/'independent_geometry.json').read_text());selection=json.loads((S/'states.json').read_text())
    assert len(fields)==64 and len(extra)==32 and len(neigh)==32 and len(diags)==48 and geo['complete']
    assert tomllib.loads((A/'frozen_complete.toml').read_text())['complete']
    ix={(r['state'],r['representation'],float(r['h']),int(r['q'])):r for r in fields}
    assert len(ix)==len(fields)
    old={r['name']:r['saved_D'] for r in selection}
    localization={s:abs(float(ix[s,'saved',.004,10]['D'])-old[s]) for s in states}
    loc=max(localization.values())
    summary=[]
    for s in [r['name'] for r in selection]:
        for h in [.004,.005,.006]:
            base=ix[s,'saved',h,20];ins=ix[s,'inserted',h,20]
            if h==.004:qerr=max(abs(float(ix[s,r,h,10]['D'])-float(ix[s,r,h,20]['D'])) for r in ['saved','inserted'])
            else:qerr=max(float(r['absolute_difference']) for r in extra if r['state']==s and float(r['h'])==h)
            rep=abs(float(base['D'])-float(ins['D']));unc=qerr+rep+loc
            D=float(base['D']);d=float(base['distance'])
            summary.append(dict(state=s,elapsed=float(base['elapsed']),h=h,h_over_a=h/.001,D=D,rate=float(base['rate']),quadrature_D_change=qerr,insertion_D_change=rep,localization_envelope=loc,empirical_D_uncertainty=unc,empirical_rate_uncertainty=unc/d,sign='approaching' if D < -unc else 'receding' if D>unc else 'unresolved',h_kappa=float(base['h_kappa_max']),outside_hk_screen=float(base['h_kappa_max'])>.2))
    with (A/'field_sensitivity.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=summary[0]);w.writeheader();w.writerows(summary)
    nout=[]
    for s in states:
        for ell in [.004,.02]:
            a=next(r for r in neigh if r['state']==s and r['representation']=='saved' and float(r['half_length'])==ell)
            b=next(r for r in neigh if r['state']==s and r['representation']=='inserted' and float(r['half_length'])==ell)
            endpoints=['am','ap','bm','bp']
            err=max(np.linalg.norm([float(a[v+c])-float(b[v+c]) for c in 'xyz']) for v in endpoints)
            nout.append(dict(state=s,half_length=ell,endpoint_error=float(err),old_chord=float(a['old_chord_length']),removed_arclength=float(a['removed_arclength']),exchange_chord=float(a['exchange_chord_length']),length_gate=a['chord_decreases'],physical_eligibility='unsupported'))
    dump('neighborhood_invariance.json',nout)
    installed=[]
    for name,v in gates.items():
        dc=read(name+'_distance_gates.csv');closest=min(dc,key=lambda r:float(r['curved_distance']))
        installed.append(dict(state_representation=name,distance_accepts=v['distance_actual_candidate_count'],fast_actual_accepts=v['fast_actual_cell_counts'].get('accepted',0),fast_actual_gate_counts=v['fast_actual_cell_counts'],distance_gate_counts=v['distance_near_counts'],closest_distance_candidate=closest))
    dump('installed_gate_summary.json',installed)
    def val(s,h):return next(r for r in summary if r['state']==s and r['h']==h)
    sensitivity={s:val(s,.006)['D']-val(s,.004)['D'] for s in states}
    numer=max(r['empirical_D_uncertainty'] for r in summary)
    geometry_pass=all(max(v['same_parameter_geometry_errors'][i] for v in states.values())<tol for i,tol in enumerate([1e-10,1e-9,1e-7]))
    geometry_pass=geometry_pass and all(v['curvature_error']<1e-7 for v in states.values())
    accuracy=bool(numer<2.6e-5 and geometry_pass)
    persistence=all(val('half_29',h)['sign']=='receding' and val('half_30',h)['sign']=='approaching' for h in [.004,.005,.006])
    accepted=sum(r['distance_accepts']+r['fast_actual_accepts'] for r in installed)
    if not accuracy:recommend='Improve field/event evaluation before model interpretation'
    elif not persistence:recommend='Independently validate or improve the local approximation'
    else:recommend='Resolve the reconnection prescription before applying a cut; independently validate the local approximation before physical trajectory claims'
    decision=dict(numerical_field_evaluation=dict(status='passed tested numerical screens' if accuracy else 'unresolved',D_absolute_target=2.6e-5,max_empirical_D_uncertainty=numer,max_affected_quadrature_change=max(r['quadrature_D_change'] for r in summary),max_exact_insertion_change=max(r['insertion_D_change'] for r in summary),saved_to_polished_localization_changes=localization,uncertainty_note='Sum of observed quadrature, exact insertion and max inherited-to-polished baseline changes. Empirical controls, not a rigorous bound or a total periodic-field/physical error estimate.'),local_approximation=dict(status='resolved quantitative sensitivity; tested signs persist',h_values=[.004,.005,.006],endpoint_D_changes_h006_minus_h004=sensitivity,endpoint_fractional_D_change=abs(sensitivity['a_15']/val('a_15',.004)['D']),screen='h=.004 passes h*kappa<=.2; .005/.006 are stress tests outside screen on every selected state',physical_accuracy='unvalidated; h/a=4 is marginal; weak/sign-preserving sensitivity is not a physical reference'),approach_transition=dict(status='persists on frozen baseline curves for all tested h' if persistence else 'sensitive or unresolved',baseline_halfstep_crossing_bracket_elapsed=[.000145,.00015],alternate_h_event_time='not established; no alternate-h trajectories',between_samples='unresolved interval retained; no certified continuous-time detection'),reconnection_eligibility=dict(status='unsupported',distance_core_radii=val('a_15',.004)['D']/val('a_15',.004)['rate']/.001,installed_accepts=accepted,notes='Model distance threshold .06, approach and anti-alignment do not establish physical core overlap; rejection does not establish safe continuation'),construction_invariance=dict(status='neighborhood measurement invariant; bridge not constructed or validated',max_physical_endpoint_error=max(r['endpoint_error'] for r in nout),length_gates_all_reject=all(r['length_gate']=='false' for r in nout),mutations=0),physical_accuracy=dict(status='unestablished',missing='Independent core-convention-matched local-field reference, applicability/eligibility at this separation, and matched prepared paper initial data/scales/clocks'),geometry=dict(status='passed' if geometry_pass else 'failed',max_position_error=max(v['same_parameter_geometry_errors'][0] for v in states.values()),max_derivative_error=max(v['same_parameter_geometry_errors'][1] for v in states.values()),max_second_derivative_error=max(v['same_parameter_geometry_errors'][2] for v in states.values()),max_curvature_error=max(v['curvature_error'] for v in states.values()),max_geometric_H_sampling_change=max(v['finest_change'] for v in geo['geometric'].values()),all_compact_checks=all(v['compact_lift_checks_pass'] for v in geo['geometric'].values()),independent_shape=geo['shape']),recommended_next_work=recommend,skipped=['counterfactual bridge: no eligible prescription or decreasing exchange in declared neighborhoods; constructing smooth surgery would add unvalidated model choices','optional evolution: frozen signs already resolve the declared persistence question; alternative-h event times remain unmeasured','independent physical reference: no core-convention-matched resolved reference in this bounded study','new campaign/full trajectory/GPE: outside scope'],failed_invocations=['frozen: erroneously required positive timestep restrictions on frozen inserted grids','frozen_v2: strict stationarity check exposed inherited roundoff line-search stagnation at half-step endpoint; gradient-based tiny Newton polishing fixed it; completed states retained'],source_scope='Stage07 stopped; Stage08-10 complete and read-only; Stage11 frozen only')
    dump('decision.json',decision)
    # Native diagnostics retain signed values without subtracting representation changes.
    diagnostic=[]
    for s in states:
        vals=[r for r in diags if r['state']==s and float(r['h'])==.004]
        diagnostic.append(dict(state=s,native_saved_H=float(next(r for r in vals if r['representation']=='saved')['H_over_Gamma2']),native_inserted_H=float(next(r for r in vals if r['representation']=='inserted')['H_over_Gamma2']),geometric_H=geo['geometric'][s]['values'][-1]['H_centerline'],geometric_sampling_change=geo['geometric'][s]['finest_change']))
    dump('diagnostic_comparison.json',diagnostic)
    plt.rcParams.update({'font.size':10})
    fig,axs=plt.subplots(1,2,figsize=(11,4.3))
    names=['a_00','a_10','a_14','half_29','a_15'];colors=['#1765a4','#c47814','#8c3f9b']
    for h,color in zip([.004,.005,.006],colors):
        rows=[val(s,h) for s in names];x=np.array([r['elapsed']*1e6 for r in rows]);y=np.array([r['rate'] for r in rows]);u=np.array([r['empirical_rate_uncertainty'] for r in rows])
        for ax in axs:
            ax.errorbar(x,y,yerr=u,fmt='o-',color=color,capsize=3,label=f'h={h:.3f}'+(' (stress test)' if h>.004 else ''))
    for ax in axs:
        ax.axhline(0,color='black',lw=.8);ax.axvspan(145,150,color='gray',alpha=.15,label='baseline crossing bracket');ax.set_xlabel('Elapsed native time × 10⁶');ax.set_ylabel('Direct separation rate D/d');ax.grid(alpha=.2)
    axs[0].legend(fontsize=8);axs[1].set_xlim(139,151);axs[1].set_ylim(-.085,.165)
    axs[0].set_title('Frozen field sensitivity on saved curves');axs[1].set_title('Crossing interval stays unresolved')
    fig.text(.5,.01,f'A checkpoints (145 uses half-step control); lines guide the eye. Empirical uncertainty ≤ {max(r["empirical_rate_uncertainty"] for r in summary):.2g}. No alternative-h trajectories.',ha='center',fontsize=8)
    fig.tight_layout(rect=[0,.05,1,1]);fig.savefig(A/'separation_rate.png',dpi=180);fig.savefig(A/'separation_rate.pdf');plt.close(fig)
    fig=plt.figure(figsize=(9,5));ax=fig.add_subplot(111,projection='3d')
    colors=['#1765a4','#d16a20']
    for ell,lw in [(.02,2),(.004,5)]:
        dat=np.genfromtxt(A/f'a_15_saved_neighborhood_{ell}.csv',delimiter=',',names=True)
        for branch in [1,2]:
            q=np.column_stack([dat[c][dat['branch']==branch] for c in 'xyz']);ax.plot(*q.T,color=colors[branch-1],lw=lw,label=f'Branch {branch}, ±{ell}' )
    r=next(r for r in neigh if r['state']=='a_15' and r['representation']=='saved' and float(r['half_length'])==.02)
    for a,b in [('am','bp'),('bm','ap')]:
        q=np.array([[float(r[p+c]) for c in 'xyz'] for p in [a,b]]);ax.plot(*q.T,'--',color='gray',lw=1)
    ax.set(xlabel='x',ylabel='y',zlabel='z',title='Physical-arclength neighborhoods at stopped encounter')
    ax.legend(fontsize=8);fig.text(.5,.02,'Dashed lines show endpoint-exchange length only; no bridge or cut was constructed.',ha='center',fontsize=9);fig.tight_layout(rect=[0,.10,1,1]);fig.savefig(A/'physical_neighborhoods.png',dpi=180);fig.savefig(A/'physical_neighborhoods.pdf');plt.close(fig)
    print(json.dumps(decision,indent=2))
if __name__=='__main__':main()
