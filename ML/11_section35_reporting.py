"""Section 3.5 reproducible reporting from frozen Module 15 predictions.
No training. No changes to Modules 15-17. Outputs in ML_Analysis/Section35_Reporting.
Run: conda run -n vra-ml python -s 18_section35_reporting.py
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Locate the repository automatically
PROJECT_DIR = Path(__file__).resolve().parent.parent

ROOT = PROJECT_DIR / "Simulations" / "Output" / "ML_Surrogate"

PROD = ROOT / "ML_Production"
OUT = ROOT / "ML_Analysis" / "Section35_Reporting"

THRESHOLD = .80
MODELS = ['LinearRegression','XGBoost','TabPFN','TabICLv2']
NAMES = {'LinearRegression':'Linear regression','XGBoost':'XGBoost','TabPFN':'TabPFN','TabICLv2':'TabICLv2'}
TESTS = ['A_unseen_biology','B_unseen_context','C_unseen_biology_and_context']
TEST_NAMES = ['Test A','Test B','Test C']
BANDS = ['≤ 0.05','0.05–0.10','0.10–0.20','> 0.20']
# Previous manuscript numbers are retained ONLY for a transparent discrepancy audit.
OLD = {
 'LinearRegression':[(.138,.194,.550,.751,92.3),(.138,.198,.576,.771,91.1),(.140,.201,.564,.763,91.0)],
 'XGBoost':[(.097,.156,.710,.843,94.3),(.066,.121,.842,.924,95.1),(.113,.178,.660,.820,92.4)],
 'TabPFN':[(.079,.141,.760,.874,95.5),(.029,.072,.943,.973,97.9),(.086,.155,.742,.863,94.8)],
 'TabICLv2':[(.081,.142,.758,.872,95.1),(.026,.064,.956,.979,98.2),(.087,.150,.758,.876,94.2)]}

def metrics(t,p):
    t=np.asarray(t,float);p=np.asarray(p,float);e=p-t
    denom=np.sum((t-t.mean())**2)
    return dict(MAE=float(np.abs(e).mean()),RMSE=float(np.sqrt(np.mean(e**2))),
                R2=float(1-np.sum(e**2)/denom) if denom else np.nan,
                Correlation=float(np.corrcoef(t,p)[0,1]) if np.std(t) and np.std(p) else np.nan,
                signed_error=float(e.mean()))

def savefig(fig,filename):
    fig.savefig(OUT / (filename+'.png'),dpi=350,bbox_inches='tight')
    fig.savefig(OUT / (filename+'.pdf'),bbox_inches='tight')
    plt.close(fig)

def main():
    paths=sorted((PROD/'Predictions').glob('fold_*__*.parquet'))
    if len(paths)!=60: raise RuntimeError(f'Expected 60 prediction files, found {len(paths)}')
    required=['model','outer_fold','test_set','p_vra','prediction','ml_recommend_vra','bayesian_recommend_vra']
    frames=[]
    for path in paths:
        x=pd.read_parquet(path,columns=required)
        frames.append(x)
    d=pd.concat(frames,ignore_index=True)
    del frames
    if not d['p_vra'].between(0,1).all() or not d['prediction'].between(0,1).all():
        raise RuntimeError('Probability outside [0,1]')
    if not np.array_equal(d.ml_recommend_vra.to_numpy(bool),d.prediction.to_numpy(float)>=THRESHOLD):
        raise RuntimeError('ML decisions inconsistent with 0.80 threshold')
    if not np.array_equal(d.bayesian_recommend_vra.to_numpy(bool),d.p_vra.to_numpy(float)>=THRESHOLD):
        raise RuntimeError('Bayesian decisions inconsistent with 0.80 threshold')
    for model in MODELS:
        for test in TESTS:
            z=d[(d.model==model)&(d.test_set==test)]
            if len(z)!=[96000,96000,24000][TESTS.index(test)]:
                raise RuntimeError(f'Unexpected sample count for {model}/{test}: {len(z)}')
            if z.outer_fold.nunique()!=5: raise RuntimeError('Expected five outer folds')
    OUT.mkdir(parents=True,exist_ok=True)
    rows=[];audit=[]
    for model in MODELS:
        for j,test in enumerate(TESTS):
            z=d[(d.model==model)&(d.test_set==test)]
            m=metrics(z.p_vra,z.prediction)
            agreement=float((z.ml_recommend_vra==z.bayesian_recommend_vra).mean()*100)
            row=dict(Model=NAMES[model],Test=TEST_NAMES[j],n=len(z),**m,Decision_agreement_pct=agreement)
            rows.append(row)
            old=OLD[model][j]
            for metric,oldval,newval in zip(['MAE','RMSE','R2','Correlation','Decision_agreement_pct'],old,
                                             [m['MAE'],m['RMSE'],m['R2'],m['Correlation'],agreement]):
                audit.append(dict(model=model,test=TEST_NAMES[j],metric=metric,manuscript=oldval,
                                  current=newval,difference=newval-oldval,
                                  differs_beyond_rounding=abs(newval-oldval)>(.051 if metric=='Decision_agreement_pct' else .00051)))
    table=pd.DataFrame(rows)
    table.to_csv(OUT/'Table2_current_frozen_predictions.csv',index=False)
    pd.DataFrame(audit).to_csv(OUT/'Table2_manuscript_discrepancy_audit.csv',index=False)
    # Figure 6A: source metrics, not previously published hardcoded values.
    fig,ax=plt.subplots(figsize=(9,4.7)); x=np.arange(3); w=.19
    shades=['#eeeeee','#bbbbbb','#777777','#333333']
    for i,model in enumerate(MODELS):
        values=table.loc[table.Model==NAMES[model],'RMSE'].to_numpy()
        bars=ax.bar(x+(i-1.5)*w,values,width=w,color=shades[i],edgecolor='black',linewidth=.5,label=NAMES[model])
        ax.bar_label(bars,labels=[f'{v:.3f}' for v in values],fontsize=8,padding=2)
    ax.set_xticks(x,TEST_NAMES);ax.set_ylabel('RMSE for Bayesian p(VRA)')
    ax.set_ylim(0,max(table.RMSE)*1.20);ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,1.15),frameon=False,fontsize=9)
    ax.spines[['top','right']].set_visible(False);fig.tight_layout();savefig(fig,'Figure6A_RMSE')
    # Figure 6B: non-overlapping absolute-distance bins, sample sizes per decision case.
    c=d[d.test_set==TESTS[2]].copy()
    distance=np.abs(c.p_vra.to_numpy(float)-THRESHOLD)
    c['distance_band']=pd.cut(distance,[-1e-12,.05,.10,.20,np.inf],labels=BANDS)
    b_rows=[]
    for model in MODELS:
        z=c[c.model==model]
        for band in BANDS:
            q=z[z.distance_band==band]
            b_rows.append(dict(model=model,band=band,n=len(q),agreement=float((q.ml_recommend_vra==q.bayesian_recommend_vra).mean()),
                               disagreement_count=int((q.ml_recommend_vra!=q.bayesian_recommend_vra).sum())))
    bt=pd.DataFrame(b_rows);bt.to_csv(OUT/'Figure6B_threshold_distance_data.csv',index=False)
    fig,ax=plt.subplots(figsize=(9,4.7));x=np.arange(4);w=.19
    for i,model in enumerate(MODELS):
        q=bt[bt.model==model].set_index('band').loc[BANDS]
        bars=ax.bar(x+(i-1.5)*w,q.agreement,width=w,color=shades[i],edgecolor='black',linewidth=.5,label=NAMES[model])
        ax.bar_label(bars,labels=[f'{v:.3f}' for v in q.agreement],fontsize=7,padding=2)
    counts=bt[bt.model==MODELS[0]].set_index('band').loc[BANDS].n.to_numpy()
    ax.set_xticks(x,[f'{b}\n(n = {n:,})' for b,n in zip(BANDS,counts)])
    ax.set_xlabel('Distance of Bayesian p(VRA) from 0.80 threshold')
    ax.set_ylabel('Agreement with Bayesian decision');ax.set_ylim(0,1.13)
    ax.spines[['top','right']].set_visible(False)
    ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,1.15),frameon=False,fontsize=9)
    fig.tight_layout();savefig(fig,'Figure6B_threshold_agreement')
    # Combined manuscript Figure 6: two panels, ONE shared legend.
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(14.5, 5.3),
                                     gridspec_kw={'width_ratios': [1, 1.30]})
    bar_width = .19
    x_a = np.arange(len(TESTS))
    for i, model in enumerate(MODELS):
        values = table.loc[table.Model == NAMES[model], 'RMSE'].to_numpy()
        bars = ax_a.bar(x_a + (i-1.5)*bar_width, values, bar_width,
                        color=shades[i], edgecolor='black', linewidth=.6,
                        label=NAMES[model])
        ax_a.bar_label(bars, labels=[f'{v:.3f}' for v in values],
                       fontsize=8, padding=2)
    ax_a.set_xticks(x_a, TEST_NAMES)
    ax_a.set_ylabel('RMSE for Bayesian p(VRA)')
    ax_a.set_ylim(0, max(table.RMSE)*1.24)
    ax_a.set_title('A', loc='left', fontsize=12, pad=10)

    x_b = np.arange(len(BANDS))
    for i, model in enumerate(MODELS):
        q = bt[bt.model == model].set_index('band').loc[BANDS]
        bars = ax_b.bar(x_b + (i-1.5)*bar_width, q.agreement.to_numpy(),
                        bar_width, color=shades[i], edgecolor='black', linewidth=.6)
        ax_b.bar_label(bars, labels=[f'{v:.3f}' for v in q.agreement],
                       fontsize=7.5, padding=2)
    counts = bt[bt.model == MODELS[0]].set_index('band').loc[BANDS].n.to_numpy()
    ax_b.set_xticks(x_b, [f'{b}\n(n = {n:,})' for b, n in zip(BANDS, counts)])
    ax_b.set_xlabel('Distance of Bayesian p(VRA) from 0.80 threshold')
    ax_b.set_ylabel('Agreement with Bayesian decision')
    ax_b.set_ylim(0, 1.12)
    ax_b.set_title('B', loc='left', fontsize=12, pad=10)

    for axis in (ax_a, ax_b):
        axis.spines['top'].set_visible(False)
        axis.spines['right'].set_visible(False)
        axis.tick_params(axis='both', labelsize=10)
    handles, labels = ax_a.get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=4,
               bbox_to_anchor=(0.5, 1.0), frameon=False, fontsize=10)
    fig.subplots_adjust(left=.075, right=.99, bottom=.18, top=.82, wspace=.30)
    savefig(fig, 'Figure6_combined')
    # Supplement: directional errors and disagreement, by target side.
    c['target_side']=np.where(c.p_vra>=THRESHOLD,'Bayesian VRA','Bayesian no VRA')
    side=[]
    for model in MODELS:
        z=c[c.model==model]
        for side_name,q in z.groupby('target_side'):
            error=q.prediction-q.p_vra
            side.append(dict(model=model,target_side=side_name,n=len(q),mean_target=q.p_vra.mean(),
                             mean_prediction=q.prediction.mean(),mean_signed_error=error.mean(),MAE=np.abs(error).mean(),
                             fraction_underpredicted=(error<0).mean(),
                             false_negative_count=int(((q.bayesian_recommend_vra==True)&(q.ml_recommend_vra==False)).sum()),
                             false_positive_count=int(((q.bayesian_recommend_vra==False)&(q.ml_recommend_vra==True)).sum()),
                             agreement=(q.ml_recommend_vra==q.bayesian_recommend_vra).mean()))
    sd=pd.DataFrame(side)
    sd.to_csv(OUT/'Supplement_target_side_errors.csv',index=False)
    fig,ax=plt.subplots(figsize=(8.5,4.8)); xx=np.arange(len(MODELS)); ww=.35
    for i,label in enumerate(['Bayesian no VRA','Bayesian VRA']):
        vals=sd[sd.target_side==label].set_index('model').loc[MODELS].mean_signed_error.to_numpy()
        ax.bar(xx+(i-.5)*ww,vals,ww,label=label,color=['#bbbbbb','#444444'][i],edgecolor='black',linewidth=.5)
    ax.axhline(0,color='black',linewidth=.8)
    ax.set_xticks(xx,[NAMES[m] for m in MODELS]);ax.set_ylabel('Mean surrogate minus Bayesian p(VRA)')
    ax.set_title('Test C: directional prediction bias by Bayesian decision')
    ax.legend(frameon=False);ax.spines[['top','right']].set_visible(False)
    fig.tight_layout();savefig(fig,'Supplement_directional_bias')

    # Supplement: model-independent target distribution; no double counting across models.
    reference=c[c.model==MODELS[0]]
    bins=[0,.70,.75,.80,.85,.90,1.00000001]
    labels=['<0.70','0.70–<0.75','0.75–<0.80','0.80–<0.85','0.85–<0.90','≥0.90']
    counts=reference.groupby(pd.cut(reference.p_vra,bins=bins,labels=labels,include_lowest=True,right=False),observed=False).size()
    dist=counts.rename('n').reset_index().rename(columns={'p_vra':'target_band'})
    dist['share']=dist.n/len(reference);dist.to_csv(OUT/'Supplement_target_distribution.csv',index=False)
    # Reuse previously computed descriptive interval summaries, if available.
    interval_path = ( 
    ROOT / "ML_Analysis"
    / "Threshold_Imbalance_Check"
    / "test_C_interval_coverage_by_threshold_side.csv"
    )
    if interval_path.exists():
        iv=pd.read_csv(interval_path)
        iv.to_csv(OUT/'Supplement_interval_coverage_by_target_side.csv',index=False)
        iv90=iv[(np.isclose(iv.nominal_level,.9)) & iv.group.isin(['below_0.80','at_or_above_0.80'])]
        if len(iv90)==8:
            fig,ax=plt.subplots(figsize=(8.5,4.8));xx=np.arange(4);ww=.35
            for i,group in enumerate(['below_0.80','at_or_above_0.80']):
                vals=iv90[iv90.group==group].set_index('model').loc[MODELS].coverage.to_numpy()
                ax.bar(xx+(i-.5)*ww,vals,ww,label='Bayesian p < 0.80' if i==0 else 'Bayesian p ≥ 0.80',
                       color=['#bbbbbb','#444444'][i],edgecolor='black',linewidth=.5)
            ax.axhline(.9,linestyle='--',color='black',label='Nominal 90%')
            ax.set_xticks(xx,[NAMES[m] for m in MODELS]);ax.set_ylabel('Empirical coverage')
            ax.set_ylim(0,1.05);ax.legend(frameon=False)
            ax.spines[['top','right']].set_visible(False)
            fig.tight_layout();savefig(fig,'Supplement_interval_coverage_by_target_side')

        iv90=iv[(np.isclose(iv.nominal_level,.9))&iv.group.isin(['below_0.80','at_or_above_0.80'])] if 'group' in iv else pd.DataFrame()
        # Preserve original labels and coverage; no recomputation from aggregate summaries.
    else:
        print('NOTE: No Module 10 interval summary at', interval_path)
        print('      Run Module 10 first for supplementary interval coverage.')
    npos=int((reference.p_vra>=THRESHOLD).sum())
    summary={'source':str(PROD/'Predictions'),'prediction_files':len(paths),'n_all_model_test_rows':len(d),
             'n_test_C_cases_per_model':len(reference),'n_test_C_bayesian_positive':npos,
             'decision_threshold':THRESHOLD,'manuscript_values_are_not_overwritten':True,
             'intervals_are_descriptive_not_formally_conditionally_calibrated':True}
    (OUT/'reporting_metadata.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print('\nTABLE 2 — CURRENT FROZEN PREDICTIONS')
    print(table[['Model','Test','MAE','RMSE','R2','Correlation','Decision_agreement_pct']].round(3).to_string(index=False))
    a=pd.DataFrame(audit)
    print(f'\nDiscrepancies versus manuscript beyond displayed rounding: {a.differs_beyond_rounding.sum()} / {len(a)}')
    print('See Table2_manuscript_discrepancy_audit.csv; do not silently replace manuscript values.')
    print('\nOutputs:',OUT)

if __name__=='__main__': main()
