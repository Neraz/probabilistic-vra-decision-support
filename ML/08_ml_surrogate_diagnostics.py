"""Module 08 — audit saved Module 07 ML predictions without fitting models.

Run with the same vra-ml environment used for Module 07.
This script reads checkpoints, writes diagnostic CSVs and figures to a NEW folder.
It never changes Module 07 inputs or checkpoints.
"""

from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PROJECT = Path(r'N:\Framework_paper\Simulations_Final')
BASE = PROJECT / 'Output' / 'ML_Surrogate' / 'ML_Production'
THRESHOLD = 0.80
MODELS = ['LinearRegression','XGBoost','TabPFN','TabICLv2']
TESTS = ['A_unseen_biology','B_unseen_context','C_unseen_biology_and_context']


def check_close(label, actual, expected, atol=1e-8):
    if not np.isclose(actual, expected, atol=atol, rtol=1e-7):
        raise AssertionError(f'{label}: calculated={actual}, recorded={expected}')


def one_file(path, summary):
    d = pd.read_parquet(path)
    required = ['p_vra','prediction_raw','prediction','prediction_was_clipped',
                'ml_recommend_vra','bayesian_recommend_vra','true_vra_worthwhile',
                'realized_net_benefit','merb','ml_environment_id','experimental_dataset_id','context_id']
    missing = sorted(set(required)-set(d.columns))
    if missing:
        raise ValueError(f'{path.name}: missing {missing}')
    fold = int(d['outer_fold'].iloc[0]); model=str(d['model'].iloc[0]); test=str(d['test_set'].iloc[0])
    assert len(d)=={TESTS[0]:19200,TESTS[1]:19200,TESTS[2]:4800}[test]
    raw=d['prediction_raw'].to_numpy(dtype=float)
    p=d['prediction'].to_numpy(dtype=float)
    target=d['p_vra'].to_numpy(dtype=float)
    clip=np.asarray(d['prediction_was_clipped'],dtype=bool)
    ml=np.asarray(d['ml_recommend_vra'],dtype=bool)
    bay=np.asarray(d['bayesian_recommend_vra'],dtype=bool)
    truth=np.asarray(d['true_vra_worthwhile'],dtype=bool)
    assert np.isfinite(raw).all() and np.isfinite(p).all()
    assert np.allclose(np.clip(raw,0,1),p,rtol=0,atol=1e-12)
    assert np.array_equal(clip,raw!=p)
    assert np.array_equal(ml,p>=THRESHOLD)
    assert np.array_equal(bay,target>=THRESHOLD), 'Bayesian decision differs from p_vra threshold'
    margin=(d['realized_net_benefit']-d['merb']).to_numpy(dtype=float)
    assert np.isfinite(margin).all()
    delta=(ml.astype(float)-bay.astype(float))*margin
    record=summary.loc[(summary.model==model)&(summary.outer_fold==fold)&(summary.test_set==test)]
    assert len(record)==1
    s=record.iloc[0]
    metrics={
      'economic_ml_merb_adjusted_surplus':float(np.mean(np.where(ml,margin,0))),
      'economic_bayesian_merb_adjusted_surplus':float(np.mean(np.where(bay,margin,0))),
      'economic_ml_minus_bayesian_merb_adjusted_surplus':float(delta.mean()),
      'fraction_prediction_clipped':float(clip.mean()),
      'probability_mae':float(np.abs(p-target).mean()),
      'economic_ml_vra_recommendation_rate':float(ml.mean()),
      'economic_bayesian_vra_recommendation_rate':float(bay.mean())
    }
    for k,v in metrics.items():check_close(f'{model}/{fold}/{test}/{k}',v,float(s[k]))
    below=raw<0;above=raw>1
    rows=[]
    for key,mask in [('all',np.ones(len(d),bool)),('disagreement',ml!=bay),('near_threshold',np.abs(target-THRESHOLD)<=0.05),('outside_threshold',np.abs(target-THRESHOLD)>0.05)]:
        if not mask.any():continue
        rows.append(dict(model=model,outer_fold=fold,test_set=test,group=key,n=int(mask.sum()),
          raw_mae=float(np.abs(raw[mask]-target[mask]).mean()),
          clipped_mae=float(np.abs(p[mask]-target[mask]).mean()),
          clipped_rate=float(clip[mask].mean()),
          ml_bayesian_agreement=float((ml[mask]==bay[mask]).mean()),
          ml_truth_accuracy=float((ml[mask]==truth[mask]).mean()),
          mean_policy_surplus_difference=float(delta[mask].mean()),
          total_policy_surplus_difference=float(delta[mask].sum())))
    clip_record=dict(model=model,outer_fold=fold,test_set=test,n=len(d),
       n_clipped=int(clip.sum()),n_below_zero=int(below.sum()),n_above_one=int(above.sum()),
       raw_min=float(raw.min()),raw_max=float(raw.max()),
       raw_q001=float(np.quantile(raw,.001)),raw_q999=float(np.quantile(raw,.999)),
       max_outside_distance=float(np.maximum(-raw,raw-1).clip(min=0).max()),
       raw_mae=float(np.abs(raw-target).mean()),clipped_mae=float(np.abs(p-target).mean()),
       threshold_decisions_changed_by_clipping=int(np.sum((raw>=THRESHOLD)!=(p>=THRESHOLD))))
    # Paired fold comparisons are computed on the same held-out rows.
    paired=pd.DataFrame({'environment_id':d['ml_environment_id'].values,
        'dataset_id':d['experimental_dataset_id'].values,'context_id':d['context_id'].values,
        'outer_fold':fold,'test_set':test,'model':model,'absolute_error':np.abs(p-target),
        'economic_difference':delta,'correct_truth':(ml==truth).astype(int),
        'correct_bayesian':(ml==bay).astype(int)})
    # Calibration bins use clipped predictions and are descriptive, not post-hoc recalibration.
    cal=d[['prediction','p_vra']].copy()
    cal['bin']=pd.cut(cal.prediction,bins=np.linspace(0,1,21),include_lowest=True)
    calib=cal.groupby('bin',observed=True).agg(n=('p_vra','size'),mean_prediction=('prediction','mean'),mean_target=('p_vra','mean')).reset_index()
    calib['bin']=calib['bin'].astype(str)
    calib.insert(0,'model',model);calib.insert(1,'outer_fold',fold);calib.insert(2,'test_set',test)
    return rows,clip_record,paired,calib


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--production-dir',type=Path,default=BASE)
    parser.add_argument('--output-dir',type=Path,default=None)
    a=parser.parse_args()
    production=a.production_dir
    out=a.output_dir or production.parent/'ML_Diagnostics'
    if out.resolve()==production.resolve():raise ValueError('Output directory must differ from Module 07 production directory')
    out.mkdir(parents=True,exist_ok=True)
    summary=pd.read_csv(production/'Metrics'/'module07_metrics_by_fold_test_model.csv')
    audit=[];clips=[];pair=[];calibs=[]
    for fold in range(1,6):
        for model in MODELS:
            for test in TESTS:
                path=production/'Predictions'/f'fold_{fold}__{model}__{test}.parquet'
                if not path.exists():raise FileNotFoundError(path)
                rows,c,paired,calib=one_file(path,summary)
                audit.extend(rows);clips.append(c);pair.append(paired);calibs.append(calib)
                print('AUDIT PASS:',path.name,flush=True)
    audit=pd.DataFrame(audit);clips=pd.DataFrame(clips);pairs=pd.concat(pair,ignore_index=True);calibs=pd.concat(calibs,ignore_index=True)
    audit.to_csv(out/'economic_and_threshold_audit.csv',index=False)
    clips.to_csv(out/'raw_prediction_clipping_audit.csv',index=False)
    calibs.to_csv(out/'calibration_bins_by_fold.csv',index=False)
    # Fold-wise model comparisons: independent outer biological-environment folds for A and C.
    metrics=['probability_mae','truth_validity_sensitivity','truth_validity_balanced_accuracy',
             'economic_ml_minus_bayesian_merb_adjusted_surplus']
    folds=summary[['model','outer_fold','test_set']+metrics].copy()
    folds.to_csv(out/'fold_metrics_for_comparison.csv',index=False)
    compare=[]
    for test in TESTS:
        sub=folds[folds.test_set==test]
        for metric in metrics:
            wide=sub.pivot(index='outer_fold',columns='model',values=metric)
            for other in ['TabICLv2','XGBoost','LinearRegression']:
                differences=(wide['TabPFN']-wide[other]).to_numpy()
                compare.append(dict(test_set=test,metric=metric,comparison=f'TabPFN minus {other}',
                    n_folds=5,mean_difference=float(differences.mean()),
                    min_difference=float(differences.min()),max_difference=float(differences.max()),
                    positive_folds=int((differences>0).sum()),negative_folds=int((differences<0).sum()),
                    fold_values=';'.join(f'{x:.8g}' for x in differences)))
    pd.DataFrame(compare).to_csv(out/'fold_paired_model_comparisons.csv',index=False)
    # Environment-level differences. Test B is repeated across four fits: don't treat rows as independent.
    env=pairs.groupby(['test_set','outer_fold','model','environment_id'],as_index=False).agg(
      mean_absolute_error=('absolute_error','mean'),mean_economic_difference=('economic_difference','mean'),
      truth_accuracy=('correct_truth','mean'),n=('absolute_error','size'))
    env.to_csv(out/'environment_level_metrics.csv',index=False)
    # Descriptive plots for Test C (distinct biological environments across folds).
    for metric,title in [('probability_mae','Probability MAE'),('economic_ml_minus_bayesian_merb_adjusted_surplus','ML minus Bayesian mean surplus')]:
        s=summary[summary.test_set==TESTS[2]]
        fig,ax=plt.subplots(figsize=(9,5))
        for model in MODELS:
            m=s[s.model==model].sort_values('outer_fold')
            ax.plot(m.outer_fold,m[metric],marker='o',label=model)
        ax.set_xlabel('Held-out biological-environment fold');ax.set_ylabel(title)
        ax.set_xticks(range(1,6));ax.legend();ax.grid(alpha=.2)
        fig.tight_layout();fig.savefig(out/f'test_C_{metric}_by_fold.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(6,6))
    c=calibs[calibs.test_set==TESTS[2]]
    for model in MODELS:
        d=c[c.model==model].copy()
        d['weight_pred']=d.mean_prediction*d.n;d['weight_target']=d.mean_target*d.n
        b=d.groupby('bin',sort=False).agg(n=('n','sum'),p=('weight_pred','sum'),y=('weight_target','sum'))
        ax.plot(b.p/b.n,b.y/b.n,marker='.',label=model)
    ax.plot([0,1],[0,1],'k--',linewidth=1)
    ax.set(xlabel='Mean predicted probability',ylabel='Mean Bayesian target probability',title='Test C calibration (descriptive)')
    ax.legend();fig.tight_layout();fig.savefig(out/'test_C_calibration.png',dpi=160);plt.close(fig)
    (out/'README.txt').write_text(
      'Module 08 diagnostics; no ML retraining or changes to Module 07.\n'
      'Audit compares original saved checkpoint values to reported fold metrics.\n'
      'Surplus = mean(decision * (realized_net_benefit - merb)).\n'
      'The MERB unit and interpretation must be checked against Modules 03-06.\n'
      'Test B reuses observations across four fitted models: do not interpret 96,000 as independent.\n'
      'Fold comparisons (5 folds) are descriptive; do not claim inferential significance from 5 fold differences.\n'
      'Calibration plots are descriptive, not fitted corrections.\n',
      encoding='utf-8'
    )  

if __name__=='__main__':main()
