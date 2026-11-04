"""Module 10: read-only Test C imbalance, directional error, interval coverage audit.
Uses the same exploratory leave-one-outer-fold-out residual intervals as Module 09.
No retraining. Target-defined strata are retrospective diagnostics, not deployable flags.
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

INPUT = ROOT / "ML_Production" / "Predictions"
OUT = ROOT / "ML_Analysis" / "Threshold_Imbalance_Check"
OUT.mkdir(parents=True, exist_ok=True)

MODELS = ['LinearRegression', 'XGBoost', 'TabPFN', 'TabICLv2']
TEST = 'C_unseen_biology_and_context'
LEVELS = [0.8, 0.9, 0.95]
THRESHOLD = 0.8
BINS = [-np.inf, .7, .75, .8, .85, .9, np.inf]
LABELS = ['<0.70', '0.70–<0.75', '0.75–<0.80', '0.80–<0.85', '0.85–<0.90', '>=0.90']

def load():
    files = sorted(INPUT.glob('fold_*__*.parquet'))
    if len(files) != 60:
        raise RuntimeError(f'Expected 60 production prediction files, found {len(files)} at {INPUT}')
    frames = []
    for file in files:
        d = pd.read_parquet(file)
        if d['test_set'].iloc[0] != TEST:
            continue
        required = {'model', 'outer_fold', 'test_set', 'p_vra', 'prediction', 'ml_environment_id',
                    'experimental_dataset_id', 'context_id'}
        if required - set(d):
            raise ValueError(f'{file}: missing {required - set(d)}')
        frames.append(d[list(required)].copy())
    d = pd.concat(frames, ignore_index=True)
    if len(d) != 96000 or d.groupby('model').size().to_dict() != dict.fromkeys(MODELS, 24000):
        raise RuntimeError('Unexpected Test C row counts')
    if d[['p_vra', 'prediction']].isna().any().any():
        raise ValueError('Missing target or prediction')
    if not d['p_vra'].between(0, 1).all() or not d['prediction'].between(0, 1).all():
        raise ValueError('Probability out of range')
    if sorted(d.outer_fold.unique().tolist()) != [1, 2, 3, 4, 5]:
        raise ValueError('Unexpected fold IDs')
    d['target_band'] = pd.cut(d.p_vra, BINS, labels=LABELS, right=False)
    d['target_side'] = np.where(d.p_vra < THRESHOLD, 'below_0.80', 'at_or_above_0.80')
    d['error'] = d.prediction - d.p_vra
    d['absolute_error'] = d.error.abs()
    d['bayes_vra'] = d.p_vra >= THRESHOLD
    d['ml_vra'] = d.prediction >= THRESHOLD
    d['false_positive'] = d.ml_vra & ~d.bayes_vra
    d['false_negative'] = ~d.ml_vra & d.bayes_vra
    d['disagree'] = d.ml_vra != d.bayes_vra
    return d

def summarize(g):
    return pd.Series({
        'n':len(g), 'mean_target':g.p_vra.mean(), 'mean_prediction':g.prediction.mean(),
        'mean_signed_error':g.error.mean(), 'mae':g.absolute_error.mean(),
        'rmse':np.sqrt(np.mean(g.error**2)), 'fraction_underpredicted':(g.error < 0).mean(),
        'bayesian_vra_rate':g.bayes_vra.mean(), 'ml_vra_rate':g.ml_vra.mean(),
        'disagreement_rate':g.disagree.mean(),
        'false_positive_count':int(g.false_positive.sum()),
        'false_negative_count':int(g.false_negative.sum()),
        'disagreement_count':int(g.disagree.sum()),
    })

def main():
    d = load()
    # Distribution is identical across models: count once, avoiding 4x duplication.
    base = d.loc[d.model == MODELS[0]]
    distribution = (base.groupby('target_band', observed=False).size().rename('n').reset_index())
    distribution['share'] = distribution.n / len(base)
    distribution.to_csv(OUT/'test_C_target_distribution.csv', index=False)
    by_side = d.groupby(['model','target_side'], observed=True).apply(summarize, include_groups=False).reset_index()
    by_side.to_csv(OUT/'test_C_error_by_threshold_side.csv', index=False)
    by_band = d.groupby(['model','target_band'], observed=True).apply(summarize, include_groups=False).reset_index()
    by_band['share_of_model_cases'] = by_band.n / 24000
    by_band.to_csv(OUT/'test_C_error_by_target_band.csv', index=False)
    totals = d.groupby('model').apply(summarize, include_groups=False).reset_index()
    totals.to_csv(OUT/'test_C_overall_metrics.csv', index=False)
    # Decompose overall MAE by target strata, and show disagreement concentration.
    decomposition = by_band[['model','target_band','n','mae','disagreement_count']].copy()
    decomposition['weighted_mae_contribution'] = decomposition.n * decomposition.mae / 24000
    decomposition['share_of_total_mae'] = decomposition.weighted_mae_contribution / decomposition.groupby('model').weighted_mae_contribution.transform('sum')
    decomposition['share_of_all_disagreements'] = decomposition.disagreement_count / decomposition.groupby('model').disagreement_count.transform('sum').replace(0, np.nan)
    decomposition.to_csv(OUT/'test_C_imbalance_decomposition.csv', index=False)

    # Same interval construction as Module 09: for fold k, calibrate on the OTHER
    # four Test C folds, and evaluate on fold k. Report sides separately.
    rows=[]
    for model in MODELS:
        dm = d[d.model == model]
        for fold in range(1,6):
            cal=dm[dm.outer_fold != fold]
            ev=dm[dm.outer_fold == fold]
            residuals=cal.absolute_error.to_numpy(float)
            for level in LEVELS:
                radius=float(np.quantile(residuals, level))
                lower=np.maximum(0, ev.prediction.to_numpy(float)-radius)
                upper=np.minimum(1, ev.prediction.to_numpy(float)+radius)
                covered=(ev.p_vra.to_numpy(float)>=lower)&(ev.p_vra.to_numpy(float)<=upper)
                crossing=(lower < THRESHOLD)&(upper>=THRESHOLD)
                groups={
                    'all':np.ones(len(ev),dtype=bool),
                    'below_0.80':(ev.p_vra < .8).to_numpy(),
                    'at_or_above_0.80':(ev.p_vra >= .8).to_numpy(),
                    '0.75_to_below_0.80':((ev.p_vra >= .75)&(ev.p_vra < .8)).to_numpy(),
                    '0.80_to_below_0.85':((ev.p_vra >= .8)&(ev.p_vra < .85)).to_numpy(),
                    'within_0.05_below':((ev.p_vra >= .75)&(ev.p_vra < .8)).to_numpy(),
                    'within_0.05_above':((ev.p_vra >= .8)&(ev.p_vra <= .85)).to_numpy(),
                }
                for group, mask in groups.items():
                    if not mask.any():continue
                    rows.append({'model':model,'fold':fold,'nominal_level':level,'group':group,
                                 'n':int(mask.sum()),'covered_count':int(covered[mask].sum()),
                                 'crossing_count':int(crossing[mask].sum()),
                                 'total_width':float(np.sum(upper[mask]-lower[mask])),
                                 'radius':radius})
    fold_intervals=pd.DataFrame(rows)
    fold_intervals['coverage']=fold_intervals.covered_count/fold_intervals.n
    fold_intervals.to_csv(OUT/'test_C_interval_by_side_and_fold.csv',index=False)
    interval_summary=(fold_intervals.groupby(['model','nominal_level','group'],as_index=False)
                      .agg(n=('n','sum'),covered_count=('covered_count','sum'),
                           crossing_count=('crossing_count','sum'),total_width=('total_width','sum'),
                           min_fold_coverage=('coverage','min'),max_fold_coverage=('coverage','max')))
    interval_summary['coverage']=interval_summary.covered_count/interval_summary.n
    interval_summary['mean_width']=interval_summary.total_width/interval_summary.n
    interval_summary['fraction_crossing_0_80']=interval_summary.crossing_count/interval_summary.n
    interval_summary.to_csv(OUT/'test_C_interval_coverage_by_threshold_side.csv',index=False)
    # Plot conditional 90% coverage on either side of threshold.
    view=interval_summary[(interval_summary.nominal_level==.9)&
                          (interval_summary.group.isin(['below_0.80','at_or_above_0.80',
                                                        'within_0.05_below','within_0.05_above']))]
    fig,ax=plt.subplots(figsize=(11,5.5))
    group_order=['below_0.80','at_or_above_0.80','within_0.05_below','within_0.05_above']
    x=np.arange(len(group_order)); width=.19
    for i,model in enumerate(MODELS):
        z=view[view.model==model].set_index('group').reindex(group_order)
        ax.bar(x+(i-1.5)*width, z.coverage.to_numpy(float),width,label=model)
    ax.axhline(.9,linestyle='--',color='black',linewidth=1,label='Nominal 90%')
    ax.set_xticks(x);ax.set_xticklabels(['Target <0.80','Target >=0.80','0.75 <= target <0.80','0.80 <= target <=0.85'])
    ax.set_ylim(0,1.03);ax.set_ylabel('Empirical coverage of 90% interval')
    ax.set_title('Test C: exploratory interval coverage by Bayesian target side')
    ax.legend(fontsize=8,ncol=3);fig.tight_layout()
    fig.savefig(OUT/'test_C_interval_coverage_by_threshold_side.png',dpi=250)
    plt.close(fig)
    manifest={'source':str(INPUT),'output':str(OUT),'test':TEST,'models':MODELS,
              'notes':['Retrospective groups use known Bayesian targets, not deployable predictors.',
                       'Leave-one-outer-fold-out residual intervals are exploratory, not guaranteed conditional coverage.',
                       'The same economic contexts occur across biological folds; dependence limits formal coverage claims.',
                       'Counts and error metrics are based on the saved clipped predictions.']}
    (OUT/'interpretation_notes.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print('\nTARGET DISTRIBUTION (24,000 Test C cases):\n',distribution.to_string(index=False))
    print('\n90% INTERVAL COVERAGE BY SIDE:\n',view[['model','group','n','coverage','mean_width']].to_string(index=False))
    print('\nSaved results to:',OUT)

if __name__=='__main__':
    main()
