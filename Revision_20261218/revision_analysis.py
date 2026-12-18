"""Reviewer-requested spatial ranking and section-heterogeneity audits.

Run from any directory. Frozen Software/ is used without modifying estimators.
All new outputs go to Revision_20261218/Results, not the archived Results/.
"""
from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats
from scipy.ndimage import gaussian_filter
from sklearn.metrics import average_precision_score
from statsmodels.stats.meta_analysis import combine_effects

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent / 'Results'
sys.path.insert(0, str(ROOT / 'Software'))
import cadspot as core

TECH = ['log_nCount', 'log_nFeature']
COMP = ['Epithelial_proxy', 'ECM_proxy', 'Contractile_proxy', 'Myeloid_proxy', 'Tcell_proxy']
METHODS = ['positive_product', 'positive_support', 'legacy']
SEED = 20261218


def write(frame, name):
    OUT.mkdir(exist_ok=True, parents=True)
    frame.to_csv(OUT / name, sep='\t', index=False)


def selected_ids(frame, budget):
    sub = frame[frame.ranking_eligible & frame.priority_score.gt(0)]
    ordered = sub.sort_values(['priority_score','barcode'], ascending=[False,True], kind='stable')
    return set(ordered.head(budget).barcode)


def compare(left, right):
    if left.barcode.tolist() != right.barcode.tolist():
        raise ValueError('Comparison requires identical ordered barcodes')
    a, b = set(left.loc[left.cadspot_candidate,'barcode']), set(right.loc[right.cadspot_candidate,'barcode'])
    row = dict(rho_all_spots=core.correlation(left.priority_score, right.priority_score),
               candidates_left=len(a), candidates_right=len(b), candidates_shared=len(a & b),
               candidate_jaccard=len(a & b)/len(a | b) if a | b else np.nan)
    for k in (10,25,50):
        a, b = selected_ids(left,k), selected_ids(right,k)
        row.update({f'top{k}_left':len(a), f'top{k}_right':len(b), f'top{k}_shared':len(a & b),
                    f'top{k}_overlap_fraction':len(a & b)/k,
                    f'top{k}_jaccard':len(a & b)/len(a | b) if a | b else np.nan})
    return row


def spatial(permutations):
    comparisons, summaries, permutation_rows = [], [], []
    for cohort, folder in [('ovarian','Primary'),('pdac','PDAC_Transfer')]:
        d = core.validate_table(core.read_table(ROOT/folder/'score_table.tsv.gz'),
                                'target_score','reference_score',TECH,COMP,spatial=True)
        _, a, b = core.fit_pair(d,'target_score','reference_score',TECH+COMP)
        fitted = {}
        for method in METHODS:
            start = time.perf_counter()
            ranked = core.spatial_ranking(d,a,b,ranking_method=method)
            fitted[method] = ranked
            write(ranked, f'{cohort}_{method}_coordinates.tsv.gz')
            print(cohort,method,'candidates',int(ranked.cadspot_candidate.sum()),'seconds',time.perf_counter()-start,flush=True)
            for section, sub in ranked.groupby('sample_id',sort=True):
                summaries.append(dict(cohort=cohort,sample_id=section,method=method,
                    n_spots=len(sub),n_spatial_valid=int(sub.spatial_status.eq('ok').sum()),
                    candidates=int(sub.cadspot_candidate.sum()),candidate_fraction=float(sub.cadspot_candidate.mean()),
                    positive_eligible=int(sub.ranking_eligible.sum()),
                    scale_method=';'.join(sorted(sub.priority_scale_method.dropna().unique()))))
        reference = pd.read_csv(ROOT/folder/'Results/composition_coordinates.tsv.gz',sep='\t')
        observed = fitted['positive_product']
        if observed[['sample_id','barcode']].values.tolist() != reference[['sample_id','barcode']].values.tolist():
            raise AssertionError('Frozen reference keys changed')
        np.testing.assert_allclose(observed.priority_score,reference.priority_score,rtol=1e-10,atol=1e-10)
        np.testing.assert_array_equal(observed.cadspot_candidate,reference.cadspot_candidate)
        for first, second in combinations(METHODS,2):
            for section, sub in fitted[first].groupby('sample_id',sort=True):
                other = fitted[second].loc[sub.index]
                comparisons.append(dict(cohort=cohort,sample_id=section,method_left=first,method_right=second,
                                        **compare(sub,other)))
        for replicate in range(permutations):
            rng = np.random.default_rng(SEED+replicate)
            shuffled = d.copy()
            for _, idx in d.groupby('sample_id',sort=True).indices.items():
                shuffled.loc[idx,['x','y']] = d.loc[rng.permutation(idx),['x','y']].to_numpy()
            for method in ('positive_product','positive_support'):
                ranked = core.spatial_ranking(shuffled,a,b,ranking_method=method)
                for section, sub in ranked.groupby('sample_id',sort=True):
                    original = fitted[method].loc[sub.index]
                    permutation_rows.append(dict(cohort=cohort,replicate=replicate,seed=SEED+replicate,
                        sample_id=section,method=method,
                        exact_priority_unchanged=bool(np.array_equal(sub.priority_score,original.priority_score)),
                        exact_candidates_unchanged=bool(np.array_equal(sub.cadspot_candidate,original.cadspot_candidate)),
                        neighbor_annotations_changed=int(np.sum(~np.isclose(sub.neighbor_reference_resid_z,
                                                                           original.neighbor_reference_resid_z))),
                        **compare(original,sub)))
            print(cohort,'coordinate permutation',replicate+1,'/',permutations,flush=True)
    write(pd.DataFrame(summaries),'spatial_method_counts.tsv')
    write(pd.DataFrame(comparisons),'spatial_method_comparisons.tsv')
    write(pd.DataFrame(permutation_rows),'coordinate_permutations.tsv')


def random_effects(effect, variance):
    effect, variance = np.asarray(effect,float), np.asarray(variance,float)
    if len(effect)<2 or not np.isfinite(effect).all() or not np.isfinite(variance).all() or np.any(variance<=0):
        raise ValueError('Need at least two finite effects and positive bootstrap variances')
    result = combine_effects(effect,variance,method_re='iterated',use_t=True)
    scale = max(1.,float(result.scale_hksj_re))
    se = np.sqrt(float(result.var_eff_w_re)*scale)
    critical = stats.t.ppf(.975,len(effect)-1)
    lo, hi = result.mean_effect_re-critical*se, result.mean_effect_re+critical*se
    return dict(k=len(effect),summary_rho=float(np.tanh(result.mean_effect_re)),
        ci_low=float(np.tanh(lo)),ci_high=float(np.tanh(hi)),
        fisher_z_mean=float(result.mean_effect_re),fisher_z_se=float(se),
        tau2_fisher_z=float(result.tau2),q=float(result.q),
        i2=max(0.,float((result.q-(len(effect)-1))/result.q)) if result.q>0 else 0.,
        hk_scale_used=scale,method='Paule-Mandel; modified HKSJ t interval',
        within_section_variance='variance of Fisher-z transformed spatial-block bootstrap draws',
        interpretation='section heterogeneity conditional on fixed scores; not a clinical population effect')


def meta():
    details, summaries = [], []
    for cohort, folder in [('ovarian','Primary'),('pdac','PDAC_Transfer')]:
        for width in (6,12,18):
            points = pd.read_csv(ROOT/folder/'Results'/f'bootstrap_{width}_ci.tsv',sep='\t')
            draws = pd.read_csv(ROOT/folder/'Results'/f'bootstrap_{width}_draws.tsv.gz',sep='\t')
            for layer in ('raw','technical_adjusted','composition_adjusted'):
                rows=[]
                subset=points[(points.scope=='section') & (points.layer==layer) & (points.method=='score_residual_spearman')]
                for _, point in subset.iterrows():
                    values=draws[(draws.scope=='section') & (draws.section==point.section)
                        & (draws.layer==layer) & (draws.method=='score_residual_spearman')].spearman_rho.to_numpy()
                    values=values[np.isfinite(values) & (np.abs(values)<1)]
                    if len(values)<900:raise ValueError('Insufficient finite bootstrap draws')
                    row=dict(cohort=cohort,sample_id=point.section,block_width=width,layer=layer,
                        rho=float(point.spearman_rho),ci_low=float(point.ci_low),ci_high=float(point.ci_high),
                        fisher_z=float(np.arctanh(point.spearman_rho)),
                        bootstrap_variance=float(np.var(np.arctanh(values),ddof=1)),n_valid=len(values))
                    rows.append(row);details.append(row)
                frame=pd.DataFrame(rows)
                summaries.append(dict(cohort=cohort,block_width=width,layer=layer,
                    **random_effects(frame.fisher_z,frame.bootstrap_variance)))
    write(pd.DataFrame(details),'section_meta_inputs.tsv')
    write(pd.DataFrame(summaries),'section_random_effects.tsv')
    print(pd.DataFrame(summaries).query("block_width==12").to_string(index=False),flush=True)


def z(x):
    x=np.asarray(x,float)
    return (x-x.mean())/(x.std() or 1.)


def heteroscedasticity(repetitions):
    rows=[]
    for scenario in ('homoscedastic_no_program','heteroscedastic_no_program',
                     'heteroscedastic_compact','heteroscedastic_dispersed'):
        for replicate in range(repetitions):
            rng=np.random.default_rng(SEED+replicate)
            frames=[];truths=[]
            yy,xx=np.mgrid[:25,:30]
            for section in range(2):
                architecture=z((xx/30+gaussian_filter(rng.normal(size=xx.shape),3)).ravel())
                depth=z(.7*architecture+rng.normal(size=xx.size))
                sigma=np.exp(.6*np.clip(depth,-2,2)) if scenario.startswith('heteroscedastic') else np.ones(xx.size)
                truth=(((xx-15)**2+(yy-12)**2)<20).ravel()
                if scenario.endswith('dispersed'):truth=rng.permutation(truth)
                if scenario.endswith('no_program'):truth[:]=False
                signal=truth.astype(float)
                frames.append(pd.DataFrame(dict(sample_id=f's{section}',barcode=[f'b{i:04}' for i in range(xx.size)],
                    x=xx.ravel(),y=yy.ravel(),architecture=architecture,depth=depth,
                    target_score=1.2*architecture+.3*depth+2.*signal+sigma*rng.normal(size=xx.size),
                    reference_score=architecture+.2*depth+1.8*signal+sigma*rng.normal(size=xx.size))))
                truths.append(truth)
            d=pd.concat(frames,ignore_index=True);truth=np.concatenate(truths)
            for method in core.METHODS:
                rho,a,b=core.fit_pair(d,'target_score','reference_score',['depth','architecture'],method=method)
                pair=pd.DataFrame({'sample_id':d.sample_id,'a':a,'b':b})
                za=core.z_by_sample(pair,'a','sample_id').to_numpy();zb=core.z_by_sample(pair,'b','sample_id').to_numpy()
                priority=core.positive_product(za,zb);flags=np.zeros(len(d),bool)
                for _,idx in d.groupby('sample_id').indices.items():
                    s=priority[idx];center=np.median(s);scale=1.4826*np.median(np.abs(s-center))
                    if scale<=0:scale=np.std(s) or 1.
                    flags[idx]=(za[idx]>0)&(zb[idx]>0)&((s-center)/scale>=3)
                rows.append(dict(scenario=scenario,replicate=replicate,seed=SEED+replicate,method=method,rho=rho,
                    selection_fraction=float(flags.mean()),
                    average_precision=average_precision_score(truth,priority) if truth.any() else np.nan,
                    interpretation='generator-specific descriptive sensitivity; no nominal false-positive-rate claim'))
                if method==core.METHODS[0]:
                    rows.append(dict(scenario=scenario,replicate=replicate,seed=SEED+replicate,
                        method='pearson_of_OLS_residuals',rho=core.correlation(a,b,rank=False),
                        selection_fraction=np.nan,average_precision=np.nan,interpretation='association comparator only'))
        print('Heteroscedasticity',scenario,'finished',flush=True)
    frame=pd.DataFrame(rows)
    write(frame,'heteroscedasticity_replicates.tsv')
    summary=frame.groupby(['scenario','method'],sort=False).agg(
        rho_mean=('rho','mean'),rho_sd=('rho','std'),rho_q025=('rho',lambda x:x.quantile(.025)),
        rho_q975=('rho',lambda x:x.quantile(.975)),selection_mean=('selection_fraction','mean'),
        ap_mean=('average_precision','mean')).reset_index()
    write(summary,'heteroscedasticity_summary.tsv')
    print(summary.to_string(index=False),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stage',choices=['all','spatial','meta','heteroscedasticity'],default='all')
    p.add_argument('--permutations',type=int,default=10)
    p.add_argument('--repetitions',type=int,default=40)
    args=p.parse_args();OUT.mkdir(exist_ok=True,parents=True)
    if args.stage in ('all','meta'):meta()
    if args.stage in ('all','heteroscedasticity'):heteroscedasticity(args.repetitions)
    if args.stage in ('all','spatial'):spatial(args.permutations)
    import sklearn,scipy,statsmodels
    (OUT/'environment.json').write_text(json.dumps(dict(python=sys.version,platform=platform.platform(),
        numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,
        statsmodels=statsmodels.__version__,core_version=core.__version__,core_sha256=core.file_sha256(Path(core.__file__)),
        seed=SEED,permutations=args.permutations,repetitions=args.repetitions),indent=2)+'\n')


if __name__=='__main__':main()
