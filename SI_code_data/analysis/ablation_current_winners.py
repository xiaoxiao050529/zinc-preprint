"""Paired feature deletion for the frozen 0.03/0.30/0.30 winners."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from statistics import fmean
import sys


WORK = Path(__file__).resolve().parent
RUN = WORK/'jstar030'
sys.path.insert(0,str(RUN))

import run_nested_training as training
import joblib
import numpy as np
from sklearn.metrics import average_precision_score


REPORT = WORK/'current_winner_ablation.json'


def verify_frozen_model(record):
    case = record['case']
    cols = [training.FEATURES.index(f['id']) for f in record['features']]
    assert len(cols)==len(set(cols))==case['k']
    assert case==training.CASES[case['index']]
    assert record['candidate_id']==f"{record['cohort']}_c{case['index']:04d}"
    path = RUN/record['model_path']
    assert training.sha(path)==record['model_sha256']
    frozen = joblib.load(path)
    assert frozen['case']==case and frozen['feature_schema']==training.FEATURES
    assert list(frozen['selected'])==cols

    population = training.CONTEXT['population']
    a, _, _, _, lower, upper = training.prepare(population,[])
    np.testing.assert_allclose(lower,frozen['lower'],atol=1e-12,rtol=0)
    np.testing.assert_allclose(upper,frozen['upper'],atol=1e-12,rtol=0)
    values = training.scaler(case['scale'],len(population)).fit_transform(a)[:,cols]
    np.testing.assert_allclose(values,frozen['scaler'].transform(a)[:,cols],atol=1e-12,rtol=0)
    seed = training.PLAN['reproducibility']['model_seed']
    labels = training.Y[population]
    model = training.fit_checked(training.build_model(case,seed),values,labels)
    assert model.get_params()==frozen['model'].get_params()
    observed = training.scores(model,values)
    np.testing.assert_allclose(observed,training.scores(frozen['model'],values),atol=1e-12,rtol=0)
    assert abs(average_precision_score(labels,observed)-record['training']['ap'])<1e-12
    return cols


def fit_fold(task):
    index, case, selected = task
    fold = training.CONTEXT['development'][index]
    train, validation = fold['train'], fold['validation']
    assert divmod(index,5)==(fold['repeat'],fold['fold'])
    assert set(training.GROUPS[train]).isdisjoint(training.GROUPS[validation])
    a,b,*_ = training.prepare(train,validation)
    scaler = training.scaler(case['scale'],len(train)).fit(a)
    a,b = scaler.transform(a),scaler.transform(b)
    y_train,y_validation = training.Y[train],training.Y[validation]
    variants = [selected]+[selected[:i]+selected[i+1:] for i in range(len(selected))]
    predictions = []
    for cols in variants:
        model = training.fit_checked(training.build_model(case,fold['seed']),a[:,cols],y_train)
        predictions.append(training.scores(model,b[:,cols]))
    ap = [float(average_precision_score(y_validation,pred)) for pred in predictions]
    independently_computed = training.matrix_ap(np.column_stack(predictions),y_validation)
    np.testing.assert_allclose(ap,independently_computed,atol=2e-14,rtol=0)
    return dict(repeat=fold['repeat']+1,fold=fold['fold']+1,validation=validation,
                seed=fold['seed'],validation_ap=ap)


def summarize_experiment(record, folds):
    population = training.CONTEXT['population']
    baseline = []
    mean_delta = [[] for _ in record['features']]
    ablated_ap = [[] for _ in record['features']]
    for i in range(10):
        repeat = folds[i*5:(i+1)*5]
        assert all(fold['repeat']==i+1 for fold in repeat)
        indices = Counter(j for fold in repeat for j in fold['validation'])
        assert indices==Counter(population)
        values = [fold['validation_ap'] for fold in repeat]
        baseline.append(fmean(row[0] for row in values))
        for j in range(len(record['features'])):
            mean_delta[j].append(fmean(row[j+1]-row[0] for row in values))
            ablated_ap[j].append(fmean(row[j+1] for row in values))
    base = fmean(baseline)
    variants = []
    for feature, deltas, aps in zip(record['features'],mean_delta,ablated_ap,strict=True):
        gain = fmean(deltas)
        assert abs(gain-(fmean(aps)-base))<1e-13
        variants.append(dict(dropped=feature['id'],ap=fmean(aps),delta_ap=gain,
                             repeats=[dict(repeat=i+1,ap=ap,delta_ap=delta)
                                      for i,(ap,delta) in enumerate(zip(aps,deltas,strict=True))]))
    return dict(cohort=record['cohort'],candidate_id=record['candidate_id'],case=record['case'],
                model_sha256=record['model_sha256'],baseline_ap=base,baseline_repeat_ap=baseline,
                selection_dev_ap=record['dev_ap'],baseline_features=[f['id'] for f in record['features']],
                variants=variants,folds=folds,fit_count=len(folds)*(len(variants)+1))


def main():
    assert len(training.FEATURES)==118
    assert training.PLAN['posthoc_Jstar']==dict(lambda_k=.03,gamma=.30,gap_tolerance=.05,eta=.30,sd_tolerance=.04)
    assert training.sklearn.__version__==training.PLAN['reproducibility']['sklearn_version']
    records = json.loads((RUN/'report/models.json').read_text('utf-8'))
    winners = {m['cohort']:m for m in records if m['recommended']}
    assert set(winners)=={52,103}
    result = []
    for index,n in enumerate((52,103)):
        training.setup(index)
        training.preflight()
        assert training.CONTEXT['name']==f'{n}_full' and not training.CONTEXT['evaluation']
        record = winners[n]
        selected = verify_frozen_model(record)
        print('MODEL_REPRODUCED',n,record['candidate_id'],len(selected),flush=True)
        tasks = [(i,record['case'],selected) for i in range(50)]
        with ProcessPoolExecutor(max_workers=6,initializer=training.setup,initargs=(index,)) as pool:
            folds = list(pool.map(fit_fold,tasks))
        experiment = summarize_experiment(record,folds)
        result.append(experiment)
        print('ABLATION_COMPLETED',n,experiment['fit_count'],experiment['baseline_ap'],flush=True)
        for row in sorted(experiment['variants'],key=lambda x:x['delta_ap']):
            print('CHANGE',row['dropped'],row['delta_ap'],flush=True)
    training.write_json(REPORT,dict(splits_sha256=training.sha(RUN/'splits.json'),
        formula=training.PLAN['posthoc_Jstar'],models=result))


if __name__=='__main__':
    main()
