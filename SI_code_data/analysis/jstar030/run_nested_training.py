"""Three-layer grouped AP search with resumable per-fold computations."""
import os

for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'

import argparse
import csv
import hashlib
import itertools
import json
import multiprocessing
import time
import warnings
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

import joblib
import numpy as np
import sklearn
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, confusion_matrix, f1_score, matthews_corrcoef
from sklearn.preprocessing import QuantileTransformer, RobustScaler, StandardScaler
from sklearn.svm import LinearSVC

from fold_feature_imputer import FoldFeatureImputer


ROOT = Path(__file__).resolve().parent
PLAN = json.loads((ROOT / 'protocol.json').read_text(encoding='utf-8'))
SPLITS = json.loads((ROOT / 'splits.json').read_text(encoding='utf-8'))
FEATURES = PLAN['shared_input_features']['ordered_feature_ids']
SCALES = PLAN['common_search']['scalers']
KS = PLAN['common_search']['feature_counts']
RS = PLAN['common_search']['absolute_pearson_thresholds']
MODELS = PLAN['model_search']
CLASSES = dict(logistic_l2=LogisticRegression, linear_svm=LinearSVC,
               random_forest=RandomForestClassifier, gradient_boosting=GradientBoostingClassifier)
CONTEXT, OUTPUT, X, Y, GROUPS, IDS, TARGETS = (None,) * 7


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def setup(context_index):
    global CONTEXT, OUTPUT, X, Y, GROUPS, IDS, TARGETS
    CONTEXT = SPLITS['contexts'][context_index]
    cohort = CONTEXT['cohort']
    OUTPUT = ROOT / 'run' / CONTEXT['name']
    OUTPUT.mkdir(parents=True, exist_ok=True)
    with (ROOT / f'train_{cohort}.csv').open(encoding='utf-8-sig', newline='') as source:
        rows = list(csv.DictReader(source))
    IDS = np.array([row['Representative'] for row in rows])
    GROUPS = np.array([row['Split_Group'] for row in rows])
    Y = np.array([int(row['Activity']) for row in rows], dtype=np.int8)
    X = np.array([[float(row[feature]) if row[feature].strip() else np.nan for feature in FEATURES] for row in rows])
    if not np.isfinite(X).all():
        raise ValueError('A missing value reached the complete-data training matrix')
    TARGETS = []
    assert len(IDS) == len(set(IDS)) == cohort and len(FEATURES) == PLAN['shared_input_features']['count'] and 'CAVER_Bottleneck_A' not in FEATURES and 'DMKR-53' not in IDS
    assert hashlib.sha256((ROOT / f'train_{cohort}.csv').read_bytes()).hexdigest() == next(
        x['raw_input_sha256'] for x in PLAN['input_audit']['cohorts'] if x['n'] == cohort)


def grid():
    cases = []
    for scale, r, k in itertools.product(SCALES, RS, KS):
        for family, description in MODELS.items():
            keys = list(description['grid'])
            for values in itertools.product(*description['grid'].values()):
                cases.append(dict(index=len(cases), scale=scale, r=r, k=k, family=family,
                                  params=dict(zip(keys, values))))
    assert len(cases) == 1440
    return cases


CASES = grid()


def write_json(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False), encoding='utf-8')
    tmp.replace(path)


def write_cache(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    joblib.dump(data, tmp, compress=2)
    tmp.replace(path)


def preflight():
    population = CONTEXT['population']
    evaluation = CONTEXT['evaluation']
    assert set(population + evaluation) == set(range(len(Y)))
    assert not set(population).intersection(evaluation)
    assert not set(GROUPS[population]).intersection(GROUPS[evaluation])
    for item in CONTEXT['development']:
        tr, va = item['train'], item['validation']
        assert sorted(tr + va) == sorted(population)
        assert not set(GROUPS[tr]).intersection(GROUPS[va])
        assert set(Y[tr]) == set(Y[va]) == {0, 1}
        for a, b in item['inner']:
            assert sorted(a + b) == sorted(tr)
            assert not set(GROUPS[a]).intersection(GROUPS[b])
            assert set(Y[a]) == set(Y[b]) == {0, 1}
    assert len(CONTEXT['development']) == 50


def scaler(name, n):
    if name == 'standard':
        return StandardScaler()
    if name == 'robust':
        return RobustScaler()
    return QuantileTransformer(n_quantiles=min(100, n), output_distribution=name.split('_', 1)[1],
                               random_state=20261119, subsample=10000)


def prepare(train, validation):
    raw = X[train]
    observed = np.isfinite(raw).any(axis=0)
    imputer = FoldFeatureImputer(FEATURES, TARGETS, random_state=20261122)
    imputer.fit(raw, groups=GROUPS[train])
    a = imputer.transform(raw)
    b = imputer.transform(X[validation]) if len(validation) else np.empty((0, len(FEATURES)))
    mean, sd = a.mean(0), a.std(0)
    lower, upper = mean - 3 * sd, mean + 3 * sd
    a, b = np.clip(a, lower, upper), np.clip(b, lower, upper)
    eligible = observed & (np.ptp(a, axis=0) > 1e-12)
    return a, b, eligible, imputer, lower, upper


def fit_checked(estimator, x, y):
    with warnings.catch_warnings():
        warnings.simplefilter('error', ConvergenceWarning)
        try:
            return estimator.fit(x, y)
        except ConvergenceWarning:
            if not hasattr(estimator, 'max_iter'):
                raise
            estimator.set_params(max_iter=estimator.max_iter * 5)
            try:
                return estimator.fit(x, y)
            except ConvergenceWarning:
                if isinstance(estimator, LinearSVC) and estimator.dual is not False:
                    return estimator.set_params(dual=False).fit(x, y)
                raise


def matrix_ap(scores, labels):
    order = np.argsort(-scores, axis=0, kind='stable')
    s = np.take_along_axis(scores, order, axis=0)
    y = labels[order]
    ranks = np.arange(1, len(labels) + 1)[:, None]
    tail = np.concatenate((s[:-1] != s[1:], np.ones((1, s.shape[1]), dtype=bool)), axis=0)
    end = np.minimum.accumulate(np.where(tail, ranks, len(labels))[::-1], axis=0)[::-1]
    precision = y.cumsum(0) / ranks
    return (np.take_along_axis(precision, end - 1, axis=0) * y).sum(0) / labels.sum()


def gpu_ap(torch, scores, labels):
    values = torch.as_tensor(scores, dtype=torch.float64, device='cuda')
    binary = torch.as_tensor(labels, dtype=torch.float64, device='cuda')
    order = torch.argsort(values, dim=0, descending=True, stable=True)
    s = torch.gather(values, 0, order)
    y = binary[order]
    ranks = torch.arange(1, len(labels) + 1, device='cuda')[:, None]
    tail = torch.cat((s[:-1] != s[1:], torch.ones((1, s.shape[1]), dtype=torch.bool, device='cuda')), dim=0)
    end = torch.cummin(torch.where(tail, ranks, len(labels)).flip([0]), dim=0).values.flip([0])
    precision = y.cumsum(0) / ranks
    result = (torch.gather(precision, 0, end - 1) * y).sum(0) / binary.sum()
    return result.cpu().numpy()


def verify_ap(torch):
    rng = np.random.default_rng(17)
    y = np.array([1, 0, 0, 1, 0, 1, 0, 0], dtype=np.int8)
    x = rng.integers(0, 4, size=(len(y), 35)).astype(float)
    x[:, 0] = 0
    x[:, 1] = y
    expected = [average_precision_score(y, x[:, j]) for j in range(x.shape[1])]
    np.testing.assert_allclose(matrix_ap(x, y), expected, atol=1e-14, rtol=0)
    if torch is not None:
        np.testing.assert_allclose(gpu_ap(torch, x, y), expected, atol=1e-14, rtol=0)


def prep_fold(index):
    task = CONTEXT['development'][index]
    blocks = []
    nfits = 0
    for train, validation in task['inner']:
        a, b, eligible, *_ = prepare(train, validation)
        sample_scores = np.zeros((len(validation), len(SCALES), len(FEATURES)))
        for si, s in enumerate(SCALES):
            trf = scaler(s, len(train)).fit(a)
            aa, bb = trf.transform(a), trf.transform(b)
            for j in np.flatnonzero(eligible & (np.ptp(aa, axis=0) > 1e-12)):
                model = fit_checked(LogisticRegression(C=0.05, solver='lbfgs', max_iter=5000), aa[:, [j]], Y[train])
                sample_scores[:, si, j] = model.predict_proba(bb[:, [j]])[:, 1]
                nfits += 1
        blocks.append((sample_scores, Y[validation]))
    return index, blocks, nfits


def rank_results(blocks, torch):
    result, p = [], []
    for scores, labels in blocks:
        flat = scores.reshape(len(labels), -1)
        aps = gpu_ap(torch, flat, labels) if torch is not None else matrix_ap(flat, labels)
        np.testing.assert_allclose(aps, matrix_ap(flat, labels), atol=1e-14, rtol=0)
        result.append(np.round(aps, 14).reshape(len(SCALES), len(FEATURES)))
        p.append(np.mean(labels))
    ap = np.asarray(result)
    pp = np.asarray(p)[:, None, None]
    return ap.mean(0), np.clip(((ap - pp) / (1 - pp)).mean(0), 0, 1)


def correlations(a):
    z = a - a.mean(0)
    lengths = np.linalg.norm(z, axis=0)
    z = np.divide(z, lengths, out=np.zeros_like(z), where=lengths > 1e-12)
    return np.abs(np.clip(z.T @ z, -1., 1.))


def select(order, eligible, corr, r, k):
    picked = []
    for j in order:
        if eligible[j] and all(corr[j, prev] <= r + 1e-12 for prev in picked):
            picked.append(int(j))
            if len(picked) == k:
                break
    return picked


def build_model(case, seed):
    who = case['family']
    params = {**MODELS[who]['fixed'], **case['params'], 'random_state': seed}
    if who == 'random_forest':
        params['n_jobs'] = 1
    return CLASSES[who](**params)


def scores(model, values):
    return model.decision_function(values) if isinstance(model, LinearSVC) else model.predict_proba(values)[:, 1]


def evaluate_fold(index, aps, qualities, rank_fits):
    task = CONTEXT['development'][index]
    train, validation = task['train'], task['validation']
    a, b, eligible, imputer, lower, upper = prepare(train, validation)
    corr = correlations(a)
    yy, yv = Y[train], Y[validation]
    choices = {}
    transforms = {}
    for si, scale in enumerate(SCALES):
        t = scaler(scale, len(train)).fit(a)
        transforms[scale] = (t.transform(a), t.transform(b))
        ordering = sorted(range(len(FEATURES)), key=lambda j: (-aps[si, j], FEATURES[j]))
        for r in RS:
            choices[scale, r] = select(ordering, eligible, corr, r, max(KS))
    predicted = np.full((len(validation), len(CASES)), np.nan)
    learned = np.full((len(train), len(CASES)), np.nan)
    lists = np.full((len(CASES), max(KS)), -1, dtype=np.int16)
    fit_cache = {}
    failures = {}
    for case in CASES:
        i = case['index']
        cols = choices[case['scale'], case['r']][:case['k']]
        if len(cols) != case['k']:
            failures[i] = 'insufficient decorrelated features'
            continue
        lists[i, :case['k']] = cols
        key = (case['scale'], tuple(cols), case['family'], tuple(case['params'].items()))
        if key not in fit_cache:
            aa, bb = transforms[case['scale']]
            try:
                model = fit_checked(build_model(case, task['seed']), aa[:, cols], yy)
                fit_cache[key] = (scores(model, aa[:, cols]), scores(model, bb[:, cols]))
            except (ValueError, ConvergenceWarning) as exc:
                fit_cache[key] = str(exc)
        result = fit_cache[key]
        if isinstance(result, str):
            failures[i] = result
        else:
            learned[:, i], predicted[:, i] = result
    valid = np.isfinite(predicted).all(0)
    ap_train, ap_dev = (np.full(len(CASES), np.nan) for _ in range(2))
    if valid.any():
        ap_train[valid] = matrix_ap(learned[:, valid], yy)
        ap_dev[valid] = matrix_ap(predicted[:, valid], yv)
    write_cache(OUTPUT / f'fold_{index:02d}.joblib', dict(choices=lists, predictions=predicted,
        ap_train=ap_train, ap_dev=ap_dev, single_ap=aps, single_quality=qualities,
        training_predictions=learned, preprocessing_audit=dict(train_indices=train, validation_indices=validation, eligible=eligible, lower=lower, upper=upper, fill=imputer.fill_, imputer_methods={FEATURES[j]:v for j,v in imputer.methods_.items()}),
        failures=failures, candidate_fits=len(fit_cache), single_fits=rank_fits, prevalence=float(yv.mean())))
    return index, int(valid.sum()), len(fit_cache), rank_fits


def metrics(y, pred, cutoff):
    guesses = pred > cutoff
    tn, fp, fn, tp = confusion_matrix(y, guesses, labels=[0, 1]).ravel()
    return dict(ap=float(average_precision_score(y, pred)), mcc=float(matthews_corrcoef(y, guesses)),
                f1=float(f1_score(y, guesses, zero_division=0)),
                tn=int(tn), tp=int(tp), fn=int(fn), fp=int(fp))


def complexity(case):
    cfg = case['params']
    return (case['k'], cfg.get('C', 0), cfg.get('max_leaf_nodes', 0), cfg.get('n_estimators', 0),
            -cfg.get('min_samples_leaf', 0), case['index'])


def freeze():
    blocks = [joblib.load(OUTPUT / f'fold_{i:02d}.joblib') for i in range(50)]
    ap_tr = np.stack([z['ap_train'] for z in blocks])
    ap_va = np.stack([z['ap_dev'] for z in blocks])
    single = np.stack([z['single_ap'] for z in blocks])
    qualities = np.stack([z['single_quality'] for z in blocks])
    choices = np.stack([z['choices'] for z in blocks])
    base = np.array([z['prevalence'] for z in blocks])
    valid = np.isfinite(ap_tr).all(0) & np.isfinite(ap_va).all(0)
    dev, train, gap = ap_va.mean(0), ap_tr.mean(0), (ap_tr - ap_va).mean(0)
    population = CONTEXT['population']
    evaluation = CONTEXT['evaluation']
    a, b, eligible, imputer, lower, upper = prepare(population, evaluation)
    corr = correlations(a)
    results, fits = {}, {}
    scalers = {s: scaler(s, len(a)).fit(a) for s in SCALES}
    models_dir = OUTPUT / 'models'
    if not evaluation:
        models_dir.mkdir(exist_ok=True)
    vote_profiles = {'double_AP_weighted': (.20, .10), 'equal_votes': (0, 0), 'single_AP_only': (.20, 0)}
    for policy in PLAN['selection_policies']:
        pid = policy['name']
        alpha, beta = vote_profiles[policy['vote_profile']]
        g = dev - policy['lambda'] * (np.array([c['k'] for c in CASES]) - 5) / 8
        g -= policy['gamma'] * np.maximum(0, gap - policy['delta'])
        family_winners = {}
        for family in MODELS:
            if pid in ('equal_votes', 'single_AP_only'):
                primary = results['primary']['families'].get(family)
                candidates = [primary['candidate_index']] if primary else []
            else:
                candidates = sorted((c['index'] for c in CASES if c['family'] == family and valid[c['index']]),
                                    key=lambda i: (-g[i], complexity(CASES[i])))
            for i in candidates:
                case = CASES[i]
                si = SCALES.index(case['scale'])
                pc = np.clip((ap_va[:, i] - base) / (1 - base), 0, 1)
                votes = np.zeros(len(FEATURES))
                counts = np.zeros(len(FEATURES), dtype=int)
                for f, cols in enumerate(choices[:, i, :case['k']]):
                    assert (cols >= 0).all()
                    votes[cols] += (1 + alpha * qualities[f, si, cols]) * (1 + beta * pc[f])
                    counts[cols] += 1
                mean_ap = single[:, si, :].mean(0)
                order = sorted(range(len(FEATURES)), key=lambda j: (-round(votes[j], 12), -counts[j], -mean_ap[j], FEATURES[j]))
                cols = select(order, eligible & (counts > 0), corr, case['r'], case['k'])
                if len(cols) == case['k']:
                    break
            else:
                if pid not in ('equal_votes', 'single_AP_only'):
                    raise ValueError(f'No viable {family} candidate in {CONTEXT["name"]} {pid}')
                continue
            trf = scalers[case['scale']]
            key = (i, tuple(cols))
            cutoff = 0.0 if family == 'linear_svm' else 0.5
            if key not in fits:
                aa = trf.transform(a)[:, cols]
                model = fit_checked(build_model(case, 20261122), aa, Y[population])
                model_path = None
                if evaluation:
                    ss = scores(model, trf.transform(b)[:, cols])
                    out_ap = metrics(Y[evaluation], ss, cutoff)
                    out_preds = [dict(id=str(IDS[idx]), label=int(Y[idx]), score=float(value), predicted=int(value > cutoff))
                                 for idx, value in zip(evaluation, ss)]
                else:
                    out_ap, out_preds = None, []
                    path = models_dir / f'model_{len(fits):03d}.joblib'
                    write_cache(path, dict(model=model, imputer=imputer, lower=lower, upper=upper, scaler=trf,
                                          selected=cols, feature_schema=FEATURES, cutoff=cutoff, case=case))
                    model_path = dict(file=str(path.relative_to(OUTPUT)), sha256=sha(path))
                coefficients = model.coef_[0].tolist() if hasattr(model, 'coef_') else model.feature_importances_.tolist()
                fits[key] = dict(outer=out_ap, predictions=out_preds, model=model_path,
                                 training=metrics(Y[population], scores(model, aa), cutoff), effects=coefficients)
            fitted = fits[key]
            family_winners[family] = dict(candidate_index=i, case=case, g=float(g[i]), development_ap=float(dev[i]),
                development_train_ap=float(train[i]), mean_gap=float(gap[i]),
                complexity_penalty=float(policy['lambda'] * (case['k']-5) / 8),
                gap_penalty=float(policy['gamma'] * max(0., gap[i] - policy['delta'])),
                features=[dict(id=FEATURES[j], count=int(counts[j]), weighted_votes=float(votes[j]),
                               mean_single_ap=float(mean_ap[j]), effect=float(effect))
                          for j, effect in zip(cols, fitted['effects'])],
                fold_development_ap=ap_va[:, i].tolist(), fold_train_ap=ap_tr[:, i].tolist(), **fitted)
        winner = min(family_winners, key=lambda f: (-family_winners[f]['g'],
                     complexity(family_winners[f]['case']))) if family_winners else None
        results[pid] = dict(policy=policy, winner=winner, families=family_winners)
    rows = []
    for i, case in enumerate(CASES):
        rows.append({**case, 'valid_all_folds': bool(valid[i]), 'development_ap': float(dev[i]) if valid[i] else None,
                     'train_ap': float(train[i]) if valid[i] else None, 'gap': float(gap[i]) if valid[i] else None})
    write_json(OUTPUT / 'all_candidates.json', rows)
    write_json(OUTPUT / 'results.json', dict(context=CONTEXT['name'], cohort=CONTEXT['cohort'],
        sklearn=sklearn.__version__, evaluation_ids=IDS[evaluation].tolist(), train_count=len(population),
        valid_candidates=int(valid.sum()), planned_candidate_slots=50*len(CASES),
        unique_development_fits=sum(b['candidate_fits'] for b in blocks), unique_consensus_fits=len(fits),
        single_feature_fits=sum(b['single_fits'] for b in blocks), policies=results))


def run(index, workers, smoke=False, cpu=False):
    setup(index)
    preflight()
    torch = None
    if not cpu:
        import torch as torch_module
        torch = torch_module
        if not torch.cuda.is_available():
            raise RuntimeError('CUDA is unavailable in this GPU allocation')
        torch.set_num_threads(1)
        print(f'GPU {torch.cuda.get_device_name()}', flush=True)
    print(f'{CONTEXT["name"]} seed-locked plan validated; workers={workers}', flush=True)
    verify_ap(torch)
    t = time.monotonic()
    if smoke:
        _, blocks, nfits = prep_fold(0)
        aps, q = rank_results(blocks, torch)
        original = OUTPUT
        globals()['OUTPUT'] = original / 'smoke'
        OUTPUT.mkdir(exist_ok=True)
        row = evaluate_fold(0, aps, q, nfits)
        assert row[1] > 0
        print('SMOKE_PASSED', row, round(time.monotonic()-t, 1), flush=True)
        return
    pending = [f for f in range(50) if not (OUTPUT / f'fold_{f:02d}.joblib').exists()]
    done_count = 50 - len(pending)
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
                             initializer=setup, initargs=(index,)) as pool:
        jobs = {}
        todo = iter(pending)
        for _ in range(min(workers, len(pending))):
            jobs[pool.submit(prep_fold, next(todo))] = 'prep'
        while jobs:
            done, _ = wait(jobs, return_when=FIRST_COMPLETED)
            for task in done:
                stage = jobs.pop(task)
                if stage == 'prep':
                    fold, blocks, rank_fits = task.result()
                    aps, q = rank_results(blocks, torch)
                    jobs[pool.submit(evaluate_fold, fold, aps, q, rank_fits)] = 'evaluate'
                else:
                    row = task.result()
                    done_count += 1
                    print('FOLD', CONTEXT['name'], str(done_count)+'/50', row,
                          'seconds', round(time.monotonic()-t, 1), flush=True)
                    fold = next(todo, None)
                    if fold is not None:
                        jobs[pool.submit(prep_fold, fold)] = 'prep'
    freeze()
    print('COMPLETED', CONTEXT['name'], round(time.monotonic()-t, 1), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('context', type=int)
    parser.add_argument('--workers', type=int, default=16)
    parser.add_argument('--cpu', action='store_true')
    parser.add_argument('--smoke', action='store_true')
    args = parser.parse_args()
    run(args.context, args.workers, args.smoke, args.cpu)
