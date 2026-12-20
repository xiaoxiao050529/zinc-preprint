"""Audit a fresh full-only run, freeze recommendations, then score SED25."""
import os
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[name]='1'
from pathlib import Path
import csv,json,hashlib,math,datetime
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import joblib
from scipy.stats import rankdata,spearmanr,pearsonr
from sklearn.metrics import average_precision_score,confusion_matrix,matthews_corrcoef,f1_score
import run_nested_training as r

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'report';DATA=OUT/'data'
FAMILIES=['logistic_l2','linear_svm','random_forest','gradient_boosting']
FAMILY_NAMES=dict(logistic_l2='L2逻辑回归',linear_svm='线性SVM',random_forest='随机森林',gradient_boosting='梯度提升树')
SCALE_NAMES=dict(standard='标准化',robust='稳健标准化',quantile_uniform='均匀分位变换',quantile_normal='正态分位变换')
SHEETS=[];VERIFICATION={};MODELS=[]

def load(p):return json.loads(Path(p).read_text('utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not math.isfinite(x):return None
    return x
def write(p,x):Path(p).write_text(json.dumps(clean(x),ensure_ascii=False,allow_nan=False),'utf-8')
def add(name,title,subtitle,headers,rows,**opts):
    file=f'{len(SHEETS):02d}.json';write(DATA/file,dict(headers=headers,rows=rows))
    SHEETS.append(dict(name=name,title=title,subtitle=subtitle,file='data/'+file,rows=len(rows),columns=len(headers),**opts))
def readcsv(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def independent_ap(y,scores):
    pairs=sorted(zip(scores,y),key=lambda x:-float(x[0]));positives=int(sum(y));total=0;ans=0.;i=0
    while i<len(pairs):
        e=i+1
        while e<len(pairs) and pairs[e][0]==pairs[i][0]:e+=1
        pos=sum(int(z[1]) for z in pairs[i:e]);total+=pos;ans+=pos/positives*total/e;i=e
    return ans
def metrics(y,scores,cutoff):
    y=np.asarray(y,dtype=int);scores=np.asarray(scores);pred=(scores>cutoff).astype(int)
    tn,fp,fn,tp=confusion_matrix(y,pred,labels=[0,1]).ravel()
    ap=float(average_precision_score(y,scores));assert abs(ap-independent_ap(y,scores))<1e-12
    return dict(ap=ap,mcc=float(matthews_corrcoef(y,pred)),f1=float(f1_score(y,pred,zero_division=0)),tn=int(tn),tp=int(tp),fn=int(fn),fp=int(fp),n=len(y),positive=int(y.sum()),negative=int(len(y)-y.sum()))
def infer(a,x):
    filled=a['imputer'].transform(x);clipped=np.clip(filled,a['lower'],a['upper']);scaled=a['scaler'].transform(clipped)[:,a['selected']]
    return r.scores(a['model'],scaled),filled,clipped,scaled
def outcome(label,pred):return 'TP' if label and pred else 'FN' if label else 'FP' if pred else 'TN'
def case_id(n,i):return f'{n}_c{i:04d}'
def delta(new,old):
    return new-old if old is not None and np.isfinite(new) else None

def audit_fold(item):
    n,fi=item;p=ROOT/'run'/f'{n}_full'/f'fold_{fi:02d}.joblib';a=joblib.load(p)
    raw=readcsv(ROOT/f'train_{n}.csv');task=r.SPLITS['contexts'][0 if n==52 else 1]['development'][fi]
    valid=np.isfinite(a['predictions']).all(0)&np.isfinite(a['training_predictions']).all(0)
    err=0.;checked=0
    for inds,key,expected in [(task['train'],'training_predictions','ap_train'),(task['validation'],'predictions','ap_dev')]:
        y=np.asarray([int(raw[i]['Activity']) for i in inds]);s=a[key][:,valid]
        actual=average_precision_score(np.broadcast_to(y[:,None],s.shape),s,average=None)
        err=max(err,float(np.max(np.abs(actual-a[expected][valid]))));checked+=len(actual)
    assert err<1e-12
    prep=a['preprocessing_audit']
    assert prep['train_indices']==task['train'] and prep['validation_indices']==task['validation']
    x=np.array([[float(raw[i][f]) for f in r.FEATURES] for i in task['train']])
    mu,sigma=x.mean(0),x.std(0)
    assert not prep['imputer_methods']
    assert a['single_ap'].shape==a['single_quality'].shape==(len(r.SCALES),118)
    np.testing.assert_array_equal(prep['fill'],np.median(x,axis=0))
    np.testing.assert_allclose(prep['lower'],mu-3*sigma,rtol=0,atol=1e-12)
    np.testing.assert_allclose(prep['upper'],mu+3*sigma,rtol=0,atol=1e-12)
    for case in r.CASES:
        if valid[case['index']]:
            cols=a['choices'][case['index'],:case['k']]
            assert len(set(cols))==case['k'] and (cols>=0).all() and (cols<118).all()
            assert prep['eligible'][cols].all()
    assert not {raw[i]['Split_Group'] for i in task['train']} & {raw[i]['Split_Group'] for i in task['validation']}
    return dict(cohort=n,fold=fi+1,checked=checked,max_ap_error=err,mtime=p.stat().st_mtime)

def consensus(case,folds,va,base,eligible,corr):
    si=r.SCALES.index(case['scale']);counts=np.zeros(len(r.FEATURES),int);votes=np.zeros(len(r.FEATURES))
    for fi,z in enumerate(folds):
        cols=z['choices'][case['index'],:case['k']];assert (cols>=0).all()
        p=z['prevalence'];q=np.clip((va[fi,case['index']]-p)/(1-p),0,1)
        counts[cols]+=1;votes[cols]+=(1+.2*z['single_quality'][si,cols])*(1+.1*q)
    single=np.stack([z['single_ap'][si] for z in folds]).mean(0)
    order=sorted(range(len(r.FEATURES)),key=lambda j:(-round(votes[j],12),-counts[j],-single[j],r.FEATURES[j]))
    picked=r.select(order,eligible&(counts>0),corr,case['r'],case['k'])
    return (picked,counts,votes,single) if len(picked)==case['k'] else None

def main():
    OUT.mkdir(exist_ok=True);DATA.mkdir(exist_ok=True)
    assert len(r.SPLITS['contexts'])==2 and all(not c['evaluation'] for c in r.SPLITS['contexts'])
    assert len(list((ROOT/'run').glob('*_full/fold_*.joblib')))==100
    assert not [p for p in (ROOT/'run').iterdir() if not p.name.endswith('_full')]
    for n in [52,103]:assert (ROOT/'run'/f'{n}_full/results.json').exists()
    print('AUDIT_START 100 verified 118-feature development fold files',flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:checks=list(pool.map(audit_fold,[(n,f) for n in [52,103] for f in range(50)]))
    VERIFICATION.update(independent_candidate_ap_checks=sum(q['checked'] for q in checks),max_candidate_ap_error=max(q['max_ap_error'] for q in checks),reused_development_folds=100,new_development_folds=0,outer_contexts=0)
    assert len(checks)==100 and all(q['checked']>0 for q in checks)
    print('AUDIT_CANDIDATE_AP_COMPLETE',VERIFICATION,flush=True)
    oldfull=load(ROOT/'previous_full_results.json');oldj=load(ROOT/'previous_jstar.json');oldtest=load(ROOT/'previous_test_results.json')
    oldrows={(a['cohort'],a['index']):a for a in oldj['all_rows']}
    datasets={};contexts={};all_candidates=[];candidate_compare=[];policy_rows=[];policy_records=[]
    ap_matrices=[];inner_rows=[];split_rows=[];pre_rows=[];selection_records=[]
    for context_index,n in enumerate([52,103]):
        r.setup(context_index);r.preflight();ctx=r.CONTEXT;raw=readcsv(ROOT/f'train_{n}.csv');datasets[n]=raw
        records=load(r.OUTPUT/'results.json');assert records['train_count']==n and not records['evaluation_ids']
        folds=[joblib.load(r.OUTPUT/f'fold_{f:02d}.joblib') for f in range(50)]
        train=np.stack([z['ap_train'] for z in folds]);va=np.stack([z['ap_dev'] for z in folds]);valid=np.isfinite(train).all(0)&np.isfinite(va).all(0)
        dev=va.mean(0);tr=train.mean(0);gap=(train-va).mean(0);sd=va.reshape(10,5,-1).mean(1).std(0,ddof=1)
        terms=r.PLAN['posthoc_Jstar']
        ks=np.array([c['k'] for c in r.CASES]);kp=terms['lambda_k']*(ks-5)/8
        gp=terms['gamma']*np.maximum(0,gap-terms['gap_tolerance']);G=dev-kp-gp
        sp=terms['eta']*np.maximum(0,sd-terms['sd_tolerance']);J=G-sp
        order=sorted(np.flatnonzero(valid),key=lambda i:(-J[i],r.complexity(r.CASES[i])));rank={int(j):k+1 for k,j in enumerate(order)}
        primary=records['policies']['primary'];artifact=joblib.load(r.OUTPUT/primary['families']['logistic_l2']['model']['file'])
        base=np.clip(artifact['imputer'].transform(r.X),artifact['lower'],artifact['upper']);eligible=np.isfinite(r.X).any(0)&(np.ptp(base,axis=0)>1e-12);corr=r.correlations(base)
        family_rank={}
        for family in FAMILIES:
            family_order=[i for i in order if r.CASES[i]['family']==family]
            family_rank.update({int(i):j+1 for j,i in enumerate(family_order)})
            chosen=None
            for i in family_order:
                c=consensus(r.CASES[i],folds,va,base,eligible,corr)
                if c is not None:chosen=(int(i),c);break
            assert chosen is not None
            i,(cols,counts,votes,single)=chosen;case=r.CASES[i]
            scaler=r.scaler(case['scale'],n).fit(base)
            model=r.fit_checked(r.build_model(case,20261122),scaler.transform(base)[:,cols],r.Y)
            a=dict(model=model,imputer=artifact['imputer'],lower=artifact['lower'],upper=artifact['upper'],scaler=scaler,selected=cols,feature_schema=r.FEATURES,cutoff=0. if family=='linear_svm' else .5,case=case)
            modelpath=r.OUTPUT/'models_jstar'/f'{family}.joblib';modelpath.parent.mkdir(exist_ok=True);r.write_cache(modelpath,a)
            assert [a['feature_schema'][j] for j in a['selected']]==[r.FEATURES[j] for j in cols]
            assert a['model'].classes_.tolist()==[0,1]
            beta=a['model'].coef_[0] if hasattr(a['model'],'coef_') else a['model'].feature_importances_
            model=dict(key=f'{n}_{family}',cohort=n,family=family,case=case,candidate_id=case_id(n,i),recommended=False,
                dev_ap=float(dev[i]),dev_train_ap=float(tr[i]),gap=float(gap[i]),repeat_sd=float(sd[i]),k_penalty=float(kp[i]),gap_penalty=float(gp[i]),g=float(G[i]),sd_penalty=float(sp[i]),jstar=float(J[i]),
                features=[dict(id=r.FEATURES[j],position=k+1,count=int(counts[j]),weighted_votes=float(votes[j]),mean_single_ap=float(single[j]),weight=float(b)) for k,(j,b) in enumerate(zip(cols,beta))],
                model_path=modelpath.relative_to(ROOT).as_posix(),model_sha256=sha(modelpath),cutoff=float(a['cutoff']),weight_kind='β' if hasattr(a['model'],'coef_') else 'MDI',scaler=SCALE_NAMES[case['scale']])
            MODELS.append(model)
        winner=min([m for m in MODELS if m['cohort']==n],key=lambda m:(-m['jstar'],r.complexity(m['case'])));winner['recommended']=True
        for policy,pr in records['policies'].items():
            for family,q in pr['families'].items():
                assert abs(q['g']-(q['development_ap']-pr['policy']['lambda']*(q['case']['k']-5)/8-pr['policy']['gamma']*max(0,q['mean_gap']-pr['policy']['delta'])))<1e-12
                policy_records.append(dict(cohort=n,policy=policy,record=q,recommended=family==pr['winner']))
        for i,case in enumerate(r.CASES):
            o=oldrows.get((n,i));cid=case_id(n,i)
            all_candidates.append([n,cid,FAMILY_NAMES[case['family']],case['k'],SCALE_NAMES[case['scale']],case['r'],json.dumps(case['params'],ensure_ascii=False),int(valid[i]),dev[i],tr[i],gap[i],sd[i],kp[i],gp[i],G[i],sp[i],J[i],rank.get(i),family_rank.get(i)])
            candidate_compare.append([n,cid,FAMILY_NAMES[case['family']],o['ap'] if o else None,dev[i],delta(dev[i],o['ap']) if o else None,o['g'] if o else None,G[i],delta(G[i],o['g']) if o else None,o['jstar'] if o else None,J[i],delta(J[i],o['jstar']) if o else None])
        labels=[f'R{rep+1:02d}F{fold+1}' for rep in range(10) for fold in range(5)]
        for role,array in [('训练',train),('验证',va)]:
            ap_matrices.append((f'{n}候选{role}AP',[['配置ID',*labels],[[case_id(n,i),*array[:,i].tolist()] for i in range(len(r.CASES))]]))
        for fi,(task,z) in enumerate(zip(ctx['development'],folds)):
            rep=task['repeat']+1;fold=task['fold']+1
            for role,inds in [('训练',task['train']),('验证',task['validation'])]:
                split_rows.extend([n,'中层',rep,fold,0,task['seed'],raw[j]['Representative'],raw[j]['Split_Group'],int(raw[j]['Activity']),role] for j in inds)
            for inner_index,(aa,bb) in enumerate(task['inner'],1):
                for role,inds in [('训练',aa),('验证',bb)]:split_rows.extend([n,'内层',rep,fold,inner_index,task['seed']+11*task['fold']+9001,raw[j]['Representative'],raw[j]['Split_Group'],int(raw[j]['Activity']),role] for j in inds)
            au=z['preprocessing_audit']
            for j,f in enumerate(r.FEATURES):
                obs=sum(bool(raw[k][f]) for k in task['train'])
                pre_rows.append([n,rep,fold,f,len(task['train']),obs,len(task['train'])-obs,float(au['fill'][j]),float(au['lower'][j]),float(au['upper'][j]),int(au['eligible'][j]),au['imputer_methods'].get(f,'无需预测补位')])
                for si,scale in enumerate(r.SCALES):inner_rows.append([n,rep,fold,SCALE_NAMES[scale],f,float(z['single_ap'][si,j]),float(z['single_quality'][si,j]),int(au['eligible'][j])])
        contexts[n]=dict(raw=raw,folds=folds,context=ctx,records=records,train=train,va=va)
    # Model and list freeze precedes loading historical test data.
    freeze=dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),models=[{k:m[k] for k in ['key','model_path','model_sha256','candidate_id','features']} for m in MODELS],policy_models=[dict(cohort=q['cohort'],policy=q['policy'],model=q['record']['model']) for q in policy_records],test_loaded=False)
    write(ROOT/'selection_freeze.json',freeze)
    print('ALL_MODELS_FROZEN',len(MODELS),flush=True)
    if '--freeze-only' in __import__('sys').argv:
        return
    test=readcsv(ROOT/'test25_observed.csv');assert len(test)==25 and [a['SED'] for a in test]==[f'SED-{i}' for i in range(25)]
    ty=np.array([int(a['Activity']) for a in test]);assert ty.sum()==8
    tx=np.array([[float(a[f]) for f in r.FEATURES] for a in test])
    assert np.isfinite(tx).all() and tx.shape == (25,118)
    assert not {q['Representative'] for q in test}&{q['Representative'] for q in datasets[103]}
    model_performance=[];test_pred=[];full_pred=[];cv_train=[];cv_valid=[];cv_folds=[];repeats=[];model_inputs=[];feature_rows=[];compare_models=[];model_audit=[];full_preprocessing=[]
    summary=[];old_test={(q['cohort'],q['family']):q for q in oldtest['results']}
    for m in MODELS:
        n=m['cohort'];raw=datasets[n];x=np.array([[float(a[f]) if a[f] else np.nan for f in r.FEATURES] for a in raw]);y=np.array([int(a['Activity']) for a in raw]);a=joblib.load(ROOT/m['model_path']);digest=sha(ROOT/m['model_path'])
        ts,tf,tc,tz=infer(a,tx);scores,filled,clipped,scaled=infer(a,x)
        m['test']=metrics(ty,ts,m['cutoff']);m['training']=metrics(y,scores,m['cutoff'])
        m['intercept']=float(a['model'].intercept_[0]) if hasattr(a['model'],'intercept_') else None
        m['positive_class']=int(a['model'].classes_[1]);m['model_parameters']=a['model'].get_params();m['scaler_parameters']=a['scaler'].get_params()
        m['fit_iterations']=clean(a['model'].n_iter_) if hasattr(a['model'],'n_iter_') else None
        model_audit.append([m['key'],n,FAMILY_NAMES[m['family']],m['positive_class'],m['intercept'],json.dumps(m['fit_iterations']),json.dumps(m['model_parameters'],ensure_ascii=False),json.dumps(m['scaler_parameters'],ensure_ascii=False),len(a['imputer'].fit_groups_),a['imputer'].fit_row_count_,m['model_path'],m['model_sha256']])
        for j,f in enumerate(r.FEATURES):
            validation=a['imputer'].validation_.get(j,{})
            full_preprocessing.append([m['key'],n,f,sum(bool(row[f]) for row in raw),float(a['imputer'].fill_[j]),float(a['lower'][j]),float(a['upper'][j]),a['imputer'].methods_.get(j,'无需预测补位'),json.dumps(validation),int(j in a['selected'])])
        m['test_missing_selected']=int((~np.isfinite(tx[:,a['selected']])).sum())
        for phase,ids,ys,ss,source,ff,cc,zz in [('训练',raw,y,scores,x,filled,clipped,scaled),('SED25',test,ty,ts,tx,tf,tc,tz)]:
            perf=m['training'] if phase=='训练' else m['test']
            model_performance.append([m['key'],n,FAMILY_NAMES[m['family']],phase,perf['n'],perf['positive'],perf['negative'],m['cutoff'],perf['ap'],perf['mcc'],perf['f1'],perf['tn'],perf['tp'],perf['fn'],perf['fp']])
            for j,(row,yy,score) in enumerate(zip(ids,ys,ss)):
                pred=int(score>m['cutoff']);display=row.get('SED',row['Representative'])
                line=[m['key'],n,FAMILY_NAMES[m['family']],display,row['Representative'],int(yy),float(score),m['cutoff'],pred,outcome(int(yy),pred)]
                (full_pred if phase=='训练' else test_pred).append(line)
                for k,col in enumerate(a['selected']):model_inputs.append([m['key'],phase,display,row['Representative'],r.FEATURES[col],None if not np.isfinite(source[j,col]) else float(source[j,col]),float(ff[j,col]),float(cc[j,col]),float(zz[j,k]),int(not np.isfinite(source[j,col]))])
        folds=contexts[n]['folds'];ctx=contexts[n]['context'];cid=m['case']['index'];cut=m['cutoff'];foldval=[];foldtrain=[]
        repeat_preds={q:[] for q in range(1,11)}
        for fi,(task,z) in enumerate(zip(ctx['development'],folds)):
            rep=task['repeat']+1;fold=task['fold']+1;parts=[]
            for phase,inds,key,target in [('训练',task['train'],'training_predictions',cv_train),('验证',task['validation'],'predictions',cv_valid)]:
                yy=np.array([int(raw[j]['Activity']) for j in inds]);ss=z[key][:,cid];perf=metrics(yy,ss,cut);parts.append(perf)
                assert abs(perf['ap']-z['ap_train' if phase=='训练' else 'ap_dev'][cid])<1e-12
                for j,label,score in zip(inds,yy,ss):
                    pred=int(score>cut);target.append([m['key'],n,FAMILY_NAMES[m['family']],rep,fold,raw[j]['Representative'],raw[j]['Split_Group'],int(label),float(score),cut,pred,outcome(int(label),pred)])
                    if phase=='验证':repeat_preds[rep].append((int(label),float(score)))
            tr,va=parts;foldval.append(va['ap']);foldtrain.append(tr['ap'])
            chosen=z['choices'][cid,:m['case']['k']];feature_list='; '.join(r.FEATURES[j] for j in chosen)
            cv_folds.append([m['key'],n,FAMILY_NAMES[m['family']],rep,fold,tr['n'],va['n'],tr['ap'],va['ap'],tr['ap']-va['ap'],tr['tn'],tr['tp'],tr['fn'],tr['fp'],tr['mcc'],tr['f1'],va['tn'],va['tp'],va['fn'],va['fp'],va['mcc'],va['f1'],feature_list])
        assert abs(np.mean(foldval)-m['dev_ap'])<1e-12 and abs(np.mean(foldtrain)-m['dev_train_ap'])<1e-12
        for rep in range(1,11):
            pred=repeat_preds[rep];assert len(pred)==n
            met=metrics([v[0] for v in pred],[v[1] for v in pred],cut);aps=np.array(foldval[(rep-1)*5:rep*5]);atr=np.array(foldtrain[(rep-1)*5:rep*5])
            repeats.append([m['key'],n,FAMILY_NAMES[m['family']],rep,20261119+31*(rep-1),float(aps.mean()),float(atr.mean()),float((atr-aps).mean()),met['ap'],met['mcc'],met['f1'],met['tn'],met['tp'],met['fn'],met['fp'],met['n']])
        for q in m['features']:feature_rows.append([m['key'],n,FAMILY_NAMES[m['family']],q['position'],q['id'],q['count'],q['count']/50,q['weighted_votes'],q['mean_single_ap'],q['weight'],m['weight_kind']])
        prev=oldfull[str(n)]['policies']['primary']['families'][m['family']];ot=old_test[n,m['family']]
        same_config=m['case']==prev['case'];same_features=[f['id'] for f in m['features']]==[f['id'] for f in prev['features']]
        oldpred={q['id']:q['score'] for q in ot['predictions']};delta_scores=max(abs(float(s)-oldpred[row['Representative']]) for s,row in zip(ts,test))
        weight_delta=max(abs(q['weight']-f['effect']) for q,f in zip(m['features'],prev['features'])) if same_features else None
        compare_models.append([m['key'],n,FAMILY_NAMES[m['family']],int(same_config),int(same_features),prev['development_ap'],m['dev_ap'],m['dev_ap']-prev['development_ap'],prev['g'],m['g'],m['g']-prev['g'],ot['metrics']['ap'],m['test']['ap'],m['test']['ap']-ot['metrics']['ap'],weight_delta,delta_scores,prev['model']['sha256'],m['model_sha256'],int(prev['model']['sha256']==m['model_sha256'])])
        summary.append([m['key'],n,FAMILY_NAMES[m['family']],int(m['recommended']),m['case']['k'],m['scaler'],m['case']['r'],json.dumps(m['case']['params']),m['dev_ap'],m['repeat_sd'],m['dev_train_ap'],m['gap'],m['k_penalty'],m['gap_penalty'],m['g'],m['sd_penalty'],m['jstar'],m['training']['ap'],m['test']['ap'],m['test']['mcc'],m['test']['f1'],m['test']['tn'],m['test']['tp'],m['test']['fn'],m['test']['fp'],m['model_sha256']])
        assert sha(ROOT/m['model_path'])==digest
    # All nine G/voting sensitivity policies are retained and scored only after freezing.
    test_cache={}
    for q in policy_records:
        n=q['cohort'];rec=q['record'];p=ROOT/'run'/f'{n}_full'/rec['model']['file'];key=sha(p)
        if key not in test_cache:
            a=joblib.load(p);ss,*_=infer(a,tx);test_cache[key]=metrics(ty,ss,a['cutoff'])
        met=test_cache[key]
        policy_rows.append([n,q['policy'],FAMILY_NAMES[rec['case']['family']],int(q['recommended']),rec['case']['k'],SCALE_NAMES[rec['case']['scale']],rec['case']['r'],json.dumps(rec['case']['params']),rec['development_ap'],rec['development_train_ap'],rec['mean_gap'],rec['g'],met['ap'],met['mcc'],met['f1'],met['tn'],met['tp'],met['fn'],met['fp']])
    add('推荐结果','118 项同口径结构特征与新版 J* 选模','依据两组 118 项候选的 10×5 个开发折，使用 0.03、0.30、0.30 重新选模。SED25 在模型冻结后评分。',['模型ID','训练集','算法','组选中','特征数','变换','|r|阈值','模型参数','开发平均AP','重复SD','平均训练AP','开发GAP','k扣分','GAP扣分','G','SD扣分','J*','最终训练AP','SED25 AP','测试MCC','测试F1','测试TN','测试TP','测试FN','测试FP','模型SHA256'],summary,role='summary')
    add('训练与测试表现','最终模型：训练与测试表现','训练行为全量拟合后的训练内成绩；SED25为冻结模型的历史测试。',['模型ID','训练集','算法','数据集','n','阳性数','阴性数','阈值','AP','MCC','F1','TN','TP','FN','FP'],model_performance,role='performance')
    add('十次重复','开发交叉验证：十次重复','每次重复均由5个中层折组成；每个样本在每次重复中验证一次。',['模型ID','训练集','算法','重复','种子','五折平均AP','五折平均训练AP','平均GAP','本次合并预测AP','MCC','F1','TN','TP','FN','FP','n'],repeats)
    add('开发逐折','开发交叉验证：50折明细','开发折沿用同一轮 118 项拟合结果。逐折 AP 已从保存的预测独立复算。',['模型ID','训练集','算法','重复','折','训练n','验证n','训练AP','验证AP','GAP','训练TN','训练TP','训练FN','训练FP','训练MCC','训练F1','验证TN','验证TP','验证FN','验证FP','验证MCC','验证F1','折内特征ID'],cv_folds)
    predheads=['模型ID','训练集','算法','重复','折','样本ID','Split_Group','真实活性','预测分数','阈值','预测类别','分类结果']
    add('开发验证逐例','开发验证：逐例预测','同一样本在10次重复中各有一次验证预测。不是新增外层评估。',predheads,cv_valid)
    add('开发训练逐例','开发训练：逐例预测','各中层模型对自身训练部分的预测；供训练AP和混淆矩阵复算。',predheads,cv_train)
    finalheads=['模型ID','训练集','算法','显示编号','原始ID','真实活性','预测分数','阈值','预测类别','分类结果']
    add('全量训练逐例','最终模型：全量训练逐例预测','模型在当前全部52或103例上拟合后得到的训练内预测。',finalheads,full_pred)
    add('SED25逐例','最终模型：SED25逐例预测','固定SED编号；8阳性17阴性；全部推荐模型冻结后载入测试输入并评分。',finalheads,test_pred)
    add('最终特征','最终特征及入选票数','加权票数不等于百分比；线性模型β有符号，树MDI无符号。',['模型ID','训练集','算法','名单顺序','特征ID','50次入选数','入选率','加权票数','平均单特征AP','模型权重','权重类型'],feature_rows)
    all_candidates.sort(key=lambda x:(x[0],x[17] if x[17] is not None else 99999))
    add('候选排名','全部2880套候选配置','52与103各1440套，分别按J*降序；G、J*和全部50折训练/验证AP均保留。',['训练集','配置ID','算法','k','变换','|r|阈值','参数','50折均有效','开发平均AP','平均训练AP','GAP','重复SD','k扣分','GAP扣分','G','SD扣分','J*','组内J*排名','算法内J*排名'],all_candidates,role='candidates')
    for name,(headers,rows) in ap_matrices:add(name,name,'每行为一套候选配置；50列依次为10次重复×5折的原始AP。',headers,rows,role='ap_matrix')
    add('内层单特征评分','内层单特征三折均分','评分器为L2 LR C=0.05；末列标记该特征在对应中层训练部分是否可用。',['训练集','中层重复','中层折','变换','特征ID','三折平均AP','校正质量q','中层可用'],inner_rows)
    add('划分记录','分组划分：中层与内层','沿用之前全量场景的相同种子与划分；同组不跨训练和验证。',['训练集','层级','重复','中层折','内层折','种子','样本ID','Split_Group','活性','角色'],split_rows)
    add('预处理记录','中层训练部分的预处理参数','参数仅在对应训练部分估计。118 项均有原始数值，统计中位数供核查。',['训练集','重复','折','特征ID','训练n','观测数','缺失数','训练中位数','截断下界','截断上界','可用','补位方法'],pre_rows)
    add('最终模型输入','最终模型使用的特征数值','保留原始值、截断值和缩放值。兼容列“补位后”与原始值逐格一致。',['模型ID','数据集','显示编号','原始ID','特征ID','原始值','补位后','截断后','缩放后','原本缺失'],model_inputs)
    add('最终模型核查','本次最终模型参数与收敛信息','正类、截距、实际拟合参数、迭代数及预处理拟合行数直接读取新保存的模型。',['模型ID','训练集','算法','正类','截距','拟合迭代数','实际模型参数','变换参数','补位拟合组数','补位拟合行数','模型文件','SHA256'],model_audit)
    add('全量预处理参数','最终模型：118项预处理参数','全量训练集的中位数和截断边界。118 项均为原始数值，补位方法及MAE列保留供格式对照。',['模型ID','训练集','特征ID','观测n','训练中位数','截断下界','截断上界','补位方法','补位验证MAE','进入最终模型'],full_preprocessing)
    add('评分规则对照','九种G与投票规则对照','以既有九项规则作 G 敏感性对照。推荐模型由新版 J* 确定。',['训练集','规则','算法','规则内组选中','k','变换','|r|阈值','参数','开发AP','平均训练AP','GAP','G','SED25 AP','测试MCC','测试F1','TN','TP','FN','FP'],policy_rows)
    add('模型复现对比','新旧全量模型对比','在同一批 118 项开发折上，对比 0.04/0.40/0.40 与 0.03/0.30/0.30 下各算法的代表模型。',['模型ID','训练集','算法','配置一致','名单一致','旧开发AP','新开发AP','开发AP差','旧G','新G','G差','旧测试AP','新测试AP','测试AP差','权重最大差','测试分数最大差','旧SHA256','新SHA256','哈希一致'],compare_models,role='comparison')
    add('候选复现对比','全部候选配置的新旧比较','以同一批 118 项开发折为基础，逐配置比较两套系数计算得到的 G 和 J*。',['训练集','配置ID','算法','旧开发AP','新开发AP','开发AP差','旧G','新G','G差','旧J*','新J*','J*差'],candidate_compare)
    # Preserve all 142 registered fields in the original training files; the model schema uses 136.
    for n in [52,103]:
        raw=datasets[n];headers=list(raw[0]);rows=[]
        for row in raw:rows.append([row[h] if h in ['Representative','Split_Group'] else int(row[h]) if h=='Activity' else float(row[h]) if row[h] else None for h in headers])
        add(f'输入_训练{n}',f'原始训练输入：{n}例','逐列复核 142 项原始字段。118 项进入本轮训练。其余原始列及缺失空白用于追溯。',headers,rows,role='raw')
    add('输入_SED25','SED25原始观测输入','按相同受体和计算口径复核 142 项原始字段。保留 SED、原ID、实验编号和活性。',list(test[0]),[[row[h] if h in ['SED','Representative','Experiment'] else int(row[h]) if h=='Activity' else float(row[h]) if row[h] else None for h in test[0]] for row in test],role='raw')
    # Save statistical inputs and model metadata for the local four-cohort correlation supplement.
    write(OUT/'models.json',MODELS);write(OUT/'verification.json',VERIFICATION);write(OUT/'checks.json',checks)
    VERIFICATION.update(selected_cv_folds=len(cv_folds),validation_predictions=len(cv_valid),training_cv_predictions=len(cv_train),final_training_predictions=len(full_pred),test_predictions=len(test_pred),candidate_rows=len(all_candidates),test_labels_used_in_selection=False)
    write(OUT/'verification.json',VERIFICATION)
    methods=[['运行范围','仅52_full与103_full；0个外层评估场景；两组各50个中层任务及每任务3个内层折。'],['输入','52为14阳性38阴性；103为51阳性52阴性；统一使用 118 项无缺失候选。Train103 包含 Train52 的 52 例及新增的 51 例。原始 142 项保留供追溯。'],['移除特征','延续 CAVER 瓶颈半径排除。在上一版135项中，再整列剔除17项含缺失特征。通道数量具备原始值。'],['候选配置','4变换×4相关阈值×5特征数量×18算法参数组合=1440/组，共2880。k=5/7/9/11/13。'],['G公式','开发平均 AP − 0.03×(k−5)/8 − 0.30×max(0, GAP−0.05)。GAP 为 50 折训练 AP 减开发 AP 的平均值。'],['J*公式','J* = 开发平均 AP − 0.03 × (k−5)/8 − 0.30 × max(0, GAP−0.05) − 0.30 × max(0, SD−0.04)。SD 是 10 次重复的五折平均 AP 的样本标准差。'],['投票','每次被选权重=(1+0.20q单特征)×(1+0.10q组合)，合计50次，依次以次数、平均单特征AP及ID破同分，去相关后固定k项。'],['预处理','每个训练部分独立拟合均值±3总体SD截断和所选缩放。对应验证与SED25用冻结参数变换。截尾后有变化的列具有折内入选资格。'],['缺失','118 项在52、103和SED25均为有限原始数值。每次拟合与推理都检查该条件，实际填补值数为0。'],['分类阈值','概率>0.5；线性SVM决策分数>0。阈值固定，不按测试集调优。'],['AP口径','开发平均AP=50个中层验证AP等权均值。十次重复另列各次5折均值与合并预测AP；训练、开发及测试AP分开报告。'],['25例测试','固定 SED-0 至 SED-24，8 阳性、17 阴性。特征完整性核对使用了 SED25 的观测覆盖情况。活性标签在模型和名单冻结后用于历史测试评分。'],['复现','两种公式共用此前拟合并独立核验的 100 个开发折。本轮从保存的预测复算 AP，按新版 J* 排序、投票，并重新拟合两组各四个全量模型。'],['完整记录','全部候选的逐折 AP 支持选模复核。最终模型的逐例预测与哈希已记录。'],['新旧比较','对照基线为同一批 118 项开发折按 0.04、0.40、0.40 选出的模型。SED25 指标在两次全量模型冻结后分别计算。']]
    verified_schema=set(r.FEATURES)
    assert len(verified_schema)==118 and not verified_schema.intersection(r.PLAN['excluded_for_complete_data'])
    assert all(row[-1]==0 and row[5]==row[6] for row in model_inputs)
    methods.append(['严格覆盖','118 项 × 128 个不重复样本 = 15,104 个有限原始数值。Train52 是 Train103 的子集。'])
    audit_counts=load(ROOT/'caver_count_audit.json')
    methods.insert(2,['统一结构输入','保留蛋白重原子、聚合物 MSE 与选定的催化 Zn，去除 ACP、辅酶、水、盐和其余非聚合物异源原子。保留原始链和 Zn 起点。'])
    methods.insert(3,['CAVER 通道数','CAVER 3.0 成功运行后按唯一通道簇 ID 计数。探针0.9 Å、外壳半径3.0 Å、深度4.0 Å、帧内聚类1、聚类3.5、种子1。'])
    for label,values in audit_counts.items():
        methods.append([label+' 通道数更新',f"{values['total']} 条已核验。与上一版同口径通道数比较， {values['changed']} 条数值变化。"])
    for filename,digest in r.PLAN['input_hashes'].items():methods.append([filename+' SHA256',digest])
    methods.append(['独立核查',json.dumps(VERIFICATION,ensure_ascii=False)])
    add('方案与核查','全量重训方案与独立核查','开发选模和历史测试分别报告；本次没有新增外层五折AP。',['项目','说明'],methods,role='methods')
    write(OUT/'manifest.json',dict(sheets=SHEETS,models_file='models.json',verification_file='verification.json',run=load(ROOT/'remote_run.json'),schema=r.FEATURES,parameters=r.PLAN['posthoc_Jstar']))
    write(OUT/'completion.json',dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),models=len(MODELS),sheets=len(SHEETS),verification=VERIFICATION))
    print('REPORT_COMPLETE',len(SHEETS),'sheets',len(MODELS),'models',flush=True)

if __name__=='__main__':main()
