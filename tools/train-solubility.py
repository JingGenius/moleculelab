#!/usr/bin/env python3
"""Train and export the aqueous-solubility model used on the full MoleculeLab page.

Data: AqSolDB (Sorkun, Khetan, Er, Sci. Data 2019, 6:143; Harvard Dataverse, CC0 1.0).
Needs: rdkit==2025.3.3 (the version bundled in the site), scikit-learn, pandas, numpy.
Run:   python3 tools/train-solubility.py <aqsoldb.csv> <huuskonen_test.sdf> <out_dir>
The training set is split by Bemis-Murcko scaffold with a fixed seed, so every number is reproducible.
"""
import sys, json, base64, os
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge, LinearRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
RDLogger.DisableLog('rdApp.*')
src, hsdf, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
ALLOWED = {1,5,6,7,8,9,14,15,16,17,35,53}
report = {}

# 1. clean
raw = pd.read_csv(src); report['aqsoldb_rows'] = len(raw)
rows, why = [], dict(unparsable=0, multi_component=0, charged=0, no_carbon=0, other_element=0)
for r in raw.itertuples():
    m = Chem.MolFromSmiles(r.SMILES)
    if m is None: why['unparsable'] += 1; continue
    c = Chem.MolToSmiles(m, isomericSmiles=False)
    if '.' in c: why['multi_component'] += 1; continue
    if any(a.GetFormalCharge() for a in m.GetAtoms()): why['charged'] += 1; continue
    if not any(a.GetAtomicNum() == 6 for a in m.GetAtoms()): why['no_carbon'] += 1; continue
    if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()): why['other_element'] += 1; continue
    rows.append((r.ID, c, r.Solubility))
d0 = pd.DataFrame(rows, columns=['ID', 'smiles', 'logS']); report['removed'] = why; report['kept_before_dedupe'] = len(d0)
g = d0.groupby('smiles').agg(logS=('logS','median'), spread=('logS', lambda x: x.max()-x.min()), ID=('ID','first')).reset_index()
report['duplicates_merged'] = len(d0)-len(g); report['conflicts_dropped'] = int((g.spread > 1.0).sum())
d = g[g.spread <= 1.0].reset_index(drop=True)

# 2. features (identical to what the web page computes with RDKit MinimalLib)
P = rdMolDescriptors.Properties(['CrippenClogP','amw','NumRotatableBonds','tpsa','NumHBD','NumHBA','FractionCSP3','NumRings','NumHeavyAtoms'])
F, keep = [], []
for i, s in enumerate(d.smiles):
    m = Chem.MolFromSmiles(s); clogp, amw, rot, tpsa, hbd, hba, fsp3, rings, hv = P.ComputeProperties(m)
    if hv == 0: continue
    F.append([clogp, amw, rot, sum(a.GetIsAromatic() for a in m.GetAtoms())/hv, tpsa, hbd, hba, fsp3, rings]); keep.append(i)
d = d.iloc[keep].reset_index(drop=True); F = np.array(F); report['clean_molecules'] = len(d)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
B = np.array([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in d.smiles], dtype=np.float32)
X = np.hstack([F, B]); y = d.logS.values

# 3. scaffold split 80/10/10, seed 42 (acyclic molecules split at random)
d['scaffold'] = [MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(s)) for s in d.smiles]
rng = np.random.RandomState(42); groups = d.groupby('scaffold').indices
ring_keys = [k for k in groups if k != '']; rng.shuffle(ring_keys)
nring = sum(len(groups[k]) for k in ring_keys)
acyc = np.array(groups.get('', []), dtype=int); rng.shuffle(acyc); na = len(acyc)
a_va, a_te, a_tr = acyc[:int(.1*na)], acyc[int(.1*na):int(.2*na)], acyc[int(.2*na):]
tv = tt = int(.1*nring); va, te, tr = [], [], []
for k in ring_keys:
    idx = list(groups[k])
    if len(te) < tt and len(idx) <= tt*.5: te += idx
    elif len(va) < tv and len(idx) <= tv*.5: va += idx
    else: tr += idx
d['split'] = 'train'; d.loc[list(va)+list(a_va), 'split'] = 'valid'; d.loc[list(te)+list(a_te), 'split'] = 'test'
tr, va, te = [np.where(d.split.values == k)[0] for k in ('train','valid','test')]
report['split'] = dict(train=len(tr), valid=len(va), test=len(te))
sc = lambda s: set(d.scaffold[d.split == s]) - {''}
report['ring_scaffolds_shared_train_test'] = len(sc('train') & sc('test'))

# 4. model (settings chosen on the validation set only; see docs/solubility-model.md)
rf = RandomForestRegressor(30, min_samples_leaf=5, max_features=0.3, n_jobs=-1, random_state=0).fit(X[tr], y[tr])
ridge = make_pipeline(StandardScaler(), Ridge(alpha=10)).fit(F[tr], y[tr])
lp = LinearRegression().fit(F[tr][:, [0]], y[tr])
esol = 0.16 - 0.63*F[:,0] - 0.0062*F[:,1] + 0.066*F[:,2] - 0.74*F[:,3]
rm = lambda a,b: float(np.sqrt(np.mean((a-b)**2))); mae = lambda a,b: float(np.mean(abs(a-b))); r2 = lambda a,b: float(1-np.sum((a-b)**2)/np.sum((a-a.mean())**2))
pred = {'RF': rf.predict(X[te]), 'Ridge': ridge.predict(F[te]), 'ESOL': esol[te], 'CrippenLogP': lp.predict(F[te][:, [0]])}
brng = np.random.RandomState(1); bi = [brng.randint(0, len(te), len(te)) for _ in range(2000)]; yt = y[te]; report['test'] = {}
for k, p in pred.items():
    ci = lambda f: np.percentile([f(yt[i], p[i]) for i in bi], [2.5, 97.5]).round(2).tolist()
    report['test'][k] = dict(rmse=round(rm(yt,p),2), rmse_ci=ci(rm), mae=round(mae(yt,p),2), mae_ci=ci(mae), r2=round(r2(yt,p),2), r2_ci=ci(r2))
report['validation_rmse_rf'] = round(rm(y[va], rf.predict(X[va])), 3)

# 5. applicability domain: max Tanimoto (Morgan r2, 2048 bits) to the training set
fpg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps = [fpg.GetFingerprint(Chem.MolFromSmiles(s)) for s in d.smiles]; trf = [fps[i] for i in tr]
sim = np.array([max(DataStructs.BulkTanimotoSimilarity(fps[i], trf)) for i in te]); err = abs(yt - pred['RF'])
bins = [0, .4, .5, .6, .7, .8, 1.01]; report['ad_bins'] = []
for a, b in zip(bins[:-1], bins[1:]):
    m = (sim >= a) & (sim < b)
    if m.sum(): report['ad_bins'].append(dict(lo=a, hi=min(b,1.0), n=int(m.sum()), rmse=round(float(np.sqrt(np.mean(err[m]**2))),2), within1=round(float(np.mean(err[m] <= 1)),2)))
report['within1_all'] = round(float(np.mean(err <= 1)), 2)
# 6. original Huuskonen test compounds (trained without them)
hset = {Chem.MolToSmiles(m, isomericSmiles=False): float(m.GetProp('SOL')) for m in Chem.SDMolSupplier(hsdf) if m is not None}
inh = np.array([s in hset for s in d.smiles]); trH = np.array([i for i in np.concatenate([tr, va]) if not inh[i]])
rfH = RandomForestRegressor(30, min_samples_leaf=5, max_features=0.3, n_jobs=-1, random_state=0).fit(X[trH], y[trH])
ix = np.where(inh)[0]; yH = np.array([hset[d.smiles[i]] for i in ix])
report['huuskonen'] = dict(n_test_file=len(hset), n_in_clean=int(inh.sum()), rf_rmse=round(rm(yH, rfH.predict(X[ix])),2), esol_rmse=round(rm(yH, esol[ix]),2), train_n=len(trH))
# 7. natural-product-like molecules among validation+test (report only)
ev = np.where(d.split.values != 'train')[0]; ee = y[ev] - rf.predict(X[ev]); report['np_like'] = {}
cls = {'glycoside-like': '[OX2;R0]C1OC(CO)C(O)C(O)C1O', 'flavonoid-like': 'c1ccccc1C1=CC(=O)c2ccccc2O1', 'steroid/terpenoid-like': 'C1CCC2CCCCC2C1'}
for k, s in cls.items():
    q = Chem.MolFromSmarts(s); mk = np.array([Chem.MolFromSmiles(d.smiles[i]).HasSubstructMatch(q) for i in ev])
    if k.startswith('steroid'): mk &= np.array([len(Chem.FindMolChiralCenters(Chem.MolFromSmiles(d.smiles[i]), includeUnassigned=True, useLegacyImplementation=False)) >= 3 for i in ev])
    report['np_like'][k] = dict(n=int(mk.sum()), rmse=round(float(np.sqrt(np.mean(ee[mk]**2))),2) if mk.sum() else None)

# 8. export
def tree(t):
    T = t.tree_; f, th, r = [], [], []
    for i in range(T.node_count):
        if T.children_left[i] == -1: f.append(-1); th.append(round(float(T.value[i,0,0]), 3)); r.append(0)
        else:
            assert T.children_left[i] == i+1
            f.append(int(T.feature[i])); th.append(float('%.6g' % T.threshold[i])); r.append(int(T.children_right[i]))
    return dict(f=f, t=th, r=r)
model = dict(v=1, rdkit='2025.03.3', desc=['CrippenClogP','amw','NumRotatableBonds','aromProp','tpsa','NumHBD','NumHBA','FractionCSP3','NumRings'],
    fp=dict(type='morgan', radius=2, nBits=1024, binary=True),
    rng=dict(logp=[round(float(F[tr,0].min()),2), round(float(F[tr,0].max()),2)], mw=[round(float(F[tr,1].min()),1), round(float(F[tr,1].max()),1)], tpsa=[0, round(float(F[tr,4].max()),1)]),
    trees=[tree(t) for t in rf.estimators_])
open(f'{out}/solubility-model.json', 'w').write(json.dumps(model, separators=(',', ':')))
bits = np.array([fpg.GetFingerprintAsNumPy(Chem.MolFromSmiles(d.smiles[i])) for i in tr], dtype=np.uint8)
open(f'{out}/solubility-ad.json', 'w').write(json.dumps(dict(v=1, nBits=2048, n=len(tr), data=base64.b64encode(np.packbits(bits, axis=1).tobytes()).decode()), separators=(',', ':')))
pick = np.random.RandomState(7).choice(te, 50, replace=False)
json.dump([dict(smiles=d.smiles[i], pred=float(rf.predict(X[i:i+1])[0])) for i in pick], open(f'{out}/parity50.json', 'w'))
json.dump(report, open(f'{out}/report.json', 'w'), indent=1)
print(json.dumps(report, indent=1))
