"""Check IDs, folds, panel composition and recompute E7 metrics from saved predictions."""
from pathlib import Path
import pandas as pd,numpy as np
from sklearn.metrics import roc_auc_score,balanced_accuracy_score,confusion_matrix
root=Path(__file__).resolve().parent
r=root/'results/ml';d=root/'data/processed'
meta=pd.read_csv(d/'ml/tcga/meta_tcga.csv')
assert meta.sample_id.is_unique and meta.patient_id.notna().all()
for col in ['fold_r1','fold_r2','fold_r3']:
 assert set(meta[col])==set(range(1,6)) and meta.groupby('patient_id')[col].nunique().max()==1
print('Patient grouping OK:',meta.patient_id.nunique(),'patients,',len(meta),'samples')
comp=pd.read_csv(r/'comparison.csv')
assert len(comp)==767 and comp.gene.is_unique and comp.beta563.count()==563
assert set(comp.gene)==set(pd.read_csv(d/'panel_genes.csv').symbol)
print('Panel OK; nonzero:',sum(comp.weight>0))
scores=pd.read_csv(r/'e7.csv')
assert set(scores.cohort)=={'GSE63898','GSE14520','GSE144269'} and len(scores)==3
for t in scores.itertuples():
 y=pd.read_csv(d/f'external/{t.cohort}_y.csv').set_index('sample',verify_integrity=True).label
 a=pd.read_csv(r/f'{t.cohort}_pred.csv').set_index('sample',verify_integrity=True).score
 assert set(a.index)==set(y.index) and len(y)==t.n and t.threshold==.5
 a=a.loc[y.index]
 assert np.allclose([roc_auc_score(y,a),balanced_accuracy_score(y,a>=.5)],[t.roc_auc,t.balanced_accuracy],atol=1e-10,rtol=0)
 assert (confusion_matrix(y,a>=.5).ravel()==[t.TN,t.FP,t.FN,t.TP]).all()
 print(t.cohort,'OK',t.n,t.TN,t.FP,t.FN,t.TP)
print('Verification OK')
