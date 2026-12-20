from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
from sklearn.metrics import roc_curve,roc_auc_score,confusion_matrix,average_precision_score
r=Path('results'); m=r/'ml'; d=Path('data/processed/external')
rows=[]
fig,ax=plt.subplots(figsize=(7,5))
for name,n in [('GSE63898',396),('GSE14520',445),('GSE144269',140)]:
 a=pd.read_csv(m/(name+'_pred.csv')).merge(pd.read_csv(d/(name+'_y.csv')),on='sample',validate='one_to_one',how='outer')
 assert len(a)==n and not a[['label','score']].isna().any().any() and set(a.label)=={0,1} and a.score.between(0,1).all()
 y=a.label; z=a.score
 tn,fp,fn,tp=confusion_matrix(y,z>=.5).ravel()
 se=tp/(tp+fn); sp=tn/(tn+fp); auc=roc_auc_score(y,z)
 rows.append([name,n,auc,(se+sp)/2,se,sp,tn,fp,fn,tp,average_precision_score(y,z),.5,a['lambda'].iloc[0]])
 x,t,_=roc_curve(y,z); ax.plot(x,t,label=f'{name}   AUC {auc:.3f}');ax.scatter(1-sp,se,s=35)
ax.plot([0,1],[0,1],'--',color='gray');ax.set(xlabel='1 − специфичность',ylabel='Чувствительность',title='E7 • LASSO на 563 генах, точки при пороге 0,5');ax.legend()
fig.tight_layout();fig.savefig(m/'e7.png',dpi=180)
a=pd.DataFrame(rows,columns='cohort n roc_auc balanced_accuracy sensitivity specificity TN FP FN TP AP threshold lambda'.split())
a.to_csv(m/'e7.csv',index=False);print(a.to_string(index=False))
b=pd.read_csv(m/'lasso767.csv').rename(columns={'beta':'beta767'}).merge(pd.read_csv(m/'lasso563.csv').rename(columns={'beta':'beta563'}),on='gene',how='left',validate='one_to_one')
b=b.merge(pd.read_csv(r/'hubs_vs_go_kegg/hubs_vs_go_kegg.csv')[['gene','Degree','robust_whole_net']],on='gene',how='left',validate='one_to_one')
files=sorted((r/'cytoscape/geo').glob('*_signature.csv'));assert len(files)==5
for f in files:b[f.stem]=b.gene.isin(pd.read_csv(f)['name'])
b['cyto_count']=b[[f.stem for f in files]].sum(axis=1)
for k in ['GO_BP','KEGG']:
 dic={};long=[]
 for direction in ['UP','DOWN']:
  df=pd.read_csv(r/f'enrichment/geo/GEO_{direction}_{k}.csv').sort_values('p.adjust')
  for _,row in df[df['p.adjust']<.05].iterrows():
   for gene in str(row.geneID).split('/'):
    if gene in set(b.gene):
     dic.setdefault(gene,[]).append(row.Description)
     long.append([gene,direction,row.ID,row.Description,row['p.adjust']])
 assert long
 pd.DataFrame(long,columns=['gene','direction','id','term','FDR']).to_csv(m/(k+'_links.csv'),index=False)
 b[k]=b.gene.map(lambda g:' | '.join(dic.get(g,[])[:3]))
 b[k+'_n']=b.gene.map(lambda g:len(dic.get(g,[])))
b['weight']=b[['beta767','beta563']].abs().max(axis=1)
b=b.sort_values('weight',ascending=False);b.to_csv(m/'comparison.csv',index=False,encoding='utf-8-sig')
v=b[b.weight>0];print(len(v),sum(v.cyto_count>0),sum(v.GO_BP_n>0),sum(v.KEGG_n>0),v.gene.head().tolist())
print(v[v.cyto_count>0].gene.tolist())
fig,ax=plt.subplots(figsize=(8,5));v.head(12).set_index('gene')[['beta767','beta563']].iloc[::-1].plot.barh(ax=ax,color=['#195979','#e68a40']);ax.set(xlabel='Коэффициент LASSO',ylabel='',title='12 наибольших абсолютных коэффициентов двух моделей');fig.tight_layout();fig.savefig(m/'weights.png',dpi=170)
