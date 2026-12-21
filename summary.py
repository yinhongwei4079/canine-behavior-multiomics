from pathlib import Path
import pandas as pd,numpy as np
p=Path(__file__).resolve().parent
root=p/'result'
def get(n):return pd.read_csv(next(root.rglob(n+'.tsv')),sep='\t')
g=get('S19_pairs_Strict')
for r,s,q in [('r','p','q'),('r_litter','p_litter','q_litter')]:print(r,len(g),sum(g[s]<.05),sum(g[q]<.05),g[q].min(),g[r].abs().median())
print('pair signs',((g.r*g.r_litter<0)&(g.q<.05)).sum(),g.loc[g.q<.05,'r_litter'].abs().median())
print('RV range',get('S18_influence').groupby(lambda i:i<19).rv.agg(['min','max']))
print('diet',sum(get('T6_external').q_12_diets<.05))
for n in ['S10_genus','S05_main','S13_sets','Rank_Genus','Rank_Profile']:
 d=get(n);a,b=('rank_perm_P','rank_BH') if 'Rank' in n else ('p','q')
 print(n,len(d),sum(d[a]<.05),sum(d[b]<.05),min(d[b]))
print(get('CV_summary')[['model','layer','RMSE','MAE','equal_litter_MAE','R2']].round(5))
print(get('CV_folds').to_string(index=False))
u=get('CV_predictions');u['ae']=abs(u.total_score-u.prediction);u['se']=u.ae**2
w=u[u.model!='Mean'].pivot(index=['model','litter','dog'],columns='layer',values='ae')
print('dogs increased',(w.Both>w.age_sex).groupby(level=0).sum())
v=u[u.model!='Mean'].groupby(['model','litter','layer']).se.mean().unstack().apply(np.sqrt)
v['change']=v.Both-v.age_sex
print(v.change.round(3).unstack())
v.reset_index().to_csv(root/'models/CV_litters.tsv',sep='\t',index=False)
print(get('CV_seeds').query("layer=='Both'").groupby('model').delta.agg(['min','max']))
print('qc');a=get('QC_screen')
k=~a.fail_QC
for b in [~a.shared_profile,~a.ambiguous_name,~a.no_unique_KEGG,~a.formula_flag,~a.precursor_flag,a.matched]:
 k=k&b;print(sum(k))
assert sum(k)==107 and all(k==a.retained)
assert not set(a[a.shared_profile].AP)&set(get('S01_annotations').AP)
print(get('External_screen').sum())
print(get('S05_main').nsmallest(2,'p'))
print(get('S08_secondary').q_joint.min())
