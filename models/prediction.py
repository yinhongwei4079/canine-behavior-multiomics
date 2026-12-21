from common import *
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
import xgboost as xgb
# Response is continuous. No training on withheld litters, no predictor selection based on score associations.
raw=read('ALL_sample_data.xlsx.1').set_index('Index')
a=raw[[s+'-2' for s in ids]].to_numpy(float).T
a[a==9]=np.nan
qc=raw[['mix01','mix02','mix03']].to_numpy(float)
passqc=qc.std(axis=1,ddof=1)/qc.mean(axis=1)<=.30
screen=read('QC_screen').set_index('vendor').loc[raw.index]
chem=screen.chem.to_numpy(bool)

pred=[];masks=[];seeds=[]
def standard(X,tr):
    s=X[tr].std(axis=0,ddof=1)
    return ((X-X[tr].mean(0))/np.where(s>1e-9,s,1))[:,s>1e-9]
for lit in np.unique(L):
    tr=L!=lit;te=~tr
    # Recompute exact duplicate groups and detection in training dogs and QC only.
    first=~pd.DataFrame(np.column_stack([a[tr].T,qc])).duplicated(keep=False).to_numpy()
    sel=passqc&first&chem&(np.isfinite(a[tr]).mean(axis=0)>=.8)
    assert not screen.shared_profile.to_numpy(bool)[sel].any()
    h=a[:,sel]
    h=np.log2(np.where(np.isnan(h),np.nanmin(h[tr],axis=0)/2,h))
    h-=np.median(h,axis=1,keepdims=True)
    h=standard(h,tr)
    gx=GR.to_numpy()
    keep=((gx[tr]>0).mean(0)>=.20)&(gx[tr].mean(0)>=1e-4)
    gx=gx[:,keep]
    add=gx[tr][gx[tr]>0].min()/2
    gx=standard(clr(gx+add),tr)
    masks.append(dict(litter=lit,train=tr.sum(),test=te.sum(),profiles=h.shape[1],genera=gx.shape[1],train_y_mean=y[tr].mean()))
    base=standard(np.c_[d.age.to_numpy(),sex],tr)
    def storepred(model,layer,values):
        for i,v in zip(np.where(te)[0],values):
            pred.append(dict(model=model,layer=layer,dog=ids[i],litter=lit,total_score=y[i],prediction=v))
    storepred('Mean','none',np.repeat(y[tr].mean(),te.sum()))
    for layer,block in [('age_sex',np.empty((n,0))),('Genus',gx),('Profile',h),('Both',np.c_[gx,h])]:
        X=np.c_[base,block]
        for name,model in [
            ('Ridge',Ridge(alpha=X.shape[1])),
            ('RF',RandomForestRegressor(n_estimators=400,max_depth=2,min_samples_leaf=3,max_features=.5,random_state=6236631,n_jobs=1)),
            ('XGB',xgb.XGBRegressor(n_estimators=35,max_depth=1,learning_rate=.04,min_child_weight=3,reg_lambda=5,colsample_bytree=.7,subsample=1,random_state=6236631,n_jobs=1,objective='reg:squarederror',tree_method='hist'))]:
            model.fit(X[tr],y[tr])
            storepred(name,layer,model.predict(X[te]))
            if name in ('RF','XGB'):
                for seed in range(6236631,6236641):
                    if seed!=6236631:
                        model.set_params(random_state=seed)
                        model.fit(X[tr],y[tr])
                    for j,val in zip(np.where(te)[0],model.predict(X[te])):
                        seeds.append(dict(seed=seed,model=name,layer=layer,dog=ids[j],error=val-y[j]))
pred=pd.DataFrame(pred)
save('CV_predictions',pred);save('CV_folds',masks)
s=[]
for (name,layer),p in pred.groupby(['model','layer']):
    assert len(p)==19 and p.dog.nunique()==19
    y0=p.total_score;err=y0-p.prediction
    s.append(dict(model=name,layer=layer,RMSE=np.sqrt(np.mean(err**2)),MAE=abs(err).mean(),equal_litter_MAE=abs(err).groupby(p.litter).mean().mean(),
        R2=1-sum(err**2)/sum((y0-y0.mean())**2),spearman=y0.rank().corr(p.prediction.rank())))
s=pd.DataFrame(s)
ref=s.loc[s.layer=='age_sex'].set_index('model').RMSE
s['delta_RMSE_vs_same_model_age_sex']=s.RMSE-s.model.map(ref)
save('CV_summary',s);print(s.to_string(index=False))
seedtab=pd.DataFrame(seeds)
assert seedtab.groupby(['model','layer','seed']).size().eq(19).all()
ss=seedtab.groupby(['model','layer','seed']).error.apply(lambda x:np.sqrt(np.mean(x*x))).rename('RMSE').reset_index()
ss=ss.merge(ss.query("layer=='age_sex'")[['model','seed','RMSE']].rename(columns={'RMSE':'base'}),on=['model','seed'])
ss['delta']=ss.RMSE-ss.base
save('CV_seeds',ss)
print(ss.groupby(['model','layer']).delta.agg(['min','median','max']))
