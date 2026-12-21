from pathlib import Path
import os,sys,itertools
import pandas as pd
import numpy as np
from scipy.stats import t,rankdata,false_discovery_control
src=Path(__file__).resolve().parent/'input'
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
def read(f):return pd.read_csv(src/(f+'.tsv'),sep='\t',keep_default_na=False,na_values=['NA','__NA__'])
def save(name,z):
    if isinstance(z,list): z=pd.DataFrame(z)
    assert len(z)>0 and not z.columns.duplicated().any(),name
    z.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.12g',na_rep='NA')
def bh(p): return false_discovery_control(np.asarray(p).flatten()).reshape(np.shape(p))
def scale(a):
    return (a-a.mean(axis=0))/a.std(axis=0,ddof=1)
def qr(A):
    assert np.linalg.matrix_rank(A)==A.shape[1]
    return np.linalg.qr(A)[0]
def unit(y):return y/np.sqrt((y*y).sum(axis=0))
def clr(a):return np.log(a)-np.log(a).mean(1,keepdims=True)
M=read('scaled_Strict').set_index('sample')
C=read('own_CLR').set_index('sample')
d=read('S02_dogs').set_index('dog').loc[M.index]
assert M.shape[0]==19 and C.shape==(19,71) and M.index.equals(C.index) and d.paired.all() and d.litter.nunique()==7
ann=read('S01_annotations')
ann1=ann[ann.candidates==1].set_index('AP')
y=d.total_score.to_numpy(float);ids=M.index.tolist()
L=d.litter.to_numpy();n=len(y);Z=(L[:,None]==np.unique(L)).astype(float)
sex=(d.sex==d.sex.iloc[0]).to_numpy(float)
W=np.column_stack([np.ones(n),scale(d.age.to_numpy(float)),scale(sex)])
A=np.column_stack([W,Z[:,1:]])
R=np.eye(n)-qr(A)@qr(A).T
x=unit(R@y);df=n-A.shape[1]-1
assert df==9

G=pd.read_csv(src/'genus_counts.tsv',sep='\t',skiprows=1,index_col=0)
all_tax=G.index.copy()
tax=G.index.str.split(';').str[-1]
use=(tax.str.startswith('g__') & (tax.str.len()>3)& ~tax.str.contains('incertae|unclassified|uncultured|unknown',case=False))
G=G.loc[use,[i+'_1' for i in ids]]
genera=tax[use].str[3:]
G=G.groupby(genera).sum().T
G.index=ids
GR=G.div(G.sum(axis=1),axis=0)
v=GR[C.columns].to_numpy()
assert np.max(abs(clr(v+v[v>0].min()/2)-C.to_numpy()))<1e-8
def pv(r,df):return 2*t.sf(abs(r)*np.sqrt(df/np.maximum(1-r*r,1e-15)),df)
def score(Y):
    e=R@Y
    r=x@unit(e)
    p=pv(r,df)
    return (x@e/np.linalg.norm(R@scale(y))),r,p,bh(p)
def permutations(B,seed=6236631):
    # Same draw at the same iteration for every feature. Indices within litter only.
    rng=np.random.default_rng(seed)
    perm=np.tile(np.arange(n),(B,1))
    for j in np.unique(L):
        b=np.where(j==L)[0];perm[:,b]=b[np.argsort(rng.uniform(size=(B,len(b))),axis=1)]
    assert (L[perm]==L).all()
    return perm
def permtest(Y,P,xx=x):
    # Freedman-Lane absolute partial r, including nuisance re-projection.
    e=R@Y
    obs=abs(xx@unit(e))
    hits=np.zeros(len(obs))
    for start in range(0,len(P),120):
        a=R@e[P[start:start+120]]
        stats=abs(xx@a)/np.sqrt((a*a).sum(axis=1))
        assert np.isfinite(stats).all()
        hits+=(stats>=obs-1e-12).sum(axis=0)
    return (1+hits)/(1+len(P))
