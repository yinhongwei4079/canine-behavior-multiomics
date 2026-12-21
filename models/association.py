from common import *
from scipy.optimize import linprog
from scipy.sparse import hstack,vstack,eye,csr_matrix
T=read('03_within_litter_full').set_index('feature')
P=permutations(49999)
# Wilcoxon score R-estimates via pairwise residual differences. P below uses a separate partial-rank test.
i,j=np.triu_indices(n,k=1)
design=np.c_[A[:,1:],scale(y)]
zz=csr_matrix(design[i]-design[j])
mat=vstack([hstack([zz,-eye(len(i))]),hstack([-zz,-eye(len(i))])]).tocsr()
def rfit(z):
    b=z[i]-z[j]
    opt=linprog(np.r_[np.zeros(zz.shape[1]),np.ones(len(i))],A_ub=mat,b_ub=np.r_[b,-b],
        bounds=[(None,None)]*zz.shape[1]+[(0,None)]*len(i),method='highs')
    assert opt.success
    return opt.x[zz.shape[1]-1]
xs=unit(R@rankdata(y))
rr=[]
for layer,u in [('Genus',C),('Profile',M)]:
    Y=scale(u.to_numpy())
    rank=rankdata(Y,axis=0)
    r=xs@unit(R@rank)
    p=permtest(rank,P,xs)
    t0=T.loc[u.columns]
    ref=read('S05_main').query("matrix=='Strict'") if layer=='Profile' else read('S10_genus')
    ref=ref.set_index('feature').loc[u.columns]
    f=pd.DataFrame(dict(layer=layer,feature=u.columns,main_beta=ref.beta.values,main_P=ref.p.values,main_BH=ref.q.values,
       fixed_beta=t0.beta.values,fixed_P=t0.p.values,fixed_BH=t0.q.values,FL_P=t0.enumerated_P.values,FL_BH=t0.enumerated_BH.values,
       Wilcoxon_slope=[rfit(z) for z in Y.T],rank_r=r,rank_perm_P=p,rank_BH=bh(p)))
    save('Rank_'+layer,f)
    print(layer,f.nsmallest(3,'rank_perm_P')[['feature','Wilcoxon_slope','rank_r','rank_perm_P','rank_BH']].to_string(index=False),flush=True)
    rr.append((unit(R@rank),p))

# Three post hoc sets. Mean z and nondirectional residual energy, corrected jointly.
sul=read('S15_members').query("feature=='KEGG|ko00270'").AP.to_list()
core=[i for i in sul if 'S' in str(ann1.loc[i,'formula'])]
assert len(sul)>=3 and len(core)>=2 and 'AP0278' in core
sets={'ko00270':sul,'S_containing':core,'S_without_AP0278':[i for i in core if i!='AP0278']}
results=[];micro=[];member=[]
for k,items in sets.items():
    Y=M[items].to_numpy()
    member.extend(dict(module=k,AP=i,candidate=ann1.loc[i,'candidate']) for i in items)
    m=scale(Y.mean(1))[:,None]
    b,r,p,q=score(m)
    flag=permtest(m,P)[0]
    results.append(dict(module=k,test='mean_z',members=len(items),beta=b[0],stat_r_or_partialR2=r[0],perm_P=flag))
    E=R@Y
    def omnibus(v):
        return np.sum((x@v)**2,axis=-1)/np.sum(v*v,axis=(-1,-2))
    obs=omnibus(E)
    null=np.concatenate([omnibus(R@E[pp]) for pp in np.array_split(P,50)])
    results.append(dict(module=k,test='joint_energy',members=len(items),beta=np.nan,stat_r_or_partialR2=obs,perm_P=(1+sum(null>=obs-1e-12))/(1+len(P))))
    xx=unit(R@m[:,0]);p2=permtest(C.to_numpy(),P,xx)
    micro.append(pd.DataFrame(dict(module=k,Genus=C.columns,r=xx@unit(R@C.to_numpy()),perm_P=p2)))
z=pd.DataFrame(results);z['BH_6']=bh(z.perm_P)
save('Sulfur_behavior',z);save('Sulfur_members',member)
