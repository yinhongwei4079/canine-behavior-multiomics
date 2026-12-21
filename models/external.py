# HSLF_Con visits, sorted exclusively by numeric age, no assumption of paired temporal causation.
from common import *
m=read('S21_public_pairs').query("food=='HSLF_Con'").sort_values(['animal','age']).reset_index(drop=True)
assert m.animal.nunique()==18 and (m.groupby('animal').size()==2).all()
assert (m.groupby('animal').sex.nunique()==1).all()
a=m.iloc[::2].reset_index(drop=True);b=m.iloc[1::2].reset_index(drop=True)
assert (a.animal==b.animal).all() and (a.age<b.age).all()
t3=read('msystems.00452-24-s0004.xlsx.1')
t5=read('msystems.00452-24-s0006.xlsx.2').set_index('Sample').loc[m.met]
assert (t5['ANIMAL_ID'].values==m.animal.values).all() and (t5.Food=='HSLF_Con').all()
ex=t3.loc[t3.iloc[:,0].str.contains(r'\|g__[^|]+$'),m.mg].values.T.astype(float)
ex/=ex.sum(1,keepdims=True)
ex=ex[:,((ex>0).mean(0)>=.20)&(ex.mean(0)>=1e-4)]
ey=np.log2(t5.iloc[:,2:].to_numpy(float)[:,read("External_screen").retained.to_numpy(bool)]);ey-=np.median(ey,axis=1,keepdims=True)
assert ey.shape[0]==36
ey=scale(ey)
z=clr(ex+ex[ex>0].min()/2)
X=z[1::2]-z[::2];Y=ey[1::2]-ey[::2]
D=np.column_stack([np.ones(18),a.age,(a.sex=='s/f')*1.])
def test(X,Y,D,idx):
    v=np.eye(len(D))-qr(D)@qr(D).T
    u=v@X;w=v@Y
    A=u@u.T;H=w@w.T;A=A/np.linalg.norm(A)
    obs=(A*H).sum()/np.linalg.norm(H)
    rng=np.random.default_rng(1128)
    null=[]
    for k in range(50):
        perm=rng.random((1000,len(D))).argsort(axis=1)
        G=v@H[perm[:,:,None],perm[:,None,:]]@v
        null.extend((A*G).sum((1,2))/np.linalg.norm(G,axis=(1,2)))
    return dict(test=idx,n=len(D),genera=X.shape[1],metabolites=Y.shape[1],RV=obs,mean_null=np.mean(null),P=(1+np.sum(np.array(null)>=obs-1e-12))/50001)
zout=pd.DataFrame([test(X,Y,D,'within_dog_change'),test(z[::2],ey[::2],D,'earlier'),test(z[1::2],ey[1::2],D,'later')])
zout['BH_3']=bh(zout.P)
print(zout.to_string(index=False))
save("External_repeat",zout)
save("External_key",pd.DataFrame(dict(dog=a.animal,earlier_age=a.age,later_age=b.age,earlier_mg=a.mg,later_mg=b.mg,earlier_met=a.met,later_met=b.met)))
def rv_drop(i):
    sel=np.arange(len(D))!=i
    u=np.eye(17)-qr(D[sel])@qr(D[sel]).T
    f=u@X[sel];h=u@Y[sel]
    A=f@f.T;B=h@h.T
    return (A*B).sum()/np.linalg.norm(A)/np.linalg.norm(B)
leave=pd.DataFrame(dict(omitted_dog=a.animal,RV=[rv_drop(i) for i in range(len(D))]))
save("External_influence",leave)
print("omission range",leave.RV.min(),leave.RV.max())
sq=np.sqrt(ex/ex.sum(1,keepdims=True))
checks=pd.DataFrame([test(sq[1::2]-sq[::2],Y,D,'Hellinger_change'),
  test(X,Y,np.c_[D,b.age-a.age],'adjust_rounded_interval'),
  test(scale(rankdata(X,axis=0)),scale(rankdata(Y,axis=0)),D,'rank_change')])
checks['BH_3']=bh(checks.P)
save("External_robustness",checks)
print(checks.to_string(index=False))
