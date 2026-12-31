from test2c import *
from links2 import grids
import itertools
h=a[a.pair.isin(df[df['mode']=='exclude'].pair)].copy()
letters='KRFWY'
rng=np.random.default_rng(30122026)
sets=[''.join(sorted(letters))]
pool=list(itertools.combinations(sorted(B),5));pool.remove(tuple(sets[0]))
sets+=[''.join(pool[k]) for k in rng.choice(len(pool),500,replace=False)]
keep=np.array([[l not in s for l in B] for s in sets],float)
sets=['','KR','FWY','FKRWY']+list(B)
keep=np.array([[l not in s for l in B] for s in sets],float)
ys=[];counts=[];names=[]
for k,meta,M,i,j in grids():
 if meta['pair'] not in set(h.pair):continue
 names.append(meta['pair'])
 valid=np.zeros((20,20));valid[i,j]=1;np.fill_diagonal(valid,0)
 mask=valid[None]*keep[:,:,None]*keep[:,None,:]
 n=mask.sum((1,2))+keep@np.diag(np.isfinite(np.where(((M[:2]>-1)&(M[:2]<5)).all(0),1.,np.nan)))
 counts.append(n)
 L=-mask.copy();L[:,np.arange(20),np.arange(20)]=mask.sum(2)
 D=np.nan_to_num((M[:2]-M[:2].transpose(0,2,1))/2)
 z=mask[:,None]*D[None]
 rhs=z.sum(3).transpose(0,2,1)
 b=np.linalg.solve(L+1e-8*np.eye(20),rhs).transpose(0,2,1)
 R=z-mask[:,None]*(b[:,:,:,None]-b[:,:,None,:])
 ys.append(np.stack([(R[:,0]*R[:,1]).sum((1,2))/n,*((R**2).sum((2,3))/n[:,None]).T],axis=1))
assert list(h.pair)==names
ref=pd.read_csv('exchange_pairs.csv');ref=ref[ref['mode']=='noncleavage'].set_index('pair').loc[names]
Y=np.array(ys).reshape(len(h),-1);N=np.array(counts)
assert np.allclose(ref.antisymmetric,Y[:,9],atol=1e-8) and np.array_equal(ref.n,N[:,3])
pred=cv(h,Y)[0];w=arrays(h)[0];err=np.sqrt(np.average((pred-Y)**2,weights=w,axis=1));gain=err[0]-err[1]

r=pd.DataFrame(gain.reshape(-1,3),columns=['cross','trypsin','chymo']);r["relative"]=gain[::3]/err[0,::3];r.insert(0,'omitted',sets);r.to_csv('channels2c.csv',index=False);print(r.round(6))
g=pd.read_csv('alphabet2c.csv');q=g.iloc[1:];q=q[(abs(q.coverage-g.coverage[0])<=2)&(q.below80==0)]
print('matched',len(q),sum(q.gain<=g.gain[0]),q.gain.median())
