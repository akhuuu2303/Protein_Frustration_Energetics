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
 ys.append((R[:,0]*R[:,1]).sum((1,2))/n)
assert list(h.pair)==names
ref=pd.read_csv('exchange_pairs.csv');ref=ref[ref['mode']=='noncleavage'].set_index('pair').loc[names]
Y=np.array(ys);N=np.array(counts)
assert np.allclose(ref.antisymmetric,Y[:,0],atol=1e-8) and np.array_equal(ref.n,N[:,0])
pred=cv(h,Y)[0];w=arrays(h)[0];err=np.sqrt(np.average((pred-Y)**2,weights=w,axis=1));gain=err[0]-err[1]
g=pd.DataFrame(dict(removed=sets,relative=gain/err[0],gain=gain,coverage=N.mean(0),below80=(N<80).sum(0),mean=Y.mean(0)))
print(g.head(),g.describe(),(gain[1:]<=gain[0]).mean())
print('restricted',np.mean(g.gain.values[1:][g.below80.values[1:]==0]<=gain[0]),(g.below80==0).sum())
g.to_csv('alphabet2c.csv',index=False)
