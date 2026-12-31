from exchange import *
ds=dict(list(pd.read_csv('protease.csv.gz').groupby('pair_name')))
out=[]
for t in o.itertuples():
 g=ds[t.pair]
 M=np.full((2,20,20),np.nan)
 M[:,g.u.map(B.index),g.v.map(B.index)]=g[['deltaG_t','deltaG_c']].values.T
 m=((M>-1)&(M<5)).all(0)
 i,j=np.where(m&m.T)
 if len(i)<150:continue
 x,y=proj(M.mean(0),i,j)
 w=pot(t.domain)[2][t.i-1,t.j-1]
 z,anti=proj(np.einsum('k,kij->ij',w,G),i,j)
 assert abs(anti).max()<1e-9
 ceiling=np.linalg.norm(x)/np.linalg.norm(x+y)
 r=corr(z,x+y);rs=corr(z,x)
 assert abs(r-rs*ceiling)<1e-9
 out.append(dict(pair=t.pair,domain=t.domain,cluster=t.cluster,ceiling=ceiling,all_r=r,sym_r=rs,delta=rs-r))
f=pd.DataFrame(out);f.to_csv('ceiling_pairs.csv',index=False);c=ci(f,['ceiling','all_r','sym_r','delta']);print(c);c.to_csv('ceiling.csv')
