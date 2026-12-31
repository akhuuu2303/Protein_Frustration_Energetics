from order2 import *
from pathlib import Path
import zipfile
m=pd.read_csv('mapping.csv')
z=m[m.duplicated(['domain','i','j'],False)]
raw=zipfile.ZipFile(Path.home()/'Downloads'/'Processed_K50_dG_datasets.zip')
s=pd.read_csv(raw.open(next(n for n in raw.namelist() if 'Dataset2_Dataset3_' in n and not n.startswith('__'))),usecols=['pair_name','mut_type','deltaG_t','deltaG_c','deltaG_t_95CI','deltaG_c_95CI','aa_seq'],low_memory=False)
s=s[s.pair_name.isin(z.pair)].copy()
s['u']=s.mut_type.str.split(':').str[0].str[-1];s['v']=s.mut_type.str[-1]
s=s[~s.duplicated(['pair_name','u','v'],False)]
ds=dict(list(s.groupby('pair_name')))
out=[];shared=[];errors=[]
for (dom,l,k),a in z.groupby(['domain','i','j']):
 p,q=a.pair
 g=ds[p].merge(ds[q],on=['u','v'],validate='one_to_one')
 assert (g.aa_seq_x==g.aa_seq_y).all()
 u,v=g.u.map(B.index),g.v.map(B.index)
 M=np.full((2,4,20,20),np.nan)
 for r,suf in enumerate(['x','y']):
    M[r][:,u,v]=g[[x+'_'+suf for x in ['deltaG_t','deltaG_c','deltaG_t_95CI','deltaG_c_95CI']]].values.T
 mask=masks(M[0],'all')&masks(M[1],'all')
 M[:,:,~mask]=np.nan
 if mask.sum()<150:continue
 d=(M[0,:2]-M[1,:2])[:,mask].T/np.sqrt(2)
 errors.extend(np.c_[d-d.mean(0),np.full(len(d),int(a.cluster.iloc[0]))])
 T,_,x=calc(M[0],'all');_,_,y=calc(M[1],'all')
 agree=(x*y>0)
 out.append(dict(domain=dom,p=p,q=q,cluster=a.cluster.iloc[0],n=len(x),both=agree.sum(),opposite=(x*y<0).sum(),strong_p=(abs(x)>=1.96).sum(),strong_q=(abs(y)>=1.96).sum(),strong_both=(agree&(abs(x)>=1.96)&(abs(y)>=1.96)).sum(),one=(x!=0).sum(),two=(y!=0).sum()))
 for j in np.flatnonzero(agree):
    shared.append(dict(p=p,q=q,abc=''.join(B[i] for i in T[j]),z1=x[j],z2=y[j]))
df=pd.DataFrame(out);df.to_csv('duplicate_grids.csv',index=False);pd.DataFrame(shared).to_csv('duplicate_matches.csv',index=False)
print(df.to_string(index=False));print(df.sum(numeric_only=True))

np.save('errors.npy',np.array(errors))

