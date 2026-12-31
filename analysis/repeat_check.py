from pathlib import Path
import pandas as pd,numpy as np,zipfile
d=pd.read_csv('cycle_stress.csv');g=d[d.strict&(d.minRaw>=1.96)&(d.maxU<.05)&(d.group==0)]
m=pd.read_csv('mapping.csv'); keys=['domain','i','j']
h=g.merge(m[['pair']+keys],on=['pair','domain']).merge(m[['pair']+keys],on=keys)
h=h[h.pair_x!=h.pair_y];print(h.to_string())
z=zipfile.ZipFile(Path.home()/'Downloads'/'Processed_K50_dG_datasets.zip')
f=next(n for n in z.namelist() if 'Dataset2_Dataset3_' in n and not n.startswith('__'))
s=pd.read_csv(z.open(f),usecols=['pair_name','mut_type','deltaG_t','deltaG_c','deltaG_t_95CI','deltaG_c_95CI'],low_memory=False)
s=s[s.pair_name.isin(h.pair_y)].copy()
s['u']=s.mut_type.str.split(':').str[0].str[-1];s['v']=s.mut_type.str[-1]
s=s[~s.duplicated(['pair_name','u','v'],False)]
for t in h.itertuples():
 a=s[s.pair_name==t.pair_y].set_index(['u','v']);abc=t.abc
 print(t.pair_y,abc)
 for x,y in zip(abc,abc[1:]+abc[0]):
    if (x,y) not in a.index or (y,x) not in a.index:print('missing',x,y);continue
    print(x,y)
    for l in ['deltaG_t','deltaG_c']:
        u,v=a.loc[(x,y)],a.loc[(y,x)]
        print(l,u[l],v[l],3.92*(u[l]-v[l])/np.hypot(u[l+'_95CI'],v[l+'_95CI']))
