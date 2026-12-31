from pathlib import Path
import zipfile,pandas as pd, numpy as np
z=zipfile.ZipFile(Path.home()/'Downloads'/'Processed_K50_dG_datasets.zip')
def read(part,cols,**kw):
 f=next(n for n in z.namelist() if part in n and not n.startswith('__'))
 return pd.read_csv(z.open(f),usecols=cols,**kw)
cols=['deltaG','deltaG_t','deltaG_c','deltaG_95CI','deltaG_t_95CI','deltaG_c_95CI']
s=read('Dataset2_Dataset3_',cols+['pair_name','mut_type'],low_memory=False)
s=s[s.pair_name.notna()].copy()
s['u']=s.mut_type.str.split(':').str[0].str[-1];s['v']=s.mut_type.str[-1]
s=s[~s.duplicated(['pair_name','u','v'],False)]
a=pd.read_csv('Aligned_cells.csv.gz')
b=a[['pair_name','u','v','deltaG']].merge(s,on=['pair_name','u','v'],validate='one_to_one')
assert len(b)==len(a) and abs(b.deltaG_x-b.deltaG_y).max()<1e-5
print(b.describe().to_string(),flush=True)
b.to_csv('protease.csv.gz',index=False)
out=[]
for c in read('Dataset1_',cols+['name'],chunksize=50000):
 out.append(c[c.name.str.contains('_3x_',na=False)])
h=pd.concat(out)
h.to_csv('triple_raw.csv.gz',index=False)
print(h.shape,h.describe().to_string())
