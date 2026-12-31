"""Stress-test exchange on G0/G1 clusters outside the 282, same assay. Use maximum observed coverage per domain and positions. Keep >=150 oriented interior cells."""
import exchange as ex
from terms import *
ex.pack={}
m=pd.read_csv('mapping.csv',dtype={'cluster':str})
z=m[~m.cluster.isin(m[m.include].cluster)&m.group.isin(['G0','G1'])]
print(z.reason.value_counts())
assert not set(z.cluster)&set(o.cluster.astype(str))
raw=zipfile.ZipFile(D/'Processed_K50_dG_datasets.zip')
s=pd.read_csv(raw.open(next(n for n in raw.namelist() if 'Dataset2_Dataset3_' in n and not n.startswith('__'))),usecols=['pair_name','mut_type','deltaG_t','deltaG_c','deltaG_t_95CI','deltaG_c_95CI'],low_memory=False)
s=s[s.pair_name.isin(z.pair)].copy()
s['u']=s.mut_type.str.split(':').str[0].str[-1];s['v']=s.mut_type.str[-1]
s=s[~s.duplicated(['pair_name','u','v'],False)]
ds=dict(list(s.groupby('pair_name')))
f=z.sort_values(['unique_cells','pair'],ascending=[False,True]).drop_duplicates(['domain','i','j'])
print(len(z),len(f))
out=pd.DataFrame([r for t in f.itertuples() if (r:=ex.measure(t,ds[t.pair],'all'))])
out['joint_anti']=np.nan
out.to_csv('other_pairs.csv',index=False)
print(len(out),out.domain.nunique(),out.cluster.nunique(),out.n.sum(),(out.r_anti>0).sum())
print(out.merge(f[['pair','reason']]).reason.value_counts())
b=ex.summarize(out)
b.to_csv('other.csv');print(b)
