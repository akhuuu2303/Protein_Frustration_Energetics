from pathlib import Path
import pandas as pd,zipfile
with zipfile.ZipFile(Path.home()/'Downloads'/'Processed_K50_dG_datasets.zip') as z:
 for k in ['Single','Triple']:
    pd.read_csv(z.open('Processed_K50_dG_datasets/'+k+'_DMS_list.csv')).to_pickle(k+'.pkl')
