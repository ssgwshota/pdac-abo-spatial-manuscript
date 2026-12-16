import sys, json, hashlib
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

root=Path('/path/to/project')
src=root/'data/PBMC/ALL_harmony.h5ad'
meta=root/'runs/test/20260821_xenium_testrun/pbmc_step01_donor_composition_ABO/pbmc_step01_donor_metadata.tsv'
out=Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
def decode(a):
    return np.array([x.decode() if isinstance(x,bytes) else str(x) for x in a])
def col(f,k):
    a=f['obs/'+k]
    if isinstance(a,h5py.Group):
        c=a['codes'][:]; cats=decode(a['categories'][:]); return np.where(c>=0,cats[np.maximum(c,0)],'NA')
    return decode(a[:])
m=pd.read_csv(meta,sep='\t')
assert m.donor_id.is_unique
m=m[m.status_group.isin(['Healthy','COVID']) & m.ABO_group.isin(['O','NonO'])].copy()
assert len(m)==235
with h5py.File(src) as f:
    ids=col(f,'ID'); status=col(f,'status'); xy=f['obsm/X_umap'][:]
    rng=np.random.default_rng(20260916); selections=[]; counts=[]
    for row in m.itertuples():
        idx=np.flatnonzero(ids==str(row.donor_id))
        assert len(idx)==row.n_cells
        assert set(status[idx])=={row.status_raw}
        assert np.isfinite(xy[idx]).all()
        chosen=rng.choice(idx,min(600,len(idx)),replace=False)
        selections.extend(chosen.tolist())
        counts.append({'donor_id':row.donor_id,'status_group':row.status_group,'ABO':row.ABO_raw,'ABO_group':row.ABO_group,'total_cells':len(idx),'display_cells':len(chosen)})
    ix=np.array(selections)
    cells=pd.DataFrame({'source_row':ix,'donor_id':ids[ix],'UMAP1':xy[ix,0],'UMAP2':xy[ix,1]})
    cells=cells.merge(m[['donor_id','status_group','ABO_raw','ABO_group']],on='donor_id',validate='many_to_one')
    cells=cells.iloc[rng.permutation(len(cells))]
    cells.to_csv(out/'UMAP_DISPLAY_SOURCE.tsv.gz',sep='\t',index=False)
pd.DataFrame(counts).to_csv(out/'DONOR_DISPLAY_COUNTS.tsv',sep='\t',index=False)
(out/'EXTRACTION.json').write_text(json.dumps({'h5ad':str(src),'h5ad_bytes':src.stat().st_size,'metadata':str(meta),'metadata_sha256':hashlib.sha256(meta.read_bytes()).hexdigest(),'embedding':'obsm/X_umap; unchanged','seed':20260916,'cap_per_donor':600,'donors':len(m),'display_cells':len(cells),'full_cells':sum(x['total_cells'] for x in counts),'scope':'Only Healthy/COVID O/NonO donors used in existing composition analysis. Display sampling only, no inferential use.'},indent=2))
print((out/'EXTRACTION.json').read_text())
