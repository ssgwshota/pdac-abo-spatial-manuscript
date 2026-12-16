import csv,json,hashlib
from pathlib import Path
root=Path('/path/to/project/runs/test/Xenium_new4_QC_v2_JUx1bf/results')
sets={'fixed3':['HK2','PKM','SLC2A1'],'T_proliferation13':['BIRC5','CCNA2','CCNB1','CCNB2','CDK1','CENPF','FOXM1','MKI67','PCNA','RRM2','STMN1','TOP2A','UBE2C'],'CD8_effector3':['GZMB','GZMK','PRF1'],'lineage_checks':['EPCAM','KRT19','KRT8','KRT18','CD3D','CD3E','CD8A','CD8B','MS4A1','CD79A','COL1A1','DCN','PECAM1','VWF','LST1','LYZ']}
out=[]
for s in ['SPECIMEN_01','SPECIMEN_02','SPECIMEN_03','SPECIMEN_04']:
 p=root/s/'gene_crosswalk.tsv';rows=list(csv.DictReader(p.open(),delimiter='\t'));names={r['original_name'] for r in rows}
 out.append({'sample':s,'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'features':len(rows),'coverage':{k:{'present':[g for g in v if g in names],'missing':[g for g in v if g not in names]} for k,v in sets.items()}})
print(json.dumps(out,indent=2))
