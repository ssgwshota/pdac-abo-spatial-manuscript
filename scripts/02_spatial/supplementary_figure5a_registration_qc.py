"""Audit DAPI registration in the exact PATIENT_11 CD21 figure crops, without refitting."""
import sys,importlib.util,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd,cv2
from PIL import Image
root=Path(sys.argv[1]);reference=len(sys.argv)>2;out=root/('reference_dapi_qc_v2' if reference else 'local_dapi_qc');out.mkdir(exist_ok=False)
base=Path('/path/to/project')
source=base/'scripts/V4PRJ2_PHENOCYCLER_XENIUM_ALL_CORE_REGISTRATION_v0.1.0.py'
sp=importlib.util.spec_from_file_location('ac',source);ac=importlib.util.module_from_spec(sp);sp.loader.exec_module(ac)
h=ac.load_helper();cv2.setNumThreads(1)
trpath=base/'runs/test/20260903_v4_phenocycler_xenium_all_core_registration_v0.1.1/02_tables/LOCAL_FULLRES_TRANSFORM.tsv'
t=pd.read_csv(trpath,sep='\t',dtype={'slide_key':str})
matrix=t[(t.slide_key=='0097870')&(t.xenium_component==6)].sort_values('row')[['m0','m1','m2']].to_numpy(float)
assert matrix.shape==(3,3)
rows=[]
for f in pd.read_csv(root/('reference_cyan_v1' if reference else 'images_v2')/'FIELD_MANIFEST.tsv',sep='\t').itertuples():
 if reference:
  component=5 if f.stage=='lymphoid' else 2
  matrix=t[(t.slide_key=='0097870')&(t.xenium_component==component)].sort_values('row')[['m0','m1','m2']].to_numpy(float)
 x0,y0,side=int(f.x0),int(f.y0),int(f.side_pixels)
 ph,_,_=h.read_pheno_patch(h.INPUTS['0097870']['qptiff'],x0,y0,side)
 corners=np.array([[x0,y0],[x0+side,y0],[x0,y0+side],[x0+side,y0+side]],float)
 mapped=ac.map_points(matrix,corners)
 xx0,yy0=np.maximum(0,np.floor(mapped.min(axis=0)).astype(int)-128)
 xx1,yy1=np.ceil(mapped.max(axis=0)).astype(int)+128
 xe,_,_=h.read_xenium_patch(h.INPUTS['0097870']['xenium_dapi'],int(xx0),int(yy0),int(xx1),int(yy1))
 p8,x8=h.stretch(ph),h.stretch(xe)
 pm=np.array([[1,0,-xx0],[0,1,-yy0],[0,0,1]])@matrix@np.array([[1,0,x0],[0,1,y0],[0,0,1]])
 warped=cv2.warpAffine(p8,pm[:2].astype(np.float32),(x8.shape[1],x8.shape[0]),flags=cv2.INTER_LINEAR,borderValue=0)
 valid=(warped>0)&(x8>0);corr=float(np.corrcoef(warped[valid],x8[valid])[0,1]) if valid.sum()>10000 else np.nan
 res,kx,kp=ac.landmark_residuals(x8,warped)
 med=float(np.median(res)) if len(res) else np.nan;p95=float(np.percentile(res,95)) if len(res) else np.nan
 status='PASS' if corr>=.45 and len(res)>=40 and med<=2 and p95<=5 else 'REVIEW'
 rgb=np.stack([warped,x8,warped],axis=-1)
 im=Image.fromarray(rgb);im.thumbnail((1400,1400));im.save(out/f'{f.stage}_DAPI_overlay.png')
 rows.append(dict(stage=f.stage,roi=f.roi,correlation=corr,matched_features=len(res),median_um=med,p95_um=p95,status=status))
 pd.DataFrame({'residual_um':res}).to_csv(out/f'{f.stage}_feature_residuals.tsv',sep='\t',index=False)
pd.DataFrame(rows).to_csv(out/'LOCAL_QC.tsv',sep='\t',index=False)
(out/'METHOD.json').write_text(json.dumps(dict(transform=str(trpath),helper=str(source),helper_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),refit=False,method='Existing SIFT feature matching, not independently adjudicated nuclear pairs. Existing 80 full-resolution-pixel (17 um) match-distance filter applies. DAPI local stretches/CLAHE for QC only, not CD21 figures.',colors='PhenoCycler DAPI magenta, Xenium DAPI green; overlap white'),indent=2))
print(pd.DataFrame(rows).to_string(index=False),flush=True)
