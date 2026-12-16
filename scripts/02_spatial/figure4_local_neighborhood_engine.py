import os, sys, json, gzip, csv
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

input_path = sys.argv[1]
output_path = sys.argv[2]
radii = [float(x) for x in sys.argv[3].split(',')]
chunk_size = int(sys.argv[4])

classes = ['B','T','Plasma','FDC_like','Endothelial','CAF','Epithelial','Other']
class_to_idx = {c:i for i,c in enumerate(classes)}

df = pd.read_csv(
    input_path, sep='\t', compression='gzip',
    dtype={
        'panel_source':str,'patient_id':str,'group4':str,'raw_cell_id':str,
        'seurat_cell_id':str,'core_id':str,'distance_zone':str,
        'fine_distance_bin':str,'broad_class':str
    }
)

required = ['panel_source','patient_id','group4','raw_cell_id','seurat_cell_id','core_id','x_um','y_um','broad_class']
missing = [c for c in required if c not in df.columns]
if missing:
    raise RuntimeError(f'Missing neighborhood input columns: {missing}')

fieldnames = [
    'panel_source','patient_id','group4','core_id','raw_cell_id','seurat_cell_id',
    'distance_zone','fine_distance_bin','focal_class','radius_um','neighbor_count'
]
for cls in classes:
    fieldnames.extend([f'count_{cls}', f'frac_{cls}'])

group_cols = ['panel_source','patient_id','group4','core_id']
total_output_rows = 0
groups_processed = 0

with gzip.open(output_path, 'wt', newline='') as fh:
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\t', extrasaction='ignore')
    writer.writeheader()

    for group_index, (keys, sub) in enumerate(df.groupby(group_cols, sort=True, observed=True)):
        panel, patient, group4, core_id = keys
        sub = sub.reset_index(drop=True)
        coords = sub[['x_um','y_um']].to_numpy(dtype=float)
        labels = sub['broad_class'].astype(str).to_numpy()
        label_idx = np.array([class_to_idx.get(x, class_to_idx['Other']) for x in labels], dtype=np.int16)
        tree = cKDTree(coords)
        n_cells = len(sub)
        groups_processed += 1

        for radius in radii:
            for start_idx in range(0, n_cells, chunk_size):
                end_idx = min(start_idx + chunk_size, n_cells)
                neigh_lists = tree.query_ball_point(coords[start_idx:end_idx], r=radius, workers=-1)
                chunk_rows = []

                for offset, neigh in enumerate(neigh_lists):
                    focal = start_idx + offset
                    if len(neigh) > 0:
                        arr = np.asarray(neigh, dtype=np.int64)
                        arr = arr[arr != focal]
                    else:
                        arr = np.asarray([], dtype=np.int64)

                    if len(arr) > 0:
                        counts = np.bincount(label_idx[arr], minlength=len(classes)).astype(float)
                        total = float(counts.sum())
                        fracs = counts / total
                    else:
                        counts = np.zeros(len(classes), dtype=float)
                        total = 0.0
                        fracs = np.zeros(len(classes), dtype=float)

                    row = {
                        'panel_source':panel,
                        'patient_id':patient,
                        'group4':group4,
                        'core_id':core_id,
                        'raw_cell_id':sub.at[focal,'raw_cell_id'],
                        'seurat_cell_id':sub.at[focal,'seurat_cell_id'],
                        'distance_zone':sub.at[focal,'distance_zone'] if 'distance_zone' in sub.columns else None,
                        'fine_distance_bin':sub.at[focal,'fine_distance_bin'] if 'fine_distance_bin' in sub.columns else None,
                        'focal_class':sub.at[focal,'broad_class'],
                        'radius_um':radius,
                        'neighbor_count':int(total)
                    }
                    for ci, cls in enumerate(classes):
                        row[f'count_{cls}'] = int(counts[ci])
                        row[f'frac_{cls}'] = float(fracs[ci])
                    chunk_rows.append(row)

                writer.writerows(chunk_rows)
                total_output_rows += len(chunk_rows)

print(json.dumps({
    'input_cells':len(df),
    'output_rows':total_output_rows,
    'radii':radii,
    'groups':groups_processed
}))
