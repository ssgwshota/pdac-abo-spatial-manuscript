from pathlib import Path
import csv,json,hashlib
import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/pdf/Figure5C_publication_v1';OUT.mkdir(parents=True,exist_ok=True)
base=ROOT/'outputs/figure4_immune_organization_addon_v1/build_figure5bc_clean.py'
code='src='+base.read_text().split('\nsrc=',1)[1]
code=code.split("(OUT/'MANIFEST.json')",1)[0]
code=code.replace("'Selected TLS interior | Fixed 13-gene score'","'Selected TLS interior | Fixed 13-gene cell-cycle / proliferation score'")
code=code.replace("t(22,401,'Selected TLS interior | Fixed 13-gene cell-cycle / proliferation score',11)","t(22,401,'Selected TLS interior | Fixed 13-gene cell-cycle / proliferation score',11)\nt(22,383,'Higher score: greater relative expression of cell-cycle-associated genes in the T-cell population.',9)")
code=code.replace("'Standardized 13-gene score'","'Standardized cell-cycle / proliferation score'")
code=code.replace("'q: BH across seven contrasts per endpoint/panel. Proliferation is not a measure of tumor killing.'","'q: BH across seven contrasts per endpoint/panel. Not a cycling-cell fraction or a tumor-killing assay.'")
exec(compile(code,str(base),'exec'),globals())
(OUT/'MANIFEST.json').write_text(json.dumps({'status':'Score interpretation clarified; values unchanged','builder':str(Path(__file__).resolve()),'builder_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'layout_dependency':str(base),'layout_sha256':hashlib.sha256(base.read_bytes()).hexdigest(),'sources':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [src,eff]},'new_inference':False},indent=2))
