"""One command from the project directory. Default uses prepared matrices."""
import argparse,sys,subprocess,json,os,shutil,time
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
p=argparse.ArgumentParser()
p.add_argument('--mode',choices=['prepared','raw','online'],default='prepared')
p.add_argument('--r',default=shutil.which('Rscript') or 'C:/Program Files/R/R-4.4.1/bin/Rscript.exe')
p.add_argument('--vanilla',action='store_true')
args=p.parse_args()
def run(path):
 print(time.ctime(),path,flush=True)
 cmd=[sys.executable] if path.endswith('.py') else [args.r]+(['--vanilla'] if args.vanilla else [])
 subprocess.run(cmd+[path],check=True)
if args.mode!='prepared':
 cells=[c for c in json.loads(Path('scripts/02_tcga/tcga_lihc.ipynb').read_text(encoding='utf8'))['cells'] if c['cell_type']=='code']
 assert 'go_kegg_tcga.R' in ''.join(cells[-1]['source'])
 Path('tcga_batch.R').write_text('\n\n'.join(''.join(c['source']) for c in cells[:-1]),encoding='utf8')
 run('tcga_batch.R')
 run('scripts/01_geo/recount_geo_deg.R')
 run('freeze_panel.R')
 if args.mode=='online':
  for name in ['go_kegg_tcga','go_kegg_geo','ppi_hubs_geo','compare_go_kegg_hubs']:
   run('scripts/05_enrichment/'+name+'.R')
 run('scripts/06_ml/standardize_labels_ab.R')
for f in ['e7.R','scripts/06_ml/e4_e6_robustness.R','scripts/06_ml/compare_rf_svm.py','summary.py','verify.py']:
 run(f)
print('OK',time.ctime())
