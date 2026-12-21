from pathlib import Path
import sys,os,subprocess,shutil
os.chdir(Path(__file__).resolve().parent)
r=os.getenv('RSCRIPT','Rscript')
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
def run(folder,*args):subprocess.run(list(args),cwd=folder,check=True)
if not Path('result/core/COMPLETE.ok').exists():
 run('core',r,'--vanilla','export_cache.R')
 run('core',r,'--vanilla','run.R','../result/core')
src=Path('models/input');src.mkdir(parents=True,exist_ok=True)
for folder in ['result/core/tables','result/core/data','core/input','core/cache']:
 for f in Path(folder).glob('*.tsv'):shutil.copyfile(f,src/f.name)
def model(n):return subprocess.Popen([sys.executable,'-X','utf8',n+'.py','../result/models'],cwd='models')
procs=[model(k) for k in ['prediction','external']]
run('sensitivity',r,'--vanilla','robust.R','../result/core','../result/exact')
shutil.copyfile('result/exact/03_within_litter_full.tsv',src/'03_within_litter_full.tsv')
procs.append(model('association'))
codes=[p.wait() for p in procs]
if any(codes):raise RuntimeError(f"Model exit codes: {codes}")
print('COMPLETED')

