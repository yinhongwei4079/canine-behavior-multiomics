from pathlib import Path
import shutil,subprocess,sys,os
os.chdir(Path(__file__).resolve().parent)
r=os.getenv('RSCRIPT','Rscript')
subprocess.run([sys.executable,'summary.py'],check=True)
subprocess.run([r,'--vanilla','distances.R'],check=True)
p=Path('result/tables')
p.mkdir(exist_ok=True)
for d in ['core/tables','models','exact']:
 for f in (Path('result')/d).glob('*.tsv'):
  if d!='exact' or f.name.startswith(('03_','10_')):shutil.copy(f,p/f.name)
shutil.copy('core/checks.tsv',p/'Annotation_checks.tsv')
if Path('ratings.csv').exists():
 subprocess.run([r,'--vanilla','agreement.R','ratings.csv',str(p/'S02_dogs.tsv'),str(p)],check=True)
elif any(p.glob('S2[56]_*.tsv')):
 raise RuntimeError('Stale agreement outputs. Start with a clean results directory.')
subprocess.run([r,'--vanilla','ecology.R','../result/ecology'],cwd='core',check=True)
for f in Path('result/ecology/tables').glob('Ecology_*.tsv'):
 shutil.copyfile(f,p/f.name)
subprocess.run([r,'--vanilla','workbook.R'],check=True)
subprocess.run([r,'--vanilla','figures.R','result','result/tables'],check=True)

