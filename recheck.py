"""Optional offline update. Supply KEGG flat files as arguments. Existing results are never overwritten."""
from pathlib import Path
import pandas as pd,re,sys
root=Path(__file__).resolve().parent
old=pd.read_csv(root/'core/checks.tsv',sep='\t')
raw=pd.read_csv(root/'core/cache/ALL_sample_data.xlsx.1.tsv',sep='\t',keep_default_na=False).set_index('Index')
assert len(sys.argv)>1
data={}
for name in sys.argv[1:]:
 for row in Path(name).read_text(encoding='utf8').split('///'):
  m=re.search(r'ENTRY\s+(C\d+)',row)
  if m:
   f=re.search(r'FORMULA\s+(\S+)',row)
   n=re.search(r'NAME +(.+?)(?=\n[A-Z])',row,re.S)
   data[m[1]]=(f[1] if f else '-',n[1].split(';') if n else [])
def norm(v):return re.sub('[^a-z0-9]','',v.lower())
def tokens(s):return sorted(re.findall('[A-Z][a-z]?[0-9]*',s)) if re.fullmatch('[A-Za-z0-9]+',s) else []
out=[]
for v,k in zip(old.vendor,old.cid):
 assert raw.loc[v,'cpd_ID']==k
 f,n=data.get(k,('?',[]))
 a=raw.loc[v,'Compounds']
 b=tokens(raw.loc[v,'Formula'])
 fm=bool(b) and b==tokens(f)
 nm=norm(a) in map(norm,n) and not re.search(r'±|\(rs\)',a,re.I)
 out.append([v,k,fm,nm,fm and nm])
z=pd.DataFrame(out,columns=old.columns)
print('Entries returned',len(data),'passing',z.match.sum())
if not z.equals(old):
 print(z.compare(old));raise ValueError('Review differences before changing frozen screen')
print('All vendor codes and frozen eligibility checks agree')
