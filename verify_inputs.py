from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
for line in (root/'inputs.sha256').read_text().splitlines():
 h,f=line.split('  ',1)
 if hashlib.sha256((root/f).read_bytes()).hexdigest()!=h:raise ValueError('Source file mismatch: '+f)
 print('OK',f)

