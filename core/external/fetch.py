"""Optional off-cluster integrity check or restoration of missing S3/S5. Python >=3.9.
No upload or network connection is needed for the analysis job.
"""
from pathlib import Path
import hashlib, urllib.request, zipfile, io
files = {
    "msystems.00452-24-s0004.xlsx": "55c6b9468649da8af19ace2e42155e6f6adbf196f8f20469b9e42eba6c9b9c4b",
    "msystems.00452-24-s0006.xlsx": "f9c4463541f1720405ef7372ec13ea0ccb702ed30941668179325d83ac2c5fde",
}
for name, expected in files.items():
    path = Path(__file__).resolve().parent / name
    if path.exists():
        data = path.read_bytes()
    else:
        with urllib.request.urlopen("https://pmc-oa-opendata.s3.amazonaws.com/PMC11748496.1/"+name, timeout=120) as h:
            data = h.read()
    if hashlib.sha256(data).hexdigest() != expected or zipfile.ZipFile(io.BytesIO(data)).testzip():
        raise ValueError("Verify release before use: "+name)
    if not path.exists():
        with path.open("xb") as h:
            h.write(data)
    print("OK",name)
