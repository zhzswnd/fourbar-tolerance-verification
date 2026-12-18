"""Recover the original deposit and verify every file with Python 3.9+."""
import base64
import hashlib
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO

ROOT = Path(__file__).resolve().parent
SHA256 = '434873053caae6bd74189b95a0668df1fae521e248939c22b101a897808c3f21'
archive = ROOT / 'MMT_R12_research_data.zip'
data = base64.b64decode(b''.join((ROOT / 'archive.b64').read_bytes().split()), validate=True)
if hashlib.sha256(data).hexdigest() != SHA256:
    raise ValueError('Archive checksum mismatch')
with ZipFile(BytesIO(data)) as z:
    manifest = dict(line.split('  ', 1)[::-1] for line in z.read('SHA256SUMS').decode().splitlines())
    if set(manifest) != set(z.namelist()) - {'SHA256SUMS'} or len(manifest) != 169:
        raise ValueError('Unexpected file list')
    for name, digest in manifest.items():
        if hashlib.sha256(z.read(name)).hexdigest() != digest:
            raise ValueError(name)
    print('Verified all 169 files in the R12 deposit.')
    if archive.exists():
        if archive.read_bytes() != data:
            raise FileExistsError(archive)
    else:
        with archive.open('xb') as f:
            f.write(data)
    out = ROOT / 'R12'
    if out.exists():
        print('R12 already exists. Existing files were left unchanged.')
    else:
        out.mkdir()
        z.extractall(out)
        print('Extracted the deposit into R12. Run the checks from that directory.')
