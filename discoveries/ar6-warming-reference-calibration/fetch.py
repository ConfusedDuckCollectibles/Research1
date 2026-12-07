from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve
from zipfile import ZipFile
archive=Path('archive.zip')
def fetch(path,url,digest):
    if not path.exists():
        urlretrieve(url,path)
    with path.open('rb') as f:
        h=sha256()
        for data in iter(lambda:f.read(1048576),b''):h.update(data)
    if h.hexdigest()!=digest:raise ValueError(f'{path} checksum mismatch')
fetch(archive,'https://zenodo.org/records/22715718/files/code_upload_to_zenodo.zip',
      'dc7b55694028b23e57cc89108843df90f41253c02dcf6268dc397c4a0bb7064d')
prefix='https://static-content.springer.com/esm/art%3A10.1038%2Fs41558-026-02790-y/MediaObjects/'
for n,h in [(7,'bc5e9dd22b3a07b98b9c4e59856e3e05cccb02aa39d3b16881556f6466791a8a'),
            (13,'ecc658ce6e29b64765f9a0392b341c0071ba94f8608fe00a5f2a3d89e32136bb')]:
    fetch(Path(f'M{n}.xlsx'),prefix+f'41558_2026_2790_MOESM{n}_ESM.xlsx',h)
with ZipFile(archive) as z:
    for name in ('1.0_IPM_Prior_posterier_Pseudo_warming_period_2016-2025_ref1850-1900.pkl',
                 '0.5.pseudo-model.15mod.run1-3.nonmasked.Tas.anomalies.46AR6regions_7cont_1glob_176years_1850-2025.pkl'):
        Path(name).write_bytes(z.read('code_upload_to_zenodo/saved_data/'+name))
