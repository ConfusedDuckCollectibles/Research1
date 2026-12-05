from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

base = 'https://stpubdata.s3.amazonaws.com/tess/public/tid/'
inputs = {
    42: ('2021232031932', '0213', '8c93810e0cfe30ecdfad2759f272a0ddf9d0ac0837336d703ed79c50403de4b6'),
    43: ('2021258175143', '0214', '31beedccda2594c2eb32bea6d18c54bc84f4fb1c36318cd8d681a08afdb0169f'),
    70: ('2023263165758', '0265', 'd7b81f0fba49f0befb72c8855f91cd1edc181a6a65526beae9754b5285095652'),
    71: ('2023289093419', '0266', '53eb4516a39bc17b99fe58942de3fa2e563c5d9104423ba644dc4b68ffe50240'),
}
for sec, (prefix, release, expected) in inputs.items():
    sector = f's{sec:04d}'
    url = f'{base}{sector}/0000/0003/3707/5714/tess{prefix}-{sector}-0000000337075714-{release}-s_lc.fits'
    path = Path(f's{sec}.fits')
    data = path.read_bytes() if path.exists() else urlopen(url, timeout=40).read()
    assert sha256(data).hexdigest() == expected, f'Archive file changed: {url}'
    if not path.exists():
        path.write_bytes(data)
    print(sec, expected, url)
