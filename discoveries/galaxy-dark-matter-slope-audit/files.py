import hashlib
import io
import tarfile
from pathlib import Path
from urllib.request import urlopen

DATA_URL = ('https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-026-03017-y/'
            'MediaObjects/41550_2026_3017_MOESM3_ESM.txt')
SOURCE_URL = 'https://arxiv.org/src/2609.16740v1'
DATA_SHA = '39c41a12c98ca344fe741c5ec99157659ab89f7397efb45232de38fc5f5b0440'
FIG_SHA = '46aa2dc5dd6d286937621a7672e38c5bfb616156c9ab95dcc1b38891029d4f6d'

def inputs(data=None, figure=None):
    def get(url, path):
        return Path(path).read_bytes() if path else urlopen(url, timeout=30).read()
    tab = get(DATA_URL, data)
    if figure:
        fig = Path(figure).read_bytes()
    else:
        with tarfile.open(fileobj=io.BytesIO(get(SOURCE_URL,None)), mode='r:*') as t:
            fig = t.extractfile('figure/gamma_DM.pdf').read()
    assert hashlib.sha256(tab).hexdigest() == DATA_SHA, 'Unexpected publisher table'
    assert hashlib.sha256(fig).hexdigest() == FIG_SHA, 'Unexpected vector figure'
    return tab.decode(), fig
