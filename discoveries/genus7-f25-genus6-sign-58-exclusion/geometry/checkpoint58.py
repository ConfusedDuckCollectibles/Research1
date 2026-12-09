"""Resolved plaintext or gzip geometry checkpoints, identical content hashes."""
import gzip, hashlib
from pathlib import Path
def locate(directory,stem):
    raw=Path(directory)/(stem+'.out')
    gz=Path(directory)/(stem+'.out.gz')
    if raw.exists() and gz.exists(): raise RuntimeError(f'duplicate checkpoint: {stem} in {directory}')
    return gz if gz.exists() else raw
def open_data(path,mode='rt'):
    return gzip.open(path,mode) if path.suffix=='.gz' else path.open(mode.replace('t',''))
def hash_data(path):
    with open_data(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def last_line(path):
    if path.suffix!='.gz':
        import subprocess
        return subprocess.check_output(['tail','-n','1',path],text=True)
    with open_data(path) as f:
        last=''
        for last in f:pass
    return last
