"""Fetch just the source matrix from the public 368 MB Zenodo ZIP."""
from pathlib import Path
import hashlib,struct,subprocess,zlib
URL='https://zenodo.org/records/22145272/files/Dataset_Henke_Entanglement.zip?download=1'
name='Data/Figure4a_rho_avg.mat'
off=17193723
end=off+889
reply=subprocess.check_output(['curl','-fsSL','--retry','1','--max-time','25','--max-filesize','4096',
                               '--range',f'{off}-{end}',URL])
assert len(reply)==end-off+1
h=struct.unpack_from('<4s5H3I2H',reply)
assert h[0]==b'PK\x03\x04' and h[3]==8
assert reply[30:30+h[-2]].decode()==name
s=30+h[-2]+h[-1]
raw=zlib.decompress(reply[s:s+590],-15)
assert len(raw)==659 and zlib.crc32(raw)==1662984151
assert hashlib.sha256(raw).hexdigest()=='63169c565eb43830c261c6ea7744cfe788f4dddf012183e51e2dcd700be8c617'
Path(Path(name).name).write_bytes(raw)
print(name,'verified')
