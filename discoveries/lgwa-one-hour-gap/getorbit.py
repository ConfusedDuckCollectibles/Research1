import urllib.request,urllib.parse
from datetime import datetime,timedelta,timezone
end=datetime(1980,1,6,tzinfo=timezone.utc)+timedelta(seconds=1420878140-18)
print(end)
a={'format':'text','COMMAND':"'301'",'CENTER':"'500@0'",'EPHEM_TYPE':"'VECTORS'",'REF_PLANE':"'FRAME'",
   'START_TIME':"'2023-11-01'",'STOP_TIME':"'2025-01-16'",'STEP_SIZE':"'1h'",'VEC_TABLE':"'1'",'VEC_CORR':"'NONE'",'OUT_UNITS':"'AU-D'",'CSV_FORMAT':"'YES'",'OBJ_DATA':"'NO'"}
url='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(a)
with urllib.request.urlopen(url,timeout=20) as f:open('moon.txt','wb').write(f.read())
from hashlib import sha256
base='https://raw.githubusercontent.com/jacopok/lgwa-response/06c347c2c6bd321e67ba4c7489597774aea5e0c1/src/lgwa_response/data/'
for name,h in [
 ('LGWA_Nb_psd.txt','db87db27fa282f9d4c7d8cdacafcd6b9f19b4d9184f6c69e9cac7d1f4e42b4b5'),
 ('LGWA_Si_psd.txt','7c4987faeaf4cbd23eab08eb437f5c30a6da60f3b52680838be31075b7c6b136')]:
    with urllib.request.urlopen(base+name,timeout=20) as f:data=f.read()
    if sha256(data).hexdigest()!=h:raise ValueError(name+' hash mismatch')
    with open(name,'wb') as f:f.write(data)
