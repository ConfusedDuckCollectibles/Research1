'''Fetch source inputs without repackaging their data.'''
from pathlib import Path
from urllib.request import urlretrieve
from urllib.parse import quote
from base64 import b64encode
D='128c5e33-5224-4197-82f0-19dcc95b80a0'
sources={}
for loc in ['greenland','antarctica']:
 name=f'imbie3_{loc}_mm_partitioned.csv'
 key=quote('synth:'+D+':'+b64encode(('/'+name).encode()).decode(),safe='')
 sources[loc+'.csv']='https://ramadda.data.bas.ac.uk/repository/entry/get/'+name+'?entryid='+key
U='https://sealevel.colorado.edu/files/'
for s in (1,2):
 name=f'2026_rel{s}/gmsl_2026rel{s}_seasons_rmvd.txt'
 sources['cu'+('2' if s==2 else '')+'.txt']=U+name
U='https://www.star.nesdis.noaa.gov/socd/lsa/SeaLevelRise/slr/'
sources.update({'noaa.csv':U+'slr_sla_gbl_free_ref_90.csv','noaa_all.csv':U+'slr_sla_gbl_free_all_66.csv'})
for name,url in sources.items():
 if not Path(name).exists():urlretrieve(url,name)
 print(name,url)
