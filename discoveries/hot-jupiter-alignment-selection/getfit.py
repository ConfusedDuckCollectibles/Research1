from urllib.request import urlopen
from urllib.parse import urlencode
p='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
q="""select pl_name, pl_orbper, pl_orbincl, pl_orbinclerr1, pl_orbinclerr2 from pscomppars where pl_name in ('CoRoT-20 b','HAT-P-2 b','HAT-P-13 b','HAT-P-17 b','HATS-59 b','HD 118203 b','K2-232 b','KELT-6 b','WASP-8 b','WASP-22 b','WASP-34 b','WASP-53 b','WASP-67 b','WASP-68 b','WASP-81 b','WASP-99 b','WASP-132 b')"""
print(urlopen(p+'?'+urlencode({'query':q,'format':'csv'}),timeout=15).read().decode(),end='')
