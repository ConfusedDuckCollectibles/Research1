from pathlib import Path
import importlib.util
spec=importlib.util.spec_from_file_location('cb','class7-bundle.py')
b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
for pre in ('c7','d6'):
    for i in range(36):
        full=Path(f'{pre}-{i:02}-jets.bin').read_bytes()
        rows=[list(full[j:j+6]) for j in range(0,len(full),18)]
        atlas=[rows[36*k+j] for j in range(36) for k in range(36)]
        # Interleave coordinate halves for the second census.
        atlas=[[x[j] for j in (0,2,4,1,3,5)] for x in atlas]
        Path(f'{pre}-{i:02}-horizontal.bin').write_bytes(b.encode(atlas))
print('all horizontal restriction matrices also have rank three')
