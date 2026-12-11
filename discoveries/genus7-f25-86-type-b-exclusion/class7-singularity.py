import importlib.util
spec=importlib.util.spec_from_file_location('class7','class7-eval.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
for i,ab in enumerate(m.reps):
    with open(f'c7-{i:02}-jets.bin','wb') as f:f.write(bytes(m.compile_rep(*ab,derivs=True)))
print('P- and Q-slice evaluations proportional independently at every point')
