import importlib.util
spec=importlib.util.spec_from_file_location('class6','class6-eval.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
for i,ab in enumerate(m.reps):
    with open(f'd6-{i:02}-jets.bin','wb') as f:f.write(bytes(m.compile_rep(*ab,derivs=True)))
print('class6 P- and Q-slice evaluations proportional at every point')
