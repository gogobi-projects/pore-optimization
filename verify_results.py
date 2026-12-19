"""Quick offline checks on included results. Run from any directory with pandas and NumPy."""
from pathlib import Path
import re
import pandas as pd
import numpy as np

root = Path(__file__).resolve().parent
for path in root.glob('*.py'):
    compile(path.read_bytes(),str(path),'exec')
for path in root.glob('*.md'):
    for link in re.findall(r'\]\(([^)]+)\)',path.read_text(encoding='utf-8')):
        if link.startswith('#'):
            headings = re.findall(r'^#+ (.+)$', path.read_text(encoding='utf-8'), re.M)
            assert link[1:] in [s.lower().replace(' ', '-') for s in headings],link
        elif not link.startswith('https://'):
            assert (root/link).is_file(),link

def read(name):
    return pd.read_csv(root/(name+'.csv'))

raw = pd.concat([read('rough_'+key) for key in ('fine','margin','stress')])
raw = raw.drop_duplicates()
assert not raw.duplicated(['seed','target','rms']).any()
assert (raw.path == (raw.glass>0)).all()
summary = raw.groupby(['target','rms']).agg(trials=('path','size'),paths=('path','sum'),
                                           mean_access=('access','mean'),max_access=('access','max'))
pd.testing.assert_frame_equal(summary.reset_index(),read('disorder_summary'))
assert summary.xs(.24,level='rms').paths.tolist()==[0,3,23]
assert read('rough_holdout').groupby('target').path.sum().tolist()==[0,0,6]
equal = read('equal_silica')
assert len(equal)==48 and not equal.path.any()
pins=read('pinholes').query('grid==120 and spacing==10')
assert pins.groupby('depth').path.sum().tolist()==[0,0,75,153,256]
with np.load(root/'access_depth.npz',allow_pickle=False) as profiles:
    access=read('access')
    np.testing.assert_allclose([profiles[str(i)].mean() for i in access.index],access.water_volume)
print('Passed Python syntax, local links, disorder, holdout, equal silica, pinhole and depth archive checks.')
bench=read('benchmark_access')
assert len(bench)==288 and not bench.duplicated(['grid','kind','seed','rms']).any()
assert (bench.path==(bench.glass>0)).all()
stats=bench.query('grid==64').groupby(['kind','rms']).agg(access=('access','mean'),changed=('changed','mean'),paths=('path','sum'))
pd.testing.assert_frame_equal(stats.reset_index(),read('benchmark_summary'))
assert len(read('benchmark'))==12 and len(read('benchmark_bias'))==3
print('Matched-pore data checks passed.')
