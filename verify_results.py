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
local=read('stress')
assert len(local)==54 and (local.p95<=local.p99).all() and (local.p99<=local.p999).all()
for load,kind in [('compression','rounded'),('combined','rounded'),('shear','fcc')]:
    table=local[local.load==load].pivot(index='grid',columns='kind',values='p99')
    assert table.idxmin(axis=1).eq(kind).all()
paired=read('paired_size')
assert paired.trials.eq(8).all() and len(paired)==10
assert paired[paired.kind=='rounded'].paths.tolist()==[7,1]
assert not read('wall').path.any() and not read('registration').path.any()
print('Local stress and sampling checks passed.')
cuts=read('groove_summary')
assert len(cuts)==48 and not cuts.duplicated(['base','kind','seed']).any()
assert (cuts.at_half<=cuts.at_three_quarters).all()
fine=cuts.query('base==40').pivot(index='seed',columns='kind',values='first')
assert (fine['rounded']>fine.fcc).sum()==7 and (fine.neovius==0).sum()==4
np.testing.assert_allclose(fine.median()[['rounded','fcc','neovius']],[161.5/240,106.5/240,2.5/240])
for base in [30,40]:
    raw=read(f'groove_{base}').query('sub==4')
    assert len(raw)==24*16*base
    first=raw.groupby(['kind','seed']).depth.min()/(6*base)
    saved=cuts[cuts.base==base].set_index(['kind','seed'])['first']
    np.testing.assert_allclose(first,saved.loc[first.index])
print('Groove archive checks passed.')
sweep=read('loading')
assert len(sweep)==405 and not sweep.duplicated(['kind','grid','ratio','degrees']).any()
np.testing.assert_allclose(sweep.normal_scale*sweep.p99,1)
for angle,leader in [(0,'fcc'),(45,'rounded')]:
    subset=sweep[(sweep.ratio==.6)&(sweep.degrees==angle)]
    assert subset.pivot(index='grid',columns='kind',values='p99').idxmin(axis=1).eq(leader).all()
blank=read('pilot_blank')
assert len(blank)==27 and blank.code.nunique()==27 and blank.iloc[:,5:].isna().all().all()
assert blank.groupby('block').role.nunique().eq(9).all()
print('Loading and blank laboratory plan checks passed.')
cal=read('noise_blank')
assert len(cal)==6 and cal.pair.nunique()==6 and cal.iloc[:,1:].isna().all().all()
slots=read('slot')
assert len(slots)==42
recess=slots.query('depth_um==0.15 and D_um2_s==780 and domain_um==1800').pivot(index='width_um',columns='level',values='slot_nA')
assert len(recess)==6 and recess[2].is_monotonic_increasing
assert (recess[1]/recess[2]-1).abs().max()<.0075
assert 14<recess.loc[1,2]<15
print('Calibration sheet and strip-current checks passed.')
