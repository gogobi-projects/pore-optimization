"""Estimate paired negative-control variation using fresh independent remounts."""
from pilot import csv,sys,math,st,Path,write
columns=['pair','dense_code','sham_code','dense_electrolyte_uA','dense_probe_uA',
         'sham_electrolyte_uA','sham_probe_uA','aperture_mm2','qc','notes']

def estimate(rows,minimum):
    if len(rows)<6 or len(set(r['pair'] for r in rows))!=len(rows):
        raise ValueError('Provide at least six distinct pairs')
    ids=[r[k+'_code'].strip() for r in rows for k in ['dense','sham']]
    if '' in ids or len(set(ids))!=len(ids): raise ValueError('Use unique specimen or site codes')
    areas={float(r['aperture_mm2']) for r in rows}
    if len(areas)!=1 or not all(math.isfinite(v) and v>0 for v in areas):
        raise ValueError('Use one positive aperture')
    if not math.isfinite(minimum) or minimum<=0: raise ValueError('Check minimum difference')
    diffs=[]
    for r in rows:
        if r['qc'].lower()!='yes': raise ValueError('Review technical checks first')
        def current(k):
            return 1000*(float(r[k+'_probe_uA'])-float(r[k+'_electrolyte_uA']))
        d=current('dense')-current('sham')
        if not math.isfinite(d): raise ValueError('Check readings')
        diffs.append(d)
    return max(minimum,st.stdev(diffs))

if __name__=='__main__':
    if sys.argv[1:]==['--template']:
        write(Path(__file__).with_name('noise_blank.csv'),columns,[dict(pair=i+1) for i in range(6)])
    elif sys.argv[1:]==['--test']:
        rows=[dict(pair=i,dense_code=f'D{i}',sham_code=f'S{i}',dense_probe_uA=i*.001,
                   dense_electrolyte_uA=0,sham_probe_uA=0,sham_electrolyte_uA=0,
                   aperture_mm2=7.07,qc='yes') for i in range(6)]
        assert math.isclose(estimate(rows,.1),st.stdev(range(6))) and estimate(rows,5)==5
        print('Synthetic noise checks passed')
    elif len(sys.argv)==3:
        with open(sys.argv[1],encoding='utf-8-sig',newline='') as f:
            print('Paired floor (nA)',estimate(list(csv.DictReader(f)),float(sys.argv[2])))
    else:
        raise SystemExit('Use --test, --template or INPUT.csv MINIMUM_nA')
