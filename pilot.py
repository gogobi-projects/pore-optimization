"""Generate the blank pilot ledger or score a completed copy. No instrument control."""
from pathlib import Path
import csv,random,sys,math,statistics as st

root=Path(__file__).parent
roles=['bare_start','dense','window','intact','sham','d25','d50','d75','bare_end']
fields='block order code role target_fraction lot thickness_nm tip_id speed_um_s normal_uN lateral_uN angle_deg depth_nm width_um exposed_ito crack spall aperture_mm2 electrolyte_uA probe_uA control_ok trace_file profile_file notes'.split()

def plan():
    rng=random.Random(9561)
    labels=list(range(101,128))
    rng.shuffle(labels)
    for block in range(1,4):
        order=[roles[0],*rng.sample(roles[1:-1],7),roles[-1]]
        for n,role in enumerate(order,1):
            yield dict(block=block,order=n,code=f'P{labels.pop()}',role=role,
                       target_fraction={'d25':.25,'d50':.5,'d75':.75}.get(role,''))

def score(rows):
    if len(rows)!=27 or len({r['code'] for r in rows})!=27:
        raise ValueError('Expected 27 unique coupon IDs')
    results=[]
    for b in ['1','2','3']:
        g={r['role']:r for r in rows if str(r['block'])==b}
        if set(g)!=set(roles): raise ValueError('Missing or repeated condition')
        current={}
        for role,r in g.items():
            area=float(r['aperture_mm2'])
            if not math.isfinite(area) or area<=0: raise ValueError('Check aperture')
            current[role]=(float(r['probe_uA'])-float(r['electrolyte_uA']))/area
            if not math.isfinite(current[role]): raise ValueError('Check currents')
        ref=st.mean([current['bare_start'],current['bare_end']])
        if ref<=0: raise ValueError('Nonpositive bare response')
        y={k:v/ref for k,v in current.items()}
        ok=(abs(y['bare_start']-y['bare_end'])<=.15 and abs(y['dense'])<=.05
            and y['window']>max(y['dense'],y['sham'],y['intact'])
            and all(r['control_ok'].lower()=='yes' for r in g.values()))
        for role,r in g.items():
            depth=''
            if role.startswith('d') and role!='dense':
                t=float(r['thickness_nm'])
                h=float(r['depth_nm'])
                if not math.isfinite(t+h) or t<=0 or h<0: raise ValueError('Check depth and thickness')
                depth=h/t
            results.append(dict(block=b,code=r['code'],role=role,block_ok=ok,
                actual_fraction=depth,normalized=y[role],minus_sham=y[role]-y['sham']))
    return results

def write(path,columns,rows):
    with path.open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=columns)
        w.writeheader()
        w.writerows(rows)

def selftest():
    rows=list(plan())
    for r in rows:
        r.update(aperture_mm2=2,probe_uA={'bare_start':2,'bare_end':2,'window':.8,
            'dense':.02,'d75':.5}.get(r['role'],.1),electrolyte_uA=0,control_ok='yes',
            thickness_nm=150,depth_nm=75)
    test=score(rows)
    assert all(x['block_ok'] for x in test)
    assert all(abs(x['minus_sham']-.20)<1e-10 for x in test if x['role']=='d75')
    rows[0]['probe_uA']=4
    assert not score(rows)[0]['block_ok']
    print('Synthetic pilot checks passed. No experimental results generated.')

if __name__=='__main__':
    if sys.argv[1:]==['--template']:
        write(root/'pilot_blank.csv',fields,plan())
    elif sys.argv[1:]==['--test']:
        selftest()
    elif len(sys.argv)==3:
        with open(sys.argv[1],newline='',encoding='utf-8-sig') as f:
            results=score(list(csv.DictReader(f)))
        write(Path(sys.argv[2]),list(results[0]),results)
    else:
        raise SystemExit('Use --template, --test or INPUT.csv OUTPUT.csv')
