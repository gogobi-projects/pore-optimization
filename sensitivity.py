"""Pilot sensitivity screen for a fixed aperture. No instrument control."""
from pilot import score,plan,math,st,csv,sys,write
from pathlib import Path

def screen(rows,floor_nA):
    if not math.isfinite(floor_nA) or floor_nA<=0:
        raise ValueError('Provide a positive measured current noise floor in nA')
    status=score(rows)
    if len({float(r['aperture_mm2']) for r in rows})!=1:
        raise ValueError('This comparison requires a common aperture')
    current={(str(r['block']),r['role']):1000*(float(r['probe_uA'])-float(r['electrolyte_uA'])) for r in rows}
    out=[]
    for role in ['dense','intact','sham']:
        diff=[current[b,'window']-current[b,role] for b in ['1','2','3']]
        scatter=st.stdev(diff)
        margin=3*max(scatter,floor_nA)
        out.append(dict(control=role,gap1_nA=diff[0],gap2_nA=diff[1],gap3_nA=diff[2],
                        mean_nA=st.mean(diff),sd_nA=scatter,margin_nA=margin,
                        separated=min(diff)>0 and st.mean(diff)>margin))
    passed=all(s['block_ok'] for s in status) and all(o['separated'] for o in out)
    return [dict(**o,pilot_screen_pass=passed) for o in out]

def test():
    rows=list(plan())
    for r in rows:
        r.update(aperture_mm2=7.07,probe_uA={'bare_start':3.4,'bare_end':3.4,'window':.014}.get(r['role'],0),
                 electrolyte_uA=0,control_ok='yes',thickness_nm=150,depth_nm=75)
    assert screen(rows,2)[0]['pilot_screen_pass']
    assert not screen(rows,5)[0]['pilot_screen_pass']
    next(r for r in rows if r['role']=='sham')['probe_uA']=.013
    assert all(o['block_ok'] for o in score(rows))
    assert not screen(rows,2)[0]['pilot_screen_pass']
    print('Synthetic checks passed including unstable sham and noisy instrument')

if __name__=='__main__':
    if sys.argv[1:]==['--test']:
        test()
    elif len(sys.argv)==4:
        with open(sys.argv[1],encoding='utf-8-sig',newline='') as f:
            report=screen(list(csv.DictReader(f)),float(sys.argv[2]))
        write(Path(sys.argv[3]),list(report[0]),report)
        print('Control separation passed' if report[0]['pilot_screen_pass'] else 'Inconclusive control separation')
    else:
        raise SystemExit('Use --test or INPUT.csv FLOOR_nA OUTPUT.csv')
