import hashlib,json,sys
sys.dont_write_bytecode=True
from pathlib import Path
from pipeline.study import run

meta=json.loads(Path('provenance.json').read_text())
assert hashlib.sha256(Path('data/dr25.csv').read_bytes()).hexdigest()==meta['sha256']
t=run()
for name,table in t.items():
    assert table.to_csv(index=False)==Path('data/'+name+'.csv').read_text(),name
s=t['summary'].iloc[0]
assert list(s[:6])==[4034,3069,219,198,188,125] and meta['rows']==s.rows
assert [round(v,4) for v in s[6:10]]==[.0947,1.0524,1.0318,.0322]
a=t['tests']
assert a.wins.tolist()==[48,48,27,27,36,37,34,36]
assert a.n.tolist()==[94,94,52,52,70,70,65,65]
for r in a.iloc[:2].itertuples():
    assert [round(x,4) for x in (r.lo,r.hi,r.p,r.adj)]==[.4054,.6152,.4590,.9179]
assert a.own[:2].round(5).tolist()==[.27858,.19959]
assert a.other[:2].round(5).tolist()==[.28501,.19860]
b=t['recovery']
assert (b.power*4000).round().tolist()==b.rejections.tolist()==[130,548,1311,2500,3476]
assert b.f.tolist()==[0,.25,.5,.75,1]
assert b.retained.round(2).tolist()==[94,91.95,89.97,87.97,85.89]
assert b.power.tolist()==[.0325,.137,.32775,.625,.869]
assert b.lo.round(4).tolist()==[.0272,.1265,.3132,.6098,.8581]
assert b.hi.round(4).tolist()==[.0385,.1480,.3425,.6400,.8793]
import numpy as np
from pipeline.study import matrix
m=t['matched']
assert s.iloc[10:].round(2).tolist()==[4.84,2.95,1.80]
p,k,S,T=[matrix(m,c) for c in ('p','k','s','T')]
central=24*p/np.pi*np.arcsin((1+k)/(m.a.values[:,None]*p**(2/3)))
assert m.kepid[(S*np.sqrt(central/T)<10).any(1)].tolist()==[8613535]
assert (len(m)//2-a.n[:2]==0).all()
d=t['diagnostics']
assert d.wins.tolist()==[40,41,44,44] and d.n.tolist()==[79,79,94,94]
g=t['grid']
assert len(g)==55 and (g.n==93).all() and (g.observed==47).all() and (g.repeats==10000).all()
assert np.array_equal(g.p_lower,(1+g.tail_count)/(1+g.repeats))
assert np.array_equal(g.power,g.rejections/g.repeats)
assert set(zip(g.sigma[g.excluded],g.f[g.excluded]))=={(0,1),(.05,1),(.1,1),(.15,1),(0,.75),(.05,.75)}
h=g[g.f==1]
assert h.power.tolist()==[.8945,.8119,.685,.5588,.4445,.3647,.1608,.1025,.0647,.0434,.0323]
assert h.p_lower.round(4).tolist()==[.0021,.0045,.0139,.0361,.0599,.0915,.257,.3412,.4339,.5101,.561]
assert h.tail_lo.round(4).tolist()[3:5]==[.0324,.0552]
assert h.tail_hi.round(4).tolist()[3:5]==[.0398,.0646]
assert Path('paper/gridrows.tex').read_text().splitlines()==[
    f'{r.sigma:.2f} & {r.mean_win:.4f} & {r.power:.4f} & {r.lo:.4f}--{r.hi:.4f} & {r.p_lower:.4f}'+r' \\'
    for r in h.itertuples()]
print('Archive, full tables, reported bounds, diagnostics and generated table verified.')
