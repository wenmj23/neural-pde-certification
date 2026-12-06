from pathlib import Path
from fractions import Fraction as F
import sys,json,hashlib
p=Path(__file__).parent;b=p.parent;r=b/'repo_20261205_1500_c482';sys.path[:0]=[str(b/'round_20261204_deepbudget_2200_0fb8/deps'),str(r/'scripts')]
from flint import arb,ctx
from arb_polynomial_forcing import PolynomialForcing
from arb_cubic_reconstruction import CubicVerifier
from arb_certification import exact_fraction
from arb_reconstruction import point
c=json.loads((p/'protocol.json').read_text());prev=json.loads((p/'prior_protocol.json').read_text());old=[json.loads(x) for x in (p/'prior_cells.jsonl').read_text().splitlines()];fixture=r/'results/2026-12-01/half_hour_verified_20261201/k5deriv/fixture.json'
for n,h in c['input_sha256'].items():assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
assert hashlib.sha256(fixture.read_bytes()).hexdigest()==prev['fixture_sha256']
for n,h in prev['source_hashes'].items():assert hashlib.sha256((r/'scripts'/n).read_bytes()).hexdigest()==h
ctx.prec=160;rows=[]
for name in c['networks']:
 model=PolynomialForcing(fixture,name,prev['fixture_sha256'],prev['source'],bits=160);orig=model.r_fourth;record=[]
 def bound(x):
  a,z=map(exact_fraction,[x.lower(),x.upper()]);parts=[]
  for j in range(4):
   l=a+(z-a)*j/4;u=a+(z-a)*(j+1)/4;k=orig(point(l).lower().union(point(u).upper())).abs_upper();parts.append((l,u,exact_fraction(k)))
  record.append(parts);return arb(0).union(max(point(t[2]) for t in parts))
 model.r_fourth=bound;v=CubicVerifier(model,'constant',subdivision=2,cache=False);cells=v.prepare([F(i,16) for i in range(17)]);assert len(record)==len(cells)==16
 for i,(cell,parts) in enumerate(zip(cells,record)):
  assert all(parts[j][1]==parts[j+1][0] for j in range(3));assert parts[0][0]<=F(i,16) and parts[-1][1]>=F(i+1,16)
  K=max(k for _,_,k in parts);delta=exact_fraction(cell['delta'].upper());ref=next(q for q in old if q['network']==name and q['cell']==i);assert delta==F(ref['delta']);need=K*F(1,16)**4/1944;assert delta>=need
  rows.append({'network':name,'cell':i,'parts':[[str(a),str(z),str(k)] for a,z,k in parts],'K':str(K),'required_shape_amplitude':str(need),'delta':str(delta),'margin':str(delta-need)})
 (p/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in rows))
print(json.dumps({'records':len(rows),'subintervals':128,'covers_and_amplitude':32}))
