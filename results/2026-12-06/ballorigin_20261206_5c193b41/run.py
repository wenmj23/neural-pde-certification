from pathlib import Path
from fractions import Fraction as F
import hashlib,json,itertools,sys
p=Path(__file__).parent;cfg=json.loads((p/'prior_protocol.json').read_text());b=p.parent;r=b/'repo_20261205_1500_c482';sys.path[:0]=[str(b/'round_20261204_deepbudget_2200_0fb8/deps'),str(r/'scripts')]
from flint import arb,ctx
from arb_polynomial_forcing import PolynomialForcing
from arb_cubic_reconstruction import LAGRANGE,NODES
from arb_reconstruction import point
from arb_certification import exact_fraction
ctx.prec=160
fixture=r/'results/2026-12-01/half_hour_verified_20261201/k5deriv/fixture.json';assert hashlib.sha256(fixture.read_bytes()).hexdigest()==cfg['fixture_sha256']
for n,h in cfg['source_hashes'].items():assert hashlib.sha256((r/'scripts'/n).read_bytes()).hexdigest()==h
rows=[]
for name in cfg['network']:
 model=PolynomialForcing(fixture,name,cfg['fixture_sha256'],cfg['source'],bits=160)
 for i in cfg['cells']:
  a=F(i,16);h=F(1,16);vals=[model.residual(point(a+h*t)) for t in NODES];actual=[];outer=[]
  for v in vals:
   m=exact_fraction(v.mid());rad=exact_fraction(v.rad());lo=m-rad;hi=m+rad;L=exact_fraction(v.lower());U=exact_fraction(v.upper());assert L<=lo<=hi<=U;actual.append((lo,hi));outer.append((L,U))
  coef=[]
  for j in range(4):
   x=arb(0)
   for k in range(4):x+=vals[k]*LAGRANGE[k][j].numerator/LAGRANGE[k][j].denominator
   cm=exact_fraction(x.mid());cr=exact_fraction(x.rad());coef.append((cm-cr,cm+cr))
  badinner=[];badouter=[]
  for mode,box,bad in [('actual',actual,badinner),('exported',outer,badouter)]:
   for ix,selection in enumerate(itertools.product(*box)):
    values=[sum((selection[k]*LAGRANGE[k][j] for k in range(4)),F(0)) for j in range(4)]
    for j,(z,(lo,hi)) in enumerate(zip(values,coef)):
     if not lo<=z<=hi:bad.append([ix,j,str(z),str(lo),str(hi)])
  row={'network':name,'cell':i,'actual_nodes':[[str(x),str(y)] for x,y in actual],'exported_nodes':[[str(x),str(y)] for x,y in outer],'actual_coeff':[[str(x),str(y)] for x,y in coef],'bad_actual':badinner,'bad_exported':badouter,'node_export_strictly_wider':sum((L<lo or hi<U) for (lo,hi),(L,U) in zip(actual,outer))}
  rows.append(row);(p/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in rows))
assert not any(r['bad_actual'] for r in rows)
print(json.dumps({'rows':len(rows),'strictly_wider_nodes':sum(r['node_export_strictly_wider'] for r in rows),'export_failures':sum(len(r['bad_exported']) for r in rows),'actual_failures':sum(len(r['bad_actual']) for r in rows)}))
