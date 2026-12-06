from fractions import Fraction as F
from pathlib import Path
import json,hashlib
from flint import arb
from arb_polynomial_forcing import PolynomialForcing
from arb_certification import exact_fraction
from arb_reconstruction import point
from driver import Combined
p=Path(__file__).parent;c=json.loads((p/'config.json').read_text());prior=[json.loads(l) for l in (p/'reference.jsonl').read_text().splitlines()];fixture=Path('/workspace/scratch/a6eae6cae132/repo_20261205_1500_c482/results/2026-12-01/half_hour_verified_20261201/k5deriv/fixture.json');sha=hashlib.sha256(fixture.read_bytes()).hexdigest();assert sha=='58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8';rows=[]
for name in c['models']:
 old=next(r for r in prior if r['network']==name and r['split']==1);lo=F(old['point_lower_prior'])
 for mesh,split in [(16,4),(32,2)]:
  model=PolynomialForcing(fixture,name,sha,c['source'],bits=160);orig=model.r_fourth
  def bound(x):
   a,b=map(exact_fraction,[x.lower(),x.upper()]);vals=[orig(point(a+(b-a)*j/split).lower().union(point(a+(b-a)*(j+1)/split).upper())).abs_upper() for j in range(split)];return arb(0).union(max(vals))
  model.r_fourth=bound;v=Combined(model,'constant',subdivision=2,cache=False);z=v.certify([F(i,mesh) for i in range(mesh+1)]);up=exact_fraction(z['upper'].upper());rem=exact_fraction(z['remainder_upper'].upper());dec={t:'exceeds' if lo>F(t) else 'within' if up<=F(t) else 'unknown' for t in c['thresholds']}
  rows.append({'network':name,'mesh':mesh,'split':split,'upper':str(up),'remainder_upper':str(rem),'point_lower_prior':str(lo),'decisions':dec,'zero_budget':'unknown','outer_calls':v.curvature_evaluations,'inner_calls':split*v.curvature_evaluations,'residual_calls':v.residual_evaluations,'seconds':z['elapsed_s']})
(p/'results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));
for r in rows:print(r['network'],r['mesh'],r['split'],float(F(r['upper'])),float(F(r['remainder_upper'])),r['decisions'])
