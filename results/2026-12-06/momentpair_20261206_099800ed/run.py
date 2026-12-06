from pathlib import Path
from fractions import Fraction as F
import sys,json,hashlib,importlib.util
p=Path(__file__).parent;b=p.parent;repo=b/'repo_20261205_1500_c482';sys.path[:0]=[str(b/'round_20261204_deepbudget_2200_0fb8/deps'),str(repo/'scripts')]
from flint import arb,ctx
from arb_polynomial_forcing import PolynomialForcing
from arb_certification import exact_fraction
from arb_reconstruction import point
spec=importlib.util.spec_from_file_location('isolated_driver',p/'prior_driver.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);Combined=mod.Combined
cfg=json.loads((p/'protocol.json').read_text());old=[json.loads(x) for x in (p/'prior_results.jsonl').read_text().splitlines()];source=['-7/13','3/8','-5/9','11/17','-2/7','1/11'];fixture=repo/'results/2026-12-01/half_hour_verified_20261201/k5deriv/fixture.json';sha=hashlib.sha256(fixture.read_bytes()).hexdigest();assert sha=='58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8'
for n in ['driver.py','results.jsonl','config.json']:assert hashlib.sha256((p/('prior_'+n)).read_bytes()).hexdigest()==cfg['prior_hashes'][n]
rows=[];ctx.prec=160
for name in ['depth3_k5_seed17','depth3_k5_seed27']:
 model=PolynomialForcing(fixture,name,sha,source,bits=160);orig=model.r_fourth
 def bound(x):
  a,z=map(exact_fraction,[x.lower(),x.upper()]);return arb(0).union(max(orig(point(a+(z-a)*j/4).lower().union(point(a+(z-a)*(j+1)/4).upper())).abs_upper() for j in range(4)))
 model.r_fourth=bound;v=Combined(model,'constant',subdivision=2,cache=False);cells=v.prepare([F(i,64) for i in range(65)]);ref=next(x for x in old if x['network']==name and x['split']==4);lo=F(ref['point_lower_prior']);assert v.residual_evaluations==193 and v.curvature_evaluations==64
 for mode in ['constant','moment']:
  v.mode=mode;zl,zu,du=v._norms(cells);up=exact_fraction((zu+du).upper());d=exact_fraction(du.upper());dec={t:('exceeds' if lo>F(t) else 'within' if up<=F(t) else 'unknown') for t in cfg['thresholds']};
  if mode=='constant':assert up==F(ref['upper']) and d==F(ref['remainder_upper'])
  rows.append({'network':name,'mode':mode,'upper':str(up),'remainder_upper':str(d),'point_lower_prior':str(lo),'decisions':dec,'zero_budget':'unknown','node_residual_evaluations_shared':193,'derivative_subinterval_evaluations_shared':256})
  (p/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in rows))
assert all(F(rows[i+1]['upper'])<=F(rows[i]['upper']) for i in [0,2])
for x in rows: print(x['network'],x['mode'],float(F(x['upper'])),float(F(x['remainder_upper'])),x['decisions'])
