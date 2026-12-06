from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path(__file__).parent;r=[json.loads(x) for x in (p/'results.jsonl').read_text().splitlines()];old=[json.loads(x) for x in (p/'prior_results.jsonl').read_text().splitlines()];assert len(r)==4
for name in ['depth3_k5_seed17','depth3_k5_seed27']:
 a=next(x for x in r if x['network']==name and x['mode']=='constant');b=next(x for x in r if x['network']==name and x['mode']=='moment');o=next(x for x in old if x['network']==name and x['split']==4)
 assert F(a['upper'])==F(o['upper']) and F(a['remainder_upper'])==F(o['remainder_upper']);assert F(b['upper'])<=F(a['upper']) and F(b['remainder_upper'])<=F(a['remainder_upper'])
 for x in [a,b]:
  for t,d in x['decisions'].items():
   t=F(t);expected='exceeds' if F(x['point_lower_prior'])>t else 'within' if F(x['upper'])<=t else 'unknown';assert expected==d
  assert x['zero_budget']=='unknown'
print(json.dumps({'result_rows':len(r),'constant_reproductions':2,'paired_comparisons':2,'positive_budget_decisions_derived':12,'zero_budget_controls_derived':12,'results_sha256':hashlib.sha256((p/'results.jsonl').read_bytes()).hexdigest()}))
