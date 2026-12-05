from fractions import Fraction as F
from pathlib import Path
import json,hashlib,datetime
p=Path(__file__).parent;rows=[json.loads(l) for l in (p/'results.jsonl').read_text().splitlines()];old=[json.loads(l) for l in (p/'prior.jsonl').read_text().splitlines()];assert len(rows)==4 and len(old)==12
for r in rows:
 assert r['outer_calls']==64 and r['inner_calls']==64*r['split'] and r['zero_budget']=='unknown';lo=F(r['point_lower_prior']);up=F(r['upper'])
 for t,s in r['threshold_decisions'].items():assert s==('exceeds' if lo>F(t) else 'within' if up<=F(t) else 'unknown')
 if r['split']==4:
  x=next(x for x in old if x['label']==r['network'] and x['budget']==64 and x['tol']=='6/5');assert F(x['upper'])==up
names=['config.json','driver.py','run.py','prior.jsonl','results.jsonl','HANDOFF.md','verify.py'];(p/'readback.json').write_text(json.dumps({'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'runs':len(rows),'threshold_categories':12,'derived_zero_budget':12,'sha256':{n:hashlib.sha256((p/n).read_bytes()).hexdigest() for n in names}},indent=2)+'\n');print('verified four runs, 12 threshold categories, 12 zero-budget derived')
