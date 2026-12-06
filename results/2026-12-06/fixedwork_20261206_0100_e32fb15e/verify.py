from pathlib import Path
from fractions import Fraction as F
import json,hashlib,datetime
p=Path(__file__).parent;rs=[json.loads(s) for s in (p/'results.jsonl').read_text().splitlines()];prior=[json.loads(s) for s in (p/'reference.jsonl').read_text().splitlines()];assert len(rs)==4 and len(prior)==4
for r in rs:
 ref=next(x for x in prior if x['network']==r['network'] and x['split']==1);assert r['inner_calls']==64 and r['mesh']*r['split']==64 and F(r['point_lower_prior'])==F(ref['point_lower_prior']);assert r['residual_calls']==3*r['mesh']+1
 for t,v in r['decisions'].items():assert v==('exceeds' if F(r['point_lower_prior'])>F(t) else 'within' if F(r['upper'])<=F(t) else 'unknown')
 assert r['zero_budget']=='unknown'
n=['config.json','driver.py','run.py','results.jsonl','reference.jsonl','HANDOFF.md','verify.py'];(p/'readback.json').write_text(json.dumps({'end_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'fresh_records':len(rs),'reference_records':len(prior),'sha256':{k:hashlib.sha256((p/k).read_bytes()).hexdigest() for k in n}},indent=2)+'\n');print('verified',len(rs),'fresh',len(prior),'reference')
