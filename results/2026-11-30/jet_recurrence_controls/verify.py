from pathlib import Path
from fractions import Fraction as F
import json,hashlib,datetime
p=Path(__file__).parent;m=json.loads((p/'manifest.json').read_text());bad=[k for k,v in m.items() if not(p/k).is_file() or hashlib.sha256((p/k).read_bytes()).hexdigest()!=v];rows=[json.loads(x) for x in (p/'results.jsonl').read_text().splitlines()];errors=[]
for r in rows:
 y=list(map(F,r['expected']));z=[F(0)]+list(map(F,r['z']));bb=[[F(k) for k in v] for v in r['bounds']];ok=F(r['y0'])==y[0] and all(l<=v<=u for (l,u),v in zip(bb,y));fault=False
 for n in range(1,7):
  terms=[z[k]*((1 if n-k==0 else 0)-sum((y[i]*y[n-k-i] for i in range(n-k+1)),F(0))) for k in range(1,n+1)];ok=ok and n*y[n]==sum((k*t for k,t in enumerate(terms,1)),F(0));fault=fault or sum(terms,F(0))!=n*y[n]
 if not ok or fault!=r['fault_detected']:errors.append(r['case'])
res={'files':len(m),'bad':bad,'rows':len(rows),'errors':errors,'fault_detected':sum(x['fault_detected'] for x in rows),'manifest_sha256':hashlib.sha256((p/'manifest.json').read_bytes()).hexdigest(),'end_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()};(p/'readback.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
