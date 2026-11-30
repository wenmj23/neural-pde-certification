import json,hashlib,datetime
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).parent;m=json.loads((p/'manifest.json').read_text());bad=[k for k,v in m.items() if not(p/k).is_file() or hashlib.sha256((p/k).read_bytes()).hexdigest()!=v];rows=[json.loads(x) for x in (p/'results.jsonl').read_text().splitlines()];errors=[]
for r in rows:
 ds=list(map(F,r['deltas']));v,d,b=map(F,[r['shaped'],r['constant'],r['bound']]);calc=F(49,90)*d+max(ds)*F(1,16)*F(4147,7962624)
 if b!=calc or v>b or r['zero_correction_detected']!=(v>F(49,90)*d):errors.append(r['case'])
s=json.loads((p/'symbolic_fixed.json').read_text());result={'files':len(m),'bad':bad,'rows':len(rows),'errors':errors,'fault_detected':sum(r['zero_correction_detected'] for r in rows),'symbolic_checks':all(z['second_derivative_match'] for z in s['checks']) and s['continuity'] and s['endpoint_zero'],'manifest_sha256':hashlib.sha256((p/'manifest.json').read_bytes()).hexdigest(),'end_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()};(p/'readback.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
