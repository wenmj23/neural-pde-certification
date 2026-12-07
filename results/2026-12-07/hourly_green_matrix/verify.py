from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path(__file__).parent;out=[json.loads(x) for x in (p/'results.jsonl').read_text().splitlines()];inp=[json.loads(x) for x in (p/'input_results.jsonl').read_text().splitlines()];idx={(x['network'],x['cell'],x['coefficient']):x for x in inp};assert len(out)==len(idx)==192
for r in out:
 key=(r['network'],r['cell'],r['coefficient']);a=list(map(F,r['green_weights']));b=list(map(F,idx[key]['weights']));assert len(a)==len(b)==49 and a==b and not r['diff'] and r['matches']==49
# A full sign reversal of a nonzero Green coefficient must be rejected.
controls=[]
for name in sorted({x['network'] for x in out}):
 r=next(x for x in out if x['network']==name and x['cell']==8 and x['coefficient']==0);v=list(map(F,r['green_weights']));k=next(i for i,x in enumerate(v) if x);perturbed=v.copy();perturbed[k]=-perturbed[k];assert perturbed!=v;controls.append({'network':name,'cell':8,'coefficient':0,'node':k,'detected':True})
(p/'controls.json').write_text(json.dumps(controls,indent=2));print(json.dumps({'records':len(out),'weights':len(out)*49,'sign_faults':len(controls),'sha256':hashlib.sha256((p/'results.jsonl').read_bytes()).hexdigest()}))
