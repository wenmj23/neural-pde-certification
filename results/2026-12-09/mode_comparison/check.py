from pathlib import Path
from fractions import Fraction as F
import json,collections
p=Path(__file__).resolve().parent
rows=[json.loads(s) for f in ('shallow.jsonl','deep.jsonl') for s in (p/f).read_text().splitlines()];assert len(rows)==18
pairs={}
for r in rows:
 k=(r['network'],r['mesh'],r['split']);pairs.setdefault(k,{})[r['mode']]=r
 assert F(r['L'])<=F(r['U']) and r['r4_calls']==64
 assert r['decision']==('within' if F(r['U'])<=F(1,1000) else 'exceeds' if F(r['L'])>F(1,1000) else 'unknown')
out=[]
for k,v in sorted(pairs.items()):
 assert set(v)=={'constant','moment'};a,b=v['constant'],v['moment'];assert a['decision']==b['decision'] and a['residual_evaluations']==b['residual_evaluations'];ratio=F(b['D'])/F(a['D']);assert ratio<1
 out.append({'network':k[0],'mesh':k[1],'split':k[2],'decision':a['decision'],'derivative_calls_each':64,'residual_calls_each':a['residual_evaluations'],'moment_over_constant_D':str(ratio)})
assert len(out)==9
(p/'checked.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in out));print('18 source records, 9 paired results; decisions and exact D ratios checked')
