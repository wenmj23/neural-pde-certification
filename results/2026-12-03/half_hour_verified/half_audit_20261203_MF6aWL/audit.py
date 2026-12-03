import json
from fractions import Fraction as F
from pathlib import Path
cfg=json.loads(Path('config.json').read_text()); rows=[]
def norm(a,b):
 c=1-a+b; pts=[F(0),F(1)]; z=c/2
 if 0<z<1:pts.append(z)
 val=lambda x:x*(1-x)+a*(1-x)+b*x
 return max(abs(val(x)) for x in pts),[str(x) for x in pts]
for aa,bb in cfg['cases']:
 a,b=F(aa),F(bb);exact,pts=norm(a,b);triangle=F(1,4)+max(abs(a),abs(b));t=F(cfg['threshold']); assert exact<=triangle
 rows.append(dict(a=str(a),b=str(b),exact=str(exact),triangle=str(triangle),gap=str(triangle-exact),points=pts,exact_status='satisfied' if exact<=t else 'exceeded',triangle_status='satisfied' if triangle<=t else 'unknown'))
assert rows[1]['exact']=='1/8' and rows[1]['triangle']=='3/8'
assert rows[1]['exact_status']=='satisfied' and rows[1]['triangle_status']=='unknown'
# Incorrectly changing boundary sign would underestimate true norm on the positive-boundary case.
assert norm(F(1,8),F(1,8))[0] > norm(F(-1,8),F(-1,8))[0]
Path('results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in rows));print(json.dumps(rows,indent=2))
