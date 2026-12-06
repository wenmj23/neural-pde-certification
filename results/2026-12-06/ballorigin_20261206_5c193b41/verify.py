from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json,hashlib
p=Path(__file__).parent; rows=[json.loads(x) for x in (p/'results.jsonl').read_text().splitlines()];assert len(rows)==6
nodes=[F(0),F(1,3),F(2,3),F(1)]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
basis=[]
for i,t in enumerate(nodes):
 q=[F(1)];d=F(1)
 for j,u in enumerate(nodes):
  if i!=j:q=mul(q,[-u,F(1)]);d*=t-u
 basis.append([v/d for v in q])
for row in rows:
 box=[tuple(map(F,x)) for x in row['actual_nodes']];outer=[tuple(map(F,x)) for x in row['exported_nodes']];co=[tuple(map(F,x)) for x in row['actual_coeff']];assert all(L<=a<=b<=U for (a,b),(L,U) in zip(box,outer))
 for corner in product(*box):
  for j,(lo,hi) in enumerate(co):
   v=sum((corner[k]*basis[k][j] for k in range(4)),F(0));assert lo<=v<=hi
failure=json.loads((p/'prior_failure.json').read_text());r=next(x for x in rows if x['network']==failure['network'] and x['cell']==failure['cell']);assert r['exported_nodes']==failure['node_bounds']
# Prior outer coefficient endpoint versus its exact ball endpoint is an outer enclosure.
assert all(F(a)<=F(c)<=F(d)<=F(b) for (a,b),(c,d) in zip(failure['coeff_bounds'],r['actual_coeff']))
miss=[j for j,(v,(a,b)) in enumerate(zip(map(F,failure['corner_coeff']),failure['coeff_bounds'])) if not F(a)<=v<=F(b)];assert miss==failure['failed_indices'] and miss
print(json.dumps({'records':len(rows),'original_box_corner_checks':96,'coefficient_checks':384,'strict_nodes':sum(x['node_export_strictly_wider'] for x in rows),'prior_failure_reproduced':miss,'sha256':hashlib.sha256((p/'results.jsonl').read_bytes()).hexdigest()}))
