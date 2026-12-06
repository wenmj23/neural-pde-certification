from pathlib import Path
from fractions import Fraction as F
import hashlib,json
p=Path(__file__).parent;r=[json.loads(x) for x in (p/'results.jsonl').read_text().splitlines()];old=[json.loads(x) for x in (p/'prior_cells.jsonl').read_text().splitlines()];assert len(r)==32 and len({(x['network'],x['cell']) for x in r})==32
for x in r:
 parts=[tuple(map(F,y)) for y in x['parts']];assert len(parts)==4 and all(parts[j][1]==parts[j+1][0] for j in range(3));i=x['cell'];assert parts[0][0]<=F(i,16) and parts[-1][1]>=F(i+1,16);K=max(k for a,b,k in parts);assert K==F(x['K']);needed=K*F(1,16)**4/1944;assert needed==F(x['required_shape_amplitude']);assert F(x['delta'])-needed==F(x['margin'])>=0
 ref=next(y for y in old if y['network']==x['network'] and y['cell']==i);assert F(ref['delta'])==F(x['delta'])
assert all(F(x['K'])*F(1,16)**4/2000<F(x['required_shape_amplitude']) for x in r if F(x['K'])>0)
print(json.dumps({'records':len(r),'subintervals':128,'coverage_checks':32,'amplitude_checks':32,'smaller_constant_fault_detected':True,'sha256':hashlib.sha256((p/'results.jsonl').read_bytes()).hexdigest()}))
