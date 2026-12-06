from fractions import Fraction as F
from pathlib import Path
import json,hashlib,datetime
p=Path(__file__).parent;rs=[json.loads(s) for s in (p/'results.jsonl').read_text().splitlines()];cs=[json.loads(s) for s in (p/'cells.jsonl').read_text().splitlines()];assert len(rs)==4 and len(cs)==96
for r in rs:
 group=sorted((x for x in cs if x['network']==r['network'] and x['mesh']==r['mesh']),key=lambda x:x['cell']);assert len(group)==r['mesh'];h=F(1,r['mesh']);y=F(0);s=F(group[0]['left_slope']);maximum=F(0)
 for i,x in enumerate(group):
  assert x['cell']==i and F(x['left_value'])==y and F(x['left_slope'])==s;d,t=F(x['delta']),F(x['peak_t']);assert d>=0 and 0<=t<=h
  if 0<t<h:assert s-d*t==0
  else:assert (t==0 and s<=0) or (t==h and s-d*h>=0) or d==0
  peak=y+s*t-d*t*t/2;assert peak==F(x['peak']);maximum=max(maximum,peak);y=y+s*h-d*h*h/2;s-=d*h;assert y==F(x['right_value'])
 assert y==0 and maximum==F(r['green_exact']) and maximum<=F(r['certifier_du']) and r['covers'] and r['zero_fault_detected']
ns=['config.json','driver.py','previous.jsonl','check.py','results.jsonl','cells.jsonl','HANDOFF.md','verify.py'];(p/'readback.json').write_text(json.dumps({'end_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'runs':len(rs),'cells':len(cs),'sha256':{n:hashlib.sha256((p/n).read_bytes()).hexdigest() for n in ns}},indent=2)+'\n');print('verified',len(rs),'runs',len(cs),'cells')
