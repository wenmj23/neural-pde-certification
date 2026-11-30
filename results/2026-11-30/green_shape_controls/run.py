from pathlib import Path
from fractions import Fraction as F
import random,json
p=Path(__file__).parent;c=json.loads((p/'config.json').read_text());rng=random.Random(c['seed']);A=F(c['average']);C=F(c['correction']);h=F(1,c['mesh_cells']);q=[F(0),-F(2,9),F(11,9),-F(2),F(1)];zones=[(F(0),F(1,3),-1),(F(1,3),F(2,3),1),(F(2,3),F(1),-1)]
def integ(coeff,a,b):return sum((v*(b**(i+1)-a**(i+1))/(i+1) for i,v in enumerate(coeff)),F(0))
def mul(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):z[i+j]+=u*v
 return z
def eval_case(x,ds):
 shaped=F(0);base=F(0)
 for j,delta in enumerate(ds):
  left=j*h;split=(x-left)/h
  for lo,hi,sign in zones:
   cuts=sorted(set([lo,hi]+([split] if lo<split<hi else [])))
   for a,b in zip(cuts,cuts[1:]):
    mid=left+h*(a+b)/2;G=[left*(1-x),h*(1-x)] if mid<=x else [x*(1-left),-x*h];w=[81*sign*z for z in q];shaped+=delta*h*integ(mul(G,w),a,b);base+=delta*h*integ(G,a,b)
 return shaped,base
rows=[]
for i in range(c['case_count']):
 x=F(rng.randint(1,256),257);ds=[F(rng.randint(0,9),rng.randint(1,9)) for _ in range(4)];v,d=eval_case(x,ds);bound=A*d+max(ds)*h*h*C;rows.append({'case':i,'x':str(x),'deltas':list(map(str,ds)),'shaped':str(v),'constant':str(d),'bound':str(bound),'valid':v<=bound,'zero_correction_detected':v>A*d})
for x in [F(0),F(1,2),F(1)]:
 v,d=eval_case(x,[F(0)]*4);rows.append({'case':'zero_'+str(x),'x':str(x),'deltas':['0']*4,'shaped':str(v),'constant':str(d),'bound':'0','valid':v==0,'zero_correction_detected':False})
(p/'results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));print('rows',len(rows),'valid',sum(r['valid'] for r in rows),'zero_correction_detected',sum(r['zero_correction_detected'] for r in rows))
