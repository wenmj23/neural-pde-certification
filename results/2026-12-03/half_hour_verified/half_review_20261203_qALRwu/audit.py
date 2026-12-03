import json,random
from fractions import Fraction as F
from pathlib import Path
c=json.loads(Path('config.json').read_text());r=random.Random(c['seed']); rows=[]
def split(v):
 levels=[v]
 while len(levels[-1])>1:
  p=levels[-1];levels.append([(p[i]+p[i+1])/2 for i in range(len(p)-1)])
 return [x[0] for x in levels],[x[-1] for x in levels[::-1]]
def shift(v,a,b):
 n=len(v)-1;return [v[i]+a+(b-a)*F(i,n) for i in range(n+1)]
for n in c['degrees']:
 for k in range(c['cases_per_degree']):
  v=[F(r.randint(-20,20),r.randint(1,9)) for i in range(n+1)];a=F(r.randint(-10,10),7);b=F(r.randint(-10,10),11)
  L,R=split(v);L1,R1=split(shift(v,a,b));mid=(a+b)/2
  assert L1==shift(L,a,mid) and R1==shift(R,mid,b)
  rows.append({'degree':n,'index':k,'coefficients':list(map(str,v)),'a':str(a),'b':str(b),'left':list(map(str,L1)),'right':list(map(str,R1)),'commutes':True})
# Wrong affine endpoint: a shift forced to zero although actual right endpoint is 1/8.
v=[F(0)]*6; actual=shift(v,F(0),F(1,8)); wrong=shift(v,F(0),F(0));assert max(map(abs,actual))>max(map(abs,wrong))
# An endpoint enclosure containing zero does not by itself prove the concrete endpoint equals zero.
lo,hi,concrete=F(-1,8),F(1,8),F(1,16);assert lo<=0<=hi and lo<=concrete<=hi and concrete!=0
Path('results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in rows));Path('controls.json').write_text(json.dumps({'wrong_boundary_true_endpoint':str(actual[-1]),'wrong_upper':str(max(map(abs,wrong))),'contains_zero_interval':[str(lo),str(hi)],'possible_nonzero_endpoint':str(concrete)},indent=2));print('rows',len(rows),'controls 2')
