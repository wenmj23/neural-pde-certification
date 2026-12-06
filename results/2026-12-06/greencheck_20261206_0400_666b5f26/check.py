from pathlib import Path
from fractions import Fraction as F
from flint import arb
from arb_polynomial_forcing import PolynomialForcing
from arb_certification import exact_fraction
from arb_reconstruction import point
from driver import Combined
import json,hashlib
p=Path(__file__).parent;c=json.loads((p/'config.json').read_text());prior=[json.loads(s) for s in (p/'previous.jsonl').read_text().splitlines()];fixture=Path('/workspace/scratch/a6eae6cae132/repo_20261205_1500_c482/results/2026-12-01/half_hour_verified_20261201/k5deriv/fixture.json');sha=hashlib.sha256(fixture.read_bytes()).hexdigest();assert sha=='58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8';runs=[];cellrows=[]
for r in prior:
 mesh,split=r['mesh'],r['split'];model=PolynomialForcing(fixture,r['network'],sha,c['source'],bits=160);orig=model.r_fourth
 def bound(x):
  a,b=map(exact_fraction,[x.lower(),x.upper()]);vals=[orig(point(a+(b-a)*j/split).lower().union(point(a+(b-a)*(j+1)/split).upper())).abs_upper() for j in range(split)];return arb(0).union(max(vals))
 model.r_fourth=bound;v=Combined(model,'constant',subdivision=2,cache=False);nodes=[F(i,mesh) for i in range(mesh+1)];cells=v.prepare(nodes);_,_,du=v._norms(cells);reported=exact_fraction(du.upper());assert reported==F(r['remainder_upper']);d=[exact_fraction(x['delta'].upper()) for x in cells];h=F(1,mesh);s=sum((x*h*(1-(nodes[i]+nodes[i+1])/2) for i,x in enumerate(d)),F(0));y=F(0);maxval=F(0)
 for i,x in enumerate(d):
  t=max(F(0),min(h,s/x)) if x else (h if s>0 else F(0));peak=y+s*t-x*t*t/2;end=y+s*h-x*h*h/2;cellrows.append({'network':r['network'],'mesh':mesh,'cell':i,'delta':str(x),'left_value':str(y),'left_slope':str(s),'peak_t':str(t),'peak':str(peak),'right_value':str(end)});maxval=max(maxval,peak);y=end;s-=x*h
 assert y==0 and maxval>=0
 runs.append({'network':r['network'],'mesh':mesh,'split':split,'certifier_du':str(reported),'green_exact':str(maxval),'covers':maxval<=reported,'zero_fault_detected':maxval>0})
(p/'cells.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in cellrows));(p/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in runs));print('runs',len(runs),'cells',len(cellrows),'covers',sum(x['covers'] for x in runs),'fault',sum(x['zero_fault_detected'] for x in runs))
for x in runs:print(x['network'],x['mesh'],float(F(x['green_exact'])),float(F(x['certifier_du'])))
