from pathlib import Path
from fractions import Fraction as F
import json,sys,hashlib,time
p=Path(__file__).parent;root=p.parent;repo=root/'shallowbudget_20261208_7fd301ab'/'inputs';prev=repo/'prior';m=json.loads((prev/'SHA256.json').read_text());assert hashlib.sha256((prev/'results.jsonl').read_bytes()).hexdigest()==m['results.jsonl'];fixture=repo/'configs/frozen_networks_depth_2026-10-29.json';sha='58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8';assert hashlib.sha256(fixture.read_bytes()).hexdigest()==sha
sys.path[:0]=[str(repo/'scripts'),str(repo/'deps')]
from flint import arb,fmpq
from arb_cubic_reconstruction import CubicVerifier,SixthOrderDeep
from arb_certification import exact_fraction
class Wrapped:
 def __init__(self,base,parts):self.base=base;self.parts=parts;self.calls=0
 def __getattr__(self,n):return getattr(self.base,n)
 def r_fourth(self,x):
  lo,hi=exact_fraction(x.lower()),exact_fraction(x.upper());vals=[]
  for i in range(self.parts):
   l=lo+(hi-lo)*F(i,self.parts);r=lo+(hi-lo)*F(i+1,self.parts);interval=arb(fmpq(l.numerator,l.denominator)).union(arb(fmpq(r.numerator,r.denominator)));vals.append(self.base.r_fourth(interval));self.calls+=1
  acc=vals[0]
  for v in vals[1:]:acc=acc.union(v)
  return acc
rows=[]
for mode in ('constant','moment'):
 for name in ('depth3_k5_seed17','depth3_k5_seed27'):
  for mesh,parts in ((16,4),(32,2),(64,1)):
   start=time.monotonic();base=SixthOrderDeep(fixture,name,sha,160);wrapped=Wrapped(base,parts);ver=CubicVerifier(wrapped,mode);nodes=[F(i,mesh) for i in range(mesh+1)];r=ver.certify(nodes);L,U=map(exact_fraction,(r['lower'],r['upper']));t=F(1,1000);decision='within' if U<=t else 'exceeds' if L>t else 'unknown';assert wrapped.calls==64
   row={'mode':mode,'network':name,'mesh':mesh,'split':parts,'L':str(L),'U':str(U),'ZL':str(exact_fraction(r['z_lower'])),'ZU':str(exact_fraction(r['z_upper'])),'D':str(exact_fraction(r['remainder_upper'])),'decision':decision,'r4_calls':wrapped.calls,'residual_evaluations':r['residual_evaluations'],'reported_cell_evaluations':r['curvature_evaluations'],'elapsed_seconds':time.monotonic()-start};rows.append(row);(p/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in rows));print(name,mesh,parts,decision,float(L),float(U),'calls',wrapped.calls,'nodes',r['residual_evaluations'],flush=True)
