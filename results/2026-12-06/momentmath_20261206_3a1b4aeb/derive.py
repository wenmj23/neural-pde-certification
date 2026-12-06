from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,sys,hashlib
import sympy as s
p=Path(__file__).parent;b=p.parent;repo=b/'repo_20261205_1500_c482';sys.path[:0]=[str(b/'round_20261204_deepbudget_2200_0fb8/deps'),str(repo/'scripts')]
from arb_cubic_reconstruction import CUBIC_AVERAGE,CUBIC_CORRECTION
x,t=s.symbols('x t');q=x*(x-s.Rational(1,3))*(x-s.Rational(2,3))*(x-1);intervals=[(s.Rational(0),s.Rational(1,3),-1),(s.Rational(1,3),s.Rational(2,3),1),(s.Rational(2,3),s.Rational(1),-1)];phi=[81*sign*q for _,_,sign in intervals];mean=s.simplify(sum(s.integrate(z,(x,a,b)) for (a,b,_),z in zip(intervals,phi)));assert F(int(mean.p),int(mean.q))==CUBIC_AVERAGE
pieces=[];value=s.Integer(0);slope=s.Integer(0)
for (a,b,_),z in zip(intervals,phi):
 r=s.expand(mean-z);local=s.expand(value+slope*(x-a)+s.integrate((x-t)*r.subs(x,t),(t,a,x)));assert s.simplify(local.subs(x,a)-value)==0;assert s.simplify(s.diff(local,x).subs(x,a)-slope)==0;pieces.append(local);value=s.factor(local.subs(x,b));slope=s.factor(s.diff(local,x).subs(x,b))
assert value==0 and slope==0
out=[]
for ix,((a,b,_),poly) in enumerate(zip(intervals,pieces)):
 for k in range(16):
  left=a+(b-a)*k/16;w=(b-a)/16;power=s.Poly(s.expand(poly.subs(x,left+w*t)),t);n=6;co=[s.Rational(power.nth(j)) for j in range(n+1)];bern=[sum(co[j]*s.Rational(comb(k2,j),comb(n,j)) for j in range(k2+1)) for k2 in range(n+1)];out.append({'piece':ix,'sub':k,'left':str(left),'right':str(left+w),'bernstein':list(map(str,bern))})
minb=min(F(v) for row in out for v in row['bernstein']);maxb=max(F(v) for row in out for v in row['bernstein']);print("diagnostic",minb,maxb,"code",CUBIC_CORRECTION);assert maxb==CUBIC_CORRECTION
(p/'results.jsonl').write_text(''.join(json.dumps(v)+'\n' for v in out));(p/'identity.json').write_text(json.dumps({'mean':str(mean),'piece_polynomials':[str(z) for z in pieces],'endpoint_value':str(value),'endpoint_slope':str(slope),'min_bernstein':str(minb),'max_bernstein':str(maxb),'code_mean':str(CUBIC_AVERAGE),'code_correction':str(CUBIC_CORRECTION)},indent=2)+'\n');print('mean',mean,'bounds',minb,maxb,'pieces',len(out))
