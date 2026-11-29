from fractions import Fraction as F
from flint import arb
import time
def A(q):
 q=F(q);return arb(q.numerator)/q.denominator
def decide(residual,rsecond,g0,g1,tol,side,meshes):
 g0,g1,tol=map(F,(g0,g1,tol));g=g0 if side=='left' else g1
 if side not in ('left','right') or tol<0 or not meshes or any(type(n) is not int or n<=0 for n in meshes):raise ValueError('invalid input')
 if abs(g)!=tol or g==0:return {'decision':'unknown','reason':'not_applicable','attempts':[]}
 attempts=[]
 for n in meshes:
  begin=time.perf_counter();ns=[F(i,n) for i in range(n+1)];rs=[residual(A(t)) for t in ns];acc=arb(0);rad=arb(0)
  if any(not x.is_finite() for x in rs):raise ArithmeticError('nonfinite residual')
  for i,(a,b) in enumerate(zip(ns,ns[1:])):
   h=b-a;wa=(1-a) if side=='left' else a;wb=(1-b) if side=='left' else b; weight=(wa+wb)*h/2
   acc+=A(h/6)*(A(2*wa+wb)*rs[i]+A(wa+2*wb)*rs[i+1]);ball=arb(A((a+b)/2),A(h/2));v=rsecond(ball)
   if not v.is_finite():raise ArithmeticError('nonfinite second residual derivative')
   rad+=v.abs_upper()*A(h*h/8)*A(weight)
  offset=g1-g0 if side=='left' else g0-g1;raw=A(offset)+acc+arb(0,rad.upper());oriented=raw if g>0 else -raw
  if not oriented.is_finite():raise ArithmeticError('nonfinite bound')
  state='exceeds' if oriented>0 else 'unknown';attempts.append({'mesh':n,'inward_slope':str(raw),'oriented_slope':str(oriented),'seconds':time.perf_counter()-begin,'state':state})
  if state=='exceeds':break
 return {'decision':state,'reason':'strict_slope' if state=='exceeds' else 'budget_or_nonpositive','attempts':attempts}
