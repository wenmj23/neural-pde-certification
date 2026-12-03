from fractions import Fraction as F
from pathlib import Path
import hashlib,sys,json,traceback
p=Path(__file__).parent;sys.path[:0]=[str(p/'deps'),str(p/'scripts')]
from arb_polynomial_forcing import PolynomialForcing
from arb_cubic_reconstruction import CubicVerifier,power_to_bernstein,norm_enclosure
from arb_certification import finite,exact_fraction
from flint import arb
class Combined(CubicVerifier):
 def _norms(self,cells):
  self.polynomial_cell_visits+=len(cells);slope=arb(0);dslope=arb(0)
  for c in cells:
   h,q=c['h'],c['p'];mass=sum((v/(j+1) for j,v in enumerate(q)),arb(0));first=sum((v/(j+2) for j,v in enumerate(q)),arb(0));slope=finite(slope+h*((1-c['a'])*mass-h*first),'initial slope');dslope=finite(dslope+c['delta']*h*(1-(c['a']+c['b'])/2),'remainder slope')
  value=dvalue=arb(0);zl=zu=du=arb(0)
  for c in cells:
   h,q,delta=c['h'],c['p'],c['delta'];power=[value,slope*h]+[-h*h*v/((j+1)*(j+2)) for j,v in enumerate(q)];coeff=[finite(v,'coefficient') for v in power_to_bernstein(power)]
   # affine boundary component evaluated at the six Bernstein control abscissae
   degree=len(coeff)-1;shifted=[finite(v+arb(1)/8-(arb(3)/16)*(c['a']+h*j/degree),'combined coefficient') for j,v in enumerate(coeff)]
   low,high=norm_enclosure(shifted,self.depth);zl=max(zl,low);zu=max(zu,high)
   value=coeff[-1];slope=finite(slope-h*sum((v/(j+1) for j,v in enumerate(q)),arb(0)),'slope');dc=[dvalue,dvalue+dslope*h/2,dvalue+dslope*h-delta*h*h/2];_,high=norm_enclosure(dc,self.depth);du=max(du,high);dvalue=dc[-1];dslope=finite(dslope-delta*h,'remainder slope')
  if not value.contains(0) or not dvalue.contains(0):raise ArithmeticError('endpoint mismatch')
  if self.mode=='moment':
   correction=max(finite(c['delta']*c['h']*c['h'],'moment').upper() for c in cells);du=min(du,finite(self.average*du+self.correction*correction,'moment bound').upper())
  return zl,zu,du
c=json.loads((p/'config.json').read_text());h=hashlib.sha256((p/'fixture.json').read_bytes()).hexdigest();rows=[]
for name in c['models']:
 for method in c['methods']:
  for ts in c['thresholds']:
   for budget in c['budgets']:
    rec={'label':name,'method':method,'tol':ts,'budget':budget,'derivative_calls':0,'fixture_sha256':h}
    if budget==0:rec.update(status='unknown',stop='budget_zero');rows.append(rec);continue
    try:
     model=PolynomialForcing(p/'fixture.json',name,h,c['source'],bits=160);u0=F(2,7)/8-F(3,5)/16+F(1,9)*F(7,192);e=model.solution(arb(1)/2)-arb(u0.numerator)/u0.denominator+arb(1)/32;lo,hi=map(exact_fraction,[e.lower(),e.upper()]);low=max(F(0),lo,-hi);rec['point_lower']=str(low);tol=F(ts)
     if low>tol:rec.update(status='exceeds',stop='point_witness')
     else:
      verifier=(CubicVerifier if method=='separate' else Combined)(model,'moment',subdivision=2,cache=False);z=verifier.certify([F(i,16) for i in range(17)]);up=exact_fraction(z['upper'].upper())+(F(1,8) if method=='separate' else F(0));rec.update(upper=str(up),derivative_calls=verifier.curvature_evaluations,residual_calls=verifier.residual_evaluations,status='within' if up<=tol else 'unknown',stop='continuous_upper' if up<=tol else 'sequence_exhausted')
    except Exception:rec.update(status='error',trace=traceback.format_exc())
    rows.append(rec)
(p/'results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));from collections import Counter;print(len(rows),Counter((r['method'],r['status']) for r in rows))
