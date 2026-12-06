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
