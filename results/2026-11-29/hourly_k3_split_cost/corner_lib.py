from flint import arb
from arb_certification import finite,exact_fraction
from arb_reconstruction import norm_enclosure
from arb_shaped_remainder import power_to_bernstein
def signed_upper(v,cells,degree,g0,g1):
 slope=arb(0)
 for cell in cells:
  a,b,h=cell['a'],cell['b'],cell['h']
  if degree==2:term=h*((1-a)*cell['r0']+4*(1-(a+b)/2)*cell['rm']+(1-b)*cell['r1'])/6
  else:
   p=cell['p'];mass=sum((z/(j+1) for j,z in enumerate(p)),arb(0));first=sum((z/(j+2) for j,z in enumerate(p)),arb(0));term=h*((1-a)*mass-h*first)
  slope=finite(slope+term,'signed initial slope')
 value=arb(0);upper=arb(0);a0=arb(g0.numerator)/g0.denominator;a1=arb(g1.numerator)/g1.denominator
 for cell in cells:
  h=cell['h'];x=cell['a'];h2=h*h
  if degree==2:
   r0,r1,rm=cell['r0'],cell['r1'],cell['rm'];B=4*rm-3*r0-r1;C=2*(r0+r1-2*rm);coeff=[value,value+slope*h/4,value+slope*h/2-r0*h2/12,value+3*slope*h/4-r0*h2/4-B*h2/24,value+slope*h-r0*h2/2-B*h2/6-C*h2/12];mass=h*(r0+4*rm+r1)/6
  else:
   p=cell['p'];power=[value,slope*h]+[-h2*z/((j+1)*(j+2)) for j,z in enumerate(p)];coeff=[finite(z,'signed Bernstein') for z in power_to_bernstein(power)];mass=h*sum((z/(j+1) for j,z in enumerate(p)),arb(0))
  count=len(coeff)-1;lift=[finite(z+a0+(a1-a0)*(x+h*j/count),'signed boundary') for j,z in enumerate(coeff)];_,hi=norm_enclosure(lift,v.depth);upper=max(upper,hi);value=coeff[-1];slope=finite(slope-mass,'signed slope')
 if not value.contains(0):raise ArithmeticError('zero-boundary reconstruction endpoint misses zero')
 return exact_fraction(upper.upper())
