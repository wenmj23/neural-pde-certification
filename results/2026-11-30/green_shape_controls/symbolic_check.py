from pathlib import Path
import sympy as s,json
p=Path(__file__).parent;t,x=s.symbols('t x',real=True);q=t*(t-s.Rational(1,3))*(t-s.Rational(2,3))*(t-1);A=s.Rational(49,90);zones=[(s.Rational(0),s.Rational(1,3),-1),(s.Rational(1,3),s.Rational(2,3),1),(s.Rational(2,3),s.Rational(1),-1)];checks=[]
for index,(l,r,sign) in enumerate(zones):
 integral=0
 for k,(a,b,sgn) in enumerate(zones):
  w=81*sgn*q-A
  if k<index:integral+=s.integrate(t*(1-x)*w,(t,a,b))
  elif k>index:integral+=s.integrate(x*(1-t)*w,(t,a,b))
  else:integral+=s.integrate(t*(1-x)*w,(t,a,x))+s.integrate(x*(1-t)*w,(t,x,b))
 integral=s.factor(integral);checks.append({'left':str(l),'right':str(r),'green_integral':str(integral),'second_derivative_match':s.simplify(s.diff(integral,x,2)-(A-81*sign*q.subs(t,x)))==0})
out={'checks':checks,'continuity':all(s.simplify(s.sympify(checks[i]['green_integral']).subs(x,zones[i][1])-s.sympify(checks[i+1]['green_integral']).subs(x,zones[i][1]))==0 for i in (0,1)),'endpoint_zero':s.sympify(checks[0]['green_integral']).subs(x,0)==0 and s.sympify(checks[-1]['green_integral']).subs(x,1)==0};(p/'symbolic.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
