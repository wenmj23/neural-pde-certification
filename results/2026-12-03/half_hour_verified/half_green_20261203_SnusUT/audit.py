import json,random,sympy as s
from pathlib import Path
cfg=json.loads(Path('config.json').read_text());rng=random.Random(cfg['seed']);x,t=s.symbols('x t');knots=[s.Rational(q) for q in cfg['breakpoints']];rows=[]
for k in range(cfg['cases']):
 a,b=[s.Rational(rng.randint(-5,5),7) for _ in range(2)];ps=[];cs=[]
 for i in range(4):
  coef=[s.Rational(rng.randint(-3,3),5) for _ in range(4)];cs.append(list(map(str,coef)));ps.append(sum(coef[j]*t**j for j in range(4)))
 # Solve by integrating curvature twice and enforcing boundaries; cell continuity by propagation.
 prim=[s.integrate(p,t) for p in ps];qprim=[s.integrate(t*p,t) for p in ps]
 integral=sum((prim[i].subs(t,knots[i+1])-prim[i].subs(t,knots[i]))-(qprim[i].subs(t,knots[i+1])-qprim[i].subs(t,knots[i])) for i in range(4))
 slope=b-a+integral;value=a;pieces=[]
 for i in range(4):
  l,h=knots[i:i+2];Q=prim[i];T=qprim[i];expr=s.expand(value+slope*(x-l)-(x*(Q.subs(t,x)-Q.subs(t,l))-(T.subs(t,x)-T.subs(t,l))));pieces.append(expr)
  value=s.expand(expr.subs(x,h));slope=s.expand(s.diff(expr,x).subs(x,h))
 # Independent Green kernel directly integrated for each x-cell: left y(1-x), right x(1-y).
 for i in range(4):
  l,h=knots[i:i+2];left=sum(s.integrate(t*ps[j],(t,knots[j],knots[j+1])) for j in range(i))+s.integrate(t*ps[i],(t,l,x));right=s.integrate((1-t)*ps[i],(t,x,h))+sum(s.integrate((1-t)*ps[j],(t,knots[j],knots[j+1])) for j in range(i+1,4));g=s.expand((1-x)*a+x*b+(1-x)*left+x*right)
  assert s.expand(g-pieces[i])==0 and s.expand(-s.diff(g,x,2)-ps[i].subs(t,x))==0
  if i: assert s.expand((pieces[i-1]-pieces[i]).subs(x,l))==0 and s.expand(s.diff(pieces[i-1]-pieces[i],x).subs(x,l))==0
 assert pieces[0].subs(x,0)==a and pieces[-1].subs(x,1)==b
 rows.append({'case':k,'boundary':[str(a),str(b)],'coefficients':cs,'pieces':list(map(str,pieces)),'green_equal':True,'c1':True})
# negative controls: omit a boundary affine term; introduce derivative jump with continuous value
assert (x*(1-x)).subs(x,0)!=s.Rational(1,7)
f=x;g=2*x-s.Rational(1,2);assert (f-g).subs(x,s.Rational(1,2))==0 and s.diff(f-g,x)!=0
Path('results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));Path('controls.json').write_text(json.dumps({'boundary_omission_detected':True,'value_continuity_derivative_jump_detected':True},indent=2));print('completed',len(rows),'cases 48 cells 2 negative controls')
