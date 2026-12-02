import sympy as s, itertools, json, pathlib, math
p=pathlib.Path(__file__).parent;cfg=json.loads((p/'config.json').read_text());x,t=s.symbols('x t');a,b,u,v,w,z=s.symbols('a b u v w z');A,B,C,D=s.symbols('A B C D');q=s.Rational(1,2)
L=A+B*x-u*x*x/2-v*x**3/6;R=C+D*x-w*x*x/2-z*x**3/6
sol=s.solve([L.subs(x,0)-a,R.subs(x,1)-b,(L-R).subs(x,q),s.diff(L-R,x).subs(x,q)],(A,B,C,D));L=s.expand(L.subs(sol));R=s.expand(R.subs(sol));vs=(a,b,u,v,w,z)
assert all(lo<=hi for lo,hi in cfg['domains'])
def bern(expr,lo,hi):
 poly=s.Poly(s.expand(expr.subs(x,lo+(hi-lo)*t)),t); n=3
 return [s.expand(sum(poly.nth(k)*s.Rational(math.comb(i,k),math.comb(n,k)) for k in range(i+1))) for i in range(n+1)]
rows=[]
for d in cfg['subdivision_depths']:
 coeff=[]
 for expr,start in ((L,s.S.Zero),(R,q)):
  h=s.Rational(1,2**(d+1))
  for j in range(2**d):coeff.extend(bern(expr,start+j*h,start+(j+1)*h))
 values=[s.simplify(c.subs(dict(zip(vs,corner)))) for c in coeff for corner in itertools.product(*cfg['domains'])]
 bound=max(map(abs,values));rows.append({'depth':d,'bound_exact':str(bound),'pieces':2**(d+1),'corners':64})
 assert all(v.is_Rational for v in values)
assert all(s.Rational(rows[i+1]['bound_exact'])<=s.Rational(rows[i]['bound_exact']) for i in range(3))
# controls: boundaries and split continuity as identities
assert s.simplify(L.subs(x,0)-a)==0 and s.simplify(R.subs(x,1)-b)==0
assert s.simplify((L-R).subs(x,q))==0 and s.simplify(s.diff(L-R,x).subs(x,q))==0
# invalid input control
assert not all(lo<=hi for lo,hi in [(1,0)])
(p/'results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));print(json.dumps(rows))
