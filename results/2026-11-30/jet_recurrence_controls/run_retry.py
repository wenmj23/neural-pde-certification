from pathlib import Path
from fractions import Fraction as F
import ast,json,random,mpmath as mp
from mpmath.libmp import to_rational
p=Path(__file__).parent;c=json.loads((p/'config.json').read_text());rng=random.Random(c['seed']);mp.iv.dps=c['iv_decimal_digits'];iv=mp.iv
source=(p/'tested_source.py').read_text();tree=ast.parse(source);nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='tanh_jet'];assert len(nodes)==1;env={'iv':iv,'Z':lambda:iv.mpf(0)};exec(compile(ast.Module(body=nodes,type_ignores=[]),'tested_source.py','exec'),env);fn=env['tanh_jet']
def interval(q):return iv.mpf(q.numerator)/q.denominator
def bounds(v):return [F(*to_rational(z)) for z in v._mpi_]
def exact(y0,z):
 E=[(1+y0)/(1-y0)]
 for n in range(1,7):E.append(F(2,n)*sum((k*z[k]*E[n-k] for k in range(1,n+1)),F(0)))
 Y=[y0]
 for n in range(1,7):Y.append((E[n]-sum((E[k]*Y[n-k] for k in range(1,n+1)),F(0)))/(E[0]+1))
 return Y
def fault(y0,z):
 Y=[y0]
 for n in range(1,7):
  Y.append(sum((z[k]*((1 if n-k==0 else 0)-sum((Y[i]*Y[n-k-i] for i in range(n-k+1)),F(0))) for k in range(1,n+1)),F(0))/n)
 return Y
with (p/'results.jsonl').open('x') as out:
 for i in range(c['cases']):
  y0=F(rng.randint(-8,8),10);z=[None]+[F(rng.randint(-5,5),rng.randint(1,7)) for _ in range(6)];z0=iv.log((1+interval(y0))/(1-interval(y0)))/2;actual=fn([z0]+[interval(q) for q in z[1:]]);expected=exact(y0,z);faulty=fault(y0,z);bb=[bounds(v) for v in actual];contains=[l<=q<=u for (l,u),q in zip(bb,expected)];detected=any(a!=b for a,b in zip(expected,faulty));out.write(json.dumps({'case':i,'y0':str(y0),'z':list(map(str,z[1:])),'expected':list(map(str,expected)),'bounds':[[str(l),str(u)] for l,u in bb],'contains':contains,'fault_detected':detected})+'\n')
