import json,sympy as s
from pathlib import Path
x=s.symbols('x'); ks=list(map(s.Rational,json.loads(Path('config.json').read_text())['breakpoints'])); rows=[json.loads(t) for t in Path('results.jsonl').read_text().splitlines()]; assert len(rows)==12
for r in rows:
 p=[s.sympify(z,locals={'x':x}) for z in r['pieces']];a,b=map(s.Rational,r['boundary']); assert p[0].subs(x,0)==a and p[-1].subs(x,1)==b
 for i in range(4):
  c=list(map(s.Rational,r['coefficients'][i]));assert s.expand(-s.diff(p[i],x,2)-sum(c[j]*x**j for j in range(4)))==0
  if i: assert (p[i-1]-p[i]).subs(x,ks[i])==0 and s.diff(p[i-1]-p[i],x).subs(x,ks[i])==0
print('12 rows; 48 equations; 12 boundary pairs; 36 C1 joins verified')
