from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,hashlib,sympy as s
p=Path(__file__).parent;rows=[json.loads(x) for x in (p/'results.jsonl').read_text().splitlines()];ident=json.loads((p/'identity.json').read_text());assert len(rows)==48
x,t=s.symbols('x t');pieces=[s.sympify(z,locals={'x':x}) for z in ident['piece_polynomials']];assert len(pieces)==3
for r in rows:
 left=s.Rational(r['left']);right=s.Rational(r['right']);poly=s.Poly(s.expand(pieces[r['piece']].subs(x,left+(right-left)*t)),t);coeff=[poly.nth(j) for j in range(7)];ber=[sum(coeff[j]*s.Rational(comb(k,j),comb(6,j)) for j in range(k+1)) for k in range(7)];assert list(map(str,ber))==r['bernstein']
for i,b in [(0,s.Rational(1,3)),(1,s.Rational(2,3))]:
 assert s.expand(pieces[i]-pieces[i+1]).subs(x,b)==0;assert s.diff(pieces[i]-pieces[i+1],x).subs(x,b)==0
values=[F(v) for r in rows for v in r['bernstein']];assert max(values)==F(ident['code_correction']);assert min(values)<0;assert F(ident['mean'])==F(49,90)
print(json.dumps({'segments':len(rows),'coefficients':len(values),'mean':ident['mean'],'max':ident['code_correction'],'min_negative':True,'sha256':hashlib.sha256((p/'results.jsonl').read_bytes()).hexdigest()}))
