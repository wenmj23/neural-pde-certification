import sympy as s,json,pathlib
p=pathlib.Path(__file__).parent;x=s.symbols('x',real=True);A,B,C,D=s.symbols('A B C D',real=True);q=s.Rational(1,2);out=[]
for case in json.loads((p/'config.json').read_text())['cases']:
 a,b=map(s.Rational,(case['a'],case['b']));u,v=map(s.Rational,case['r_left']);w,z=map(s.Rational,case['r_right']);L=A+B*x-u*x*x/2-v*x**3/6;R=C+D*x-w*x*x/2-z*x**3/6
 eq=[L.subs(x,0)-a,R.subs(x,1)-b,L.subs(x,q)-R.subs(x,q),s.diff(L-R,x).subs(x,q)]
 sol=s.solve(eq,(A,B,C,D),dict=True);assert len(sol)==1;L=s.expand(L.subs(sol[0]));R=s.expand(R.subs(sol[0]));assert s.simplify(L.subs(x,q)-R.subs(x,q))==0 and s.simplify(s.diff(L-R,x).subs(x,q))==0
 assert s.simplify(-s.diff(L,x,2)-(u+v*x))==0 and s.simplify(-s.diff(R,x,2)-(w+z*x))==0
 vals=[]
 for expr,lo,hi in ((L,s.S.Zero,q),(R,q,s.S.One)):
  roots=s.solve(s.diff(expr,x),x);pts=[lo,hi]+[r for r in roots if r.is_real and bool(r>lo) and bool(r<hi)];vals.extend(s.simplify(abs(expr.subs(x,t))) for t in pts)
 mx=max(vals,key=lambda y:float(s.N(y,60)));assert all(bool(s.simplify(mx-y)>=0) for y in vals)
 out.append({'input':case,'left':str(L),'right':str(R),'norm':str(mx),'piece_values':list(map(str,vals))})
# A derivative jump is invisible if only endpoint and value continuity are checked.
left=x;right=1-x;assert left.subs(x,q)==right.subs(x,q) and s.diff(left-right,x).subs(x,q)==2
(p/'results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in out));print(json.dumps(out,indent=2));print('derivative-jump control=2')
