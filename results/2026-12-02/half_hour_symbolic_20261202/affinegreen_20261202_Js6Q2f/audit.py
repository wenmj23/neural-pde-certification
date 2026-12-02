import sympy as s,json,pathlib
p=pathlib.Path(__file__).parent;x=s.symbols('x',real=True);rows=[]
for a,b,r0,r1 in json.loads((p/'config.json').read_text())['cases']:
 a,b,r0,r1=map(s.Rational,(a,b,r0,r1));e=a+(b-a+r0/2+r1/6)*x-r0*x*x/2-r1*x*x*x/6
 assert s.expand(-s.diff(e,x,2)-(r0+r1*x))==0 and e.subs(x,0)==a and e.subs(x,1)==b
 roots=s.solve(s.diff(e,x),x); pts=[s.S.Zero,s.S.One]+[t for t in roots if t.is_real and bool(t>0) and bool(t<1)]
 vals=[s.simplify(abs(e.subs(x,t))) for t in pts]; mx=max(vals,key=lambda v:float(s.N(v,50)))
 # ordering itself is verified symbolically rather than by floating-point ordering
 assert all(bool(s.simplify(mx-v)>=0) for v in vals)
 rows.append({'a':str(a),'b':str(b),'r0':str(r0),'r1':str(r1),'polynomial':str(e),'critical':list(map(str,pts)),'norm_exact':str(mx)})
assert rows[1]['norm_exact']=='1' and rows[2]['norm_exact']=='1/4'
(p/'results.jsonl').write_text(''.join(json.dumps(z)+'\n' for z in rows));print(json.dumps(rows,indent=2))
