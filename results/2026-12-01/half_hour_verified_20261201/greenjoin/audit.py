import json,random
from pathlib import Path
import sympy as s
p=Path(__file__).parent;c=json.loads((p/'config.json').read_text());R=s.Rational;t,u=s.symbols('t u');cuts=[R(0),R(1,3),R(2,3),R(1)];prod=t*(t-cuts[1])*(t-cuts[2])*(t-1);shape=[-81*prod,81*prod,-81*prod];mass=R(c['mass']);upper=R(c['upper']);q=[v-mass for v in shape]
assert sum(s.integrate(q[i],(t,cuts[i],cuts[i+1])) for i in range(3))==0
assert sum(s.integrate(t*q[i],(t,cuts[i],cuts[i+1])) for i in range(3))==0
def intq_weight(a,b,X,kind):
 h=b-a;total=0
 for i in range(3):
  l=a+h*cuts[i];r=a+h*cuts[i+1];sub=q[i].subs(t,(t-a)/h)
  for lo,hi in [(l,min(r,X)),(max(l,X),r)]:
   if lo>=hi:continue
   kernel=t*(1-X) if hi<=X else X*(1-t)
   total+=s.integrate(kernel*sub,(t,lo,hi))
 return s.factor(total)
def zval(U):
 total=0
 for i in range(3):
  lo=cuts[i];hi=min(cuts[i+1],U)
  if hi>lo:total-=s.integrate((U-t)*q[i],(t,lo,hi))
 return s.factor(total)
rng=random.Random(20261201);rows=[]
for case in range(c['cases']):
 selected=sorted(rng.sample(range(1,20),3));mesh=[R(0)]+[R(k,20) for k in selected]+[R(1)];X=R(rng.randint(1,99),100);deltas=[R(rng.randint(1,8),rng.randint(1,9)) for _ in range(4)];parts=[];total=0
 for i,(a,b) in enumerate(zip(mesh,mesh[1:])):
  val=intq_weight(a,b,X,'exact'); interior=a<X<b;expected=(b-a)**2*zval((X-a)/(b-a)) if interior else 0;assert s.simplify(val-expected)==0;total+=deltas[i]*val;parts.append({'cell':i,'a':str(a),'b':str(b),'delta':str(deltas[i]),'integral':str(val),'expected':str(expected)})
 local=max(deltas[i]*(mesh[i+1]-mesh[i])**2 for i in range(4))*upper;assert total<=local
 rows.append({'case':case,'x':str(X),'mesh':list(map(str,mesh)),'parts':parts,'correction':str(total),'upper':str(local),'identity':'pass'})
# Fault: use zero correction in the known one-cell positive witness.
w=zval(R(1,100));assert w==R(2187352343,90000000000000) and w>0
controls={'zero_correction_wrong':True,'witness_x':'1/100','witness':str(w),'zero_budget':'unknown_simulated','note':'control concerns shape correction, not total network error'}
(p/'results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));(p/'controls.json').write_text(json.dumps(controls,indent=2));print(json.dumps({'rows':len(rows),'exact_localization':True,'witness':str(w)}))
