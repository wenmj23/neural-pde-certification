from pathlib import Path
from fractions import Fraction as F
import json,sys,hashlib,traceback,mpmath as mp
from mpmath.libmp import to_rational
from flint import arb
p=Path(__file__).parent;sys.path.insert(0,str(p/'scripts'));from arb_cubic_reconstruction import SixthOrderDeep
from arb_certification import exact_fraction
c=json.loads((p/'config.json').read_text());mp.iv.dps=c['iv_digits'];iv=mp.iv;f=p/'training/frozen_networks.json';sha=hashlib.sha256(f.read_bytes()).hexdigest();nets=json.loads(f.read_text())['networks'];A=lambda q:arb(q.numerator)/q.denominator
Z=lambda:iv.mpf(0)
def weight(x):
 n,d=float(x).as_integer_ratio();return iv.mpf(n)/d
def tanh_jet(z):
 e=iv.exp(2*z[0]);y=[(e-1)/(e+1)]
 for n in range(1,7):
  acc=Z()
  for k in range(1,n+1):
   j=n-k;conv=sum((y[i]*y[j-i] for i in range(j+1)),Z());v=(1 if j==0 else 0)-conv;acc+=k*z[k]*v
  y.append(acc/n)
 return y
def netjet(net,X):
 state=[[X,iv.mpf(1)]+[Z() for _ in range(5)]]
 for layer in net['layers']:
  new=[]
  for weights,bias in zip(layer['weight'],layer['bias']):
   jet=[sum((weight(w)*v[j] for w,v in zip(weights,state)),Z())+(weight(bias) if j==0 else 0) for j in range(7)];new.append(tanh_jet(jet) if layer['activation']=='tanh' else jet)
  state=new
 return state[0]
def bd(x):return tuple(F(*to_rational(q)) for q in x._mpi_)
with (p/'results.jsonl').open('x') as out:
 for n in nets:
  for mesh in c['meshes']:
   model=SixthOrderDeep(f,n['label'],sha,bits=c['arb_bits'])
   for i in range(mesh):
    tag={'network':n['label'],'mesh':mesh,'cell':i,'left':str(F(i,mesh)),'right':str(F(i+1,mesh))};out.write(json.dumps({**tag,'mode':'zero_budget','status':'unknown','iv_calls':0,'arb_calls':0})+'\n')
    try:
     X=iv.mpf([i,i+1])/mesh;P=netjet(n,X);omega=2*iv.pi;source=omega**6*iv.sin(omega*X);V=-720*(X*(1-X)*P[6]+(1-2*X)*P[5]-P[4])-source;ivl,ivu=bd(V);l,u=F(i,mesh),F(i+1,mesh);XX=arb(A((l+u)/2),A((u-l)/2));actual=model.r_fourth(XX);al,au=map(exact_fraction,[actual.lower(),actual.upper()]);fl,fu=bd(-source)
     for mode,L,U in [('normal',al,au),('fault_no_network',fl,fu)]:out.write(json.dumps({**tag,'mode':mode,'status':'finite','iv_lower':str(ivl),'iv_upper':str(ivu),'other_lower':str(L),'other_upper':str(U),'overlap':L<=ivu and ivl<=U,'iv_calls':1 if mode=='normal' else 0,'arb_calls':1 if mode=='normal' else 0,'reuse':'same interval calculated once'})+'\n')
    except Exception as e:out.write(json.dumps({**tag,'mode':'error','status':'error','error':repr(e),'trace':traceback.format_exc()})+'\n')
   out.flush();print(n['label'],mesh,flush=True)
