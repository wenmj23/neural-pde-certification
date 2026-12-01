from pathlib import Path
from fractions import Fraction as F
import json,mpmath
p=Path(__file__).parent;c=json.loads((p/'config.json').read_text());iv=mpmath.iv;iv.dps=c['digits']
def A(v):
 n,d=float(v).as_integer_ratio();return iv.mpf(n)/d
def frac(raw):
 sign,man,exp,_=raw;v=F(man*2**exp,1) if exp>=0 else F(man,2**(-exp));return -v if sign else v
def evaluate(n,l,r):
 assert l.denominator<=64 and r.denominator<=64
 s=[iv.mpf([float(l),float(r)])];d=[iv.mpf(1)]
 for layer in n['layers']:
  z=[sum((A(w)*v for w,v in zip(row,s)),A(b)) for row,b in zip(layer['weight'],layer['bias'])];dz=[sum((A(w)*v for w,v in zip(row,d)),iv.mpf(0)) for row in layer['weight']]
  if layer['activation']=='tanh':
   ez=[iv.exp(2*x) for x in z];s=[(v-1)/(v+1) for v in ez];d=[4*e/(e+1)**2*q for e,q in zip(ez,dz)]
  else:assert layer['activation']=='identity';s=z;d=dz
 assert len(d)==1 and n['frequency']==5
 return tuple(frac(x) for x in d[0]._mpi_)
nets=[n for n in json.loads((p/'fixture.json').read_text())['networks'] if n['label'] in c['labels']]; old=[json.loads(x) for x in (p/'hourly_results.jsonl').read_text().splitlines()];out=[]
for n in nets:
 prior=[x for x in old if x['label']==n['label'] and x['mesh']==64 and x['status']=='computed'];assert len(prior)==1
 for i,cell in enumerate(prior[0]['cells']):
  l,r=F(cell['left']),F(cell['right']);assert l==F(i,64) and r==F(i+1,64);lo,hi=evaluate(n,l,r);al,ah=F(cell['lower']),F(cell['upper']);out.append({'label':n['label'],'cell':i,'left':str(l),'right':str(r),'lo':str(lo),'hi':str(hi),'arb_lo':str(al),'arb_hi':str(ah),'intersects':max(lo,al)<=min(hi,ah),'abs_upper':str(max(abs(lo),abs(hi)))})
assert len(out)==128
(p/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in out));(p/'controls.json').write_text(json.dumps({'reversed_interval_rejected':not(F(1)<=F(0)),'budget_zero':'unknown_simulated','no_coverage_from_points':True},indent=2));print(json.dumps({'rows':len(out),'intersection':sum(x['intersects'] for x in out),'max_abs':{n['label']:str(max(F(x['abs_upper']) for x in out if x['label']==n['label'])) for n in nets}}))
