from pathlib import Path
from fractions import Fraction as F
import json,hashlib,sys,importlib.util,itertools,traceback,time
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D/'scripts'));sp=importlib.util.spec_from_file_location('v320',D/'scripts/320_evaluate_fixed_testset_20261112.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
from corner_lib import signed_upper
c=json.loads((D/'config.json').read_text());f=D/'training/frozen_networks.json';sha=hashlib.sha256(f.read_bytes()).hexdigest();nets=json.loads(f.read_text())['networks']
with (D/'split4.jsonl').open('x') as out:
 for n in nets:
  for g,degree,tol in itertools.product(c['boundary_errors'],c['degrees'],c['tolerances']):
   row={'network':n['label'],'boundary_error':g,'degree':degree,'tolerance':tol,'attempts':[]};start=time.perf_counter()
   try:
    g0,g1=map(F,g);u0,u1=map(F,c['true_boundary']);B=max(abs(g0),abs(g1));p,v=m.construct(f,sha,n,degree,4,c)
    for mesh in c['meshes']:
     v.uniform(mesh);z=m.bounds(v.certify());lo=max(F(0),F(z['lower'])-B,abs(g0),abs(g1));hi=min(F(z['upper'])+B,signed_upper(v,v.prepare(v.nodes),degree,g0,g1)+F(z['remainder_upper']));assert lo<=hi
     state='within' if hi<=F(tol) else 'exceeds' if lo>F(tol) else 'unknown';row['attempts'].append({'mesh':mesh,'zero_certificate':z,'lower':str(lo),'upper':str(hi),'state':state})
     if state!='unknown':break
    row.update(underlying_derivative_calls=p.underlying_derivative_calls,status='finite',decision=state,stop='mesh_limit' if state=='unknown' else 'decision',candidate_boundary=[str(u0+g0),str(u1+g1)])
   except Exception as e:row.update(status='error',error=repr(e),traceback=traceback.format_exc())
   row['seconds']=time.perf_counter()-start;out.write(json.dumps(row)+'\n');out.flush()
  print(n['label'],flush=True)
