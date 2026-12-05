import pathlib,json,subprocess,os,time,hashlib
p=pathlib.Path(__file__).parent;repo=pathlib.Path('/workspace/scratch/a6eae6cae132/close_20261205_0000_8f21_repo');cfg=json.loads((p/'protocol.json').read_text());base=json.loads((repo/'configs/examples/deep_sine.json').read_text()); fixture=repo/'configs/frozen_networks_depth_2026-10-29.json';assert hashlib.sha256(fixture.read_bytes()).hexdigest()=='58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8';env=os.environ.copy();env['PYTHONPATH']='/workspace/scratch/a6eae6cae132/round_20261204_deepbudget_2200_0fb8/deps'
records=[]
for label in cfg['labels']:
 case=json.loads(json.dumps(base));case['name']=label;case['network']['label']=label;case['network']['fixture']=str(fixture);f=p/(label+'.json');f.write_text(json.dumps(case,indent=2)+'\n')
 for degree in cfg['degrees']:
  for cap in cfg['grid_caps']:
   tag=f'{label}_d{degree}_m{cap}';out=p/'outputs'/tag;cmd=['python','scripts/certify.py','--case',str(f),'--out',str(out),'--degree',str(degree),'--mesh','uniform','--goal','decision','--error-tolerance',cfg['tol'],'--max-intervals',str(cap),'--max-attempts','4','--time-limit-seconds','30'];start=time.monotonic_ns()
   try:r=subprocess.run(cmd,cwd=repo,env=env,text=True,capture_output=True,timeout=75);item={'returncode':r.returncode,'stdout':r.stdout,'stderr':r.stderr}
   except subprocess.TimeoutExpired as e:item={'returncode':None,'error':'hard_timeout','stdout':str(e.stdout),'stderr':str(e.stderr)}
   records.append({'tag':tag,'command':cmd,'elapsed_ns':time.monotonic_ns()-start,**item});(p/'run_records.jsonl').write_text(''.join(json.dumps(z,ensure_ascii=False)+'\n' for z in records));print(tag,item['returncode'],flush=True)
