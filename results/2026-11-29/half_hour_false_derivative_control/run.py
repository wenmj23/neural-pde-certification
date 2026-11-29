from pathlib import Path
import json,traceback
from fractions import Fraction as F
from flint import arb,ctx
from guarded import decide
P=Path(__file__).parent;c=json.loads((P/'config.json').read_text());ctx.prec=c['precision_bits'];out=[]
for a in c['a']:
 for sg in c['sign']:
  def residual(x):return sg*2*(6*a*x*x-6*a*x+a-1)
  for side in c['sides']:
   for mesh in c['meshes']:
    for mode in c['modes']:
     try:
      p=decide(residual,lambda x:arb(sg*24*a if mode=='valid_rsecond' else 0),str(sg),str(sg),'1',side,[mesh]); out.append({'a':a,'sign':sg,'side':side,'mesh':mesh,'mode':mode,'status':'ok','decision':p['decision'],'bound':p['attempts'][0]['oriented_slope'],'truth_sup_le_1':True,'false_exceeds':p['decision']=='exceeds'})
     except Exception as e:out.append({'a':a,'sign':sg,'side':side,'mesh':mesh,'mode':mode,'status':'error','error':repr(e),'trace':traceback.format_exc()})
(P/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in out));print('rows',len(out),'errors',sum(x['status']!='ok' for x in out),'valid_false',sum(x.get('false_exceeds',False) and x['mode']=='valid_rsecond' for x in out),'injected_false',sum(x.get('false_exceeds',False) and x['mode']=='injected_zero' for x in out))
