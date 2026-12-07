from pathlib import Path
from fractions import Fraction as F
import json
p=Path(__file__).parent;rows=[json.loads(s) for s in (p/'input_results.jsonl').read_text().splitlines()];assert len(rows)==192
h=F(1,16);nodes=[F(0),F(1,3),F(2,3),F(1)];L=[]
for k,x in enumerate(nodes):
 poly=[F(1)];den=F(1)
 for j,y in enumerate(nodes):
  if j==k:continue
  w=[F(0)]*(len(poly)+1)
  for m,v in enumerate(poly):w[m]-=y*v;w[m+1]+=v
  poly=w;den*=x-y
 L.append([z/den for z in poly])
mat={}
for i in range(16):
 x=F(i,16);q=[[F(0)]*49 for _ in range(6)]
 for c in range(16):
  a=F(c,16)
  for k,poly in enumerate(L):
   I0=sum((v/F(j+1) for j,v in enumerate(poly)),F(0));I1=sum((v/F(j+2) for j,v in enumerate(poly)),F(0));sint=h*(a*I0+h*I1);rest=h*((1-a)*I0-h*I1);idx=3*c+k
   if c<i:q[0][idx]+=(1-x)*sint;q[1][idx]-=h*sint
   else:q[0][idx]+=x*rest;q[1][idx]+=h*rest
   if c==i:
    for j,v in enumerate(poly):q[j+2][idx]-=h*h*v/F((j+1)*(j+2))
 for j in range(6):mat[(i,j)]=q[j]
out=[]
for z in rows:
 w=list(map(F,z['weights']));expected=mat[(z['cell'],z['coefficient'])];assert len(w)==49;diff=[k for k in range(49) if w[k]!=expected[k]];out.append({'network':z['network'],'cell':z['cell'],'coefficient':z['coefficient'],'matches':len(w)-len(diff),'diff':diff,'green_weights':list(map(str,expected))})
(p/'results.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in out));print(json.dumps({'rows':len(out),'comparisons':len(out)*49,'mismatches':sum(len(x['diff']) for x in out)}))
