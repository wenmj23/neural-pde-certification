"""Fixed-budget residual-only PINN training with NumPy/SciPy complex-step Jacobians.

No known solution, error reference, or certificate is used for training or
selection. All scheduled outcomes are kept. This is a new solver cohort.
"""
from pathlib import Path
import argparse,hashlib,json,os,platform,tempfile,time,traceback
import numpy as np
import scipy
from scipy.optimize import least_squares

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dimensions(depth,width):return [1]+[width]*depth+[1]
def unpack(theta,dims):
    i=0;layers=[]
    for nin,nout in zip(dims[:-1],dims[1:]):
        w=theta[i:i+nin*nout].reshape(nout,nin);i+=nin*nout
        b=theta[i:i+nout];i+=nout;layers.append((w,b))
    if i!=len(theta):raise ValueError('parameter shape')
    return layers
def initial(seed,dims):
    rng=np.random.default_rng(seed);pieces=[]
    for nin,nout in zip(dims[:-1],dims[1:]):
        pieces.extend([rng.normal(0,np.sqrt(2/(nin+nout)),size=nin*nout),rng.normal(0,.1,size=nout)])
    return np.concatenate(pieces)
def candidate(theta,dims,x):
    x=np.asarray(x).reshape(-1,1);a=x;d1=np.ones_like(x);d2=np.zeros_like(x)
    for i,(w,b) in enumerate(unpack(theta,dims)):
        z=a@w.T+b;z1=d1@w.T;z2=d2@w.T
        if i<len(dims)-2:
            a=np.tanh(z);s=1-a*a;d1=s*z1;d2=s*z2-2*a*s*z1*z1
        else:a,d1,d2=z,z1,z2
    q=x*(1-x)
    return (q*a)[:,0],(q*d2+2*(1-2*x)*d1-2*a)[:,0]
def forcing(source,x):
    if source['kind']=='sine':return (source['frequency']*np.pi)**2*np.sin(source['frequency']*np.pi*x)
    return np.polynomial.polynomial.polyval(x,source['coefficients'])
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--config',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
    c=json.loads(args.config.read_text());out=args.out.resolve()
    if out.exists():raise FileExistsError(out)
    out.parent.mkdir(parents=True,exist_ok=True);stage=Path(tempfile.mkdtemp(prefix='.fixed-training-',dir=out.parent))
    (stage/'locked_config.json').write_bytes(args.config.read_bytes());nets=[];logs=[]
    x=np.arange(1,c['collocation_points']+1,dtype=float)/(c['collocation_points']+1)
    for source in c['sources']:
        for depth in c['depths']:
            for seed in c['seeds']:
                label=f"fixed_{source['name']}_d{depth}_s{seed}";dims=dimensions(depth,c['width']);theta=initial(seed,dims);f=forcing(source,x)
                scale=max(1.,float(np.sqrt(np.mean(f*f))));started=time.perf_counter()
                def residual(t):return (-candidate(t,dims,x)[1]-f)/scale
                try:
                    start_loss=float(np.mean((residual(theta)*scale)**2))
                    fit=least_squares(residual,theta,jac='cs',method='trf',max_nfev=c['max_nfev'],ftol=c['ftol'],xtol=c['xtol'],gtol=c['gtol'])
                    loss=float(np.mean((residual(fit.x)*scale)**2))
                    if not np.isfinite(fit.x).all() or not np.isfinite(loss):raise ValueError('nonfinite training result')
                    layers=[{'weight':w.tolist(),'bias':b.tolist(),'activation':'identity' if i==len(dims)-2 else 'tanh'} for i,(w,b) in enumerate(unpack(fit.x,dims))]
                    row={'label':label,'frequency':source.get('frequency',1),'source_kind':source['kind'],'source_name':source['name'],'depth':depth,'width':c['width'],'seed':seed,'layers':layers}
                    if source['kind']=='polynomial':row['source_coefficients']=source['coefficients']
                    nets.append(row);entry={'label':label,'status':'finite_candidate','optimizer_success':bool(fit.success),'optimizer_status':int(fit.status),'optimizer_message':fit.message,'nfev':int(fit.nfev),'njev':int(fit.njev),'initial_collocation_mse':start_loss,'final_collocation_mse':loss,'loss_normalization':scale,'optimality':float(fit.optimality),'training_seconds':time.perf_counter()-started}
                except Exception as exc:entry={'label':label,'status':'failed','error':str(exc),'traceback':traceback.format_exc(),'training_seconds':time.perf_counter()-started}
                logs.append(entry);(stage/(label+'.json')).write_text(json.dumps({'log':entry,'network':nets[-1] if entry['status']=='finite_candidate' else None},indent=2)+'\n')
                print(label,entry['status'],entry.get('final_collocation_mse'),flush=True)
    (stage/'frozen_networks.json').write_text(json.dumps({'protocol':c,'networks':nets},indent=2)+'\n');(stage/'training_log.json').write_text(json.dumps(logs,indent=2)+'\n')
    summary={'expected':len(c['sources'])*len(c['depths'])*len(c['seeds']),'finite_candidates':len(nets),'optimizer_success':sum(z.get('optimizer_success',False) for z in logs),'failures':[z for z in logs if z['status']=='failed'],'config_sha256':sha(args.config),'source_sha256':sha(Path(__file__)),'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'file_sha256':{p.name:sha(p) for p in sorted(stage.glob('*.json'))},'scope':'new residual-trained candidates, all planned seeds retained including optimizer budget exhaustion; not iid or universal generalization evidence'}
    (stage/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');os.rename(stage,out);print(json.dumps({k:v for k,v in summary.items() if k!='file_sha256'}))
if __name__=='__main__':main()
