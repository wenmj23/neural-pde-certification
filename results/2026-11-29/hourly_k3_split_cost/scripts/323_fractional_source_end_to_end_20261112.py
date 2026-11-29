"""Full PDE diagnostic for rational forcing on two existing frozen networks.

These are transferred networks, not newly trained PINNs. High-precision point
checks and separate continuous mpmath.iv references are diagnostic evidence,
conditional on implementations/backends, not a formal verification.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,importlib.util,json,os,tempfile
import mpmath as mp
from arb_polynomial_forcing import PolynomialForcing
from arb_shaped_remainder import ShapedVerifier
from arb_cubic_reconstruction import CubicVerifier
from arb_certification import exact_fraction
from arb_reconstruction import point

ROOT=Path(__file__).resolve().parents[1]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,ROOT/path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
PolyReference=module('reference321','scripts/321_fixed_testset_references_20261112.py').PolyReference
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(path,obj):
    with path.open('x') as f:json.dump(obj,f,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno())
def ep(x,side):return F(int(x[side]['numerator']),int(x[side]['denominator']))
def high_precision(net,coeff,x,order,digits):
    with mp.workdps(digits):
        layers=[([[mp.mpf(v) for v in row] for row in l['weight']],[mp.mpf(v) for v in l['bias']],l['activation']) for l in net['layers']]
        c=[mp.mpf(v.numerator)/v.denominator for v in map(F,coeff)]
        def candidate(q):
            a=[q]
            for weights,bias,activation in layers:
                a=[sum((w*z for w,z in zip(row,a)),b) for row,b in zip(weights,bias)]
                if activation=='tanh':a=[mp.tanh(z) for z in a]
            return q*(1-q)*a[0]
        def residual(q):return -mp.diff(candidate,q,2)-sum((v*q**i for i,v in enumerate(c)),mp.mpf(0))
        return mp.nstr(mp.diff(residual,mp.mpf(x.numerator)/x.denominator,order),digits-8)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    fixture=ROOT/'configs/frozen_poly_new_training_2026-11-01.json';h=sha(fixture);nets=json.loads(fixture.read_text())['networks'];chosen=[nets[0],nets[2]]
    sources=[['1/2'],['-1/2'],['1/2','-3/4','5/8'],['1/3','0','0','0','0','-7/11']]
    a.out.parent.mkdir(parents=True,exist_ok=True);stage=Path(tempfile.mkdtemp(prefix='.fractional-pde-',dir=a.out.parent));records=[];spots=[];refs=[]
    for ni,net in enumerate(chosen):
        for si,coeff in enumerate(sources):
            rnet={**net,'source_coefficients':coeff};r=PolyReference(rnet).maximum(relative=F(1,10**7),absolute=F(1,10**14),cap=5000);lo,hi=ep(r,'lower'),ep(r,'upper')
            refs.append({'network':net['label'],'source':coeff,**r})
            p=PolynomialForcing(fixture,net['label'],h,coeff)
            for x in [F(1,4),F(3,4)]:
                for order in [0,2,3,4]:
                    value=getattr(p,'residual' if order==0 else f'r_{["zero","one","second","third","fourth"][order]}')(point(x))
                    l,u=exact_fraction(value.lower()),exact_fraction(value.upper());a60=high_precision(net,coeff,x,order,60);a90=high_precision(net,coeff,x,order,90)
                    stable=abs(F(a60)-F(a90))<F(1,10**45);contained=l<=F(a90)<=u
                    spots.append({'network':net['label'],'source':coeff,'point':str(x),'residual_derivative_order':order,'interval_lower':str(l),'interval_upper':str(u),'mp_60':a60,'mp_90':a90,'stable':stable,'point_contained':contained})
            for degree in [2,3]:
                for mesh in [16,32,64]:
                    p=PolynomialForcing(fixture,net['label'],h,coeff);v=ShapedVerifier(p,'moment') if degree==2 else CubicVerifier(p,'moment');v.uniform(mesh);z=v.certify()
                    l,u=exact_fraction(z['lower']),exact_fraction(z['upper'])
                    records.append({'network':net['label'],'source':coeff,'degree':degree,'mesh':mesh,'lower':str(l),'upper':str(u),'reference_lower':str(lo),'reference_upper':str(hi),'reference_converged':r['converged'],'overlaps_reference':l<=hi and lo<=u,'contains_reference':l<=lo<=hi<=u})
            print(net['label'],coeff,'done',flush=True)
    write(stage/'references.json',refs);write(stage/'records.json',records);write(stage/'spot_checks.json',spots)
    summary={'problem_pairs':len(refs),'certificates':len(records),'point_checks':len(spots),'reference_converged':sum(r['converged'] for r in refs),'reference_overlaps':sum(r['overlaps_reference'] for r in records),'reference_contained':sum(r['contains_reference'] for r in records),'point_stable':sum(r['stable'] for r in spots),'point_contained':sum(r['point_contained'] for r in spots),'fixture_sha256':h,'source_sha256':{p:sha(ROOT/p) for p in ['scripts/323_fractional_source_end_to_end_20261112.py','scripts/321_fixed_testset_references_20261112.py','scripts/arb_polynomial_forcing.py','scripts/24_depth_continuous_reference.py','scripts/18_continuous_reference_crosscheck.py']},'file_sha256':{p.name:sha(p) for p in stage.glob('*.json')},'scope':'two existing frozen networks transferred to four artificial rational-source Poisson problems; mpmath.iv continuous reference and finite mpmath point checks, conditional on backends'}
    write(stage/'summary.json',summary);os.rename(stage,a.out);print(json.dumps(summary))
if __name__=='__main__':main()
