#!/usr/bin/env python3
"""Fresh integer-source Acb separator for a user-specified exact upper heat time.

All moments are rebuilt unless --reuse-moments is explicitly supplied.
Default: full closed [0,1/5] x [0,1]. No earlier numerical witnesses are read.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse,csv,hashlib,json,math,time
from fractions import Fraction as F
from pathlib import Path
import flint
from flint import arb,acb,ctx
ROOT=Path(__file__).resolve().parent
X=6000000185827;N=690988;MOMENTS=ROOT/'moments_acb_256.json'
def q(v):
 v=F(v);return arb(v.numerator)/v.denominator
def iv(a,b):
 a=F(a);b=F(b);return arb(str((a+b)/2),str((b-a)/2))
def enc(x):return x.str(100,more=True)
def rebuild():
 theta=arb(2*X+1)/4;ell=(arb(N)/2).log();s=[acb(0) for _ in range(184)];start=time.monotonic()
 for n in range(1,N+1):
  ln=arb(n).log();d=ln-ell;v=acb(0,theta*ln).exp()/arb(n).sqrt()
  for k in range(184):s[k]+=v;v*=d
  if n%100000==0:print('MOMENTS',n,'seconds',round(time.monotonic()-start,2),flush=True)
 rows=[]
 for k,v in enumerate(s):
  re=enc(v.real);im=enc(v.imag)
  assert arb(re).contains(v.real) and arb(im).contains(v.imag)
  rows.append({'k':k,'real':re,'imag':im})
 data={'source':'sum n^-1/2 exp(i*(2X+1)*log(n)/4)*(log(2n/N))^k, exact integer n=1..N',
       'X':X,'N':N,'precision_bits':ctx.prec,'python_flint':flint.__version__,'FLINT':flint.__FLINT_VERSION__,
       'moments':rows,'seconds':time.monotonic()-start}
 MOMENTS.write_text(json.dumps(data,indent=2)+'\n')
 return s

def setup(s):
 pi=arb.pi();ell=(arb(N)/2).log()
 C=[[s[e+2*j]/(math.factorial(e)*math.factorial(j)*4**j) for j in range(62)] for e in range(62)]
 def alpha(w):return 1/(2*w)+1/(w-1)+(w/(2*pi)).log()/2
 def poly(z,t):
  out=acb(0)
  for row in reversed(C):
   a=acb(0)
   for c in reversed(row):a=a*t+c
   out=out*z+a
  return out
 def model(t,y):
  s=acb((1-y)/2,arb(X)/2);h=1-s
  aa=alpha(s);bb=alpha(h)
  gamma=(-(s-h)*(pi.log()+1)/2+(s/2-q(F(1,2)))*(s/2).log()-(h/2-q(F(1,2)))*(h/2).log()+t*(aa**2-bb**2)/4).exp()
  b=acb(-y/2,q(F(-1,4)))-t*bb/2
  a=acb(y/2,q(F(-1,4)))-t*alpha(s.conjugate())/2
  B=((b+t*ell/4)*ell).exp()*poly(b+t*ell/2,t)
  A=((a+t*ell/4)*ell).exp()*poly(a+t*ell/2,t)
  return B+gamma*A.conjugate()
 return model,alpha,ell

def errors(T,alpha,ell):
 A=q(T);xx=arb(X);nn=arb(N);n0=nn/2;pi=arb.pi();t=iv(0,T);y=iv(0,1)
 s=acb((1-y)/2,xx/2);h=1-s
 za=acb(y/2,q(F(-1,4)))+t*(ell-alpha(s.conjugate()))/2
 zb=acb(-y/2,q(F(-1,4)))+t*(ell-alpha(h))/2
 assert abs(za)<q(F(2,3)) and abs(zb)<q(F(2,3))
 assert alpha(h).real/2>ell/4 and alpha(s.conjugate()).real/2>ell/4
 U=2*ell/3;V=A*ell**2/4
 ET=nn*(1+n0.sqrt())*(U+V).exp()*(U**62+V**62)/math.factorial(62)
 Q=xx/(4*pi);l=Q.log()
 assert nn**2<Q and Q+A/16<(nn+1)**2 and l/2>q(F(1,50))
 delta=A*(1+8/xx**2)/(2*xx**2);k=A/(2*(xx-6))
 u=(A**2*l**2/16+q(F(313,500)))/(xx-q(F(333,50)))
 eAB=2*nn.sqrt()*(1+(q(F(1,50))+k*nn.log()).exp())*(delta*nn.log()).exp()*u.expm1()
 eC=Q**(-q(F(1,4)))*(q(F(31,25))*4/(nn-q(F(1,8)))+(3*(l*l+(pi/2)**2).sqrt()+q(F(261,25)))/(xx-12)).exp()
 total=ET+eAB+eC
 assert ET<arb('1e-10') and total<q(F(1,800))
 return {'max_time':str(T),'E_T':enc(ET),'e_AB':enc(eAB),'e_C':enc(eC),'total_error':enc(total),
         'shift_A_upper':enc(abs(za).upper()),'shift_B_upper':enc(abs(zb).upper()),
         'index_left_margin_Q_minus_N_squared':enc(Q-nn**2),'index_right_margin_next_square_minus_Q_minus_T_over16':enc((nn+1)**2-Q-A/16)},ET,total

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--max-time',default='1/5');ap.add_argument('--min-time',default='0')
 ap.add_argument('--reuse-moments',action='store_true');ap.add_argument('--floor',default='1/100')
 args=ap.parse_args();ctx.prec=256;T=F(args.max_time);tmin=F(args.min_time);floor=F(args.floor)
 assert 0<=tmin<T<=F(1,2) and floor>0
 if args.reuse_moments:
  data=json.loads(MOMENTS.read_text());assert data['N']==N and data['X']==X and data['precision_bits']==256
  moments=[acb(arb(r['real']),arb(r['imag'])) for r in data['moments']];assert len(moments)==184
 else:moments=rebuild()
 model,alpha,ell=setup(moments);err,ET,Etotal=errors(T,alpha,ell)
 print('ERRORS',json.dumps(err),flush=True)
 edges=[tmin]
 k=math.floor(tmin*1024)+1
 while F(k,1024)<T:edges.append(F(k,1024));k+=1
 edges.append(T)
 start=time.monotonic();rows=[];fails=[];splits=0;checks=0;worst=None;worstbox=None;maxdepth=0
 for j in range(50):
  for i,(ta,tb) in enumerate(zip(edges,edges[1:])):
   ya=F(j,50);yb=F(j+1,50);todo=[(ta,tb,ya,yb,0)]
   while todo:
    a,b,c,d,depth=todo.pop();checks+=1;maxdepth=max(maxdepth,depth)
    lo=model(iv(a,b),iv(c,d)).abs_lower();ok=lo>q(floor)
    if ok or depth==14:
     if not ok:fails.append([str(a),str(b),str(c),str(d),enc(lo)])
     if worst is None or lo<worst:worst=lo;worstbox=[str(a),str(b),str(c),str(d)]
     rows.append([i,j,str(a),str(b),str(c),str(d),enc(lo),bool(ok)])
    elif (d-c)/(yb-ya)>=(b-a)/(tb-ta):
     m=(c+d)/2;todo.extend([(a,b,c,m,depth+1),(a,b,m,d,depth+1)]);splits+=1
    else:
     m=(a+b)/2;todo.extend([(a,m,c,d,depth+1),(m,b,c,d,depth+1)]);splits+=1
  print('Y_BANDS',j+1,'checks',checks,'leaves',len(rows),'fails',len(fails),'worst',enc(worst),'seconds',round(time.monotonic()-start,2),flush=True)
 tag=f'{tmin.numerator}_{tmin.denominator}_to_{T.numerator}_{T.denominator}'
 csvpath=ROOT/f'leaves_{tag}.csv'
 with csvpath.open('w',newline='') as h:
  w=csv.writer(h);w.writerow(['time_index','height_index','t0','t1','y0','y1','lower_bound_ball','proved']);w.writerows(rows)
 out={'X':X,'N':N,'precision_bits':ctx.prec,'python_flint':flint.__version__,'FLINT':flint.__FLINT_VERSION__,
      'source_moments_sha256':hashlib.sha256(MOMENTS.read_bytes()).hexdigest(),'t_range':[str(tmin),str(T)],'y_range':['0','1'],
      'exact_time_edges':list(map(str,edges)),'seeds':(len(edges)-1)*50,'leaves':len(rows),'checks':checks,'splits':splits,'max_depth':maxdepth,
      'failures':fails,'model_floor':enc(worst),'weakest_leaf':worstbox,'exact_admission_threshold':str(floor),
      'full_Dirichlet_model_floor_after_Taylor':enc(worst-ET),'conditional_physical_floor':enc(worst-Etotal),
      'error_envelopes':err,'leaf_csv':csvpath.name,'leaf_sha256':hashlib.sha256(csvpath.read_bytes()).hexdigest(),
      'seconds':time.monotonic()-start,'scope':'Finite polynomial whole-box certificate. Physical conclusion consumes stated Polymath approximation and gamma-modulus bounds, freshly bounded over [0,T].'}
 (ROOT/f'result_{tag}.json').write_text(json.dumps(out,indent=2)+'\n')
 print('COMPLETE',json.dumps(out),flush=True)
 assert not fails
if __name__=='__main__':main()
