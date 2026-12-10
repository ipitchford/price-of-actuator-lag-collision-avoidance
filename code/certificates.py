# SPDX-License-Identifier: MIT
"""Interval certificates for the grazing cap k_c(S) of the limiting encounter (Table 2, Appendix E).

Lower bounds use a start and a command staircase that brake too much and still make contact;
upper bounds use ones that brake too little and still turn.  Floating-point calculations only
propose event times.  Every accepted event is checked by outward-rounded integer arithmetic on
the exact constant-command motion.  Any failed check raises an exception; nothing relies on the
assert statement.  Standard library only.

  python3 certificates.py [--workers 4] [--skip-s8] [--out results/certificates]
"""
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction
from pathlib import Path
import argparse
import hashlib
import json
import math
import sys
import time

sys.path.insert(0,str(Path(__file__).resolve().parent))
import interval
from interval import I,exp_neg

HERE=Path(__file__).resolve().parent

# (S, lower bound, upper bound, bits, grid ratio)
COARSE=Fraction(511,512);FINE=Fraction(1023,1024)
ROWS=[('0','0.02145','0.02170',256,FINE),('0.1','0.02305','0.02335',256,FINE),
      ('0.5','0.03158','0.03200',256,FINE),('1','0.04945','0.05025',256,FINE),
      ('2','0.1410','0.1440',256,FINE),('4','1.61','1.68',256,FINE),
      ('8','340','390',1024,COARSE)]


def bisect(fun,a,b):
    """Floating-point proposal of a root of a function that is positive at a, negative at b."""
    for _ in range(80):
        m=(a+b)/2
        if not a<m<b:break
        if fun(m)>0:a=m
        else:b=m
    return (a+b)/2


def nonnegative(a):
    # The caller only uses analytic positive convolution kernels.
    if a.hi<0:raise ArithmeticError('Positive kernel enclosure is negative')
    return I(max(0,a.lo),a.hi)


def flow(state,f,S,t):
    x,v,z,a=state;t=I.of(t);f=I.of(f);S=I.of(S)
    if S.hi==0:
        return (x-v*t+z*t*t/2+f*t*t*t/6,
                v-z*t-f*t*t/2,z+f*t,z+f*t)
    e=exp_neg(t/S)
    h1=nonnegative(S*(1-e))
    h2=nonnegative(t-h1)
    h3=nonnegative(t*t/2-S*h2)
    h4=nonnegative(t*t*t/6-S*h3)
    zz=z+f*t
    aa=e*a+(1-e)*z+f*h2
    vv=v-h1*a-h2*z-f*h3
    xx=x-t*v+S*h2*a+h3*z+f*h4
    return xx,vv,zz,aa


def float_flow(state,f,S,t):
    x,v,z,a=[i.mid_float() for i in state]
    f=float(f);S=float(S)
    if S==0:return (x-v*t+z*t*t/2+f*t*t*t/6,v-z*t-f*t*t/2)
    em1=math.expm1(-t/S);c=a-z+f*S;d=z-f*S
    return (x-v*t+d*t*t/2+f*t*t*t/6+c*S*(t+S*em1),
            v-d*t-f*t*t/2+c*S*em1)


def bracket_root(state,f,S,index,target,guess,upper_limit=None):
    # These decimal rational candidates are subsequently checked rigorously.
    radius=max(1e-18,abs(guess)*1e-12)
    target=I.of(target)
    evaluations=0
    for _ in range(70):
        left=max(0.0,guess-radius);right=guess+radius
        if upper_limit is not None:right=min(right,upper_limit)
        if right<=left:raise RuntimeError('Invalid event bracket')
        lo=I.of(str(left)).lower();hi=I.of(str(right)).upper()
        a=flow(state,f,S,lo)[index]-target
        b=flow(state,f,S,hi)[index]-target
        evaluations+=2
        if a.lo>0 and b.hi<0:
            enclosure=I(lo.lo,hi.hi)
            # Interval Newton: for each initial state in the input box its
            # unique root is in the initial sign bracket. The mean-value
            # derivative over the whole current bracket therefore encloses
            # every such root after each intersection. No floating-point
            # computation enters these contractions.
            for _ in range(10):
                middle=I.point((enclosure.lo+enclosure.hi)//2)
                value=flow(state,f,S,middle)[index]-target
                whole=flow(state,f,S,enclosure)
                speed=whole[3] if index==1 else whole[1]
                evaluations+=2
                if speed.lo<=0:break
                proposal=middle+value/speed
                left=max(enclosure.lo,proposal.lo)
                right=min(enclosure.hi,proposal.hi)
                if left>right:raise ArithmeticError('Empty interval Newton image')
                refined=I(left,right)
                old_width=enclosure.hi-enclosure.lo
                enclosure=refined
                if refined.hi-refined.lo >= old_width*4//5:break
                if refined.hi-refined.lo<=16:break
            return enclosure,evaluations
        radius*=4
    raise RuntimeError('Could not certify event bracket')


def initial_state(k,S,R,strong):
    r=I.of(R);s=I.of(S)
    if Fraction(1,R**3)>k:raise ValueError('Tail must be unclipped')
    if R<16 or Fraction(R)<2*S:raise ValueError('Tail hypotheses fail')
    q=(1-2/r).sqrt().lower()
    vlo=(1-1/(q*r)).sqrt().lower()
    vhi=(1-1/r+s/(r*r)).sqrt().upper()
    zlo=(1/(2*r*r)).lower()
    zhi=(1/(2*q*r*r)).upper()
    alo=(zlo-s/(r*r*r)).lower()
    alo=I.point(max(0,alo.lo))
    if strong:return (r,vlo,zhi,zhi)
    return (r,vhi,zlo,zlo if S==0 else alo)


def certify(k,S,strong,R=256,ratio=Fraction(99,100)):
    k=Fraction(k);S=Fraction(S);ratio=Fraction(ratio)
    if k<=0 or S<0 or not 0<ratio<1:raise ValueError('Invalid parameter')
    state=initial_state(k,S,R,strong)
    initial=[x.record() for x in state]
    x=Fraction(R);steps=0;evals=0
    elapsed=I.of(0);max_width=0;trace=hashlib.sha256()
    def log_event(kind,event):
        nonlocal max_width
        max_width=max(max_width,event.hi-event.lo)
        row=[kind,str(x),str(f),str(event.lo),str(event.hi)]
        trace.update((json.dumps(row,separators=(',',':'))+'\n').encode())
    while steps<20000:
        capped=Fraction(1,1)/(x*x*x)>=k
        # Exact dyadic grid points keep rational numerators bounded. Rounding
        # the proposed section down changes only the grid, not its envelopes.
        proposed=x*ratio
        grid_scale=1<<64
        next_x=Fraction((proposed.numerator*grid_scale)//proposed.denominator,grid_scale)
        if not 0<next_x<x:raise RuntimeError('Spatial grid lost resolution')
        f=min(k,1/(next_x**3) if strong else 1/(x**3))
        def vfun(t):return float_flow(state,f,S,t)[1]
        high=max(1e-8,float(x)/max(state[1].mid_float(),1e-20))
        for _ in range(100):
            if vfun(high)<0:break
            high*=2
        else:raise RuntimeError('No proposed turn')
        guess=bisect(vfun,0,high)
        turn,neval=bracket_root(state,f,S,1,0,guess)
        evals+=neval
        log_event('proposed_constant_force_turn',turn)
        minimum=flow(state,f,S,turn)[0]
        if capped or minimum.lo>I.of(next_x).hi:
            if minimum.lo>0:outcome='turn'
            elif minimum.hi<0:outcome='cross'
            else:outcome='unresolved'
            result={'k':str(k),'S':str(S),'envelope':'strong' if strong else 'weak',
                    'R':R,'ratio':str(ratio),'grid_rounding_bits':64,'bits':interval.BITS,'bins':steps+1,
                    'certified_interval_evaluations':evals,'minimum_clearance':minimum.record(),
                    'outcome':outcome,'initial_state':initial}
            result['universal_implication']=(
                'positive_clearance_turn' if not strong and outcome=='turn'
                else 'positive_speed_contact' if strong and outcome=='cross'
                else 'none')
            result['turn_time_from_R']=(elapsed+turn).record()
            if outcome=='cross':
                guess_wall=bisect(lambda t:float_flow(state,f,S,t)[0],0,guess)
                wall,neval=bracket_root(state,f,S,0,0,guess_wall,
                                       upper_limit=turn.lower().mid_float())
                evals+=neval
                log_event('wall',wall)
                velocity=flow(state,f,S,wall)[1]
                if velocity.lo<=0:raise RuntimeError('Wall event lacks positive speed')
                result['wall_speed']=velocity.record()
                result['wall_time_from_R']=(elapsed+wall).record()
                result['certified_interval_evaluations']=evals
            result['maximum_local_event_interval_width']=I.point(max_width).record()
            result['event_trace_sha256']=trace.hexdigest()
            result['dependency_sha256']={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                                        for name in ('certificates.py','interval.py')}
            return result
        if minimum.hi>=I.of(next_x).lo:
            raise RuntimeError('Turn overlaps spatial bin boundary; change grid ratio')
        guess_edge=bisect(lambda t:float_flow(state,f,S,t)[0]-float(next_x),0,guess)
        edge,neval=bracket_root(state,f,S,0,next_x,guess_edge,
                               upper_limit=turn.lower().mid_float())
        evals+=neval
        log_event('spatial_section',edge)
        reached=flow(state,f,S,edge)
        if reached[1].lo<=0:raise RuntimeError('Spatial event lacks positive speed')
        # At the spatial event x is exactly the prescribed rational section.
        state=(I.of(next_x),reached[1],reached[2],reached[3])
        elapsed=elapsed+edge
        x=next_x;steps+=1
    raise RuntimeError('Spatial grid exhausted')


def job(S,k,strong,bits,ratio):
    started=time.perf_counter()
    interval.set_precision(bits)
    result=certify(k,S,strong,R=512,ratio=ratio)
    expected='positive_speed_contact' if strong else 'positive_clearance_turn'
    if result['universal_implication']!=expected:
        raise RuntimeError(f'no conclusion for S={S}, k={k}: {result["outcome"]}')
    return result,time.perf_counter()-started


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--skip-s8',action='store_true',help='omit the two slow S=8 bounds (about 10 min each)')
    ap.add_argument('--out',default=str(HERE/'results'/'certificates'))
    args=ap.parse_args()
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    jobs=[(S,k,strong,bits,ratio) for S,lo,hi,bits,ratio in reversed(ROWS) for k,strong in ((lo,True),(hi,False))
          if not (args.skip_s8 and S=='8')]
    failed=0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(job,*j):j for j in jobs}
        for fut in as_completed(futures):
            S,k,strong,_,_=futures[fut]
            side='lower' if strong else 'upper'
            try:
                result,seconds=fut.result()
            except Exception as exc:
                failed+=1
                print(f'FAIL S={S} {side} bound {k}: {exc!r}',flush=True)
                continue
            (out/f'S{S.replace(".","p")}_{side}.json').write_text(json.dumps(result,indent=1)+'\n')
            print(f'PASS S={S}: k_c {">" if strong else "<"} {k}  ({result["bins"]} bins, {seconds:.0f} s)',flush=True)
    print(f'{len(jobs)-failed} of {len(jobs)} bounds certified')
    return 1 if failed else 0


if __name__=='__main__':raise SystemExit(main())
