# SPDX-License-Identifier: MIT
"""Numerical checks of the price law (Theorem 6.1).  Illustration only; not used in the proof.

1. The (P, Q, s) system and the exact balance against the raw equations at random states.
2. The limit constant from the universal orbit, against k_c(S) at S = 64..512.
3. The explicit bounds of part (a) at S = 8..256 and finite (delta, eta).
Each comparison has a declared tolerance; a failure gives exit status 1."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from threshold_orbit import *
from mpmath import euler
bad = 0
def check(name, ok, info=""):
    global bad
    bad += not ok
    print(("PASS " if ok else "FAIL ")+name, info, flush=True)
def rhs(x,P,Q,s,S,d,e):
    v=(s/S)**mpf('0.25')
    return 1-d*x-e*x*P/v-2*P-P*Q/s, P-Q-x*Q/(S*v)-2*Q*Q/s, -4*Q
# 1. (P,Q,s) system against raw equations at random states, and the total-derivative identity
import random; random.seed(3)
mx=0
for _ in range(200):
    x,v,Z,A,S,d,e=[mpf(random.uniform(.1,3)) for _ in range(7)]; d/=10
    # raw time derivatives, force x^-3-d x^-2; d/dlam=(x/v)d/dt
    g=x/v; xd,vd,Zd,Ad=-v*g,-A*g,(x**-3-d*x**-2-e*Z)*g,(Z-A)/S*g
    P=x*x*Z*v; Q=S*x*A*v*v; s=S*v**4
    Pd=2*x*xd*Z*v+x*x*Zd*v+x*x*Z*vd; Qd=S*(xd*A*v*v+x*Ad*v*v+2*x*A*v*vd); sd=4*S*v**3*vd
    a,b,c=rhs(x,P,Q,s,S,d,e); mx=max(mx,abs(a-Pd)/(1+abs(Pd)),abs(b-Qd)/(1+abs(Qd)),abs(c-sd)/(1+abs(sd)))
    lhs=sd-2*Pd-4*Qd; r=-2+(2*P*Q+8*Q*Q)/s+x*(2*d+2*e*P/v+4*Q/(S*v)); mx=max(mx,abs(lhs-r)/(1+abs(r)))
check("system and balance identity, 200 random states, tolerance 1e-28", mx<mpf("1e-28"), "max residual "+mp.nstr(mx,3))
# 2. inner orbit: P'=1-2P-PQ/s, Q'=P-Q-2Q^2/s, s'=-4Q from the slow manifold at s0
def inner(s0,N=26):
    # series P=sum p_j s^-j, Q=sum q_j s^-j from invariance: dP/ds*(-4Q)=1-2P-PQ/s
    J=14; p=[mpf(1)/2]; q=[mpf(1)/2]
    for n in range(1,J):
        conv=lambda a,b,m: sum(a[i]*b[m-i] for i in range(m+1))
        # dP/ds = sum -j p_j s^-(j+1);  -4Q dP/ds coefficient s^-n = 4 sum_j j p_j q_{n-1-j}
        dP=4*sum(j*p[j]*q[n-1-j] for j in range(1,n)); dQ=4*sum(j*q[j]*q[n-1-j] for j in range(1,n))
        pn=(-conv(p,q,n-1)-dP)/2; qn=pn-2*conv(q,q,n-1)-dQ
        p.append(pn); q.append(qn)
    P=sum(p[j]*s0**-j for j in range(J)); Q=sum(q[j]*s0**-j for j in range(J)); s=s0; lam=mpf(0)
    # invariant s+(5/4)log s+2 lam -> c as s->inf along the orbit; correct by its asymptotic series numerically via larger s0
    def ser(P0,Q0,s0):
        P=[P0];Q=[Q0];s=[s0];r=[1/s0]
        for n in range(N):
            Qr=[sum(Q[i]*r[m-i] for i in range(m+1)) for m in range(n+1)]
            dP=(1 if n==0 else 0)-2*P[n]-sum(P[i]*Qr[n-i] for i in range(n+1))
            dQ=P[n]-Q[n]-2*sum(Q[i]*Qr[n-i] for i in range(n+1))
            P.append(dP/(n+1));Q.append(dQ/(n+1));s.append(-4*Q[n]/(n+1))
            r.append(-sum(s[i]*r[n+1-i] for i in range(1,n+2))/s0)
        return P,Q,s
    def clear(P,Q,s):
        # clip at x=1 in units x_c=1, S=1 scale: v=s^(1/4), Z=P/v, A=Q/v^2, k=1, kernel t (A'=Z)
        v=s**mpf('.25'); Z=P/v; A=Q/v**2
        X=lambda t:1-v*t+A*t**2/2+Z*t**3/6+t**4/24
        V=lambda t:v-A*t-Z*t*t/2-t**3/6
        t=2/v
        if V(t)>0: return mpf(-1)
        for _ in range(200):
            dt=V(t)/(A+Z*t+t*t/2); t+=dt
            if abs(dt)<mpf(10)**-28:break
        return X(t)
    ev=lambda q,h: mp.polyval(q[::-1],h)
    c0=s+mpf(5)/4*log(s)
    while True:
        a,b,c=ser(P,Q,s); h=mpf(1)/2
        for z in (a,b,c):
            for j in (N-1,N):
                if z[j]!=0:h=min(h,(mpf(10)**-28/abs(z[j]))**(mpf(1)/j))
        h*=mpf('.8'); n=[ev(z,h) for z in (a,b,c)]
        if n[2]<20 and (n[2]<=0 or clear(*n)>=0):
            lo,hi=mpf(0),h
            for _ in range(90):
                m=(lo+hi)/2
                if clear(*[ev(z,m) for z in (a,b,c)])>=0:hi=m
                else:lo=m
            return c0-2*(lam+lo), ev(c,lo)
        P,Q,s=n;lam+=h
vals=[inner(mpf(x)) for x in (200,400,800)]
cs=[v[0] for v in vals]
c=cs[2]+(cs[2]-cs[1]); r=2*cs[1]-cs[0]; c=(4*c-r)/3
print("inner c(s0)",[mp.nstr(z,12) for z in cs],"extrapolated",mp.nstr(c,9),"s at clip",mp.nstr(vals[2][1],8))
lK=3*euler-mpf(3)/2*c
print("log K_inf from inner orbit",mp.nstr(lK,8)," K_inf",mp.nstr(exp(lK),7))
vals=[]
for S in (64,128,256,512):
    vals.append(log(kc(S))-mpf(3)*S/2+mpf(9)/8*log(S))
    print("S",S,"log[k_c S^(9/8) e^(-3S/2)]",mp.nstr(vals[-1],9),flush=True)
check("gap to the limit halves when S doubles (ratio in 1.9..2.1)",
      all(mpf('1.9')<(lK-vals[i])/(lK-vals[i+1])<mpf('2.1') for i in range(3)),
      " ".join(mp.nstr((lK-vals[i])/(lK-vals[i+1]),5) for i in range(3)))
check("Richardson value 2v(512)-v(256) against universal orbit, tolerance 2e-4",
      abs(2*vals[3]-vals[2]-lK)<mpf('2e-4'), mp.nstr(2*vals[3]-vals[2],8))
worst=[mpf(100),mpf(-100)]; ok=True
for S in (8,16,64,256):
    for di,ei in ((0,0),(1,1),(1,100),(10,1),(10,10),(100,1),(100,1000),(1000,10),(10**5,10**5),(S,S)):
        k=kc(S,mpf(1)/di if di else 0, mpf(1)/ei if ei else 0)
        M=min([S]+[q for q in (di,ei) if q])
        L=log(k)-mpf(3)*S/2+3*log(M)
        ok=ok and -7<=L<=mpf(15)/8*log(S)+28
        d=L-mpf(15)/8*log(S); worst=[min(worst[0],d),max(worst[1],d)]
check("explicit bounds of part (a), 40 cases", ok)
check("difference in part (b) lies in (-3.8, 3.2), the range quoted in Section 8", mpf('-3.8')<worst[0] and worst[1]<mpf('3.2'), f"range {mp.nstr(worst[0],5)} .. {mp.nstr(worst[1],5)}")
sys.exit(1 if bad else 0)
