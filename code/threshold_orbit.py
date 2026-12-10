# SPDX-License-Identifier: MIT
"""Independent high-precision grazing caps k_c(S; delta, eta).

Written from the model equations only, separately from certificates.py; not rigorous.
Before clipping the orbit does not depend on the cap,
so ONE orbit per (S, delta, eta) is integrated in lam = -log x with the scaled states
  v,  z = x^2 Z,  a = x A,
by a Taylor-series method in multiprecision arithmetic.  For a trial clip point x_c the rest of
the encounter has the constant command k = x_c^-3(1 - delta x_c); it is solved in closed form.
Incoming state for delta = 0: formal series in 1/x generated from the equations."""
import sys
from mpmath import mp, mpf, exp, log
mp.dps = 34

def tail(S, R, N=24):
    # v=sum c_n X^n, Z=sum z_n X^n, A=sum a_n X^n with X=1/x;  x-derivatives: d/dx X^n = -n X^(n+1)
    # v v_x = A ; v Z_x = -x^-3 ; S v A_x = A - Z
    c=[mpf(0)]*(N+2); z=[mpf(0)]*(N+2); a=[mpf(0)]*(N+2); c[0]=mpf(1)
    for n in range(1, N+1):
        # Z: coefficient of X^(n+1):  sum_j c_{n-j} (-j) z_j = -[n+1==3]
        s = sum(c[n-j]*j*z[j] for j in range(1, n))
        z[n] = ((1 if n == 2 else 0) - s)/n
        # A: coefficient of X^n:  a_n - z_n = S * sum_{j} c_{n-1-j} (-j) a_j
        a[n] = z[n] - S*sum(c[n-1-j]*j*a[j] for j in range(1, n))
        # v: needs a_{n+1}: coefficient X^(n+1): -sum_j c_{n-j} j c_j = a_{n+1}; c_n enters as -n c_n,
        # a_{n+1} depends on c_0..c_{n-1} only
        m = n+1
        s = sum(c[m-j]*j*z[j] for j in range(1, m)if m-j!=0)
        zm = ((1 if m == 2 else 0) - s)/m
        am = zm - S*sum(c[m-1-j]*j*a[j] for j in range(1, m))
        c[n] = -(am + sum(c[n-j]*j*c[j] for j in range(1, n)))/n
    X = 1/mpf(R)
    ev = lambda q: sum(q[j]*X**j for j in range(N+1))
    return ev(c), ev(z), ev(a), [abs(c[N])*X**N, abs(a[N])*X**N]

def step_series(x0, v0, z0, a0, S, delta, eta, N):
    # Taylor coefficients in lam of x, v, z, a, w=1/v
    x=[x0]; v=[v0]; z=[z0]; a=[a0]; w=[1/v0]
    xz=[]; xa=[]
    for n in range(N):
        xz.append(sum(x[i]*z[n-i] for i in range(n+1)) if eta else mpf(0))
        xa.append(sum(x[i]*a[n-i] for i in range(n+1)))
        aw = sum(a[i]*w[n-i] for i in range(n+1))
        g = [ (1 if i==0 else 0) - delta*x[i] - eta*xz[i] for i in range(n+1)]
        dz = -2*z[n] + sum(g[i]*w[n-i] for i in range(n+1))
        q = [z[i]-xa[i] for i in range(n+1)]
        da = -a[n] + (sum(q[i]*w[n-i] for i in range(n+1))/S if S else 0)
        x.append(-x[n]/(n+1)); v.append(-aw/(n+1)); z.append(dz/(n+1))
        a.append(da/(n+1))
        w.append(-sum(v[i]*w[n+1-i] for i in range(1,n+2))/v0)
    return x,v,z,a

def turn(x, v, Z, A, k, S, eta):
    """clearance at v=0 with constant command k (closed form for eta=0; small-series otherwise)"""
    if eta == 0:
        if S == 0:
            t = 2*v/(Z+mp.sqrt(Z*Z+2*k*v))
            return x - v*t + Z*t*t/2 + k*t**3/6
        def st(t):
            # accurate for t<<S through series
            u=t/S
            if u < mpf('1e-2'):
                # phi_j = sum_{i>=0} (-u)^i/(i+j)!
                ph=lambda j: sum((-u)**i/mp.factorial(i+j) for i in range(0,22))
                H1=t*ph(1); H2=t*t/S*ph(2); H3=t**3/S*ph(3); H4=t**4/S*ph(4)
                e=exp(-u)
            else:
                e=exp(-u); H1=S*(1-e); H2=t-H1; H3=t*t/2-S*H2; H4=t**3/6-S*H3
            # A' = (Z0+kt-A)/S
            Aa = e*A + (1-e)*Z + k*H2
            vv = v - H1*A - H2*Z - k*H3
            xx = x - v*t + S*H2*A + H3*Z + k*H4   # S*H2 = int H1
            return xx, vv, Aa
    else:
        # linear constant-coefficient system: evaluate by scaled Taylor series of the matrix flow
        def st(t):
            xx,vv,ZZ,AA = x,v,Z,A
            n=max(1,int(mp.ceil(t*max(eta, 1/S if S else 0)*4)))
            h=t/n
            for _ in range(n):
                X,V,ZT,AT=xx,vv,ZZ,AA
                sx,sv,sz,sa=xx,vv,ZZ,AA
                for j in range(1,40):
                    if S:
                        nX,nV,nZ,nA = -V*h/j, -AT*h/j, ((k if j==1 else 0)-eta*ZT)*h/j, (ZT-AT)/S*h/j
                    else:
                        nZ=((k if j==1 else 0)-eta*ZT)*h/j; nX,nV,nA=-V*h/j,-ZT*h/j,nZ
                    X,V,ZT,AT=nX,nV,nZ,nA
                    sx+=X; sv+=V; sz+=ZT; sa+=AT
                xx,vv,ZZ,AA=sx,sv,sz,sa
            return xx,vv,AA
    # v is concave, so a turn at clearance >= 0 happens no later than 2x/v.  If v is still positive
    # then, the wall is reached first; otherwise Newton from the right converges monotonically.
    t=2*x/v
    if st(t)[1]>0: return mpf(-1)
    for _ in range(300):
        xx,vv,aa=st(t)
        dt=vv/aa
        t+=dt
        if abs(dt)<t*mpf(10)**(-mp.dps+8): break
    return st(t)[0]

def kc(S, delta=0, eta=0, N=28, want_state=False):
    S=mpf(S); delta=mpf(delta); eta=mpf(eta)
    if delta == 0:
        if eta != 0: raise ValueError('eta > 0 needs delta > 0')
        R = mpf(400)*max(1,S)
        v,Z,A,err = tail(S,R)
        x=R; z=x*x*Z; a=x*A
    else:
        x=1/delta; v=mpf(1); z=a=mpf(0); err=None
    if S==0: a=z/x   # A=Z
    def clear(x,v,z,a):
        k=(1-delta*x)/x**3
        return turn(x,v,z/x**2,(z/x**2 if S==0 else a/x),k,S,eta)
    lam=mpf(0); tol=mpf(10)**(-mp.dps+6)
    while True:
        if S==0:
            X,V,ZZ,AA = step0(x,v,z,delta,eta,N)
        else:
            X,V,ZZ,AA = step_series(x,v,z,a,S,delta,eta,N)
        h=mpf(1)/2
        for q in (V,ZZ,AA):
            for j in (N-1,N):
                if q[j]!=0: h=min(h,(tol/abs(q[j]))**(mpf(1)/j))
        h*=mpf('0.8')
        ev=lambda q,h: mp.polyval(q[::-1],h)
        nx,nv,nz,na=x*exp(-h),ev(V,h),ev(ZZ,h),ev(AA,h)
        ok = nv>0 and nx<=8
        if ok or nv<=0:
            c1 = clear(nx,nv,nz,na) if nv>0 else mpf(1)
            if c1>=0:
                lo,hi=mpf(0),h
                f=lambda s:clear(x*exp(-s),ev(V,s),ev(ZZ,s),ev(AA,s))
                for _ in range(100):
                    m=(lo+hi)/2
                    if f(m)>=0: hi=m
                    else: lo=m
                    if hi-lo<mpf(10)**(-mp.dps+10): break
                xc=x*exp(-(lo+hi)/2); vc=ev(V,(lo+hi)/2)
                k=(1-delta*xc)/xc**3
                return (k,xc,vc) if want_state else k
        x,v,z,a=nx,nv,nz,na

def step0(x0,v0,z0,delta,eta,N):
    x=[x0]; v=[v0]; z=[z0]; w=[1/v0]; y=[1/x0]
    for n in range(N):
        # A=Z: dv/dlam = -x Z/v = -(z/x)/v
        zy=[sum(z[i]*y[m-i] for i in range(m+1)) for m in range(n+1)]
        g=[(1 if i==0 else 0)-delta*x[i]-(eta*sum(x[p]*z[i-p] for p in range(i+1)) if eta else 0) for i in range(n+1)]
        dv=-sum(zy[i]*w[n-i] for i in range(n+1))
        dz=-2*z[n]+sum(g[i]*w[n-i] for i in range(n+1))
        x.append(-x[n]/(n+1)); y.append(y[n]/(n+1)); v.append(dv/(n+1)); z.append(dz/(n+1))
        w.append(-sum(v[i]*w[n+1-i] for i in range(1,n+2))/v0)
    return x,v,z,[mpf(0)]*(N+1)

if __name__=="__main__":
    cert={0:(.02145,.02170),'0.1':(.02305,.02335),'0.5':(.03158,.03200),1:(.04945,.05025),2:(.1410,.1440),4:(1.61,1.68),8:(340,390)}
    bad=0
    for s,(l,u) in cert.items():
        k,xc,vc=kc(s,want_state=True); ok=l<k<u; bad+=not ok
        print(f"S={s}: k_c={mp.nstr(k,16)} in certified ({l},{u}): {ok}",flush=True)
    k0=kc(0); print("8/729<=kc(0)<=1/27:", mpf(8)/729<=k0<=mpf(1)/27)
    sys.exit(bad)
