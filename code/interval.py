# SPDX-License-Identifier: MIT
"""Small outward-rounded dyadic interval core using exact Python integers.

Only arithmetic, integer powers, square root and exp(-x) for x>=0 are used.
The exponential enclosure has a finite Taylor polynomial and an explicit
positive-series remainder; no transcendental library result is trusted.
Numbers are integers divided by 2**BITS; call set_precision() before use.
"""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import isqrt

BITS=256
Q=1<<BITS


def set_precision(bits):
    """Change the working precision.  Intervals made earlier must not be reused."""
    global BITS,Q
    if not isinstance(bits,int) or bits<64:raise ValueError('At least 64 bits required')
    BITS=bits;Q=1<<bits
    _exp_neg_point.cache_clear()


def ceildiv(n,d):
    if d<=0: raise ValueError('Positive divisor required')
    return -((-n)//d)


@dataclass(frozen=True)
class I:
    lo:int
    hi:int

    def __post_init__(self):
        if self.lo>self.hi:raise ValueError('Reversed interval')

    @classmethod
    def of(cls,value):
        if isinstance(value,I):return value
        f=Fraction(str(value)) if isinstance(value,float) else Fraction(value)
        return cls((f.numerator*Q)//f.denominator,ceildiv(f.numerator*Q,f.denominator))

    @classmethod
    def point(cls,endpoint):return cls(endpoint,endpoint)

    def __add__(self,other):
        b=I.of(other);return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,other):return self+-I.of(other)
    def __rsub__(self,other):return I.of(other)+-self
    def __mul__(self,other):
        b=I.of(other)
        p=[self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi]
        return I(min(p)//Q,ceildiv(max(p),Q))
    __rmul__=__mul__
    def __truediv__(self,other):
        b=I.of(other)
        if b.lo<=0<=b.hi:raise ZeroDivisionError('Interval contains zero')
        if b.hi<0:return (-self)/(-b)
        pairs=[(a*Q,d) for a in (self.lo,self.hi) for d in (b.lo,b.hi)]
        return I(min(n//d for n,d in pairs),max(ceildiv(n,d) for n,d in pairs))
    def __rtruediv__(self,other):return I.of(other)/self
    def __pow__(self,n):
        if not isinstance(n,int) or n<0:raise ValueError('Nonnegative integer power required')
        result=I.of(1);base=self
        while n:
            if n&1:result=result*base
            n>>=1
            if n:base=base*base
        return result
    def sqrt(self):
        if self.lo<0:raise ValueError('Negative square root')
        low=isqrt(self.lo*Q);high=isqrt(self.hi*Q)
        if high*high<self.hi*Q:high+=1
        return I(low,high)
    def mid_float(self):return (self.lo+self.hi)/(2*Q)
    def lower(self):return I.point(self.lo)
    def upper(self):return I.point(self.hi)
    def decimal(self,digits=12):
        scale=10**digits
        low=self.lo*scale//Q;high=ceildiv(self.hi*scale,Q)
        def fmt(n):
            sign='-' if n<0 else '';n=abs(n)
            return f'{sign}{n//scale}.{n%scale:0{digits}d}'
        return [fmt(low),fmt(high)]
    def record(self):
        return {'dyadic_numerators':[str(self.lo),str(self.hi)],'denominator_power_of_two':BITS,
                'decimal_enclosure':self.decimal()}


@lru_cache(maxsize=16384)
def _exp_neg_point(x):
    if x<0:raise ValueError('exp(-x) needs x>=0')
    if x==0:return I.of(1)
    # e>2 implies exp(-x)<=2^-BITS when x>=BITS.
    if x>=BITS*Q:return I(0,1)
    n=0
    while x> (Q//8)*(1<<n):n+=1
    u=I.point(x)/(1<<n)
    total=I.of(1);term=I.of(1)
    N=max(48,BITS)
    for j in range(1,N+1):
        term=term*u/j;total=total+term
        if term.hi<=2:
            N=j
            break
    next_term=term*u/(N+1)
    remainder=next_term/(1-u/(N+2))
    epos=I(total.lo,total.hi+remainder.hi)
    result=1/epos
    for _ in range(n):result=result*result
    return I(max(0,result.lo),min(Q,result.hi))


def exp_neg(x):
    x=I.of(x)
    if x.lo<0:raise ValueError('Negative exponential argument')
    if x.lo==x.hi:return _exp_neg_point(x.lo)
    low=_exp_neg_point(x.hi).lo
    high=_exp_neg_point(x.lo).hi
    return I(low,high)
