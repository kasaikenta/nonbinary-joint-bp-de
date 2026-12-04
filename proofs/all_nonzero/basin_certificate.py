#!/usr/bin/env python3
"""Exact-rational sufficient local SPA convergence basins for GF(4), GF(8).

Only the displayed p coordinates are rounded.  Every certificate is checked
at that exact decimal rational p, with a rational upper bound on sqrt.
No finite-population success is used as mathematical evidence of entry.
"""
from decimal import Decimal, localcontext, ROUND_FLOOR
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parent


def sqrt_upper(x, digits=45):
    scale=10**digits
    a=isqrt(x.numerator*scale*scale//x.denominator)
    if F(a*a,scale*scale)<x:
        a+=1
    result=F(a,scale)
    assert result*result>=x
    assert (result-F(1,scale))**2<x
    return result


def poly_add(a,b):
    return [(a[i] if i<len(a) else F(0))+(b[i] if i<len(b) else F(0))
            for i in range(max(len(a),len(b)))]


def poly_mul(a,b):
    result=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): result[i+j]+=x*y
    return result


def poly_eval(poly,x):
    y=F(0)
    for c in reversed(poly): y=y*x+c
    return y


def make_envelope(e,p):
    q=2**e
    B=2*sqrt_upper(p*(1-p)/3)+2*p/3
    A=((1+B)**e-1)/(q-1)
    S=((1+3*B)**e-2*(1+B)**e+1)/(q-1)
    D=[F(0)]+[F(comb(5,j)*(q-2)**(j-1)) for j in range(1,6)]
    cubic=poly_mul(poly_mul(D,D),D)
    envelope=poly_add([A*c for c in D],[S*c for c in cubic])
    assert envelope[0]==0
    assert all(c>=0 for c in envelope)
    assert envelope[1]==5*A<1
    return B,A,S,D,envelope


def bisect_positive_poly(poly,target,digits=30):
    # Return a certified rational sublevel endpoint with 2^-100 resolution.
    lo,hi=F(0),F(1)
    assert poly_eval(poly,lo)<target<poly_eval(poly,hi)
    for _ in range(4*digits):
        mid=(lo+hi)/2
        if poly_eval(poly,mid)<=target: lo=mid
        else: hi=mid
    assert poly_eval(poly,lo)<=target<poly_eval(poly,hi)
    return lo,hi


def certificate(e,p):
    B,A,S,D,envelope=make_envelope(e,p)
    ratio=envelope[1:]
    target=(1+ratio[0])/2
    lo,hi=bisect_positive_poly(ratio,target)
    maximal_lo,maximal_hi=bisect_positive_poly(ratio,F(1))
    cert={
        'e':e, 'q':2**e, 'p_decimal':str(Decimal(p.numerator)/Decimal(p.denominator)),
        'p_exact':str(p),
        'channel_B_upper_exact':str(B),
        'A_upper_exact':str(A), 'S_upper_exact':str(S),
        'linear_factor_upper':float(5*A),
        'linear_factor_upper_exact':str(5*A),
        'contraction_factor_upper':float(target),
        'contraction_factor_upper_exact':str(target),
        'certified_basin_b':float(lo), 'certified_basin_b_exact':str(lo),
        'basin_root_bracket':[float(lo),float(hi)],
        'maximal_envelope_basin_bracket':[float(maximal_lo),float(maximal_hi)],
        'maximal_envelope_basin_bracket_exact':[str(maximal_lo),str(maximal_hi)],
        'check_envelope_coefficients':list(map(str,D)),
        'F_coefficients_exact':list(map(str,envelope)),
        'checks':{
            'sqrt_upper':B>=2*p/3 and ((B-2*p/3)/2)**2>=p*(1-p)/3,
            'linear_factor_strictly_less_than_one':5*A<1,
            'positive_polynomial_coefficients':all(c>=0 for c in ratio),
            'certified_endpoint_contracts':poly_eval(ratio,lo)<=target<1,
            'positive_endpoint':lo>0,
        },
    }
    assert all(cert['checks'].values())
    return cert


def exact_cap_decimal(e):
    with localcontext() as ctx:
        ctx.prec=75
        value=Decimal(1)+Decimal(2**e-1)/5
        x=Decimal('1.3')
        for _ in range(100): x=((e-1)*x+value/x**(e-1))/e
        b=x-1
        return Decimal(3)/8*(1+b-(1+2*b-3*b*b).sqrt())


def main():
    certs=[]
    for e in (2,3):
        cap=exact_cap_decimal(e)
        for exponent in (3,4,5,6):
            with localcontext() as ctx:
                ctx.prec=70
                delta=Decimal(10)**(-exponent)
                p=(cap-delta).quantize(Decimal('1e-20'),rounding=ROUND_FLOOR)
            cert=certificate(e,F(p))
            cert['offset_below_cap_nominal']=str(delta)
            certs.append(cert)
    out={
        'schema':'exact-rational-gf48-local-contraction-basin-v1',
        'metric':'b=E[((sum_a sqrt(M(a)))^2-1)/(q-1)], expectation over the actual channel-output law',
        'D_definition':'D_q(b)=((1+(q-2)*b)^5-1)/(q-2)',
        'F_definition':'F(b)=A*D_q(b)+S*D_q(b)^3',
        'claim':'If the exact DE density enters b<=certified_basin_b, it converges to zero at the certified geometric rate or faster.',
        'nonclaim':'A finite-population estimate entering the basin does not itself certify entry by the exact density.',
        'cases':certs,
        'generator_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (ROOT/'basin_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    for c in certs:
        print(f"q={c['q']:2d} p={c['p_decimal']} cap-p~{c['offset_below_cap_nominal']:>8} "
              f"b<={c['certified_basin_b']:.12g} gamma<={c['contraction_factor_upper']:.12g}")


if __name__=='__main__':main()
