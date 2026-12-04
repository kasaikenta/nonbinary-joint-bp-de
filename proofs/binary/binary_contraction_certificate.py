#!/usr/bin/env python3
"""Exact rational certificate for the e=1 global Bhattacharyya contraction.

Construction: power-to-Bernstein conversion after affine substitution.
Verification: independently expand the Bernstein basis into power coefficients
and compare to the affine-substituted polynomial, using Fraction throughout.
No floating-point grid or numerical root isolation is used for positivity.
"""
from fractions import Fraction as F
import hashlib
import json
from math import comb
from pathlib import Path
import sys

OUT=Path(__file__).with_name('binary_contraction_certificate.json')


def add(a,b):
    return [(a[j] if j<len(a) else F(0))+(b[j] if j<len(b) else F(0))
            for j in range(max(len(a),len(b)))]


def multiply(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out


def polynomial():
    # c(b)=1-(1-b)^5, then G(b)=5b-c(b)-c(b)^3.
    c=[F(0)]+[F((-1)**(j+1)*comb(5,j)) for j in range(1,6)]
    g=add([F(0),F(5)],[-x for x in c])
    g=add(g,[-x for x in multiply(multiply(c,c),c)])
    assert g[0]==g[1]==0
    return g,g[2:]


def affine_power(a,lo,hi):
    n=len(a)-1
    return [sum(a[j]*comb(j,k)*lo**(j-k)*(hi-lo)**k
                for j in range(k,n+1)) for k in range(n+1)]


def power_to_bernstein(a):
    n=len(a)-1
    return [sum(a[j]*F(comb(k,j),comb(n,j)) for j in range(k+1))
            for k in range(n+1)]


def bernstein_to_power(beta):
    # Expand each C(n,k)t^k(1-t)^(n-k) separately.
    n=len(beta)-1
    out=[F(0)]*(n+1)
    for k,b in enumerate(beta):
        for j in range(n-k+1):
            out[k+j]+=b*comb(n,k)*comb(n-k,j)*(-1)**j
    return out


def split_decasteljau(beta):
    rows=[list(beta)]
    while len(rows[-1])>1:
        prev=rows[-1]
        rows.append([(prev[j]+prev[j+1])/2 for j in range(len(prev)-1)])
    return [r[0] for r in rows],[r[-1] for r in rows[::-1]]


def verify(cert):
    g,q=polynomial()
    assert list(map(F,cert['G_power_coefficients']))==g
    assert list(map(F,cert['Q_power_coefficients']))==q
    assert cert['degree_Q']==len(q)-1==13
    next_endpoint=F(0)
    minima=[]
    halves=split_decasteljau(power_to_bernstein(q))
    for i,interval in enumerate(cert['intervals']):
        lo,hi=map(F,interval['interval'])
        beta=list(map(F,interval['bernstein_coefficients']))
        assert lo==next_endpoint and hi>lo
        assert len(beta)==14 and all(x>0 for x in beta)
        assert bernstein_to_power(beta)==affine_power(q,lo,hi)
        assert beta==halves[i]
        assert min(beta)==F(interval['minimum_coefficient'])
        minima.append(min(beta));next_endpoint=hi
    assert next_endpoint==1
    assert min(minima)==F(cert['global_Q_lower_bound'])==F(2245,13728)
    assert cert['inequality']=='5*b-c(b)-c(b)^3 >= (2245/13728)*b^2 for 0<=b<=1'
    return True


def construct():
    g,q=polynomial()
    intervals=[]
    for lo,hi in [(F(0),F(1,2)),(F(1,2),F(1))]:
        beta=power_to_bernstein(affine_power(q,lo,hi))
        intervals.append(dict(interval=[str(lo),str(hi)],
                              bernstein_coefficients=list(map(str,beta)),
                              minimum_coefficient=str(min(beta))))
    cert=dict(schema='exact-rational-bernstein-certificate-v1',
              c_definition='c(b)=1-(1-b)^5',G_definition='G(b)=5*b-c(b)-c(b)^3',
              Q_definition='G(b)/b^2 with continuous extension at b=0',
              G_power_coefficients=list(map(str,g)),Q_power_coefficients=list(map(str,q)),
              degree_Q=13,intervals=intervals,global_Q_lower_bound='2245/13728',
              inequality='5*b-c(b)-c(b)^3 >= (2245/13728)*b^2 for 0<=b<=1',
              construction='Exact rational power-to-Bernstein conversion on two affine intervals',
              verification=['Independent Bernstein basis expansion into power coefficients',
                            'Independent de Casteljau half subdivision from the full-interval Bernstein coefficients',
                            'Strict positivity of every rational Bernstein coefficient and complete interval coverage'],
              analytical_application={
                  'channel_overlap':'B(p)=2*sqrt((1-p)*p/3)+2*p/3',
                  'butterfly_bound':'b_next <= B(p)*c_x*(1+c_z^2)',
                  'symmetric_ensemble':'c_x=c_z=c <= c(b)',
                  'global_recursion':'b_next <= 5*B(p)*b - (2245/13728)*B(p)*b^2',
                  'below_cap':'If 5*B(p)<1, convergence follows by geometric contraction.',
                  'at_cap':'If 5*B(p)=1, b_next <= b - (449/13728)*b^2. A nonnegative sequence with this recursion converges to zero.',
                  'exact_binary_threshold':'p_star=(9-6*sqrt(2))/20, the smaller root of 400*p^2-360*p+9=0 satisfying 5*B(p)=1.',
                  'threshold_claim_scope':'Combined with the separate necessary local-stability theorem, this proves the e=1 threshold equals the unique root of 5*B(p)=1. It does not extend to e>=2.'
              })
    assert verify(cert)
    cert['exact_verification_passed']=True
    cert['generator_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    return cert


if __name__=='__main__':
    if '--verify' in sys.argv:
        assert verify(json.loads(OUT.read_text()))
        print('PASS: exact rational certificate, two intervals, no numerical positivity test.')
    else:
        cert=construct()
        OUT.write_text(json.dumps(cert,indent=2)+'\n')
        print(json.dumps({'passed':True,'global_Q_lower_bound':cert['global_Q_lower_bound'],
                          'interval_minima':[i['minimum_coefficient'] for i in cert['intervals']]},indent=2))
