#!/usr/bin/env python3
"""Actual qQ numerator/contact identity and nested soft-p complement bounds."""
import sympy as s,json
import formal_lp as f
from pathlib import Path
OUT=Path(__file__).resolve().parent
U1,W=s.symbols('U1 W')
def trace_coeff(word,n):return f.word_coeffs(word,n)
def dot_coeff(a,b,n):
    result=[s.S.Zero]*(n+1)
    for pa,ca,va in f.routed[a]:
        for pb,cb,vb in f.routed[b]:
            if pa+pb<=n:result[pa+pb]+=ca*cb*f.dot(va,vb)
    return [s.expand(v) for v in result]
def mul(a,b,n):return [s.expand(sum(a[j]*b[k-j] for j in range(k+1))) for k in range(n+1)]
def qQ_reduced_coeff(n):
    pq=dot_coeff('p','Q',n);qq=dot_coeff('Q','Q',n)
    tq=trace_coeff(('Q','e','r','B','r2','f','m','A'),n)
    tp=trace_coeff(('p','e','r','B','r2','f','m','A'),n)
    a=mul(pq,tq,n);b=mul(qq,tp,n)
    return [s.expand((f.d-2)*(2*a[k]-b[k])) for k in range(n+1)],tq,tp
def setup_nested():
    f.routed.update({
      'p':[(1,-f.Z,'P'),(1,1,'K'),(1,-1,'L'),(2,-f.sg,'P'),(2,U1,'R')],
      'Q':[(0,f.x,'P'),(1,1,'K'),(2,-f.sg,'P'),(2,W,'R')],
      'r':[(0,1-f.x,'P'),(1,-1,'K'),(2,f.sg,'P'),(2,-W,'R')],
      'm':[(0,f.y,'R'),(1,1,'q'),(1,-1,'K'),(2,f.sg,'P'),(2,-W,'R')],
      'r2':[(0,1-f.y,'R'),(1,1,'K'),(1,-1,'q'),(2,-f.sg,'P'),(2,W,'R')],
    })
def setup_balanced():
    f.transverse.add('J')
    f.routed.update({
      'p':[(2,-f.Z,'P'),(3,1,'J'),(4,-f.sg,'P'),(4,U1,'R')],
      'Q':[(0,f.x,'P'),(2,1,'K'),(4,-f.sg,'P'),(4,W,'R')],
      'r':[(0,1-f.x,'P'),(2,-1,'K'),(4,f.sg,'P'),(4,-W,'R')],
      'm':[(0,f.y,'R'),(2,1,'q'),(2,-1,'K'),(4,f.sg,'P'),(4,-W,'R')],
      'r2':[(0,1-f.y,'R'),(2,1,'K'),(2,-1,'q'),(4,-f.sg,'P'),(4,W,'R')],
    })
def main():
    # A cyclic rotation places the contracted gammas around p, without
    # commuting either physical hard insertion through another gamma matrix.
    lhs=-f.contracted(('I','p','I','Q','e','r','B','r2','f','m','A','Q'))
    rhs=(f.d-2)*(2*f.dot('p','Q')*f.trace(('Q','e','r','B','r2','f','m','A'))-f.dot('Q','Q')*f.trace(('p','e','r','B','r2','f','m','A')))
    exact=s.expand(lhs-rhs);assert exact==0
    data={'exact_Clifford_identity_residual':str(exact),'identity':'N_qQ=(d-2)[(p²+Q²-ell²) T_Q-Q² T_p]',
      'finite_width_identity':'N_qQ=(d-2)[(Dp+DQ-Dell)T_Q-DQ T_p-i delta(T_Q-T_p)]',
      'contact_multisets':[['r','ell','m','r2','Q','Q'],['p','r','ell','m','r2','Q'],['p','r','m','r2','Q','Q']],
      'width_multiset':['p','r','ell','m','r2','Q','Q']}
    setup_nested()
    # Only the leading two trace powers and leading scalar powers are needed
    # after the exact algebraic reduction, so no truncated matrix test is used.
    tq=trace_coeff(('Q','e','r','B','r2','f','m','A'),2)
    tp=trace_coeff(('p','e','r','B','r2','f','m','A'),2)
    assert tq[:2]==[0,0] and tp[:2]==[0,0]
    pq=dot_coeff('p','Q',2);qq=dot_coeff('Q','Q',2)
    assert pq[:2]==[0,0] and qq[:2]==[0,0]
    lead=s.expand((f.d-2)*(2*pq[2]*tq[2]-qq[2]*tp[2]))
    data['nested_U']={'numerator_minimum':4,'leading':str(lead),'measure_power':'11-4 epsilon','denominator_power':14,'net_power':'1-4 epsilon','common_delta':'delta=lambda^2 delta_bar; no independently reset daughter widths'}
    setup_balanced()
    tqb=trace_coeff(('Q','e','r','B','r2','f','m','A'),4)
    tpb=trace_coeff(('p','e','r','B','r2','f','m','A'),4)
    pqb=dot_coeff('p','Q',4);qqb=dot_coeff('Q','Q',4)
    assert all(v==0 for v in tqb[:4]) and all(v==0 for v in tpb[:5])
    assert all(v==0 for v in pqb[:4]) and all(v==0 for v in qqb[:4])
    leadb=s.expand((f.d-2)*2*pqb[4]*tqb[4])
    assert s.expand(leadb-2*f.x*(f.d-2)*U1*tq[2])==0
    data['balanced_p_transverse']={'lambda':'rho^2','numerator_minimum_rho':8,'leading_rho8':str(leadb),'measure_power_lambda':'12-5 epsilon','denominator_power_lambda':15,'net_power_lambda':'1-5 epsilon','common_delta':'Resolving p²~lambda^3 uses one delta=lambda^3 delta_bar for all original lines; delta~lambda² weakens this singularity.'}
    (OUT/'nested_p_complement_results.json').write_text(json.dumps(data,indent=2))
    print('Exact qQ Clifford/contact identity verified.')
    print('Nested U complement: numerator lambda^4; net lambda^(1-4epsilon).')
    print('Balanced p transverse complement: numerator lambda^4; net lambda^(1-5epsilon).')
if __name__=='__main__':main()
