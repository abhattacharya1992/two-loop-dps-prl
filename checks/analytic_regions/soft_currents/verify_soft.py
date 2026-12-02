#!/usr/bin/env python3
"""Symbolic checks of soft-current identities, independent of stored amplitudes.
Light-cone basis p,n,e1,e2; p.n=1, ei.ej=-delta_ij.
Every check is a polynomial identity in the displayed symbols, not sampling.
"""
import itertools as it
import sympy as S

G=S.Matrix([[0,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,0,-1]])
B=[S.eye(4)[:,i] for i in range(4)]
p,n,e1,e2=B

def dot(a,b): return (a.T*G*b)[0]
def sq(a): return dot(a,a)
def eps(*a):
    # Constant overall orientation is immaterial, but common for V2A,V3A.
    return S.Matrix.hstack(*a).det(method='domain-ge')
def v2(model,k,r,u,v):
    if model=='H': return dot(k,r)*dot(u,v)-dot(u,r)*dot(v,k)
    return eps(k,u,r,v)
def v3vec(k,r,l,u,v):
    return dot(u,v)*(k-r)+dot(u,r-l)*v+dot(v,l-k)*u
def contact(model,k,r,l,u,v,z):
    if model=='H': return dot(v3vec(k,r,l,u,v),z)
    return -eps(k+r+l,u,v,z)
def pi(k,u): return sq(k)*u-dot(k,u)*k

def numerators(model,k,r,l,u,v,z):
    # common colour factor f^{abc}: (-,+,+,+)
    a=-v2(model,k+l,r,v3vec(k,l,-k-l,u,z),v)
    b= v2(model,k,r+l,u,v3vec(r,l,-r-l,v,z))
    c=contact(model,k,r,l,u,v,z)
    d= v2(model,k+r,l,v3vec(k,r,-k-r,u,v),z)
    return a,b,c,d

def assert0(a,label):
    a=S.expand(a)
    if a!=0: raise AssertionError((label,a))

def ward_checks():
    k,r,l=[S.Matrix(S.symbols(f'{v}0:4')) for v in ('k','r','l')]
    dk,dr,dt=map(sq,(k+l,r+l,k+r))
    count=0
    for m in ('H','A'):
        # Since v,z are arbitrary basis vectors, this is the full rank-two identity.
        for v,z in it.product(B,repeat=2):
            # k-contracted: r-line graph vanishes exactly by V2 transversality.
            a,b,c,d=numerators(m,k,r,l,k,v,z)
            assert0(b,('k contracted, r graph',m,v,z))
            rhs1=v2(m,k+l,r,pi(l,z),v)
            rhs2=-v2(m,k+r,l,pi(r,v),z)
            assert0(dt*(a-rhs1)+dk*(c*dt+d-rhs2),('Ward k',m,v,z))
            # r-contracted: k-line graph vanishes exactly.
            a,b,c,d=numerators(m,k,r,l,v,r,z)
            assert0(a,('r contracted, k graph',m,v,z))
            rhs1=-v2(m,k,r+l,v,pi(l,z))
            rhs2=v2(m,k+r,l,pi(k,v),z)
            assert0(dt*(b-rhs1)+dr*(c*dt+d-rhs2),('Ward r',m,v,z))
            count+=4
        for z in B:
            a,b,c,d=numerators(m,k,r,l,k,r,z)
            for label,w in [('k',a),('r',b),('contact+tip',c*dt+d)]:
                assert0(w,('double Ward',m,label,z)); count+=1
        # Negative control: remove the contact. The double-longitudinal
        # term is then nonzero, rather than an identity of each diagram.
        z=B[2];a,b,c,d=numerators(m,k,r,l,k,r,z)
        assert S.expand(d)!=0, ('missing contact not detected',m)
    return count

def leading_checks():
    # Generic interior fractions and arbitrary scaled soft momentum, no sampling.
    x,y,lp,lm,tx,ty,ux,uy=S.symbols('x y lp lm tx ty ux uy',nonzero=True)
    t,a,b=S.symbols('t a b')
    l=lp*p+lm*n+ux*e1+uy*e2
    k=x*p; r=y*n
    k_full=k+t*(tx*e1+ty*e2)+t**2*a*n
    r_full=r+t*(ux*e1+uy*e2)+t**2*b*p
    assert0(S.expand(sq(k_full+t*l)).coeff(t,1)-2*dot(k,l),'k denominator')
    assert0(S.expand(sq(r_full+t*l)).coeff(t,1)-2*dot(r,l),'r denominator')
    count=2
    for m in ('H','A'):
        for u,v,z in it.product(B[2:],B[2:],B):
            # For physical transverse u,v, the order-lambda^0 numerators
            # of the two external emissions are pure eikonal. At this
            # order V2 can use unshifted momenta; contact is order 0.
            a,b,_,_=numerators(m,k,r,S.zeros(4,1),u,v,z)
            assert0(a-2*dot(k,z)*v2(m,k,r,u,v),('TT k',m,u,v,z))
            assert0(b+2*dot(r,z)*v2(m,k,r,u,v),('TT r',m,u,v,z))
            count+=2
    return count

def splitting_checks():
    t=S.symbols('t'); x,a,b,tx,ty,hx,hy=S.symbols('x a b tx ty hx hy',nonzero=True)
    e=hx*e1+hy*e2
    k=x*p+t*(tx*e1+ty*e2)+t**2*(a*p+b*n); kb=p-k
    # J for two outgoing daughter lines, both indices contravariant.
    J=e*(p+k).T+dot(kb-k,e)*G-(p+kb)*e.T
    assert0((n.T*G*J*G*n)[0], 'double-longitudinal splitting')
    # Clear denominators. Their leading term is x(1-x), nonzero in domain.
    L=dot(n,k)*S.eye(4)-k*(n.T*G)
    R=dot(n,kb)*S.eye(4)-kb*(n.T*G)
    N=(L*J*R.T).applyfunc(S.expand)
    count=1
    for i,j in it.product(range(4),repeat=2):
        assert0(N[i,j].coeff(t,0),('splitting leading',i,j)); count+=1
        if i<2 or j<2:
            assert0(N[i,j].coeff(t,1),('splitting non-TT',i,j)); count+=1
    assert any(S.expand(N[i,j].coeff(t,1))!=0 for i,j in it.product((2,3),repeat=2))
    # Negative control: unprojected splitting contains unsuppressed terms.
    assert J.subs(t,0)!=S.zeros(4,4)
    return count

# Parent emission and same-jet reabsorption, the routing where k+ell is
# near its DPS shell while k is off shell by O(lambda). No fitted inputs.
def parent_bad_routing_checks():
    t=S.symbols('t')
    x,lp,lm,lx,ly,kx,ky,hx,hy=S.symbols('x lp lm lx ly kx ky hx hy')
    ap,am,bp,bm,ux,uy,vx,vy,up,vp=S.symbols('ap am bp bm ux uy vx vy up vp')
    e=hx*e1+hy*e2
    l=t*(lp*p+lm*n+lx*e1+ly*e2)
    kd=x*p+t*(kx*e1+ky*e2); kb=p-kd; k=kd-l; P=p-l
    # Leading external currents transverse to the beam (may contain p).
    # Arbitrary O(lambda) longitudinal corrections allowed.
    u=up*p+ux*e1+uy*e2+t*am*n
    v=vp*p+vx*e1+vy*e2+t*bm*n
    nz=[(i,j,G[i,j]) for i,j in it.product(range(4),repeat=2) if G[i,j]]
    def trunc_vec(w):
        return w.applyfunc(lambda z:S.expand(z).coeff(t,0)+t*S.expand(z).coeff(t,1))
    def parent_numer(u,v):
        numer=0
        for i,j,g in nz:
            # Vertices ordered cyclically. The metric inverse equals G.
            par=trunc_vec(v3vec(p,-l,-P,e,B[i]))
            split=trunc_vec(v3vec(-kb,P,-k,v,par))
            attach=trunc_vec(v3vec(-kd,k,l,u,split))
            numer+=g*dot(attach,B[j])
        return S.expand(numer)
    numer=parent_numer(u,v)
    for order in (0,1): assert0(numer.coeff(t,order),('parent gluon same jet',order))
    # The four-gluon contact at the splitting has no momentum. Test each
    # colour-stripped metric structure, separately; only one triple vertex.
    for j in range(3):
        numer=0
        for i,h,g in nz:
            # four-leg tensor contracted with parent e, kb v, soft B[i], k free
            if j==0: T=dot(e,B[i])*v-dot(v,B[i])*e
            elif j==1: T=dot(e,v)*B[i]-dot(v,B[i])*e
            else: T=dot(e,v)*B[i]-dot(e,B[i])*v
            numer+=g*dot(v3vec(-kd,k,l,u,T),B[h])
        assert0(numer.subs(t,0),('four-gluon contact same jet',j))
    # Quark splitting and parent-gluon attachment. 4D matrix check of
    # gamma algebra (power-counting proof uses only the d-dimensional Clifford algebra).
    from sympy.physics.matrices import mgamma
    gam=[mgamma(i) for i in range(4)]
    slash_basis=[gam[0]-gam[3],(gam[0]+gam[3])/2,-gam[1],-gam[2]]
    def sl(a): return sum((a[i]*slash_basis[i] for i in range(4)),S.zeros(4))
    mat=S.zeros(4)
    for i,j,g in nz:
        par=trunc_vec(v3vec(p,-l,-P,e,B[i]))
        mat+=g*sl(kb)*sl(par)*sl(k)*sl(B[j])*sl(kd)
    mat=mat.applyfunc(S.expand)
    for order in (0,1):
        for ij in it.product(range(4),repeat=2): assert0(mat[ij].coeff(t,order),('parent quark same jet',ij,order))
    # Negative control: replacing a physical hard current by a leading
    # conjugate-direction current need not preserve the O(lambda^2) bound.
    assert any(parent_numer(a,b).coeff(t,1)!=0 for a,b in ((n,e1),(e1,n),(n,n)))
    return 2+3+32

if __name__=='__main__':
    print('Ward polynomial identities:',ward_checks(),flush=True)
    print('TT leading eikonal numerator identities:',leading_checks(),flush=True)
    print('Splitting projection identities:',splitting_checks(),flush=True)
    print('Parent-emission same-jet identities:',parent_bad_routing_checks(),flush=True)
    print('PASS (including missing-contact, unprojected-splitting and conjugate-current negative controls)')
