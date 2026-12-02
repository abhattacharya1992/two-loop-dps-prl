#!/usr/bin/env python3
"""Full symbolic interbeam Glauber numerators vs projected splitting currents.
All 4 x 4 cross-beam attachment classes (daughter, parent, contact), HH/AA,
four incoming polarisations; same-beam leading coefficients checked for
independence of unused longitudinal integration variable after rerouting.
The statement is about LP homogeneous numerators, not all region overlaps.
"""
import itertools as it, json, argparse, time
from collections import defaultdict,Counter
from verify_dimensional_soft import *

def T(v):return (Z,Z,*v[2:])
def tree(e,k,z):
    # z(1-z)/2 times the projected tree g->gg splitting tensor.
    # (coefficient, transverse rank-1 product or transverse metric)
    return [(z,e,k),(-z*(1-z)*dot(e,k),None,None),(1-z,k,e)]

def inner(a,b,bar=False,transpose=False):
    out=Z
    for c,u,v in a:
        for d,w,z in b:
            if transpose:w,z=z,w
            if u is None and w is None:term=2 if bar else D-2
            elif u is None:term=dot(w,z,bar=bar)
            elif w is None:term=dot(u,v,bar=bar)
            else:term=dot(u,w,bar=bar)*dot(v,z,bar=bar)
            out+=c*d*term
    return out

def tr(a):return sum(c*(2 if u is None else dot(u,v,bar=True)) for c,u,v in a)

def expected(g,model,src,dst,pol):
    mom=momenta(g,-g.s,0,(2,2,1))
    def rel(up,ub,z):
        a=T(mom[up]);b=T(mom[ub]);return add(mul(1-z,a),mul(-z,b))
    v1=tree(BAS[pol[0]],rel('kup','kbup',x),x)
    v2=tree(BAS[pol[1]],rel('rup','rbup',y),y)
    if 'a' in (src[0],dst[0]):return C.zero
    z1={'k':x,'kb':1-x,'leg1':O}[src];z2={'r':y,'rb':1-y,'leg2':O}[dst]
    # Hard factors x(1-x)y(1-y) exactly cancel denominators of S1 S2.
    # Two eikonal emissions contribute 4*z1*z2*(p.n).
    if model=='H':z=16*z1*z2*inner(v1,v2)
    else:z=16*z1*z2*(tr(v1)*tr(v2)-inner(v1,v2,bar=True,transpose=True))
    return g.colour({})*coeff(z,2)

def colour_audit(graphs):
    import networkx as nx
    counts=Counter()
    for g in graphs:
        g4=[i for i,(kind,_,_) in enumerate(g.vertices) if kind=='g4']
        for ch in it.product(range(3),repeat=len(g4)):
            choices=dict(zip(g4,ch));labels=[];ds=[]
            for i,(kind,slots,info) in enumerate(g.vertices):
                labs=['external' if l in ('P1','P2') else l for l,_ in slots]
                if kind in ('g3','eff3','EIK'):labels.append(labs)
                elif kind=='eff2':ds.append(labs)
                elif kind=='g4':
                    for a,b in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))][choices[i]]:labels.append([labs[a],labs[b],'internal_color'+str(i)])
            pp={k:k for k in it.chain.from_iterable(labels+ds)}
            def root(x):
                while pp[x]!=x:x=pp[x]
                return x
            for a,b in ds:pp[root(a)]=root(b)
            inc=defaultdict(list)
            for i,ls in enumerate(labels):
                for l in ls:inc[root(l)].append(i)
            assert len(labels)==4 and all(len(v)==2 for v in inc.values())
            G=nx.MultiGraph();G.add_nodes_from(range(4));G.add_edges_from(inc.values())
            if nx.number_of_selfloops(G):
                assert g.colour(choices)==0;counts['selfloop zero']+=1
            elif nx.is_connected(G):
                if len(set(frozenset(e) for e in G.edges()))==6:
                    assert abs(g.colour(choices))==6;counts['K4']+=1
                else:
                    assert abs(g.colour(choices))==12;counts['bubble']+=1
            else:raise AssertionError(('disconnected colour network',g.name,ch))
    return dict(counts)

def main(args):
    start=time.time();c=0;same=0
    b1=('k','kb','leg1','a1');b2=('r','rb','leg2','a2')
    graphs=[Graph(a,b) for a,b in it.product(b1,b2)]
    sg=[Graph(a,b) for beam in (b1,b2) for a,b in it.combinations(beam,2) if not (a.startswith(('leg','a')) and b.startswith(('leg','a')))]
    # a graph with both ends on the same splitting does not have this simple
    # construction. Same-line self energies are also outside these graphs.
    audit=colour_audit(graphs+sg)
    for m in args.model:
        for g in graphs:
            src,dst=g.src,g.dst
            for pol in it.product((2,3),repeat=2):
                num,dens=evaluate(g,m,-g.s,0,(2,2,1),pol)
                want=expected(g,m,src,dst,pol)
                if num!=want:raise AssertionError((m,g.name,pol,num-want,num,want))
                c+=1
            print('cross',m,src,dst,'passed',c,'seconds',round(time.time()-start,1),flush=True)
        for g in sg:
            src,dst=g.src,g.dst
            for pol in it.product((2,3),repeat=2):
                num,dens=evaluate(g,m,-g.s,0,(2,2,1),pol)
                # All leading denominators and numerator must be independent
                # of the longitudinal momentum conjugate to this beam's p.
                idx=9 if src in b2 else 8 # C variables: lp index 8; lm 9
                assert all(p.degree(idx)<=0 for p in [num,*dens] if p),(m,g.name,pol,num,dens)
                same+=1
            print('same',m,src,dst,'passed',same,'seconds',round(time.time()-start,1),flush=True)
    print(json.dumps({'cross_beam_checks':c,'same_beam_unused_longitudinal_checks':same,'colour_graphs':audit,'scope':'Glauber LP homogeneous numerator/denominator identities in d dimensions; not full integrated overlap matching'}),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--model',nargs='+',default=['H','A']);main(p.parse_args())
