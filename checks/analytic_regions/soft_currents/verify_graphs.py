#!/usr/bin/env python3
"""Independent rooted multigraph enumeration for two-loop DPS-capable graphs.
No import of the original graph census. Pure gluon valences form a superset
of the allowed H/A and massless-quark Z graphs. This is a topology check, not
an exhaustive momentum-region or Landau-equation classification.
"""
from itertools import product, permutations, combinations_with_replacement
from collections import Counter
import networkx as nx

T=('p1','p2','H1','H2')
REQ={frozenset((a,b)) for a in T[:2] for b in T[2:]}

def canonical(G):
    other=[v for v in G if v not in T]
    seq=[]
    for extra in permutations(other):
        vs=T+extra
        seq.append(tuple(G.number_of_edges(a,b) for i,a in enumerate(vs) for b in vs[i:]))
    return (len(G), min(seq))

def all_adjacencies(ds):
    # Enumerate all symmetric nonnegative adjacency matrices with fixed
    # multigraph degrees (diagonal loop contributes two units).
    n=len(ds); rem=list(ds); edges=[]
    def row(i,j):
        if i==n:
            if not any(rem): yield list(edges)
            return
        if j==n:
            if rem[i]==0: yield from row(i+1,i+1)
            return
        maxq=rem[i]//2 if i==j else min(rem[i],rem[j])
        for q in range(maxq+1):
            rem[i]-=q;rem[j]-=q
            edges.extend([(i,j)]*q)
            yield from row(i,j+1)
            if q: del edges[-q:]
            rem[i]+=q;rem[j]+=q
    yield from row(0,0)

def rooted_box_minor(G):
    # Contract connected, pairwise disjoint branch sets, each containing
    # exactly one of the four terminal vertices. Spare vertices can be
    # absorbed into branch sets in a connected graph.
    rest=[v for v in G if v not in T]
    for a in product(T,repeat=len(rest)):
        label=dict(zip(T,T));label.update(zip(rest,a))
        if any(not nx.is_connected(G.subgraph([v for v in G if label[v]==b])) for b in T):continue
        seen={frozenset((label[u],label[v])) for u,v in G.edges() if label[u]!=label[v]}
        if REQ<=seen:return True
    return False

def inventory():
    graphs={}; allg={}; counts=Counter()
    for n in range(4,7):
        nodes=T+tuple('v'+str(i) for i in range(n-4))
        # One external line at each root. Incoming g3/g4 -> internal degree 2/3;
        # H2/H3/H4 -> 2/3/4; other QCD vertices -> 3/4.
        for ds in product((2,3),(2,3),(2,3,4),(2,3,4),*((3,4),)*(n-4)):
            if sum(ds)!=2*(n+1):continue
            for edges in all_adjacencies(ds):
                G=nx.MultiGraph();G.add_nodes_from(nodes);G.add_edges_from((nodes[i],nodes[j]) for i,j in edges)
                if not nx.is_connected(G):continue
                key=canonical(G)
                if key in allg:continue
                allg[key]=G
                if rooted_box_minor(G):graphs[key]=G;counts[n]+=1
    return allg,graphs,counts

BASE={'k':('p1','H1'),'kb':('p1','H2'),'r':('p2','H1'),'rb':('p2','H2')}
SITES=tuple(BASE)+('leg1','leg2','a1','a2','H1','H2')
TIP=[('T1','H1'),('T2','H2'),('T1','T2'),('T1','H2'),('H1','T2')]

def add_chord(a,b):
    # Reconstruct attachment topology from documented sites, independently
    # of the existing momentum-routing/graph implementation.
    G=nx.MultiGraph(); ends=[]
    sites=(a,b)
    leg={i:('a'+str(i) if 'leg'+str(i) in sites else 'p'+str(i)) for i in (1,2)}
    hard={i:('c'+str(i) if 'T'+str(i) in sites else 'H'+str(i)) for i in (1,2)}
    for i in (1,2):
        if leg[i]!='p'+str(i):G.add_edge('p'+str(i),leg[i])
        if hard[i]!='H'+str(i):G.add_edge(hard[i],'H'+str(i))
    for name,(u,v) in BASE.items():
        chain=[leg[int(u[1])]]+['cut'+str(i) for i,s in enumerate(sites) if s==name]+[hard[int(v[1])]]
        G.add_edges_from(zip(chain,chain[1:]))
    for i,s in enumerate(sites):
        if s in BASE:ends.append('cut'+str(i))
        elif s.startswith('leg'):ends.append('p'+s[-1])
        elif s.startswith('a'):ends.append(leg[int(s[-1])])
        elif s.startswith('H'):ends.append(hard[int(s[-1])])
        elif s.startswith('T'):ends.append('H'+s[-1])
        else:raise ValueError(s)
    G.add_edge(*ends)
    return G

def omitted_kind(G):
    # Any massless tadpole has a momentum-independent denominator and is
    # scaleless in dimensional regularisation (separate from UV/IR splits).
    if nx.number_of_selfloops(G):return 'massless tadpole'
    # External on-shell self-energy: the p_i root and one unmarked vertex
    # share two parallel lines; removing the bridge from this pair leaves
    # just the external momentum feeding the rest of the graph.
    for t in T[:2]:
        for u in G[t]:
            if u in T or G.number_of_edges(t,u)!=2 or G.degree(t)!=2:continue
            if G.degree(u)==3:return 'on-shell incoming self-energy'
    # A single adjoint line carrying all of a colour-singlet final-state
    # momentum cannot couple to a singlet subgraph (no invariant adjoint
    # vector). Check this graph-theoretic condition, not a graph name.
    for h in T[2:]:
        for u,v in list(nx.bridges(G)):
            C=G.copy();C.remove_edge(u,v)
            part=nx.node_connected_component(C,h)
            if part.intersection(T)=={h}:return 'one-coloured-line singlet bridge'
    return 'unexplained'

def main():
    allg,box,counts=inventory()
    raw=[(a,b) for a,b in combinations_with_replacement(SITES,2) if a!=b or a in BASE]+TIP
    gen={canonical(add_chord(a,b)) for a,b in raw}
    # Match the documented 54 entries, allowing isomorphic duplicates.
    assert len(raw)==54
    assert gen<=set(box),('inventory contains non-box class',gen-set(box))
    missed={key:G for key,G in box.items() if key not in gen}
    kind=Counter(omitted_kind(G) for G in missed.values())
    print('All connected distinct rooted multigraphs:',len(allg))
    print('Rooted box minor:',len(box),'by number of vertices:',dict(counts))
    print('Box-plus-chord input entries:',len(raw),'distinct rooted graphs:',len(gen))
    print('Omitted rooted classes:',len(missed),dict(kind))
    for key,G in missed.items():
        if omitted_kind(G)=='unexplained': print('UNEXPLAINED',sorted(G.edges()),'degrees',dict(G.degree()))
    assert not kind.get('unexplained'),kind
    # Negative control: remove a genuinely unique cross exchange.
    control=canonical(add_chord('k','rb'))
    assert control in gen and control in box and omitted_kind(box[control])=='unexplained'
    bad={key:G for key,G in box.items() if key not in gen-{control}}
    assert sum(omitted_kind(G)=='unexplained' for G in bad.values())==1
    print('PASS: all rooted classes covered apart from scaleless or colour-zero omissions; missing cross-exchange control detected')
    print('Scope: rooted K2,2 minor only, distinct external terminals, no species/colour/numerator/Landau completeness implied.')

if __name__=='__main__':main()
