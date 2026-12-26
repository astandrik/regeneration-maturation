"""Exact support functions for systems of integer differences.

An arc (i,j,c) is x[j] <= x[i]+c. Bounds are an explicit input. The
propagation step is an equivalence, not a relaxation. Variable thresholds
above tightened lower bounds are binary. No floating point or external solver.
"""
from collections import deque
from dataclasses import dataclass
from itertools import accumulate
import sys

class Empty(Exception):
    """Incompatible integer constraints."""

class Network:
    def __init__(self, n):
        self.edges = [[] for _ in range(n)]
        self.data = []

    def arc(self, i, j, capacity):
        if not (i != j and isinstance(capacity, int) and capacity >= 0):
            raise ValueError('bad capacity or loop')
        self.edges[i].append(len(self.data))
        self.edges[j].append(len(self.data)+1)
        self.data.extend([[j,capacity],[i,0]])

    def maxflow(self, root, end, upper):
        adj, edges = self.edges, self.data
        size = len(adj)
        total = 0
        if size+512 > sys.getrecursionlimit():
            sys.setrecursionlimit(size+512)
        while True:
            d = [-1]*size
            d[root] = 0
            fringe = deque([root])
            while fringe:
                v = fringe.popleft()
                for e in adj[v]:
                    w,cap = edges[e]
                    if cap > 0 and d[w] < 0:
                        d[w] = d[v]+1
                        fringe.append(w)
            if d[end] < 0:
                side = {k for k,x in enumerate(d) if x >= 0}
                break
            pos = [0]*size
            def send(v, amount):
                if v == end: return amount
                while pos[v] < len(adj[v]):
                    e = adj[v][pos[v]]
                    w,cap = edges[e]
                    if cap > 0 and d[w] == d[v]+1:
                        z = send(w,min(amount,cap))
                        if z:
                            edges[e][1] -= z
                            edges[e^1][1] += z
                            return z
                    pos[v] += 1
                return 0
            while True:
                z = send(root, upper)
                if not z: break
                total += z
        # Separate balance and cut checks in original, non-residual capacities.
        bal = [0]*size
        cut = 0
        for j in range(0,len(edges),2):
            b,res = edges[j]
            a,f = edges[j+1]
            assert f >= 0 and res >= 0
            bal[a] += f
            bal[b] -= f
            if a in side and b not in side: cut += res+f
        assert total == cut == bal[root] == -bal[end]
        assert not any(bal[i] for i in range(size) if i not in (root,end))
        return total,side

@dataclass
class Optimum:
    value: int
    x: list
    flow: int

class Potentials:
    def __init__(self):
        self.raw = []
        self.arcs = []
        self.labels = []
        self.tight = False

    def node(self, label, lo, hi):
        assert not self.tight and type(lo) is type(hi) is int
        if lo>hi: raise Empty(label)
        self.labels.append(label)
        self.raw.append((lo,hi))
        return len(self.raw)-1

    def arc(self,i,j,c=0):
        assert not self.tight and type(c) is int
        if i==j:
            if c<0: raise Empty(self.labels[i])
        else: self.arcs.append((i,j,c))

    def bound(self,i,lo,hi):
        assert not self.tight
        a,b=self.raw[i]
        if max(a,lo)>min(b,hi):raise Empty(self.labels[i])
        self.raw[i]=(max(a,lo),min(b,hi))

    def pair(self,i,j,lo,hi):
        self.arc(i,j,hi)
        self.arc(j,i,-lo)

    def tighten(self):
        """Prove feasibility and coordinates of the least and greatest potentials."""
        if self.tight: return
        L = [a for a,b in self.raw]
        U = [b for a,b in self.raw]
        adj = [[] for _ in L]
        for i,j,c in self.arcs:
            adj[i].append((j,c,1))
            adj[j].append((i,c,-1))
        q = deque(range(len(L)))
        inside = [True]*len(L)
        while q:
            i = q.popleft()
            inside[i] = False
            for j,c,k in adj[i]:
                if k==1 and U[i]+c < U[j]:
                    U[j] = U[i]+c
                elif k==-1 and L[i]-c > L[j]:
                    L[j] = L[i]-c
                else:
                    continue
                if L[j] > U[j]: raise Empty((self.labels[j],L[j],U[j]))
                if not inside[j]:
                    q.append(j)
                    inside[j] = True
        self.check(L)
        self.check(U)
        self.L,self.U=L,U
        # The index for threshold j of variable i is off[i]+j.
        sizes=[b-a for a,b in zip(L,U)]
        starts=list(accumulate([0]+sizes))
        self.nthresholds=starts[-1]
        self.off=[starts[i]-L[i]-1 for i in range(len(L))]
        implications=set()
        for i,(a,b) in enumerate(zip(L,U)):
            k=self.off[i]
            implications.update((k+j,k+j-1)for j in range(a+2,b+1))
        for i,j,c in self.arcs:
            for v in range(max(L[j]+1,L[i]+c+1),U[j]+1):
                assert L[i] < v-c <= U[i]
                implications.add((self.off[j]+v,self.off[i]+v-c))
        self.requires=sorted(implications)
        self.tight=True

    def check(self,x):
        assert len(x)==len(self.raw)
        assert all(type(v) is int and a<=v<=b for v,(a,b) in zip(x,self.raw))
        assert all(x[j]<=x[i]+c for i,j,c in self.arcs)

    def maximize(self,w,constant=0,certificate=None):
        self.tighten()
        assert len(w)==len(self.L) and all(type(v) is int for v in w)
        assert type(constant) is int
        pos = sum(max(0,z)*(b-a)for a,b,z in zip(self.L,self.U,w))
        base = constant+sum(a*z for a,z in zip(self.L,w))
        s = self.nthresholds
        t = s+1
        g = Network(t+1)
        for i,(a,b,z) in enumerate(zip(self.L,self.U,w)):
            if z:
                for k in range(a+1,b+1):
                    v=self.off[i]+k
                    if z>0:g.arc(s,v,z)
                    else:g.arc(v,t,-z)
        for v,u in self.requires:g.arc(v,u,pos+1)
        flow,side=g.maxflow(s,t,pos+1)
        assert all(u in side or v not in side for v,u in self.requires)
        x=[a+sum(self.off[i]+k in side for k in range(a+1,b+1))
           for i,(a,b)in enumerate(zip(self.L,self.U))]
        self.check(x)
        val=constant+sum(a*z for a,z in zip(x,w))
        assert val==base+pos-flow
        if certificate is not None:
            certificate.update(base=base,positive=pos,flow_value=flow,
                 selected=sorted(side-{s}),vertices=t+1,arcs=len(g.data)//2,
                 flows=[[j//2,g.data[j+1][1]]for j in range(0,len(g.data),2) if g.data[j+1][1]])
        return Optimum(val,x,flow)

