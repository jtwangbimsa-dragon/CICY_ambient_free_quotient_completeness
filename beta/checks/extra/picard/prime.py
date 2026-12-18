"""Iterate a stabilizer chain for the extended-class test."""
from itertools import product

def permutations(G):
    # The stabilizer chain stores one transversal for each orbit at each level.
    I=tuple(range(len(G['pool'])))
    pos=0
    levels=[]
    for i,orbit in G['chain']:
        nxt=pos+len(orbit)-1
        options=[I]+G['gens'][pos:nxt]
        assert [h[G['base'][i]] for h in options]==orbit
        pos=nxt
        if len(options)>1:levels.append(options)
    assert pos==len(G['gens'])
    for ops in product(*levels):
        g=I
        for h in ops:g=tuple(g[j] for j in h)
        yield g

