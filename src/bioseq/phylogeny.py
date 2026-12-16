"""Educational UPGMA clustering of aligned sequences."""
from itertools import combinations

def upgma(sequences: dict[str,str]) -> str:
    """Return Newick with p-distance and average linkage; assumes equal rates."""
    if not sequences: raise ValueError("At least one sequence required")
    labels=list(sequences)
    if any(not label or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-' for c in label) for label in labels):
        raise ValueError("Use simple unique labels")
    seqs=[''.join(s.split()).upper() for s in sequences.values()]
    if not seqs[0] or len({len(s) for s in seqs})!=1 or any(set(s)-set('ACGT') for s in seqs):
        raise ValueError("Use equal-length aligned ACGT sequences without gaps")
    nodes={i:(labels[i],1,0.0) for i in range(len(labels))}
    distances={ (i,j):sum(a!=b for a,b in zip(seqs[i],seqs[j]))/len(seqs[i]) for i,j in combinations(nodes,2)}
    next_id=len(nodes)
    while len(nodes)>1:
        i,j=min(distances,key=lambda k:(distances[k],k))
        a,na,ha=nodes[i]; b,nb,hb=nodes[j]
        h=distances[i,j]/2
        others=[k for k in nodes if k not in (i,j)]
        updates={tuple(sorted((k,next_id))):(na*distances[tuple(sorted((i,k)))]+nb*distances[tuple(sorted((j,k)))])/(na+nb) for k in others}
        distances={k:v for k,v in distances.items() if i not in k and j not in k}
        distances.update(updates)
        del nodes[i]; del nodes[j]
        nodes[next_id]=(f"({a}:{max(0,h-ha):.6f},{b}:{max(0,h-hb):.6f})",na+nb,h)
        next_id+=1
    return next(iter(nodes.values()))[0]+";"
