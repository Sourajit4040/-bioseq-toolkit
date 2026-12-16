"""Pairwise alignment with linear gap penalties."""
from dataclasses import dataclass

@dataclass(frozen=True)
class Alignment:
    first: str
    second: str
    score: int
    first_start: int
    second_start: int

def align(first: str, second: str, *, local: bool = False, match: int = 2, mismatch: int = -1, gap: int = -2) -> Alignment:
    """Needleman-Wunsch (global) or Smith-Waterman (local); deterministic ties."""
    a, b = first.upper(), second.upper()
    if '-' in a+b or gap >= 0 or match <= 0 or mismatch > 0:
        raise ValueError("Use ungapped sequences, positive match and negative gap scores")
    n, m = len(a), len(b)
    if (n+1)*(m+1) > 2_000_000:
        raise ValueError("Alignment exceeds educational implementation size limit")
    d = [[0]*(m+1) for _ in range(n+1)]
    t = [[0]*(m+1) for _ in range(n+1)]
    if not local:
        for i in range(1,n+1): d[i][0],t[i][0] = i*gap,2
        for j in range(1,m+1): d[0][j],t[0][j] = j*gap,3
    best = (0,0,0)
    for i in range(1,n+1):
        for j in range(1,m+1):
            options = (d[i-1][j-1]+(match if a[i-1]==b[j-1] else mismatch),d[i-1][j]+gap,d[i][j-1]+gap)
            v=max(options)
            if local and v<=0: continue
            d[i][j],t[i][j]=v,options.index(v)+1
            if v>best[0]: best=(v,i,j)
    score,i,j=best if local else (d[n][m],n,m)
    x,y=[],[]
    while (i or j) and t[i][j]:
        move=t[i][j]
        if move==1:
            x.append(a[i-1]); y.append(b[j-1]); i-=1; j-=1
        elif move==2:
            x.append(a[i-1]); y.append('-'); i-=1
        else:
            x.append('-'); y.append(b[j-1]); j-=1
    return Alignment(''.join(reversed(x)),''.join(reversed(y)),score,i,j)
