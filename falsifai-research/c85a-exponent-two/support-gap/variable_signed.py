from fractions import Fraction as Q
from collections import defaultdict, deque
from itertools import combinations
import json

counts = dict(variable_stars=0, variable_diagonal_checks=0,
              reciprocal_cancellations=0, depth_formula_checks=0,
              threshold_negative_controls=0, signed_moment_checks=0,
              reversible_pair_checks=0, small_pruning_replays=0)

# Independently evaluate the normalized differential recurrence using a rational
# star diagonally similar to the symmetric star in the positive-product case.
for m in range(2, 13):
    d = m+1
    for sigma in (-1, 1):
        for t in (Q(-1,4), Q(0), Q(1,4)):
            a = [Q(0)] + [Q(sigma*j*j, m*m+1) for j in range(1,d)]
            alpha = [Q(0)] + [Q(sigma*(j+1),m+1) for j in range(1,d)]
            alpha[0] = -sum(alpha[1:])
            mat = lambda: [[Q(0) for j in range(d)] for i in range(d)]
            B = mat()
            for j in range(1,d):
                B[0][j] = Q(1)
                B[j][0] = alpha[j]*(a[j]-a[0])
            G = [mat()]
            for j in range(d): G[0][j][j] = Q(1)
            lam = [a]
            for k in range(1,5):
                BG = [[sum(B[i][l]*G[k-1][l][j] for l in range(d))
                       for j in range(d)] for i in range(d)]
                lam.append([BG[j][j] for j in range(d)])
                if k == 4: break
                V = mat()
                for i in range(d):
                    for j in range(d):
                        if i == j: continue
                        z = BG[i][j]-sum(G[k-r][i][j]*lam[r][j] for r in range(1,k))
                        if k >= 3: z -= t*(k-2)*G[k-2][i][j]
                        V[i][j] = z/(a[j]-a[i])
                G.append(V)
            S = sum(alpha[j]/(a[j]-a[0]) for j in range(1,d))
            assert lam[2] == alpha
            assert lam[4][0] == -(alpha[0]+t)*S
            for j in range(1,d):
                want = alpha[j]*sum(alpha[i]/(a[j]-a[i]) for i in range(1,d) if i != j) + alpha[j]*(alpha[0]-t)/(a[j]-a[0])
                assert lam[4][j] == want
                counts['variable_diagonal_checks'] += 1
            assert sum(lam[4][1:]) == (alpha[0]-t)*S
            counts['reciprocal_cancellations'] += 1
            counts['variable_stars'] += 1

# Exact descendant-average formula, two-step upper recurrence, and strict
# subthreshold contradiction for constant quadratic flow (D=1).
for m in range(2,101):
    M = Q(m,m-1)
    for tau in (Q(0),Q(1,8),Q(1,4)):
        b = M*M*(m*m*(1-tau)-(1+tau))/(m*m+m)
        assert b == M*(1-tau*Q(m*m+1,m*m-1))
        assert b >= 1-tau
        for L0 in (Q(1), M, Q(3)):
            L = L0
            for k in range(12):
                assert L/m**k == M+(L0-M)/m**k
                L += m**(k+1)
                counts['depth_formula_checks'] += 1
        # For a strict subthreshold residual, the normalized two-step upper
        # estimate drops below the constant-flow Jensen lower bound.
        e = Q(99,100)*b
        f = 2*M*M
        R = (1+tau)/(1-tau)/m**2
        for _ in range(20): f = R*f+e*(1+Q(1,m))/(1-tau)
        assert f < M*M
        counts['threshold_negative_controls'] += 1

# Signed-product t=0 local moment identity; no real-order hypothesis on the center.
for n in range(3,13):
    for m in range(2,min(n-1,5)+1):
        for a in range(n):
            for leaves in combinations([j for j in range(n) if j != a],m):
                W = sum(Q(1,b-a) for b in leaves)
                w = [sum(Q(1,b-c) for c in leaves if c!=b)/m-Q(1,b-a) for b in leaves]
                assert sum(w) == -W
                assert sum(b*z for b,z in zip(leaves,w)) == -a*W-Q(m+1,2)
                counts['signed_moment_checks'] += 2
# Reversible pair identity holds for arbitrary distinct rational labels.
for n in range(2,40):
    for a,b in combinations(range(n),2):
        assert Q(a,b-a)+Q(b,a-b) == -1
        counts['reversible_pair_checks'] += 1

# Exact finite-alphabet viability for m=2, t=0, equal-flow signed stars.
# State=(center a, unordered child labels b,c). A state survives precisely when
# both required child (label,W) keys have at least one surviving realizing state.
def prune(n, slow=False):
    states=[]; bykey=defaultdict(list); need=[]; reverse=defaultdict(list)
    for a in range(n):
        for b,c in combinations([x for x in range(n) if x!=a],2):
            w=Q(1,b-a)+Q(1,c-a)
            i=len(states); states.append((a,b,c,w)); bykey[a,w].append(i)
            ns=((b,Q(1,2*(b-c))-Q(1,b-a)),(c,Q(1,2*(c-b))-Q(1,c-a)))
            need.append(ns)
            for k in ns: reverse[k].append(i)
    cnt={k:len(v) for k,v in bykey.items()}; alive=[True]*len(states)
    queue=deque(i for i,ns in enumerate(need) if any(k not in cnt for k in ns)); initial=len(queue)
    while queue:
        i=queue.popleft()
        if not alive[i]: continue
        alive[i]=False; a,b,c,w=states[i]; k=(a,w); cnt[k]-=1
        if cnt[k]==0: queue.extend(reverse[k])
    survivors={i for i,v in enumerate(alive) if v}
    if slow:
        live=set(range(len(states)))
        while True:
            keys={(states[i][0],states[i][3]) for i in live}
            new={i for i in live if all(k in keys for k in need[i])}
            if new==live:break
            live=new
        assert live==survivors
        counts['small_pruning_replays'] += 1
    return dict(labels=n,states=len(states),initial_rejected=initial,survivors=len(survivors))

res=[prune(n, n<=12) for n in [3,4,5,6,7,8,10,12,16,20,24,32,40,50]]
assert all(r['survivors']==0 for r in res)
print(json.dumps(dict(counts=counts,grid=res,total_grid_states=sum(r['states'] for r in res)), indent=2))
