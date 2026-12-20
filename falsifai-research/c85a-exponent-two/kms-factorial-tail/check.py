from fractions import Fraction as Q
from math import factorial

counts = dict(gibbs=0, recurrence=0, envelope=0, paths=0, tail=0, negative=0)
# Truncated ladder: D e_i = e_(i-1), X e_i=(i+1)e_(i+1),
# out-of-range terms zero. E = -N P_(N-1). State weights t^(-i).
for N in range(2,19):
    for t in (Q(1,3),Q(1,2),Q(2,3),Q(3,4)):
        w=[t**(-i) for i in range(N)]; z=sum(w); w=[x/z for x in w]
        def phi(word):
            s=Q(0)
            for i in range(N):
                k=i; c=1
                for a in reversed(word):
                    if a=='D': k-=1
                    elif a=='X': c*=k+1; k+=1
                    else: c*=(-N if k==N-1 else 0)
                    if not 0<=k<N: c=0; break
                if k==i: s+=w[i]*c
            return s
        for m in range(1,N+3):
            F=phi('X'*m+'D'*m); F0=phi('X'*(m-1)+'D'*(m-1))
            assert phi('D'+'X'*m+'D'*(m-1))==t*F
            counts['gibbs']+=1
            de=sum(phi('X'*j+'E'+'X'*(m-1-j)+'D'*(m-1)) for j in range(m))
            assert (t-1)*F==m*F0+de
            a=(-1)**m*(1-t)**m*F/factorial(m)
            a0=(-1)**(m-1)*(1-t)**(m-1)*F0/factorial(m-1)
            assert a-a0==(-1)**(m+1)*(1-t)**(m-1)*de/factorial(m)
            counts['recurrence']+=2
            x=(1-t)*(N-1)
            assert abs(a)<=x**m/factorial(m)
            assert abs(a-a0)<=N*x**(m-1)/factorial(m-1)
            counts['envelope']+=2
            if m==1:
                assert (1-t)*F!=m*F0+de # wrong sign
                counts['negative']+=1
# A path with one n->1 corner and 2j ordinary letters can close
# only if 2j>=n-1, since each ordinary step gains at most one.
for n in range(3,151):
    for j in range(n):
        if j<n//2:
            assert 2*j<n-1
            counts['paths']+=1
    assert 2*(n//2)>=n-1
    counts['paths']+=1
# Exact finite tail bracket: sum through L and geometric upper bound.
for p in range(1,21):
    for q in range(1,9):
        x=Q(p,q)
        for h in (0,1,2,4,8,16):
            L=max(h,int(x)+3)
            S=sum((x**j/factorial(j) for j in range(h,L+1)),Q(0))
            nextterm=x**(L+1)/factorial(L+1)
            U=S+nextterm/(1-x/Q(L+2))
            longer=S+sum((x**j/factorial(j) for j in range(L+1,L+9)),Q(0))
            assert S<longer<U
            assert longer>S+nextterm # first omitted term alone is not an upper bound
            counts['tail']+=1; counts['negative']+=1
print(counts)
