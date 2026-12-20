# Independent verifier: fixed partitions, Bernstein polynomial lower bounds,
# no imports or calls from check.py. Only standard-library rational arithmetic.
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb
import json

def convolution(a,b):
    p=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): p[i+j]+=x*y
    return p

def lower_bernstein(p):
    p=list(p)+[Q(0)]*(5-len(p))
    return min(sum(p[j]*Q(comb(i,j),comb(4,j)) for j in range(i+1)) for i in range(5))

def check(k,caps,top=None):
    # Reconstruct harmonic constants from normalized sphere moments.
    c=Q(3,k*(k+2)); d=Q(2,3*k); norm=c-d+Q(1,21)
    a=Q(5,12)*(Q(1,k)+Q(1,5-k)); z0=Q(18*k,5); R=Q(3,4)*18-Q(18**2,28)
    offset=ss=Q(0); counts=[0,0]; minima=[None,None]; subdivisions=512
    if top is not None:
        jmin=c*top**2-d*top+Q(1,21)
        assert 2*c*top>d and jmin>0
        assert Q(5,12)*(1-top**2/3)+Q(8,21)-jmin**2/norm<Q(7,10)
    for cap in caps:
        w=cap/subdivisions
        for i in range(subdivisions):
            l=offset+i*w; u=l+w
            hp=[Q(18,21)+c*(ss+(l-offset)**2)-d*l, (2*c*(l-offset)-d)*w, c*w*w]
            hu=max(hp[0],sum(hp))  # convex quadratic, max at an endpoint
            pp=[a*x for x in convolution([l-z0,w],[l-z0,w])]+[Q(0),Q(0)]
            pp[0]-=R
            if hu<=0:
                pp=[x+y/norm for x,y in zip(pp,convolution(hp,hp))]
            b=lower_bernstein(pp)
            if b>0: index=0; margin=b
            else:
                assert top is not None and hu<0, ('not excluded',k,i,str(l),str(b))
                B=-b; assert B<=Q(7,10)
                # Bilinear function reaches its extrema at the four corners.
                m=max(Q(18-z,2)+q*(Q(z,3)-Q(18-z,2)) for z,q in product((l,u),(top,Q(1))))
                A=Q(3,4)+Q(18,21)-Q(5,12)*m-hu*jmin/norm
                margin=A*A-Q(7,10)*B
                assert A>0 and margin>0, ('coupling failed',k,i,str(l),str(margin))
                index=1
            counts[index]+=1; minima[index]=margin if minima[index] is None else min(margin,minima[index])
        offset+=cap; ss+=cap**2
    return {'subdivisions':subdivisions,'scalar':counts[0],'coupled':counts[1],'minima':[str(x) if x is not None else None for x in minima]}

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def solve(a,b):
    m=[list(row)+[v] for row,v in zip(a,b)]
    for i in range(3):
        r=next((r for r in range(i,3) if m[r][i]),None)
        if r is None:return None
        m[i],m[r]=m[r],m[i]; d=m[i][i];m[i]=[x/d for x in m[i]]
        for j in range(3):
            if i!=j:
                d=m[j][i];m[j]=[x-d*y for x,y in zip(m[j],m[i])]
    return [row[-1] for row in m]

def main():
    thresholds=(Q(47,500),Q(667,2000),Q(139,250),Q(19,25))
    out={'rank_caps':{str(k):check(k,[t]*18) for k,t in enumerate(thresholds,1)}}
    t=Q(64,125);q=Q(47,50)
    out['second_rank3']={'small':check(3,[q]+[t]*17),'large':check(3,[Q(1)]+[t]*17,q)}
    # Reconstruct rational vectors from independent stereographic parameters.
    rows=[]
    for u,v,s in [(-91,13,1),(72,28,1),(-5,6,-1),(-23,78,1),(0,-37,1)]:
        u,v=Q(u,100),Q(v,100);d=1+u*u+v*v;rows.append([s*2*u/d,s*2*v/d,s*(1-u*u-v*v)/d])
    assert all(dot(r,r)==1 for r in rows)
    assert all(dot(r,s)<=Q(1,2) for r,s in combinations(rows,2))
    vertices=[]
    for rows3 in combinations(rows,3):
        for b in product([Q(-1,2),Q(1,2)],repeat=3):
            y=solve(rows3,b)
            if y is not None and all(abs(dot(r,y))<=Q(1,2) for r in rows): vertices.append(dot(y,y))
    assert len(vertices)==16 and max(vertices)<thresholds[2]
    out['polar']={'vertices':len(vertices),'max_sq':str(max(vertices))}
    # A concrete scalar negative control, not a code or failure of theorem.
    t=Q(557,1000);z=16*t;h=Q(6,7)+Q(16,5)*t*t-Q(2,9)*z
    v=Q(25,72)*(z-Q(54,5))**2+h*h/Q(8,315)-Q(27,14)
    assert h<0 and v<0
    out['negative_control']=str(v)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
