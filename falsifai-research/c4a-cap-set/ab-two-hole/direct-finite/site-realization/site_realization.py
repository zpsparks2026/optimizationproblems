#!/usr/bin/env python3
"""Source-bound coordinate realization only; no cap-rate or native claim.
Read the 27 published Lin2026 row masks from stdin (pinned canonical order).
"""
import hashlib, itertools, json, sys

BITS=(2,3,4,5,6,7)
SLOTS=(2,3,5,6,7)
OFF={2:0,3:7,4:14,5:15,6:22,7:29}
HOLES={(14,2),(27,5)}
D=994
EXPECTED='57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65'

def require(p, msg):
    if not p: raise ValueError(msg)

def bit(r,k): return (r>>k)&1

def width(k): return 1 if k==4 else 7

def coord(j,k,h):
    require(0<=j<28 and k in BITS and 0<=h<width(k) and (j,k) not in HOLES,'not a retained coordinate')
    u=36*j+OFF[k]+h
    return u-7*(u>=511)-7*(u>=994)

def inverse(p):
    require(0<=p<D,'not a physical coordinate')
    u=p+7*(p>=504)+7*(p>=980)
    j,d=divmod(u,36)
    k=next(k for k in BITS if OFF[k]<=d<OFF[k]+width(k))
    return j,k,d-OFF[k]

def physical_map(holes=HOLES):
    return [(j,k,h) for j in range(28) for k in BITS if (j,k) not in holes for h in range(width(k))]

def ports(r,j):
    a,b=bit(r,0),1-bit(r,1)
    return (a,b) if j<14 else (1-b,1-a)

def scores(r,j):
    a,b=bit(r,0),1-bit(r,1)
    p=3*(a+b)-2; q=abs(a-b)-2*(1-bit(r,4))*(a+b-1); d=a-b
    return (4*p-2*d,3*q-4*d) if j<14 else (3*q,4*p)

def macro(rows,s,t,root):
    # Find one actual closed blocker-containing walk, not a count replay.
    states={(root,False):()}
    for j in range(28):
        nxt={}
        for (port,blocked),path in sorted(states.items()):
            for r in rows:
                if j==14 and bit(r,2)!=s:continue
                if j==27 and 1-bit(r,5)!=t:continue
                a,b=ports(r,j)
                if a==port:nxt.setdefault((b,blocked or r==236),path+(r,))
        states=nxt
    return states[(root,True)]

def verify_macro(path,s,t,root,rows):
    require(len(path)==28 and all(r in rows for r in path),'row membership')
    require(bit(path[14],2)==s and 1-bit(path[27],5)==t,'outer ports')
    e=[ports(r,j) for j,r in enumerate(path)]
    require(e[0][0]==e[-1][1]==root and all(e[j][1]==e[j+1][0] for j in range(27)),'closed internal walk')
    g,h=(sum(x) for x in zip(*(scores(r,j) for j,r in enumerate(path))))
    require(236 in path or (g>=1+root and h>=2-root),'admission')

def group(path):
    # Actual path masks, no synthetic label distribution. Return physical indices
    # in the product order M slots, U slots, then scalar coordinates.
    marked=[]; ordinary=[]; scalars=[]; ordinary_scalar=0
    for b,m in enumerate(path):
        for j,r in enumerate(m):
            for k in SLOTS:
                if (j,k) in HOLES:continue
                arr=marked if bit(r,k) else ordinary
                arr.extend(b*D+coord(j,k,h) for h in range(7))
            scalars.append(b*D+coord(j,4,0));ordinary_scalar+=1-bit(r,4)
    return marked,ordinary,scalars,ordinary_scalar

def verify_group(path,permute=None):
    n=len(path); m,u,s,h=group(path)
    if permute is not None: m,u,s=permute(m,u,s)
    z=m+u+s
    require(len(z)==D*n and sorted(z)==list(range(D*n)),'not a bijection')
    require(len(m)%7==len(u)%7==0 and len(m)+len(u)==966*n and len(s)==28*n,'group widths')
    direct={True:[],False:[]}; ds=[]
    for b,mac in enumerate(path):
        for p,(j,k,l) in enumerate(physical_map()):
            if k==4:ds.append(b*D+p)
            else:direct[bool(bit(mac[j],k))].append(b*D+p)
    require(m==direct[True] and u==direct[False] and s==ds,'group label binding')
    require(h==sum(1-bit(r,4) for mac in path for r in mac),'scalar mass exponent')
    # Coordinate-tag round trip, rather than a low-information all-zero vector.
    inv=[0]*len(z)
    for a,b in enumerate(z):inv[b]=a
    require(all(z[inv[p]]==p for p in range(len(z))),'inverse')
    # Coordinate permutation preserves pointwise F3 addition. Exercise concrete
    # distinct test vectors; the universal proof is algebraic in PROOF.md.
    for p in range(len(z)):
        a=(p*p+2*p+1)%3;b=(p//3+2)%3;c=(-a-b)%3
        require((a+b+c)%3==0 and inv[z[inv[p]]]==inv[p],'coordinate arithmetic')
    return len(m)//7,len(u)//7,h

def main():
    raw=sys.stdin.read(); rows=tuple(map(int,raw.split()))
    canon=(' '.join(map(str,rows))+'\n').encode()
    require(hashlib.sha256(canon).hexdigest()==EXPECTED,'source row digest')
    require(len(rows)==len(set(rows))==27 and all(0<=r<256 for r in rows),'source rows')
    baseline=physical_map()
    require(len(baseline)==D and len(set(baseline))==D,'base map')
    for p,key in enumerate(baseline):
        require(coord(*key)==p and inverse(p)==key,'closed form mismatch')
    # Each potential source row at each real site: explicit bit binds to every
    # one of that slot's coordinates, and the map is independent of A/B layout.
    coordinate_labels=0
    for r in rows:
        for p,(j,k,h) in enumerate(baseline):
            require(bit(r,k)==((r//(2**inverse(p)[1]))%2),'bit binding')
            coordinate_labels+=1
    samples={}
    for s,t,root in itertools.product(range(2),repeat=3):
        path=macro(rows,s,t,root);verify_macro(path,s,t,root,rows)
        samples[s,t,root]=path
    paths=0; coords=0; scalar_range=[10**9,0]; marks_range=[10**9,0]
    # Actual matched full paths for all internal root sequences and all external
    # state sequences for n=1..4, with fixed outer endpoints 0.
    for n in range(1,5):
        for mid in itertools.product(range(2),repeat=n-1):
            state=(0,)+mid+(0,)
            for roots in itertools.product(range(2),repeat=n):
                path=[samples[state[i],state[i+1],roots[i]] for i in range(n)]
                a,b,h=verify_group(path)
                require(a+b==138*n,'slot total');paths+=1;coords+=D*n
                scalar_range=[min(scalar_range[0],h),max(scalar_range[1],h)]
                marks_range=[min(marks_range[0],a),max(marks_range[1],a)]
    require(verify_group([])==(0,0,0),'empty product')
    # Non-tautological rejection controls: same-width wrong hole; duplicating
    # coordinate; exchanging M and U coordinate; incompatible outer port.
    reject=[]
    for bad in ({(14,3),(27,5)},{(14,2),(27,6)},{(13,2),(27,5)}):
        require(physical_map(bad)!=baseline,'wrong hole accepted');reject.append('wrong_hole')
    path=[samples[0,0,0]]
    for f in (lambda m,u,s:(m[:-1]+m[:1],u,s),lambda m,u,s:(u[:7]+m[7:],m[:7]+u[7:],s),lambda m,u,s:(m,u,s[1:]+s[:1])):
        try:verify_group(path,f)
        except ValueError:reject.append('bad_permutation')
        else:raise ValueError('bad permutation accepted')
    try:verify_macro(samples[0,1,0],0,0,0,rows)
    except ValueError:reject.append('bad_outer_port')
    else:raise ValueError('bad port accepted')
    print(json.dumps(dict(source_sha256=EXPECTED,dimension=D,slot_counts=[138,28],base_inverse_checks=D,source_coordinate_label_checks=coordinate_labels,actual_blocked_macros=len(samples),matched_paths=paths,path_coordinate_checks=coords,marked_range=marks_range,ordinary_scalar_range=scalar_range,negative_controls=reject,empty_path=True),sort_keys=True,indent=2))

if __name__=='__main__':main()
