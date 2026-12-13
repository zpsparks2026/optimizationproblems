#!/usr/bin/env python3
"""Exact integer certificate for Lu's r=7,w=15 pivot-window matching relaxation."""
from collections import deque, defaultdict
from itertools import combinations
from pathlib import Path
import base64, hashlib, json, struct, zlib
R,W,S=7,15,128
DEN=1<<S

def weights(k):
    mult=(1<<(R+1))-1
    for j in range(k): mult*= (1<<(R-j))-1
    for rows in combinations(range(1,W+1),k+1):
        u=sum(1<<(t-1) for t in rows)
        for i,t in enumerate(rows):
            e=S-(R-k)*W-sum(rows)+i-(R+1)
            assert e>=0
            yield (u^(1<<(t-1)),u),mult<<e

def scd(k):
    m={}
    for h in range(1<<W):
        if h.bit_count()!=k:continue
        stack=[]
        for j in range(W):
            if h>>j&1:
                if stack:stack.pop()
            else:stack.append(j)
        assert stack
        m[h]=h|(1<<stack[0])
    assert len(set(m.values()))==len(m)
    return m

def evaluate(k,prices,triangles):
    E=dict(weights(k));H={a:0 for a,b in E};U={b:0 for a,b in E}
    for b,v in prices.items():
        assert b in U and isinstance(v,int) and v>=0;U[b]=v
    P=defaultdict(int);mass=0;seen=set()
    for t,v in triangles:
        t=tuple(sorted(t));assert isinstance(v,int) and v>=0 and t not in seen;seen.add(t)
        assert len(t)==3 and len({a for a,b in t})==3 and len({b for a,b in t})==3
        assert all(e in E for e in t)
        for a,b in t:
            assert sum(1 for c,d in t if a!=c and c&b==c)==1
        mass+=v
        for e in t:P[e]+=v
    for (a,b),w in E.items():H[a]=max(H[a],w-U[b]-P[a,b])
    assert all(H[a]+U[b]+P[a,b]>=w for (a,b),w in E.items())
    return sum(H.values())+sum(U.values())+2*mass,len(E)

def exact_relaxed(k):
    E=dict(weights(k));M=scd(k);U={b:0 for a,b in E};adj={b:[] for b in U}
    for (a,b),w in E.items():adj[M[a]].append((b,w-E[a,M[a]]))
    q=deque(sorted(U));queued=set(q);steps=0
    while q:
        b=q.popleft();queued.remove(b);steps+=1;assert steps<1000000
        for v,d in adj[b]:
            z=U[b]+d
            if z>U[v]:
                U[v]=z
                if v not in queued:q.append(v);queued.add(v)
    val,n=evaluate(k,U,[])
    assert val==sum(E[a,b] for a,b in M.items())
    return val,n

def decode(cert):
    assert cert['grid_power']==23 and int(cert['denominator'])==DEN
    raw=zlib.decompress(base64.b64decode(cert['data'],validate=True))
    assert hashlib.sha256(raw).hexdigest()==cert['raw_sha256']
    nu,nt=struct.unpack_from('>HH',raw);assert nu==cert['upper_count'] and nt==cert['triangle_count']
    assert len(raw)==4+5*nu+7*nt
    unit=1<<(S-cert['grid_power']);pos=4;U={};T=[]
    for _ in range(nu):
        u=int.from_bytes(raw[pos:pos+2],'big');v=int.from_bytes(raw[pos+2:pos+5],'big');pos+=5
        assert u not in U and v>0;U[u]=v*unit
    for _ in range(nt):
        c=int.from_bytes(raw[pos:pos+2],'big');ijk=int.from_bytes(raw[pos+2:pos+4],'big');v=int.from_bytes(raw[pos+4:pos+7],'big');pos+=7
        i,j,k=ijk>>8,(ijk>>4)&15,ijk&15
        assert 0<=i<W and 0<=j<W and 0<=k<W and len({i,j,k})==3 and not c&((1<<i)|(1<<j)|(1<<k)) and v>0
        a,b,d=c|(1<<i),c|(1<<j),c|(1<<k)
        T.append((((a,a|b),(b,b|d),(d,d|a)),v*unit))
    return U,T

def main():
    cert=json.loads(Path(__file__).with_name('compact23.json').read_text());U,T=decode(cert)
    vals=[];n=0
    for k in range(8):
        value,rows=exact_relaxed(k);vals.append(value);n+=rows
    assert n==148620 and sum(vals)==117114398727290393675621794132745256960
    value,rows=evaluate(7,U,T);total=sum(vals[:-1])+value
    assert rows==51480 and value==int(cert['rank7_numerator']) and total==int(cert['total_numerator'])
    assert total*1000<322*DEN
    def reject(f):
        try:f()
        except (AssertionError,ValueError,KeyError):return
        raise AssertionError('negative control accepted')
    t,v=T[0]
    reject(lambda:evaluate(7,{0:1},[]))
    reject(lambda:evaluate(7,{next(iter(U)):-1},[]))
    reject(lambda:evaluate(7,U,[(t,-1)]))
    reject(lambda:evaluate(7,U,[(t,v),(t,v)]))
    reject(lambda:evaluate(7,U,[((t[0],t[0],t[2]),v)]))
    reject(lambda:evaluate(7,U,[(((0,1),t[1],t[2]),v)]))
    print('exact relaxed maximum:',sum(vals),'/',DEN)
    print('triangle-aware upper:',total,'/',DEN)
    print('PASS: 148620 rank-incidence inequalities, 51480 triangle-aware inequalities,',len(T),'valid triangles, 6 negative controls')
if __name__=='__main__':main()
