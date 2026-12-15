#!/usr/bin/env python3
"""Source-matched row interface audit. No third-party row table/source is bundled.
Usage: python3 concrete_trace_interface.py record_poly.cpp rows.txt
Requires Python 3 and g++ (C++17). Does not run the coefficient DP.
"""
from hashlib import sha1, sha256
from itertools import product
from pathlib import Path
import json, re, subprocess, sys, tempfile


def gitblob(data):
    return sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()


def must_replace(s, old, new):
    if s.count(old)!=1: raise ValueError(('source extraction changed',old,s.count(old)))
    return s.replace(old,new)


def oracle(r,j,s,t):
    # Independent bit decoding by binary string, explicit score lookup table.
    # Tuple: (in,out,score1,score2,marked-count,scalar exponent,blocker).
    b=tuple(map(int, f'{r:08b}'[::-1]))
    if (j==14 and b[2]!=s) or (j==27 and b[5]==t): return None
    raw=(b[0],b[1],b[4])
    # (A_in,A_out,A_score1,A_score2,B_score1,B_score2)
    scores={
        (0,0,0):(0,1,6,7,3,4),
        (0,0,1):(0,1,6,7,3,4),
        (0,1,0):(0,0,-8,6,6,-8),
        (0,1,1):(0,0,-8,0,0,-8),
        (1,0,0):(1,1,16,-6,-6,16),
        (1,0,1):(1,1,16,0,0,16),
        (1,1,0):(1,0,2,-1,3,4),
        (1,1,1):(1,0,2,-1,3,4),
    }
    a,c,g,h,u,v=scores[raw]
    # B exchanges the raw port bits, not the already-complemented states.
    portscore=(a,c,g,h) if j<14 else (b[1],1-b[0],u,v)
    slots=set((2,3,5,6,7)) - ({2} if j==14 else {5} if j==27 else set())
    return (*portscore,sum(b[k] for k in slots),int(b[4]==0),int(r==236))


def main():
    if not __debug__: raise SystemExit("Assertions must be enabled")
    if len(sys.argv)!=3: raise SystemExit(__doc__)
    raw=Path(sys.argv[1]).read_bytes(); rbytes=Path(sys.argv[2]).read_bytes()
    if gitblob(raw)!='7633a37e064e496e77acbdb9b708ebf5e649efc5': raise ValueError('source blob mismatch')
    if sha256(rbytes).hexdigest()!='57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65': raise ValueError('row digest mismatch')
    source=raw.decode('utf-8'); rows=list(map(int,rbytes.split()))
    assert len(rows)==len(set(rows))==27
    # Extract the exact original C++ source lines, not a hand-coded substitute.
    edge_decl=re.search(r'struct Edge \{[^\n]+\};\nint bit\([^\n]+\n',source).group()
    body=source.split('    vector<Edge> edges;\n',1)[1].split('    array<Map,2> next;',1)[0]
    body='    vector<Edge> edges;\n'+body
    pack=re.search(r'constexpr int B=192, W=2048, M=138, O=1024;',source).group()
    advance=re.search(r'int x=key/W-O\+e.g,y=key%W-O\+e.h;',source).group()
    enc=re.search(r'next\[e.b\]\[(\(x\+O\)\*W\+y\+O)\]',source).group(1)
    predicate=re.search(r'if\((key/W-O>=1\+root&&key%W-O>=2-root)\)',source).group(1)
    variants={'original':body,
        'wrong_inlet_bit':must_replace(body,'j==14&&bit(r,2)!=s','j==14&&bit(r,3)!=s'),
        'uncomplemented_outlet':must_replace(body,'j==27&&1-bit(r,5)!=t','j==27&&bit(r,5)!=t'),
        'wrong_B_ports':must_replace(body,'Edge{1-b,1-a,3*q,4*p','Edge{b,a,3*q,4*p'),
        'count_deleted_inlet':must_replace(body,'!(j==14&&k==2)&&!(j==27&&k==5)','!(j==27&&k==5)'),
        'wrong_scalar':must_replace(body,'h=1-bit(r,4)','h=bit(r,4)'),
        'wrong_blocker':body.replace('r==236','r==226'),
        'wrong_score':must_replace(body,'4*p-2*d,3*q-4*d','4*p+2*d,3*q-4*d')}
    pre='#include <iostream>\n#include <vector>\n#include <cstdlib>\nusing namespace std;\n'+edge_decl+pack+'\n'
    funcs=''
    for name,b in variants.items():
        funcs+=f'void {name}(int r0,int j,int s,int t){{vector<int> rows{{r0}};\n'+b+'''if(edges.empty()){cout<<"-\\n";return;}
        auto e=edges.front(); cout<<e.a<<' '<<e.b<<' '<<e.g<<' '<<e.h<<' '<<e.m<<' '<<e.k<<' '<<e.block<<'\\n';}\n'''
    main='int main(){int mode,r,j,s,t;while(cin>>mode>>r>>j>>s>>t){switch(mode){'
    for i,name in enumerate(variants): main+=f'case {i}: {name}(r,j,s,t);break;'
    # Execute the exact original score-key update and admission predicate as well.
    main+='''case 8:{int key=r,root=s;Edge e{0,0,j,t,0,0,false};'''+advance+'int newkey='+enc+';key=newkey;cout<<newkey<<\' \'<<('+predicate+')<<\'\\n\';break;}\n}}}\n'
    events=list(product(rows,range(28),range(2),range(2)))
    expected=[oracle(*e) for e in events]
    inputs=''.join(f'{i} {r} {j} {s} {t}\n' for i in range(len(variants)) for r,j,s,t in events)
    # score extremes by actual row events, summed separately at each physical row
    step_bounds=[]
    for j in range(28):
        z=[oracle(r,j,s,t) for r in rows for s,t in product(range(2),repeat=2)]
        z=[x for x in z if x is not None]
        step_bounds.append((max(abs(x[2]) for x in z),max(abs(x[3]) for x in z)))
    A=sum(x for x,y in step_bounds); C=sum(y for x,y in step_bounds)
    assert A<1024 and C<1024
    # All valid score pairs in the conservative rectangle; zero-step packed decoding
    # checks the exact source predicate at every pair including all threshold edges.
    key_controls=[(x,y,root,0,0) for x in range(-A,A+1) for y in range(-C,C+1) for root in range(2)]
    # Additionally test all actual step-score pairs at offsets near zero and score limits.
    delta=sorted(set((x[2],x[3]) for x in expected if x is not None))
    for x,y,root,(dx,dy) in product((-A, -1,0,1,A),(-C,-1,0,1,C),range(2),delta):
        key_controls.append((x,y,root,dx,dy))
    inputs+=''.join(f'8 {(x+1024)*2048+y+1024} {dx} {root} {dy}\n' for x,y,root,dx,dy in key_controls)
    with tempfile.TemporaryDirectory() as td:
        src=Path(td)/'adapter.cpp'; exe=Path(td)/'adapter'; src.write_text(pre+funcs+main)
        subprocess.run(['g++','-std=c++17','-O2','-Wall','-Wextra',str(src),'-o',str(exe)],check=True)
        out=subprocess.run([str(exe)],input=inputs,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(out)==len(variants)*len(events)+len(key_controls)
    mismatch={}
    for i,name in enumerate(variants):
        got=[None if x=='-' else tuple(map(int,x.split())) for x in out[i*len(events):(i+1)*len(events)]]
        bad=[k for k,(a,b) in enumerate(zip(got,expected)) if a!=b]
        mismatch[name]={'mismatches':len(bad),'first':None if not bad else {'event':events[bad[0]],'expected':expected[bad[0]],'actual':got[bad[0]]}}
        if name=='original': assert not bad,mismatch[name]
        else: assert bad,name
    for line,(x,y,root,dx,dy) in zip(out[len(variants)*len(events):],key_controls):
        xx,yy=x+dx,y+dy
        a,b=map(int,line.split())
        assert a==(xx+1024)*2048+yy+1024 and b==int(xx>=1+root and yy>=2-root)
    bound=54**28
    assert bound<2**192 and bound.bit_length()<=192
    results={'source_git_blob':gitblob(raw),'source_sha256':sha256(raw).hexdigest(),'rows_sha256':sha256(rbytes).hexdigest(),
       'events_checked':len(events),'admitted_row_events':sum(v is not None for v in expected),'rejected_row_events':sum(v is None for v in expected),
       'key_controls_checked':len(key_controls),'score_delta_types':len(delta),'cumulative_abs_score_bounds':[A,C],
       'coefficient_bound':str(bound),'coefficient_bound_bit_length':bound.bit_length(),'radix_bits':192,'maximum_marked_degree':28*5-2,
       'mutations':mismatch,'scope':'extracted actual C++ row builder and score-key/predicate logic only; full coefficient DP not rerun; no Lean/native receipt'}
    print(json.dumps(results,sort_keys=True,indent=2))
if __name__=='__main__':main()
