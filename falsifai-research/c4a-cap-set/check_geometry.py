"""Direct Appendix B geometry verification; input manually transcribed from published Table 4 and text.
No external ancillary archive, upstream script, or 512-cap file needed for geometry properties.
Run python3 check_geometry.py geometry_input.json. Source input not redistributed by this checker.
"""
import itertools, collections, json, hashlib, sys
from pathlib import Path
N=3**7
powers=[3**i for i in range(7)]
digits=[tuple((v//p)%3 for p in powers) for v in range(N)]
def third(a,b): return sum(((-x-y)%3)*p for x,y,p in zip(digits[a],digits[b],powers))
def require(cond,msg):
    if not cond: raise ValueError(msg)
def lines(A):
    return [(a,b,c) for a,b in itertools.combinations(sorted(A),2) if (c:=third(a,b))>b and c in A]
def isolated(A,L): return A-set(itertools.chain.from_iterable(L))
# Every unknown must have sign +1 or -1. Propagate exact parity constraints.
def color(A,L,anchors):
    require(set(anchors)<=A,'anchors outside alphabet')
    Z={a for a,v in anchors.items() if v==0}; nonz=A-Z
    adj={a:[] for a in nonz}; forced={a:v for a,v in anchors.items() if v!=0}
    def edge(a,b,p): adj[a].append((b,p));adj[b].append((a,p))
    for line in L:
        x=[a for a in line if a in nonz]
        if len(x)==0: continue
        require(len(x)!=1,'exactly one nonzero on a line')
        if len(x)==2: edge(*x,-1)
        if len(x)==3: edge(x[0],x[1],1);edge(x[1],x[2],1)
    out={a:0 for a in Z}; comps=0
    for start in sorted(nonz):
        if start in out: continue
        parity={start:1}; queue=[start]; comps+=1
        for a in queue:
            for b,p in adj[a]:
                val=parity[a]*p
                if b in parity: require(parity[b]==val,'inconsistent parity')
                else: parity[b]=val;queue.append(b)
        signs={forced[a]*p for a,p in parity.items() if a in forced}
        require(len(signs)<=1,'inconsistent anchors')
        root=next(iter(signs),1)
        out.update({a:root*p for a,p in parity.items()})
    require(set(out)==A,'incomplete coloring')
    require(all(out[a]==v for a,v in anchors.items()),'anchor mismatch')
    require(all(sum(out[a] for a in l)%3==0 for l in L),'not zero-sum preserving')
    return out,comps

def run(inp):
    rows=inp['T0_hex'];require(len(rows)==9 and all(len(r)==3 for r in rows),'mask shape')
    T=set()
    for j,row in enumerate(rows):
        for i,h in enumerate(row):
            val=int(h,16);require(0<=val<2**81,'mask overflow')
            T.update(243*j+81*i+k for k in range(81) if val>>k&1)
    E,C,Dp,Dm=map(lambda k:set(inp[k]),['E','C','Dplus','Dminus'])
    M=T|E|C|Dp|Dm
    require((len(T),len(E),len(C),len(Dp),len(Dm),len(M))==(160,4,12,3,3,182),'marked geometry sizes or overlaps')
    U=set(range(N))-{third(a,b) for a in T for b in T}
    require(len(U)==200 and not M&U,'U size/disjoint')
    require(not ({third(a,b) for a in M for b in M}&U),'two marked one ordinary')
    UL,ML=lines(U),lines(M);UI=isolated(U,UL);UA=U-UI
    require((len(UL),len(UI),len(UA),len(ML))==(80,64,136,336),'line/isolated counts')
    degree=collections.Counter(itertools.chain.from_iterable(UL));UZ=set(inp['U_zero'])
    require(UZ=={a for a in UA if degree[a]==10},'ordinary zero centers')
    uc,ucomps=color(UA,UL,{a:0 for a in UZ})
    require(collections.Counter(uc.values())=={-1:64,0:8,1:64},'ordinary fibers')
    require(all(set(uc[a] for a in l)=={-1,0,1} for l in UL),'ordinary rainbow')
    mc,mcomps=color(M,ML,{**{a:0 for a in E|C},**{a:1 for a in Dp},**{a:-1 for a in Dm}})
    require(collections.Counter(mc.values())=={-1:83,0:16,1:83},'marked fibers')
    mf={s:{a for a in M if mc[a]==s} for s in [-1,0,1]}
    require(mf[0]==E|C,'marked zero pool')
    li={s:lines(A) for s,A in mf.items()}
    require([len(li[s]) for s in [-1,0,1]]==[35,8,35],'marked internal lines')
    require(len(ML)-sum(map(len,li.values()))==258,'marked rainbow count')
    require(isolated(mf[0],li[0])==E,'E isolated')
    proj=lambda a:(digits[a][1]+digits[a][6])%3
    require(collections.Counter(map(proj,C))=={0:4,1:4,2:4},'zero projection counts')
    require(all(set(map(proj,l))=={0,1,2} for l in li[0]),'zero projection rainbow')
    nested={}
    for s,key in [(1,'M_second_plus'),(-1,'M_second_minus')]:
        A=mf[s];L=li[s];I=isolated(A,L);J=A-I
        require((len(I),len(J))==(24,59),'83 isolation')
        col,comps=color(J,L,dict(zip(inp[key],[-1,0,1])))
        require(collections.Counter(col.values())=={-1:29,0:1,1:29},'second-level fiber sizes')
        ss={}
        for a in [-1,1]:
            F={p for p in J if col[p]==a};FL=lines(F);FI=isolated(F,FL);active=F-FI
            deg=collections.Counter(itertools.chain.from_iterable(FL));center=[p for p in active if deg[p]==11]
            require((len(FL),len(FI),len(active),len(center))==(11,6,23,1),'star geometry')
            require(all(deg[p]==1 for p in active if p!=center[0]),'star disjoint spokes')
            require(all(center[0] in l for l in FL),'star common center')
            ss[str(a)]={'star_lines':len(FL),'isolated':len(FI),'center':center[0]}
        nested[str(s)]={'isolated':len(I),'active':len(J),'components':comps,'stars':ss}
    return {'T0':len(T),'M':len(M),'U':len(U),'U_lines':len(UL),'M_lines':len(ML),'U_isolated':len(UI),'ordinary_components':ucomps,'marked_components':mcomps,'nested':nested,'pair_checks_with_repetition':len(M)**2,'source_geometry_pass':True}
if __name__=='__main__':
    raw=Path(sys.argv[1]).read_bytes(); inp=json.loads(raw); out=run(inp)
    out['input_sha256']=hashlib.sha256(raw).hexdigest()
    # Deliberately change source facts; both controls must fail.
    import copy
    controls=[]
    for name,change in [('seed bit',lambda d:d['T0_hex'][0].__setitem__(0,hex(int(d['T0_hex'][0][0],16)^1))),('wrong second-level center',lambda d:d['M_second_plus'].__setitem__(1,d['M_second_plus'][0]))]:
        bad=copy.deepcopy(inp);change(bad)
        try: run(bad)
        except ValueError as e: controls.append({'mutation':name,'rejected':True,'reason':str(e)})
        else: raise ValueError('negative control unexpectedly passed: '+name)
    out['controls']=controls
    print(json.dumps(out,indent=2,sort_keys=True))
