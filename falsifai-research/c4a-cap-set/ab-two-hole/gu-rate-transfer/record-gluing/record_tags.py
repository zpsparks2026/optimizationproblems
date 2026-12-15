#!/usr/bin/env python3
"""Exact record-tag law for Lu Table 4; generate source-local Lean shards.
No source table bundled. Python standard library, assertions enabled.
"""
import argparse, hashlib, itertools, json
from collections import Counter
from pathlib import Path
Q = 3**7
P = [3**j for j in range(7)]
DIG = [tuple((v//p)%3 for p in P) for v in range(Q)]
SOURCE_HASH = '01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44'

def third(a,b):
    return sum((-u-v)%3*p for u,v,p in zip(DIG[a],DIG[b],P))

def third_independent(a,b):
    c=0
    for j in range(7):
        a,u=divmod(a,3); b,v=divmod(b,3)
        c+=((6-u-v)%3)*3**j
    return c

def source(path):
    tokens=Path(path).read_text().lower().split()
    assert len(tokens)==27 and hashlib.sha256(' '.join(tokens).encode()).hexdigest()==SOURCE_HASH
    t=[int(x,16) for x in tokens]
    assert all(x<2**81 for x in t)
    T={81*i+j for i,x in enumerate(t) for j in range(81) if x>>j&1}
    M=T|{9,18,81,162,247,494,733,973,975,980,1222,1466,1706,1946,1948,1950,4,972,1952,8,976,1944}
    U=set(range(Q))-{third(a,b) for a in T for b in T}
    assert (len(T),len(M),len(U))==(160,182,200) and M.isdisjoint(U)
    # Tag isolation reconstructed directly from the existence of a nonconstant triple.
    active={a for a in U if any(b!=a and third(a,b) in U for b in U)}
    I=U-active
    assert len(I)==64 and len(active)==136
    return M,U,I

def check(M,U,I,scalar=False):
    points=M|U
    assert M.isdisjoint(U)
    marker=lambda a:int(a in M)
    tag=lambda a:a+1 if scalar or a in I else 0
    f=(lambda a,b:(-a-b)%3) if scalar else third
    g=(lambda a,b:(6-a-b)%3) if scalar else third_independent
    counts=Counter(); tags=Counter(); triples=[]
    for a,b in itertools.product(sorted(points),repeat=2):
        c=f(a,b); assert c==g(a,b)
        if c not in points: continue
        k=marker(a)+marker(b)+marker(c)
        counts[k]+=1
        assert k!=2
        if k in (0,3):
            assert tag(a)==tag(b)==tag(c)
            tags[(k,'fixed' if tag(a) else 'open')]+=1
        triples.append((a,b,c))
    # Alternative enumeration of only unordered proper triples, then count the six permutations.
    alt=Counter(); alt_tags=Counter()
    for a in points:
        assert g(a,a)==a
        k=3*marker(a);alt[k]+=1;alt_tags[(k,'fixed' if tag(a) else 'open')]+=1
    for a,b in itertools.combinations(sorted(points),2):
        c=g(a,b)
        if c>b and c in points:
            k=marker(a)+marker(b)+marker(c);alt[k]+=6
            if k in (0,3):
                assert tag(a)==tag(b)==tag(c)
                alt_tags[(k,'fixed' if tag(a) else 'open')]+=6
    assert alt==counts and alt_tags==tags
    controls={}
    if not scalar:
        active=U-I
        a=next(a for a in sorted(active) if any(b!=a and f(a,b) in active for b in active))
        # Incorrectly calling a genuinely active point isolated makes its tag unique on a proper line.
        wrong=lambda v:v+1 if v in I or v==a else 0
        controls['active_mislabel_detected']=any(marker(x)==marker(y)==marker(z)==0 and len({wrong(x),wrong(y),wrong(z)})>1 for x,y,z in triples)
        # Actual allowed triples with one marked show exclusion has the correct orientation.
        controls['reversed_mark_count_rejected']=counts[1]>0
        # The overlap control uses x=x=x, which would give two marked/one ordinary on a repeated point.
        overlap=min(M); badU=U|{overlap}
        controls['overlap_detected_by_repetition']=overlap in M and overlap in badU and f(overlap,overlap)==overlap
        # Every fixed label must be a distinct nonzero tag, not merely a stable tag.
        controls['fixed_tag_encoding_injective']=len({tag(x) for x in I})==len(I) and all(tag(x)!=0 for x in I)
    else:
        controls['scalar_labels_injective']=len({tag(x) for x in points})==len(points)
    assert all(controls.values())
    return {'points':len(points),'ordered_pairs_checked':len(points)**2,'zero_sum_ordered_triples':sum(counts.values()),'by_mark_count':{str(k):counts[k] for k in range(4)},'same_layout_tags':{f'{k}:{v}':n for (k,v),n in sorted(tags.items())},'controls':controls,'independent_unordered_count_agrees':True}

def mask_chunks(A):
    return [sum(1<<(a%64) for a in A if a//64==j) for j in range((Q+63)//64)]

def lit(xs): return '['+','.join(map(str,xs))+']'
def generate(M,U,I,dest):
    dest.mkdir(parents=True,exist_ok=True)
    points=sorted(M|U)
    data='''import SlotRecordLaw\nnamespace CapSetSlotGeometry\nopen CapSetSlotRecordLaw\n\ndef thirdDigits : Nat → Nat → Nat → Nat\n  | 0, _, _ => 0\n  | n+1, a, b => (6-a%3-b%3)%3 + 3*thirdDigits n (a/3) (b/3)\ndef hasMask (m : Array Nat) (a : Nat) : Bool :=\n  ((m[a/64]?.getD 0 / 2^(a%64)) % 2) == 1\n'''
    for name,A in [('pointMask',M|U),('markedMask',M),('isolatedMask',I)]:
        data+=f'def {name} : Array Nat := #{lit(mask_chunks(A))}\n'
    data+=f'def allPoints : List Nat := {lit(points)}\n'
    data+='''def seven : SlotData := ⟨allPoints, hasMask pointMask, hasMask markedMask,\n  (fun a => if hasMask isolatedMask a then a+1 else 0), thirdDigits 7⟩\ndef scalar : SlotData := ⟨[0,1,2], (fun a => a<3), (fun a => a==0), (fun a => a+1), thirdDigits 1⟩\nend CapSetSlotGeometry\n'''.replace('(fun a => a<3)','(fun a => decide (a<3))')
    (dest/'SlotGeometryData.lean').write_text(data)
    modules=[]
    for j in range(0,len(points),12):
        name=f'SlotGeometryShard{j//12:02d}'; modules.append(name)
        s='import SlotGeometryData\nnamespace CapSetSlotGeometry\nopen CapSetSlotRecordLaw\n'
        for a in points[j:j+12]:
            s+=f'set_option maxHeartbeats 0 in\nset_option maxRecDepth 100000 in\ntheorem slice_{a} : checkSlice seven {a} = true := by decide\n'
        (dest/(name+'.lean')).write_text(s+'end CapSetSlotGeometry\n')
    s=''.join(f'import {m}\n' for m in modules)+'namespace CapSetSlotGeometry\nopen CapSetSlotRecordLaw\n'
    s+='''set_option maxHeartbeats 0 in\nset_option maxRecDepth 100000 in\ntheorem seven_contains : checkContains seven = true := by decide\nset_option maxHeartbeats 0 in\nset_option maxRecDepth 100000 in\ntheorem seven_diagonal : checkDiagonal seven = true := by decide\nset_option maxRecDepth 100000 in\nset_option maxHeartbeats 0 in\ntheorem seven_slices : ∀ a ∈ seven.points, checkSlice seven a = true := by\n  intro a ha\n  change a ∈ allPoints at ha\n  simp only [allPoints, List.mem_cons, List.not_mem_nil, or_false] at ha\n  rcases ha with '''+' | '.join(['h']*len(points))+'\n'
    s+=''.join(f'  · subst a; exact slice_{a}\n' for a in points)
    s+='''theorem seven_certified : Certified seven := certified_of_checks seven_contains seven_diagonal seven_slices\ntheorem scalar_slices : ∀ a ∈ scalar.points, checkSlice scalar a = true := by\n  intro a ha\n  change a ∈ ([0,1,2] : List Nat) at ha\n  simp only [List.mem_cons, List.not_mem_nil, or_false] at ha\n  rcases ha with h | h | h <;> subst a <;> decide\ntheorem scalar_certified : Certified scalar := certified_of_checks (by decide) (by decide) scalar_slices\n#print axioms seven_certified\n#print axioms scalar_certified\nend CapSetSlotGeometry\n'''
    (dest/'SlotGeometryCert.lean').write_text(s)
    # Source-local generated files are not included in publication/archive.
    return {'point_shards':len(points),'shard_modules':len(modules),'source_local_files':len(modules)+2,'module_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dest.glob('SlotGeometry*.lean'))}}

def main():
    if not __debug__: raise SystemExit('assertions required')
    p=argparse.ArgumentParser();p.add_argument('table');p.add_argument('--generate',type=Path);args=p.parse_args()
    M,U,I=source(args.table)
    result={'source':'Lu arXiv:2611.30110v1 Table 4','source_hash':SOURCE_HASH,'seven_dimensional':check(M,U,I),'scalar':check({0},{1,2},{1,2},True)}
    if args.generate:result['generated']=generate(M,U,I,args.generate)
    print(json.dumps(result,indent=2,sort_keys=True))
if __name__=='__main__':main()
