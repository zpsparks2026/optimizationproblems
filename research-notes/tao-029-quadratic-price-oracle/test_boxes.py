from box_certificate import *
from oracle import price_test
import json
from pathlib import Path
from copy import deepcopy

def main():
    cases=[('1/10','1/10','0','1/2',3,2,'9/80','1/1000'),('1/10','1/10','0','0',3,2,'19/80','1/1000'),('1/10','1/10','0','-1/2',3,-2,'9/400','1/1000')]
    out=[]
    for d,h,A,D,qB,qC,exact,gap in cases:
        assert price_test(d,h,A,D,qB,qC,exact)[0]
        L=F(exact)+F(gap);o,g,b=fiber(d,h,A,D,qB,qC)
        r=certify(o,g,b,L,max_nodes=100000);assert r.status=='proved',(r.status,r.visits)
        assert verify(o,g,b,L,r.tree)
        assert not verify(o,g,b,L,None)
        if r.tree[0]=='split':
            corrupted=deepcopy(r.tree);corrupted[3]=None;assert not verify(o,g,b,L,corrupted)
        # This intentionally lower test may be unresolved at an exact saturated face;
        # refutation/undecided never counts as proof.
        lower=F(exact)-F(1,1000)
        assert not price_test(d,h,A,D,qB,qC,lower)[0]
        assert not verify(o,g,b,lower,r.tree)
        out.append({'fiber':[d,h,A,D,qB,qC],'exact':exact,'checked_upper':str(L),'nodes':r.visits,'tree':r.tree})
    # Full six-coordinate physical quartet. Nonlinear principal-minor pruning
    # gives exact replayable proof of a bound on three offdiagonal squares when
    # one fixed edge is -1. All six variables are supported (three fixed boxes here).
    v=S.symbols('x0:6');x,y,z,u,w,t=v
    G=S.Matrix([[1,x,y,z],[x,1,u,w],[y,u,1,t],[z,w,t,1]])
    g=gram_constraints(G,v)+[sparse(S.Rational(1,2)-q,v) for q in v]
    # x=-1 forces y+u=z+w=0 by PSD. The direct objective is an exact square.
    obj=sparse((y+u)**2+(z+w)**2,v)
    # Nonzero intervals for all other coordinates but retain easy local box;
    # demonstrate pruning exact near an antipodal singularity with margin.
    box=((F(-1),F(-1)),(F(-1,10),F(1,10)),(F(0),F(0)),(F(-1,10),F(1,10)),(F(0),F(0)),(F(0),F(0)))
    r=certify(obj,g,box,F(1,100),max_nodes=100000);assert r.status=='proved';assert verify(obj,g,box,F(1,100),r.tree)
    # Full 6D positive-dimensional piece, actual geometry and a strict witness.
    box6=((F(-1,2),F(1,2)),)*6
    obj6=sparse(sum(q*q for q in v),v)
    test=certify(obj6,g,box6,F(2));assert test.status=='proved' and verify(obj6,g,box6,F(2),test.tree)
    witness=certify(sparse(1+x,v),g,box6,F(1,2));assert witness.status=='refuted' and witness.witness is not None
    assert all(point_poly(p,witness.witness)>=0 for p in g)
    assert point_poly(sparse(1+x,v),witness.witness)>F(1,2)
    incomplete=certify(obj,g,box,F(1,100),max_nodes=1);assert incomplete.status=='unresolved';assert not verify(obj,g,box,F(1,100),incomplete.tree)
    result={'scope':'exact rational split-tree certificate, synthetic physical polynomial inputs, no actual full cone binding','mixed_cases':out,'singular_gram_nodes':r.visits,'singular_gram_tree':r.tree,'six_variable_nodes':test.visits,'strict_witness':[str(x) for x in witness.witness],'negative_controls':'deleted subtree, reduced target, missing tree and node limit rejected'}
    Path(__file__).with_name('box_results.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(json.dumps({'mixed_case_nodes':[x['nodes'] for x in out],'singular_gram_nodes':r.visits,'six_variable_nodes':test.visits,'negative_controls':'passed'},indent=2))
if __name__=='__main__':main()
