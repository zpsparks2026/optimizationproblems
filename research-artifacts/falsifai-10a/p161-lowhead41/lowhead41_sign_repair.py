"""Correct j=0 signed raw profile parity, preserving square-invariant prior cells.
Uses immutable prior arrays. Does not change the original source or production state.
"""
from lowhead41_resume import *
import inspect
src=inspect.getsource(cell)
old='k=np.argmax(b>0,axis=1);assert np.all(b[np.arange(len(b)),k]>0)'
new=old+'\n   odd=np.sum(b%2,axis=1)+1-2*(b[np.arange(len(b)),k]%2)'
assert src.count(old)==1
exec(src.replace(old,new).replace('def cell(', 'def corrected_cell(',1))
q,p,d=load();parts=allparts();old=json.loads(Path('j41_00.json').read_text());rows=[];changed_sign_profiles=0
for s,l,h in old['cells']:
 for b,m in parts[s]:
  k=next(i for i,x in enumerate(b) if x)
  if b[k]%2==0:changed_sign_profiles+=1
 v,w=corrected_cell(0,parts[s],q,p,d);assert v.l==l and v.h==h,(s,v.bounds(),l,h)
 rows.append([s,*v.bounds()])
assert len(rows)==21 and changed_sign_profiles>0
out={'status':'repaired signed raw parity; all previously recorded squared cells bit-identical','j':0,'changed_raw_sign_profiles':changed_sign_profiles,'identical_squared_cells':len(rows),'original_j0_sha256':sha('j41_00.json'),'array_sha256':sha(ARRAY)}
put_json('sign_repair_result.json',out);print(json.dumps(out,indent=2))
