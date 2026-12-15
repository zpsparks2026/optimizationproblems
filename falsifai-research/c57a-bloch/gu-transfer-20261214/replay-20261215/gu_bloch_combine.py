"""Combine the eight interval receipts from gu_bloch_vertex_iv.py."""
from pathlib import Path
from mpmath import iv
from decimal import Decimal
import json,hashlib
iv.dps=45; R=iv.mpf
source=Path(__file__).with_name('gu_bloch_iv_replay.py').read_bytes()
assert hashlib.sha256(source).hexdigest()=='724112d6a57181517ab7de57c62bb34edaf0e34cdfc8aa971f9677c91b499b66'
exec(source.decode().split('# Logarithmic area')[0])
W=R(['0.50074522355746631819034158021178147296801440','0.50074522355746631819034158021178147296802078'])
# mpmath printed decimal endpoints may be rounded to nearest. Add +/- 1e-45
# before reimport, sufficient for every subunit interval displayed here.
from decimal import localcontext
pad=R(['-1e-45','1e-45'])
def parse(s):return R(s[1:-1].split(', '))+pad
records=[]
for path in ['gu_vertex_group1.log','gu_vertex_group2.log']:
    records += [json.loads(l) for l in Path(__file__).with_name(path).read_text().splitlines() if l.startswith('{')]
assert len(records)==8 and {r['vertex'] for r in records}=={'P','Q','E5','E7','E9','E11','Q5','Q7'}
X0=sum(parse(r['X']) for r in records); E0=sum(parse(r['E']) for r in records)
assert X0>R('0.21767') and R('0.086738')<E0<R('0.086739')
radius=R('0.56375'); eg=R('1e-6')*radius*sqrt(R(21)); es=R('0.000161')
err_x=(sqrt(W)*2+eg)*eg+es*(sqrt(W)+eg)**2/2
err_b=(1/d+t*bb/2)*(es*(sqrt(W)+eg)+eg)+t*(aa-bb/2)*eg
assert err_x<R('0.00006') and err_b<R('0.00014')
assert not X0>R('0.218') and not E0>R('0.08674')
assert A<R('0.471861654')
Xlower=X0-R('0.00006'); Eterm=(E0-2*R('0.00014')*sqrt(E0))/R('1.008')
coef=R('0.7501')*W-Xlower/2-Eterm
logk=-6*t*R('0.00045706')/d+t*t*coef
B=A*exp(logk)
assert B<R('0.47185675')
print(json.dumps({k:str(v) for k,v in locals().copy().items() if k in ['X0','E0','err_x','err_b','Xlower','Eterm','coef','logk','B']},indent=2))
print('PASS: all eight vertex arithmetic classes; original Gu coarse bound verified by alternate interval backend. No analytic-source or native closure asserted.')
