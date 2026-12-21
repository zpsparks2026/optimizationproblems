from fractions import Fraction as F
from pathlib import Path
import hashlib,json,sys
# Input: MINIMAL_RESULT.json from the pinned 9b837d51061a206499d54a03601d4f97a90e2040 replay.
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='16ae40d44384a9592c946d87e4c2c83a705e1e67343b0cb66aeccf4887f11274'
r=json.loads(raw)
margin=F(r['margin'])
b=96;atom=F(31,2**50);tail=F(257,2**b);eps=tail/atom;loss=32*eps
assert eps<F(1,2) and margin-loss>F(14,10**7)
print(json.dumps({'b':b,'minimum_atom':str(atom),'bad_event_upper':str(tail),'relative_loss':str(eps),'log_rate_loss_upper':str(loss),'remaining_margin_lower':str(margin-loss),'remaining_margin_approx':float(margin-loss),'strict_check':'remaining > 14/10^7'},indent=2))
