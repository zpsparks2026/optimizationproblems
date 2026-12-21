from fractions import Fraction as F
from pathlib import Path
import json,sys
# Input: MINIMAL_RESULT.json from the pinned 9b837d51061a206499d54a03601d4f97a90e2040 replay.
r=json.loads(Path(sys.argv[1]).read_bytes())
margin=F(r['margin'])
assert margin==F(21955643569248140998695553365728726000708372885715667744383804372252017461278655163,15463785462029954335359911387367801723269870386703165162520576000000000000000000000000)
b=96;atom=F(31,2**50);tail=F(257,2**b);eps=tail/atom;loss=32*eps
assert eps<F(1,2) and margin-loss>F(14,10**7)
print(json.dumps({'b':b,'minimum_atom':str(atom),'bad_event_upper':str(tail),'relative_loss':str(eps),'log_rate_loss_upper':str(loss),'remaining_margin_lower':str(margin-loss),'remaining_margin_approx':float(margin-loss),'strict_check':'remaining > 14/10^7'},indent=2))
