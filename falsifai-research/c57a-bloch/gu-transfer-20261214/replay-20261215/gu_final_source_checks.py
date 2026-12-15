"""Supplemental analytic-constant checks, source audit 2026-12-15."""
from pathlib import Path
import hashlib
p=Path(__file__).with_name('gu_bloch_iv_replay.py')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='724112d6a57181517ab7de57c62bb34edaf0e34cdfc8aa971f9677c91b499b66'
exec(p.read_text().split('# Logarithmic area')[0])
# All constants used in the source's derivation, not merely final endpoint.
assert R(0)<m0<R(1)
assert A<R('0.471861653452681784874468793612')
assert 1/(2*tanh(de/2))<R('2.2')
assert R(0)<alpha<vs[0]<vs[1]<pi/2
assert R(0)<gamma<alpha and R(0)<R('0.56375')<rm<sigma
assert 1-3*rm**2>0 and 13-15*rm**2>0
assert R('0.75')<aa<R('0.7501') and R('0.5')<bb<R('0.501') and aa-bb/2>0
for u,v in zip(us,vs):
 assert 5*ell+u>R('7.8') and 11*ell/2-u>R('7.8')
 assert R('0.64')/(1-(R('0.64')*exp(-R('7.8')))**2)<R('0.65')
 assert 2*cos(v)/cos(alpha)/(1-exp(-2*R('7.8')))<R('1.1')
 assert 3*kappa>tan(v)
# Absolute truncation error per panel, source 64th-degree log polynomial.
err=2*((R(2)**-63/65)*(2+R(2)**-63)+4*R(2)**-63)
assert err<R('1e-16') and 6*48*8*err/(2*pi)<R('1e-12')
# Exact spectrum of determinant-one symmetric deformation matrix.
trace=d+(1+t*t)/d; N=(trace+sqrt(trace**2-4))/2
assert 1<N<R('1.008')
print('PASS: signs, both omitted-chain cutoffs, logarithm and derivative tails, panel error budget, spectrum')
