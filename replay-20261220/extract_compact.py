import hashlib,json,sys
from pathlib import Path
A=Path(sys.argv[1]).read_bytes();B=Path(sys.argv[2]).read_bytes()
assert hashlib.sha256(A).hexdigest()=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f'
assert hashlib.sha256(B).hexdigest()=='7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17'
a,b=json.loads(A),json.loads(B)
s=json.dumps({'stars':a['stars'],'extras':b['extra_base'],'layouts':b['jB']},separators=(',',':')).encode()
assert hashlib.sha256(s).hexdigest()=='c15f1a40ec55469bc6a6cd5b1d83f5ed02ba1a6cc88cc3c6d8fa115b13a29500'
Path(sys.argv[3]).write_bytes(s)
