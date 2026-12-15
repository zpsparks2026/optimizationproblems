"""Synthetic end-to-end test only; no FLINT or physical certificate is used."""
import copy, json, pathlib, sys, tempfile, types
import panel_export as p

MOCK = '''from fractions import Fraction as Q
class Upper:
    def __init__(self, n): self.n=n
    def man_exp(self): return (self.n,0)
    def __le__(self,b): return self.n<=b
    def __ge__(self,b): return self.n>=b
class Major:
    def __init__(self,n): self.n=n
    def upper(self): return Upper(self.n)
    def __mul__(self,b): return self.n*b.n
def arb(x): return Q(x)
def require(ok,msg):
    if not ok: raise ValueError(msg)
def verify_flint320_tail(spec,phys,tail,prec,workers):
    tot_sq=0
    for row in tail['intervals']:
        k=row['interval']
        maj=Major(824519)
        stored_exact_ub=Q(row['fourth_derivative_upper']['m'])
        stored_ub_lo=stored_exact_ub
        require(bool(maj.upper() <= stored_ub_lo), f"Panel {k} upper bound exceeded exact stored Tier-1 endpoint")
        tot_sq += maj * maj
    C4_spec = arb(str(Q(spec["parameters"]["C4"])))
    require(tot_sq <= len(tail['intervals'])*C4_spec*C4_spec,'mock global')
def run_negative_controls(): pass
'''

def main():
    original_pins=p.PINS.copy()
    fake=types.ModuleType('flint');fake.__version__='SYNTHETIC_FIXTURE_ONLY';sys.modules['flint']=fake
    with tempfile.TemporaryDirectory() as d:
        root=pathlib.Path(d)
        (root/'certificate').mkdir()
        def write(n,obj): (root/n).write_text(json.dumps(obj),encoding='utf8')
        (root/'verify_c10a.py').write_text(MOCK,encoding='utf8')
        write('certificate/cert_exact.json',{'parameters':{'C4':'827161'}})
        write('certificate/c10a_v2_physical.json',{})
        tail={'panels':2048,'intervals':[{'interval':k,'fourth_derivative_upper':{'m':825000,'r':0,'e':0}} for k in range(2048)]}
        write('certificate/c10a_v2_tail.json',tail)
        p.PINS={k:p.blob((root/k).read_bytes()) for k in original_pins}
        out=root/'parent.json'
        s=p.produce(root,out); assert p.check(root,out)==s and s['passes']['824519'] and not s['parent_exceedances']
        tail['intervals'][0]['fourth_derivative_upper']['m']=824518
        write('certificate/c10a_v2_tail.json',tail)
        p.PINS={k:p.blob((root/k).read_bytes()) for k in original_pins}
        out=root/'aggregate.json'
        s=p.produce(root,out,True); assert p.check(root,out)==s and s['parent_exceedances']==2
        rejected=[]
        for label,change in [('summary',lambda x:x['summary'].update(rms_up_1e12='0')),('source_digest',lambda x:x.update(patched_sha256='0'*64)),('missing',lambda x:x['rows'].pop()),('mode',lambda x:x.update(aggregate=False))]:
            obj=json.loads(out.read_text());change(obj);bad=root/(label+'.json');bad.write_text(json.dumps(obj))
            try:p.check(root,bad)
            except ValueError:rejected.append(label)
            else:raise AssertionError(label)
        (root/'verify_c10a.py').write_text(MOCK+'\n')
        try:p.check(root,out)
        except ValueError:rejected.append('source mutation')
        else:raise AssertionError('source mutation')
    p.PINS=original_pins
    print(json.dumps({'synthetic_only':True,'full_export_check_roundtrips':2,'rows_per_roundtrip':4096,'negative_controls':rejected,'physical_replay':False},indent=2))
if __name__=='__main__':main()
