"""Generate an uncompiled Mathlib proof draft from the exact interval DAG."""
import json
from pathlib import Path
j=json.loads(Path('interval_height.json').read_text());S=j['scale'];ns=j['nodes']
header='''import InnerChain

/-! Generated arithmetic binding for the reduced-height chain proof.
    Uncompiled; no native receipt. All values are rational. -/
namespace CapSetAB.HeightSlack
open CapSetAB.RationalCone CapSetAB.InnerChain

def Bounds (l u x : ℚ) : Prop := l ≤ x ∧ x ≤ u

theorem bound_add {al au bl bu l u a b : ℚ}
    (ha : Bounds al au a) (hb : Bounds bl bu b)
    (hl : l ≤ al+bl) (hu : au+bu ≤ u) : Bounds l u (a+b) :=
  ⟨hl.trans (add_le_add ha.1 hb.1), (add_le_add ha.2 hb.2).trans hu⟩

theorem bound_mul {al au bl bu l u a b : ℚ}
    (ha : Bounds al au a) (hb : Bounds bl bu b)
    (hal : 0 ≤ al) (hbl : 0 ≤ bl)
    (hl : l ≤ al*bl) (hu : au*bu ≤ u) : Bounds l u (a*b) := by
  exact ⟨hl.trans (mul_le_mul ha.1 hb.1 hbl (hal.trans ha.1)),
    (mul_le_mul ha.2 hb.2 (hbl.trans hb.1) (hal.trans (ha.1.trans ha.2))).trans hu⟩

theorem bound_div {al au bl bu l u a b : ℚ}
    (ha : Bounds al au a) (hb : Bounds bl bu b)
    (hbl : 0 < bl) (hl0 : 0 ≤ l) (hu0 : 0 ≤ u)
    (hl : l*bu ≤ al) (hu : au ≤ u*bl) : Bounds l u (a/b) := by
  have hb0 : 0 < b := hbl.trans_le hb.1
  constructor
  · apply (le_div_iff₀ hb0).2
    exact (mul_le_mul_of_nonneg_left hb.2 hl0).trans (hl.trans ha.1)
  · apply (div_le_iff₀ hb0).2
    exact ha.2.trans (hu.trans (mul_le_mul_of_nonneg_left hb.1 hu0))

/-- The numerical certificate needs only four bounded endpoint literals. -/
theorem root_transfer {a b c h al bl cl hu : ℚ}
    (ha : al ≤ a) (hb : bl ≤ b) (hc : cl ≤ c) (hh : h ≤ hu)
    (ha0 : 0 ≤ al) (hb0 : 0 ≤ bl) (hc0 : 0 ≤ cl)
    (hh0 : 0 ≤ h) (hu0 : 0 < hu)
    (hinit : (124:ℚ)/125*(hu*(1+4/10^6)) ≤ al)
    (hsub : (hu*(1+4/10^6))*(hu*(1+4/10^6)) ≤ al*(hu*(1+4/10^6))+bl*cl) :
    h^2048 < (iter (chain a b c) 2048 e0).1 := by
  let δ : ℚ := 4/10^6
  let r : ℚ := hu*(1+δ)
  let α : ℚ := 124/125
  have hδ : 0 ≤ δ := by norm_num [δ]
  have hα : 0 ≤ α := by norm_num [α]
  have hα1 : α ≤ 1 := by norm_num [α]
  have hr : 0 < r := mul_pos hu0 (by linarith)
  have hi : α*r ≤ a := hinit.trans ha
  have hs : r*r ≤ a*r+b*c := hsub.trans (add_le_add
    (mul_le_mul_of_nonneg_right ha hr.le)
    (mul_le_mul hb hc hc0 (hb0.trans hb)))
  have hB := bernoulli_nat δ hδ 2048
  have hcoef : 1 < α*(1+(2048:ℚ)*δ) := by norm_num [α,δ]
  have hfac : 1 < α*(1+δ)^2048 := hcoef.trans_le (mul_le_mul_of_nonneg_left hB hα)
  have hpos : 0 < hu^2048 := pow_pos hu0 _
  have hp : h^2048 ≤ hu^2048 := by gcongr
  have hlt : hu^2048 < α*r^2048 := by
    calc
      hu^2048 = 1*hu^2048 := by simp
      _ < (α*(1+δ)^2048)*hu^2048 := mul_lt_mul_of_pos_right hfac hpos
      _ = α*r^2048 := by simp only [r,mul_pow]; ac_rfl
  have hL := inner_chain_lower a b c α r (ha0.trans ha) (hb0.trans hb)
    (hc0.trans hc) hα hα1 hr hi hs 2047
  change α*r^2048 ≤ (iter (chain a b c) 2048 e0).1 at hL
  exact hp.trans_lt (hlt.trans_le hL)

'''
lines=[header]
q=lambda n:f'(({n}:ℚ)/{S})'
for i,n in enumerate(ns):
    op=n['op'];args=n['args'];l,u=q(n['lo']),q(n['hi'])
    if op=='lit':expr=f'({n["numerator"]}:ℚ)/{n["denominator"]}'
    else:
        a,b=args;expr=f'v{a} '+{'add':'+','mul':'*','div':'/'}[op]+f' v{b}'
    lines.append(f'def v{i} : ℚ := {expr}\n')
    lines.append(f'theorem b{i} : Bounds {l} {u} v{i} := by\n')
    if op=='lit':lines.append(f'  norm_num [Bounds,v{i}]\n\n')
    else:
        args_count={'add':2,'mul':4,'div':5}[op]
        lines.append(f'  unfold v{i}\n  exact bound_{op} b{a} b{b}'+ ' (by norm_num)'*args_count+'\n\n')
for k,r in enumerate(j['roots']):
    a,b,c,h=r['ids'];A,B,C,H=[ns[i] for i in r['ids']]
    lines.append(f'theorem chain_{k}_{r["arity"]} : v{h}^2048 < (iter (chain v{a} v{b} v{c}) 2048 e0).1 := by\n')
    lines.append(f'  apply root_transfer (al := {q(A["lo"])}) (bl := {q(B["lo"])}) (cl := {q(C["lo"])}) (hu := {q(H["hi"])}) b{a}.1 b{b}.1 b{c}.1 b{h}.2\n')
    lines.append(f'  · norm_num\n  · norm_num\n  · norm_num\n  · exact (by norm_num : 0 ≤ {q(H["lo"])}).trans b{h}.1\n  · norm_num\n  · norm_num\n  · norm_num\n\n')
    lines.append(f'#print axioms chain_{k}_{r["arity"]}\n\n')
lines.append('end CapSetAB.HeightSlack\n')
Path('HeightSlackIntervals.lean').write_text(''.join(lines))
print('generated',len(ns),'node theorem targets and',len(j['roots']),'chain targets; UNCOMPILED')
