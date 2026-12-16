import Mathlib

/- Arithmetic core of the ternary-to-binary node interface.
   Draft: the conventional proof supplies the word/column-count bridge.
   Compile against pinned Mathlib before claiming any kernel result. -/
namespace CapSetTernaryInterface

theorem column_cases (a b c : Fin 3)
    (h : (a.val + b.val + c.val) % 3 = 0) :
    (a.val = b.val ∧ b.val = c.val) ∨
    (a.val = 0 ∧ b.val = 1 ∧ c.val = 2) ∨
    (a.val = 0 ∧ b.val = 2 ∧ c.val = 1) ∨
    (a.val = 1 ∧ b.val = 0 ∧ c.val = 2) ∨
    (a.val = 2 ∧ b.val = 0 ∧ c.val = 1) ∨
    (a.val = 1 ∧ b.val = 2 ∧ c.val = 0) ∨
    (a.val = 2 ∧ b.val = 1 ∧ c.val = 0) := by
  have ha := a.isLt
  have hb := b.isLt
  have hc := c.isLt
  omega

theorem one_exception (p q : Nat)
    (hp : p ≤ 1) (hq : q ≤ 1) (hs : p + q = 1)
    (h₁ : (2*p) % 3 = 1) (h₂ : (2*q) % 3 = 1) : False := by
  omega

theorem two_exceptions (p q r : Nat)
    (hp : p ≤ 1) (hq : q ≤ 1) (hr : r ≤ 2)
    (hs : p + q + r = 2)
    (h₁ : (2*p+1) % 3 = (2*q+1) % 3)
    (h₂ : (2*q+1) % 3 = (2*r) % 3) :
    (p = 0 ∧ q = 0 ∧ r = 2) ∨ (p = 1 ∧ q = 1 ∧ r = 0) := by
  omega

theorem three_exceptions (p q r : Nat)
    (hp : p ≤ 2) (hq : q ≤ 2) (hr : r ≤ 2)
    (hs : p + q + r = 3)
    (h₁ : (2*p+1) % 3 = (2*q+1) % 3)
    (h₂ : (2*q+1) % 3 = (2*r+1) % 3) :
    p = 1 ∧ q = 1 ∧ r = 1 := by
  omega

theorem reversal_bound (b h : Nat) (hb : 6 ≤ b) (hh : h < 3) :
    3 ≤ b - 1 - h := by omega

theorem mixed_bound (k : Nat) (hk : 5 ≤ k) :
    3 ≤ k - 2 ∧ 3 ≤ k + 1 := by omega

def colour (a b : Bool) : Nat := if a == b then 1 else 2

theorem xor_cancel (a b : Bool) :
    colour a b + colour a (!b) = 3 ∧ colour a b ≠ colour a (!b) := by
  cases a <;> cases b <;> decide

#print axioms column_cases
#print axioms one_exception
#print axioms two_exceptions
#print axioms three_exceptions
#print axioms reversal_bound
#print axioms mixed_bound
#print axioms xor_cancel
end CapSetTernaryInterface
