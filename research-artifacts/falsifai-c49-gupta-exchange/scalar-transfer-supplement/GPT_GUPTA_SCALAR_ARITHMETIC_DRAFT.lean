import Mathlib.Tactic.NormNum

/- Draft only: concrete exact arithmetic goals for the C49 scalar-transfer certificate.
   Not compiled; not a native receipt; witness and generic gluing/recurrence lemmas separate. -/
namespace C49ScalarDraft
def a : ℕ := 26498
def b : ℕ := 36687
def c : ℕ := 16047
def H : ℕ := 10000000000000
def T : ℕ := 242634764409389612
def Q : ℕ := 1570593974214809544
def D : ℕ := 1000000000000000000
def E : ℕ := 1000000000000000000
def k : ℕ := 60000000000000000

theorem root_sq : T*T ≤ b*c*H*H := by
  norm_num [T, b, c, H]

theorem root_sum : 2*T ≤ (b+c)*H := by
  norm_num [T, b, c, H]

theorem rate_slack :
    H*Q^24*(E+4) ≤ (a*H+T)*D^24*E := by
  norm_num [H,Q,E,a,T,D]

theorem endpoint_slack :
    E*Q*Q < 2*(E+4*k)*D*D := by
  norm_num [E,Q,k,D]

end C49ScalarDraft
