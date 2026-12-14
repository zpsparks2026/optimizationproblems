import MacroBinding

namespace Cap4aMacro

-- Three independently specified row lists with one shared layout.
-- No population trace is assumed as an input.
def validWalk : List Bool → List R → Nat → Nat → Prop
  | [], [], a, b => a = b
  | l :: ls, r :: rs, a, b => src l r = a ∧ validWalk ls rs (dst l r) b
  | _, _, _, _ => False

def compatibleLists : List Bool → List R → List R → List R → Prop
  | [], [], [], [] => True
  | _ :: ls, i :: xs, j :: ys, k :: zs =>
      compatible i j k ∧ compatibleLists ls xs ys zs
  | _, _, _, _ => False

def walkScore (hi : Bool) : List Bool → List R → Int
  | l :: ls, r :: rs => score l hi r + walkScore hi ls rs
  | _, _ => 0

def rowBlock (r : R) : Bool := decide (mask r = 236)

def walkBlocked : List R → Bool
  | [] => false
  | r :: rs => rowBlock r || walkBlocked rs

def sameFlags : List R → List R → List R → List Bool
  | i :: xs, j :: ys, k :: zs => sameRows i j k :: sameFlags xs ys zs
  | _, _, _ => []

def tripleBlocked (xs ys zs : List R) : Bool :=
  walkBlocked xs || walkBlocked ys || walkBlocked zs

def tripleScore (hi : Bool) (ls : List Bool) (xs ys zs : List R) : Int :=
  walkScore hi ls xs + walkScore hi ls ys + walkScore hi ls zs

theorem anyBlock_eq (i j k : R) :
    anyBlock i j k = (rowBlock i || rowBlock j || rowBlock k) := by
  unfold anyBlock rowBlock
  by_cases h1 : mask i = 236 <;> by_cases h2 : mask j = 236 <;>
    by_cases h3 : mask k = 236 <;> simp [h1,h2,h3]

theorem or_shuffle (a b c d e f : Bool) :
    ((a || d) || (b || e) || (c || f)) =
      ((a || b || c) || (d || e || f)) := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> rfl

theorem tripleBlocked_cons (i j k : R) (xs ys zs : List R) :
    tripleBlocked (i :: xs) (j :: ys) (k :: zs) =
      (anyBlock i j k || tripleBlocked xs ys zs) := by
  simp only [tripleBlocked, walkBlocked, anyBlock_eq]
  exact or_shuffle _ _ _ _ _ _

theorem tripleScore_cons (hi l : Bool) (ls : List Bool)
    (i j k : R) (xs ys zs : List R) :
    tripleScore hi (l :: ls) (i :: xs) (j :: ys) (k :: zs) =
      total l hi i j k + tripleScore hi ls xs ys zs := by
  simp only [tripleScore, walkScore, total]
  omega

-- Synchronized induction constructs the concrete RowTrace from individual
-- walk validity and coordinatewise compatibility.
theorem bindWalks (ls : List Bool) (xs ys zs : List R)
    (a b c A B C : Nat) :
    validWalk ls xs a A → validWalk ls ys b B → validWalk ls zs c C →
    compatibleLists ls xs ys zs →
    RowTrace (a+b+c) (A+B+C) (sameFlags xs ys zs)
      (tripleBlocked xs ys zs) (tripleScore false ls xs ys zs)
      (tripleScore true ls xs ys zs) := by
  induction ls generalizing xs ys zs a b c A B C with
  | nil =>
      intro hx hy hz hc
      cases xs <;> cases ys <;> cases zs <;> simp [validWalk] at hx hy hz
      subst A
      subst B
      subst C
      exact RowTrace.nil _
  | cons l ls ih =>
      intro hx hy hz hc
      cases xs with
      | nil => simp [validWalk] at hx
      | cons i xt =>
        cases ys with
        | nil => simp [validWalk] at hy
        | cons j yt =>
          cases zs with
          | nil => simp [validWalk] at hz
          | cons k zt =>
            change src l i = a ∧ validWalk ls xt (dst l i) A at hx
            change src l j = b ∧ validWalk ls yt (dst l j) B at hy
            change src l k = c ∧ validWalk ls zt (dst l k) C at hz
            change compatible i j k ∧ compatibleLists ls xt yt zt at hc
            have ht := ih xt yt zt (dst l i) (dst l j) (dst l k)
              A B C hx.2 hy.2 hz.2 hc.2
            have hs : a+b+c = aPop l i j k := by
              simp [aPop,hx.1,hy.1,hz.1]
            rw [hs, tripleBlocked_cons, tripleScore_cons, tripleScore_cons]
            exact RowTrace.cons l i j k hc.1 ht

theorem flags_equal (ls : List Bool) (xs ys zs : List R) :
    compatibleLists ls xs ys zs →
    (∀ x ∈ sameFlags xs ys zs, x = true) →
    xs = ys ∧ ys = zs := by
  induction ls generalizing xs ys zs with
  | nil =>
      intro hc hf
      cases xs <;> cases ys <;> cases zs <;>
        simp [compatibleLists] at hc ⊢
  | cons l ls ih =>
      intro hc hf
      cases xs with
      | nil => simp [compatibleLists] at hc
      | cons i xt =>
        cases ys with
        | nil => simp [compatibleLists] at hc
        | cons j yt =>
          cases zs with
          | nil => simp [compatibleLists] at hc
          | cons k zt =>
            change compatible i j k ∧ compatibleLists ls xt yt zt at hc
            have hh : sameRows i j k = true :=
              hf _ (by simp [sameFlags])
            have he : i = j ∧ j = k := by simpa [sameRows] using hh
            have ht : ∀ x ∈ sameFlags xt yt zt, x = true := by
              intro x hx
              exact hf x (by simp [sameFlags,hx])
            obtain ⟨hxy,hyz⟩ := ih xt yt zt hc.2 ht
            exact ⟨by rw [he.1,hxy], by rw [he.2,hyz]⟩

def admittedPositive (ls : List Bool) (xs : List R) : Prop :=
  walkBlocked xs = false → 0 < walkScore false ls xs ∧ 0 < walkScore true ls xs

theorem or3_false (x y z : Bool) (h : (x || y || z) = false) :
    x = false ∧ y = false ∧ z = false := by
  cases x <;> cases y <;> cases z <;> simp_all

-- This is the actual individual-walk theorem, not an assumed trace theorem.
theorem closedThree (ls : List Bool) (xs ys zs : List R)
    (a b c : Nat) (ha : a ≤ 1) (hb : b ≤ 1) (hc : c ≤ 1)
    (hx : validWalk ls xs a a) (hy : validWalk ls ys b b)
    (hz : validWalk ls zs c c) (hcompat : compatibleLists ls xs ys zs)
    (hax : admittedPositive ls xs) (hay : admittedPositive ls ys)
    (haz : admittedPositive ls zs) : xs = ys ∧ ys = zs := by
  have htrace := bindWalks ls xs ys zs a b c a b c hx hy hz hcompat
  have hstart : a+b+c ≤ 3 := by omega
  have hAd : tripleBlocked xs ys zs = false →
      0 < tripleScore false ls xs ys zs ∧ 0 < tripleScore true ls xs ys zs := by
    intro h
    obtain ⟨bx,by_,bz⟩ := or3_false (walkBlocked xs) (walkBlocked ys)
      (walkBlocked zs) h
    obtain ⟨lx,hx'⟩ := hax bx
    obtain ⟨ly,hy'⟩ := hay by_
    obtain ⟨lz,hz'⟩ := haz bz
    unfold tripleScore
    constructor <;> omega
  exact flags_equal ls xs ys zs hcompat (concrete_closed_macro htrace hstart hAd)

def threshold (hi : Bool) (start : Nat) : Int :=
  if hi then 2 - Int.ofNat start else 1 + Int.ofNat start

def admittedThreshold (ls : List Bool) (xs : List R) (start : Nat) : Prop :=
  walkBlocked xs = false →
    threshold false start ≤ walkScore false ls xs ∧
    threshold true start ≤ walkScore true ls xs

theorem positive_of_threshold (ls : List Bool) (xs : List R)
    (a : Nat) (ha : a ≤ 1) (h : admittedThreshold ls xs a) :
    admittedPositive ls xs := by
  intro hb
  obtain ⟨hl,hh⟩ := h hb
  simp only [threshold, Bool.false_eq_true, if_false, if_true] at hl hh
  constructor <;> omega

-- In a layout beginning in A, raw head bit 0 is the start port.
theorem firstA_head (ls : List Bool) (r : R) (rs : List R) (a b : Nat)
    (h : validWalk (false :: ls) (r :: rs) a b) : bit r 0 = a :=
  h.1

theorem firstA_threshold_equiv (ls : List Bool) (r : R) (rs : List R)
    (a b : Nat) (h : validWalk (false :: ls) (r :: rs) a b) :
    admittedThreshold (false :: ls) (r :: rs) (bit r 0) ↔
      admittedThreshold (false :: ls) (r :: rs) a := by
  rw [firstA_head ls r rs a b h]

-- Staged, uncompiled. Exact source-row threshold equivalence is checked
-- separately by compressed_walk.py; a source-matched kernel run remains needed.
end Cap4aMacro
