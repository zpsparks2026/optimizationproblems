import Init

/- Exact local Boolean certificate; uncompiled draft, Lean 4.36.0 target.
   Masks encode actual subsets of binary vectors, not the Wu table. -/
namespace DirectReader
def vecs (w : Nat) : List Nat := List.range (2^w)
def spaces (w : Nat) : List Nat := if w = 1 then [1,3] else [1,3,5,9,15]
def has (a v : Nat) : Bool := a.testBit v
def dim (a : Nat) : Nat := if a = 1 then 0 else if a = 15 then 2 else 1
def sub (w a b : Nat) : Bool :=
  (vecs w).all (fun v => !(has a v) || has b v)
def cover (w a b : Nat) : Bool := sub w a b && (dim a + 1 == dim b)
def dot (f v : Nat) : Bool :=
  (f.testBit 0 && v.testBit 0) != (f.testBit 1 && v.testBit 1)
def upperCheck (w a b c : Nat) : Bool :=
  !(cover w b a && cover w c a) ||
  (vecs w).any (fun v => has a v && !(has b v) && !(has c v))
def agrees (w f a b : Nat) : Bool :=
  (vecs w).all (fun v => !(has b v) || (dot f v == !(has a v)))
def lowerCheck (w a b c : Nat) : Bool :=
  !(cover w a b && cover w a c) ||
  (vecs w).any (fun f => agrees w f a b && agrees w f a c)
def allTriples (check : Nat → Nat → Nat → Nat → Bool) : Bool :=
  ([1,2] : List Nat).all (fun w =>
    (spaces w).all (fun a => (spaces w).all (fun b => (spaces w).all (fun c => check w a b c))))
theorem upper_local : allTriples upperCheck = true := by decide
theorem lower_local : allTriples lowerCheck = true := by decide
theorem three_lines_upper_control :
    ((vecs 2).any (fun v => !(has 3 v) && !(has 5 v) && !(has 9 v))) = false := by decide
theorem three_lines_lower_control :
    ((vecs 2).any (fun f => agrees 2 f 1 3 && agrees 2 f 1 5 && agrees 2 f 1 9)) = false := by decide
#print axioms upper_local
#print axioms lower_local
#print axioms three_lines_upper_control
#print axioms three_lines_lower_control
end DirectReader
