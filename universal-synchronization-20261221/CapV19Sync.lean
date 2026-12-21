import Lean

/- Draft for Lean 4.36.0, ordinary kernel decide only.
   No compiler execution or native admission is asserted.
   State 0..7 holds three port bits; bit 3 records any unequal row triple.
   This file proves the complete product graph invariant if compiled.
   The raw-mask sharded certificate below binds both projective graphs to
   the 55 masks, not merely an unverified externally supplied edge list. -/
namespace CapV19
def safe (s : Fin 16) : Prop :=
  s = 0 ∨ s = 7 ∨ s = 9 ∨ s = 10 ∨ s = 12

def edge (es : List (Fin 16 × Fin 16)) (a b : Fin 16) : Prop :=
  (a,b) ∈ es

inductive Walk (E : Fin 16 → Fin 16 → Prop) : Fin 16 → Fin 16 → Prop where
  | nil (s) : Walk E s s
  | cons {a b c} : E a b → Walk E b c → Walk E a c

theorem preserves {E : Fin 16 → Fin 16 → Prop}
    (hstep : ∀ a b, E a b → safe a → safe b)
    {a b : Fin 16} (w : Walk E a b) : safe a → safe b := by
  induction w with
  | nil => exact id
  | cons h _ ih => exact fun hs => ih (hstep _ _ h hs)

theorem noSplitReturn {E : Fin 16 → Fin 16 → Prop}
    (hstep : ∀ a b, E a b → safe a → safe b)
    (w : Walk E 0 8) : False := by
  have h := preserves hstep w (show safe 0 from Or.inl rfl)
  have hn : ¬ safe 8 := by decide
  exact hn h

def port67Edges : List (Fin 16 × Fin 16) := [(0,0),(0,7),(1,12),(1,10),(1,9),(2,12),(2,10),(2,9),(3,12),(3,8),(3,14),(3,13),(3,11),(4,12),(4,10),(4,9),(5,8),(5,10),(5,14),(5,11),(5,13),(6,8),(6,14),(6,9),(6,13),(6,11),(7,0),(7,12),(7,10),(7,9),(7,7),(8,8),(8,15),(9,12),(9,10),(9,9),(10,12),(10,10),(10,9),(11,12),(11,8),(11,14),(11,13),(11,11),(12,12),(12,10),(12,9),(13,8),(13,10),(13,14),(13,11),(13,13),(14,8),(14,14),(14,9),(14,13),(14,11),(15,8),(15,12),(15,10),(15,9),(15,15)]
def port01Edges : List (Fin 16 × Fin 16) := [(0,0),(0,7),(0,9),(0,12),(0,10),(1,12),(1,10),(1,9),(2,12),(2,10),(2,9),(3,12),(3,8),(3,14),(3,10),(3,11),(3,13),(3,9),(3,15),(4,12),(4,10),(4,9),(5,8),(5,10),(5,14),(5,12),(5,13),(5,11),(5,9),(5,15),(6,8),(6,14),(6,9),(6,13),(6,11),(6,15),(6,12),(6,10),(7,0),(7,12),(7,10),(7,9),(7,7),(8,8),(8,15),(8,9),(8,12),(8,10),(9,12),(9,10),(9,9),(10,12),(10,10),(10,9),(11,12),(11,8),(11,14),(11,10),(11,11),(11,13),(11,9),(11,15),(12,12),(12,10),(12,9),(13,8),(13,10),(13,14),(13,12),(13,13),(13,11),(13,9),(13,15),(14,8),(14,14),(14,9),(14,13),(14,11),(14,15),(14,12),(14,10),(15,8),(15,12),(15,10),(15,9),(15,15)]
def ordinaryEdges : List (Fin 16 × Fin 16) := [(0,7),(0,0),(1,1),(1,10),(1,12),(2,9),(2,2),(2,12),(3,3),(3,13),(3,14),(3,12),(3,8),(4,9),(4,10),(4,4),(5,11),(5,5),(5,14),(5,10),(5,8),(6,11),(6,13),(6,9),(6,6),(6,8),(7,7),(7,9),(7,10),(7,12),(7,0),(8,15),(8,8),(9,9),(9,10),(9,12),(10,9),(10,10),(10,12),(11,11),(11,13),(11,14),(11,12),(11,8),(12,9),(12,10),(12,12),(13,11),(13,13),(13,14),(13,10),(13,8),(14,11),(14,13),(14,9),(14,14),(14,8),(15,15),(15,9),(15,10),(15,12),(15,8)]

set_option maxRecDepth 10000 in
theorem port67Safe : ∀ a b, edge port67Edges a b → safe a → safe b := by decide
set_option maxRecDepth 10000 in
theorem port01Safe : ∀ a b, edge port01Edges a b → safe a → safe b := by decide
set_option maxRecDepth 10000 in
theorem ordinarySafe : ∀ a b, edge ordinaryEdges a b → safe a → safe b := by decide

theorem port67NoSplit (w : Walk (edge port67Edges) 0 8) : False :=
  noSplitReturn port67Safe w
theorem port01NoSplit (w : Walk (edge port01Edges) 0 8) : False :=
  noSplitReturn port01Safe w
theorem ordinaryNoSplit (w : Walk (edge ordinaryEdges) 0 8) : False :=
  noSplitReturn ordinarySafe w

-- Exact raw-mask binding: each shard checks both previous divergence flags
-- and all 55^2 possible second and third masks for one fixed first mask.
def masks : List Nat := [682,312,267,294,248,187,213,218,183,681,159,189,277,205,659,647,111,123,613,618,617,300,125,227,626,604,692,628,95,214,291,583,677,654,230,175,236,278,269,601,595,282,668,665,241,590,119,203,690,305,126,190,896,832,448]
def bits (i a b c : Nat) : Nat :=
  (if a.testBit i then 1 else 0) +
  (if b.testBit i then 2 else 0) +
  (if c.testBit i then 4 else 0)
def two (n : Nat) : Bool := n == 3 || n == 5 || n == 6
def admissible (p q a b c : Nat) : Bool :=
  (List.range 10).all fun i =>
    i == p || i == q || !(two (bits i a b c))
def inputState (p a b c : Nat) (d : Bool) : Nat :=
  bits p a b c + (if d then 8 else 0)
def outputState (q a b c : Nat) (d : Bool) : Nat :=
  7 - bits q a b c + (if d || !(a == b && b == c) then 8 else 0)
def graphContains (es : List (Fin 16 × Fin 16)) (x y : Nat) : Bool :=
  es.any fun e => e.1.val == x && e.2.val == y
def checkRow (es : List (Fin 16 × Fin 16)) (p q a b c : Nat) : Bool :=
  !admissible p q a b c ||
    (graphContains es (inputState p a b c false) (outputState q a b c false) &&
     graphContains es (inputState p a b c true) (outputState q a b c true))
def checkFirst (es : List (Fin 16 × Fin 16)) (p q a : Nat) : Bool :=
  masks.all fun b => masks.all fun c => checkRow es p q a b c
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_0 : checkFirst port01Edges 0 1 682 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_1 : checkFirst port01Edges 0 1 312 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_2 : checkFirst port01Edges 0 1 267 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_3 : checkFirst port01Edges 0 1 294 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_4 : checkFirst port01Edges 0 1 248 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_5 : checkFirst port01Edges 0 1 187 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_6 : checkFirst port01Edges 0 1 213 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_7 : checkFirst port01Edges 0 1 218 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_8 : checkFirst port01Edges 0 1 183 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_9 : checkFirst port01Edges 0 1 681 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_10 : checkFirst port01Edges 0 1 159 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_11 : checkFirst port01Edges 0 1 189 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_12 : checkFirst port01Edges 0 1 277 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_13 : checkFirst port01Edges 0 1 205 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_14 : checkFirst port01Edges 0 1 659 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_15 : checkFirst port01Edges 0 1 647 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_16 : checkFirst port01Edges 0 1 111 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_17 : checkFirst port01Edges 0 1 123 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_18 : checkFirst port01Edges 0 1 613 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_19 : checkFirst port01Edges 0 1 618 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_20 : checkFirst port01Edges 0 1 617 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_21 : checkFirst port01Edges 0 1 300 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_22 : checkFirst port01Edges 0 1 125 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_23 : checkFirst port01Edges 0 1 227 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_24 : checkFirst port01Edges 0 1 626 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_25 : checkFirst port01Edges 0 1 604 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_26 : checkFirst port01Edges 0 1 692 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_27 : checkFirst port01Edges 0 1 628 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_28 : checkFirst port01Edges 0 1 95 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_29 : checkFirst port01Edges 0 1 214 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_30 : checkFirst port01Edges 0 1 291 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_31 : checkFirst port01Edges 0 1 583 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_32 : checkFirst port01Edges 0 1 677 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_33 : checkFirst port01Edges 0 1 654 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_34 : checkFirst port01Edges 0 1 230 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_35 : checkFirst port01Edges 0 1 175 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_36 : checkFirst port01Edges 0 1 236 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_37 : checkFirst port01Edges 0 1 278 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_38 : checkFirst port01Edges 0 1 269 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_39 : checkFirst port01Edges 0 1 601 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_40 : checkFirst port01Edges 0 1 595 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_41 : checkFirst port01Edges 0 1 282 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_42 : checkFirst port01Edges 0 1 668 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_43 : checkFirst port01Edges 0 1 665 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_44 : checkFirst port01Edges 0 1 241 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_45 : checkFirst port01Edges 0 1 590 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_46 : checkFirst port01Edges 0 1 119 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_47 : checkFirst port01Edges 0 1 203 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_48 : checkFirst port01Edges 0 1 690 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_49 : checkFirst port01Edges 0 1 305 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_50 : checkFirst port01Edges 0 1 126 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_51 : checkFirst port01Edges 0 1 190 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_52 : checkFirst port01Edges 0 1 896 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_53 : checkFirst port01Edges 0 1 832 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind01_54 : checkFirst port01Edges 0 1 448 = true := by decide
theorem bind01 : masks.all (checkFirst port01Edges 0 1) = true := by
  simp only [masks, List.all_cons, List.all_nil, bind01_0, bind01_1, bind01_2, bind01_3, bind01_4, bind01_5, bind01_6, bind01_7, bind01_8, bind01_9, bind01_10, bind01_11, bind01_12, bind01_13, bind01_14, bind01_15, bind01_16, bind01_17, bind01_18, bind01_19, bind01_20, bind01_21, bind01_22, bind01_23, bind01_24, bind01_25, bind01_26, bind01_27, bind01_28, bind01_29, bind01_30, bind01_31, bind01_32, bind01_33, bind01_34, bind01_35, bind01_36, bind01_37, bind01_38, bind01_39, bind01_40, bind01_41, bind01_42, bind01_43, bind01_44, bind01_45, bind01_46, bind01_47, bind01_48, bind01_49, bind01_50, bind01_51, bind01_52, bind01_53, bind01_54, Bool.true_and]
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_0 : checkFirst port67Edges 6 7 682 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_1 : checkFirst port67Edges 6 7 312 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_2 : checkFirst port67Edges 6 7 267 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_3 : checkFirst port67Edges 6 7 294 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_4 : checkFirst port67Edges 6 7 248 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_5 : checkFirst port67Edges 6 7 187 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_6 : checkFirst port67Edges 6 7 213 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_7 : checkFirst port67Edges 6 7 218 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_8 : checkFirst port67Edges 6 7 183 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_9 : checkFirst port67Edges 6 7 681 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_10 : checkFirst port67Edges 6 7 159 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_11 : checkFirst port67Edges 6 7 189 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_12 : checkFirst port67Edges 6 7 277 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_13 : checkFirst port67Edges 6 7 205 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_14 : checkFirst port67Edges 6 7 659 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_15 : checkFirst port67Edges 6 7 647 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_16 : checkFirst port67Edges 6 7 111 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_17 : checkFirst port67Edges 6 7 123 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_18 : checkFirst port67Edges 6 7 613 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_19 : checkFirst port67Edges 6 7 618 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_20 : checkFirst port67Edges 6 7 617 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_21 : checkFirst port67Edges 6 7 300 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_22 : checkFirst port67Edges 6 7 125 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_23 : checkFirst port67Edges 6 7 227 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_24 : checkFirst port67Edges 6 7 626 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_25 : checkFirst port67Edges 6 7 604 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_26 : checkFirst port67Edges 6 7 692 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_27 : checkFirst port67Edges 6 7 628 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_28 : checkFirst port67Edges 6 7 95 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_29 : checkFirst port67Edges 6 7 214 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_30 : checkFirst port67Edges 6 7 291 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_31 : checkFirst port67Edges 6 7 583 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_32 : checkFirst port67Edges 6 7 677 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_33 : checkFirst port67Edges 6 7 654 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_34 : checkFirst port67Edges 6 7 230 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_35 : checkFirst port67Edges 6 7 175 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_36 : checkFirst port67Edges 6 7 236 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_37 : checkFirst port67Edges 6 7 278 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_38 : checkFirst port67Edges 6 7 269 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_39 : checkFirst port67Edges 6 7 601 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_40 : checkFirst port67Edges 6 7 595 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_41 : checkFirst port67Edges 6 7 282 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_42 : checkFirst port67Edges 6 7 668 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_43 : checkFirst port67Edges 6 7 665 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_44 : checkFirst port67Edges 6 7 241 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_45 : checkFirst port67Edges 6 7 590 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_46 : checkFirst port67Edges 6 7 119 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_47 : checkFirst port67Edges 6 7 203 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_48 : checkFirst port67Edges 6 7 690 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_49 : checkFirst port67Edges 6 7 305 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_50 : checkFirst port67Edges 6 7 126 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_51 : checkFirst port67Edges 6 7 190 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_52 : checkFirst port67Edges 6 7 896 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_53 : checkFirst port67Edges 6 7 832 = true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 20000000 in
theorem bind67_54 : checkFirst port67Edges 6 7 448 = true := by decide
theorem bind67 : masks.all (checkFirst port67Edges 6 7) = true := by
  simp only [masks, List.all_cons, List.all_nil, bind67_0, bind67_1, bind67_2, bind67_3, bind67_4, bind67_5, bind67_6, bind67_7, bind67_8, bind67_9, bind67_10, bind67_11, bind67_12, bind67_13, bind67_14, bind67_15, bind67_16, bind67_17, bind67_18, bind67_19, bind67_20, bind67_21, bind67_22, bind67_23, bind67_24, bind67_25, bind67_26, bind67_27, bind67_28, bind67_29, bind67_30, bind67_31, bind67_32, bind67_33, bind67_34, bind67_35, bind67_36, bind67_37, bind67_38, bind67_39, bind67_40, bind67_41, bind67_42, bind67_43, bind67_44, bind67_45, bind67_46, bind67_47, bind67_48, bind67_49, bind67_50, bind67_51, bind67_52, bind67_53, bind67_54, Bool.true_and]
end CapV19
