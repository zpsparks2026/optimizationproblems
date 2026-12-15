#!/usr/bin/env python3
"""Emit an uncompiled core/Std Lean 4.36.0 local-law module from lawful row input."""
import sys
rows=list(map(int,sys.stdin.read().split()))
assert len(rows)==len(set(rows))==27 and all(0<=r<256 for r in rows)
print('import Std\n\nnamespace Tao4aPairCompletion')
print('def rows : List Nat := ['+', '.join(map(str,rows))+']')
print(r'''
def bit (r k : Nat) : Nat := (r / 2^k) % 2

def inlet (l r : Nat) : Nat := bit r l

def outlet (l r : Nat) : Nat := 1 - bit r (1-l)

def rank (n : Nat) : Nat := if n == 2 then 0 else if n == 1 then 2 else 1

def compatible (a b c : Nat) : Bool :=
  [2,3,4,5,6,7].all (fun k => bit a k + bit b k + bit c k != 2)

def score (l j r : Nat) : Int :=
  let i : Int := Int.ofNat (inlet 0 r)
  let o : Int := Int.ofNat (outlet 0 r)
  let h : Int := Int.ofNat (1-bit r 4)
  let p := 3*(i+o)-2
  let q := Int.ofNat (i-o).natAbs - 2*h*(i+o-1)
  let d := i-o
  if l == 0 then (if j == 1 then 4*p-2*d else 3*q-4*d)
  else (if j == 1 then 3*q else 4*p)

def localGood (l a b c : Nat) : Bool :=
  if !compatible a b c then true else
    let i := inlet l a + inlet l b + inlet l c
    let o := outlet l a + outlet l b + outlet l c
    decide (rank i ≤ rank o) &&
      (if rank i == rank o then
        if i == 0 || i == 3 then a == b && b == c
        else i == o && a != 236 && b != 236 && c != 236 &&
          decide (score l i a + score l i b + score l i c ≤ 0)
      else true)

def allGood : Bool := [0,1].all (fun l =>
  rows.all (fun a => rows.all (fun b => rows.all (fun c => localGood l a b c))))

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem sourceLocalLaw : allGood = true := by decide +kernel

#print axioms sourceLocalLaw

end Tao4aPairCompletion''')
