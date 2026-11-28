import Std.Tactic

namespace Euler6.EisensteinLift19

private def sixth19 (i : Fin 4) : Nat :=
  match i.val with
  | 0 => 0
  | 1 => 1
  | 2 => 7
  | _ => 11

theorem sixth_residues19 :
    ∀ x : Fin 19, ∃ i : Fin 4, x.val ^ 6 % 19 = sixth19 i := by decide

private def nonzero (i : Fin 4) : Nat := if i.val = 0 then 0 else 1

set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem primitive_four_term_zero_has_three_units :
    ∀ a b c d : Fin 4, a.val + b.val + c.val + d.val > 0 →
      (sixth19 a + sixth19 b + sixth19 c + sixth19 d) % 19 = 0 →
      nonzero a + nonzero b + nonzero c + nonzero d = 3 := by decide

private def square19 (i : Fin 10) : Nat :=
  match i.val with
  | 0 => 0
  | 1 => 1
  | 2 => 4
  | 3 => 5
  | 4 => 6
  | 5 => 7
  | 6 => 9
  | 7 => 11
  | 8 => 16
  | _ => 17

theorem square_residues19 :
    ∀ x : Fin 19, ∃ i : Fin 10, x.val ^ 2 % 19 = square19 i := by decide

private def component (root slope : Nat) : Nat :=
  (((1 + root * slope) * ((1 + slope) ^ 17 % 19)) % 19) ^ 3 % 19

private def signature (slope : Nat) : Nat × Nat :=
  (component 7 slope, component 11 slope)

set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem finite_square_slopes_have_distinct_signatures :
    ∀ i j : Fin 10, signature (square19 i) = signature (square19 j) → i = j := by decide

theorem incompatible_triangle :
    signature 5 = (7, 8) ∧ signature 16 = (12, 11) ∧ signature 4 = (8, 7) ∧
      (5 * 4) % 19 ≠ 16 := by decide

end Euler6.EisensteinLift19
