import Std.Tactic

namespace Euler6.CancelledPairs13

theorem opposite_slope_factors :
    ∀ t : Fin 13, t.val ^ 3 % 13 = 12 →
      (t.val = 12 ∧ (1 + t.val) % 13 = 0 ∧ (1 + 3 * t.val) % 13 ≠ 0 ∧
        (1 + 9 * t.val) % 13 ≠ 0) ∨
      (t.val = 4 ∧ (1 + t.val) % 13 ≠ 0 ∧ (1 + 3 * t.val) % 13 = 0 ∧
        (1 + 9 * t.val) % 13 ≠ 0) ∨
      (t.val = 10 ∧ (1 + t.val) % 13 ≠ 0 ∧ (1 + 3 * t.val) % 13 ≠ 0 ∧
        (1 + 9 * t.val) % 13 = 0) := by decide

private def signatureComponent (r t : Nat) : Nat :=
  (((1 + r*t) * ((1 + t)^11 % 13)) % 13)^2 % 13

private def signature (t : Nat) : Nat × Nat :=
  (signatureComponent 3 t, signatureComponent 9 t)

theorem same_sign_signatures :
    ∀ t : Fin 13, t.val ^ 3 % 13 = 1 →
      (t.val = 1 ∧ signature t.val = (4, 12)) ∨
      (t.val = 3 ∧ signature t.val = (3, 10)) ∨
      (t.val = 9 ∧ signature t.val = (12, 9)) := by decide

private def sign (b : Bool) : Int := if b then 1 else -1

theorem first_digit_matching_exclusion :
    ∀ i j : Bool, (sign i * 7 + sign j * 4) % 13 ≠ 5 := by decide

theorem orientation_triangle_exclusion : (10 * 12) % 13 ≠ 9 := by decide

end Euler6.CancelledPairs13
