import Std.Tactic

namespace Euler6.CubicFrobenius43

private def component (x : Nat) : Nat := (x ^ 3 + 12) % 43

theorem delta_squared : 12 ^ 2 % 43 = 15 := by decide

theorem difference_component_is_cubic :
    ∀ x : Fin 43, x.val ^ 6 % 43 = 16 →
      component x.val ≠ 0 ∧ component x.val ^ 14 % 43 = 1 := by decide

theorem sum_component_is_noncubic :
    ∀ r s : Fin 43, (r.val ^ 6 + s.val ^ 6) % 43 = 15 →
      component s.val ≠ 0 ∧ component s.val ^ 14 % 43 ≠ 1 := by native_decide

end Euler6.CubicFrobenius43
