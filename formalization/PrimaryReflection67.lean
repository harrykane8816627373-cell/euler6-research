import Std.Tactic

namespace Euler6.PrimaryReflection67

private def component (x : Nat) : Nat := (x ^ 3 + 17) % 67

theorem delta_squared : 17 ^ 2 % 67 = 21 := by decide

theorem difference_component_is_cubic :
    ∀ x : Fin 67, x.val ^ 6 % 67 = 22 →
      component x.val ≠ 0 ∧ component x.val ^ 22 % 67 = 1 := by native_decide

theorem sum_components_have_distinct_types :
    ∀ r s : Fin 67, (r.val ^ 6 + s.val ^ 6) % 67 = 21 →
      ((r.val ^ 6 % 67 = 24 ∧ s.val ^ 6 % 67 = 64) ∨
        (r.val ^ 6 % 67 = 64 ∧ s.val ^ 6 % 67 = 24)) ∧
      component r.val ≠ 0 ∧ component s.val ≠ 0 ∧
      (component r.val ^ 22 % 67 = 1 ↔ r.val ^ 6 % 67 = 64) ∧
      (component s.val ^ 22 % 67 = 1 ↔ s.val ^ 6 % 67 = 64) := by native_decide

end Euler6.PrimaryReflection67
