import Std.Tactic

namespace Euler6.PrimaryPairCycles

private def component (p e x : Nat) : Nat := (x ^ 3 + e) % p

theorem mod31_mixed :
    ∀ r s : Fin 31, (r.val ^ 6 + s.val ^ 6) % 31 = 5 →
      ((r.val ^ 6 % 31 = 1 ∧ s.val ^ 6 % 31 = 4) ∨
        (r.val ^ 6 % 31 = 4 ∧ s.val ^ 6 % 31 = 1)) ∧
      component 31 6 r.val ≠ 0 ∧ component 31 6 s.val ≠ 0 ∧
      (component 31 6 r.val ^ 10 % 31 = 1 ↔ r.val ^ 6 % 31 = 4) ∧
      (component 31 6 s.val ^ 10 % 31 = 1 ↔ s.val ^ 6 % 31 = 4) := by native_decide

theorem mod67_mixed :
    ∀ r s : Fin 67, (r.val ^ 6 + s.val ^ 6) % 67 = 4 →
      ((r.val ^ 6 % 67 = 9 ∧ s.val ^ 6 % 67 = 62) ∨
        (r.val ^ 6 % 67 = 62 ∧ s.val ^ 6 % 67 = 9)) ∧
      component 67 2 r.val ≠ 0 ∧ component 67 2 s.val ≠ 0 ∧
      (component 67 2 r.val ^ 22 % 67 = 1 ↔ r.val ^ 6 % 67 = 9) ∧
      (component 67 2 s.val ^ 22 % 67 = 1 ↔ s.val ^ 6 % 67 = 9) := by native_decide

theorem no_triangle_with_three_opposite_signs :
    ∀ a b c : Bool, a ≠ b → b ≠ c → a = c := by decide

private def different (a b : Bool) : Nat := if a = b then 0 else 1

theorem four_vertex_cut_sizes :
    ∀ a b c d : Bool,
      let total := different a b + different a c + different a d +
        different b c + different b d + different c d
      total = 0 ∨ total = 3 ∨ total = 4 := by decide

end Euler6.PrimaryPairCycles
