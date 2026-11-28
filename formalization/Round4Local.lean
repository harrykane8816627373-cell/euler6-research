import Std.Tactic

namespace Euler6.Round4

private def sixth31 (i : Fin 6) : Nat :=
  match i.val with
  | 0 => 0
  | 1 => 1
  | 2 => 2
  | 3 => 4
  | 4 => 8
  | _ => 16

theorem sixth_residue31 :
    ∀ x : Fin 31, ∃ i : Fin 6, x.val ^ 6 % 31 = sixth31 i := by decide

set_option maxRecDepth 8192 in
set_option maxHeartbeats 2000000 in
theorem four_terms_no_primitive_zero31 :
    ∀ a b c d : Fin 6, a.val + b.val + c.val + d.val > 0 →
      (sixth31 a + sixth31 b + sixth31 c + sixth31 d) % 31 ≠ 0 := by decide

private def bit (x : Bool) : Nat := if x then 1 else 0

-- The choices select one edge from 12|34, 13|24, and 14|23, respectively.
theorem complementary_edge_shapes :
    ∀ a b c : Bool,
      let d1 := bit a + bit b + bit c
      let d2 := bit a + bit (!b) + bit (!c)
      let d3 := bit (!a) + bit b + bit (!c)
      let d4 := bit (!a) + bit (!b) + bit c
      (d1 = 3 ∨ d2 = 3 ∨ d3 = 3 ∨ d4 = 3) ∨
      (d1 = 0 ∨ d2 = 0 ∨ d3 = 0 ∨ d4 = 0) := by decide

end Euler6.Round4
