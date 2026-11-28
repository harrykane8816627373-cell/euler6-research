import Std.Tactic

namespace Euler6.Round3

-- This is the residue of x^4 - x^2*y^2 + y^4, expressed without negative naturals.
def quartic8 (x y : Fin 8) : Nat :=
  (8 + x.val ^ 4 + y.val ^ 4 - ((x.val * y.val) ^ 2 % 8)) % 8

theorem odd_pair_quartic8 :
    ∀ x y : Fin 8, x.val % 2 = 1 →
      quartic8 x y = if y.val % 4 = 2 then 5 else 1 := by decide

def quartic7 (t : Fin 7) : Nat :=
  (7 + t.val ^ 4 + 1 - (t.val ^ 2 % 7)) % 7

theorem quartic7_residues :
    ∀ t : Fin 7, t.val ≠ 0 →
      (quartic7 t = 1 ↔ t.val ^ 2 % 7 = 1) ∧
      (quartic7 t = 1 ∨ quartic7 t = 3 ∨ quartic7 t = 6) := by decide

theorem quartic7_square_only_one :
    ∀ t : Fin 7, t.val ≠ 0 →
      ((∃ y : Fin 7, y.val ^ 2 % 7 = quartic7 t) ↔ t.val ^ 2 % 7 = 1) := by decide

theorem three_color_triangle :
    ∀ a b c : Fin 3,
      ((if a = b then 0 else 1) + (if a = c then 0 else 1) +
       (if b = c then 0 else 1) : Nat) ≠ 1 := by decide

end Euler6.Round3
