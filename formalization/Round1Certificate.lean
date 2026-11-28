import Std.Tactic

namespace Euler6.Round1

theorem sixth_mod8 :
    ∀ x : Fin 8, x.val ^ 6 % 8 = if x.val % 2 = 0 then 0 else 1 := by decide

theorem sixth_mod9 :
    ∀ x : Fin 9, x.val ^ 6 % 9 = if x.val % 3 = 0 then 0 else 1 := by decide

theorem sixth_mod7 :
    ∀ x : Fin 7, x.val ^ 6 % 7 = if x.val = 0 then 0 else 1 := by decide

theorem primitive_count_mod8 :
    ∀ (count : Fin 6) (rhs : Fin 2), count.val + rhs.val > 0 →
      count.val % 8 = rhs.val → count.val = 1 ∧ rhs.val = 1 := by decide

theorem primitive_count_mod9 :
    ∀ (count : Fin 6) (rhs : Fin 2), count.val + rhs.val > 0 →
      count.val % 9 = rhs.val → count.val = 1 ∧ rhs.val = 1 := by decide

theorem primitive_count_mod7 :
    ∀ (count : Fin 6) (rhs : Fin 2), count.val + rhs.val > 0 →
      count.val % 7 = rhs.val → count.val = 1 ∧ rhs.val = 1 := by decide

theorem mixed_parity_quartic_mod8 :
    ∀ (u v : Fin 8), (u.val + v.val) % 2 = 1 →
      (16 + 14 * u.val ^ 2 * v.val ^ 2 - (u.val ^ 4 % 8 + v.val ^ 4 % 8)) % 8 = 7 := by
  decide

set_option maxRecDepth 4096 in
theorem odd_quartic_mod16 :
    ∀ (u v : Fin 16), u.val % 2 = 1 → v.val % 2 = 1 →
      (32 + 14 * u.val ^ 2 * v.val ^ 2 - (u.val ^ 4 % 16 + v.val ^ 4 % 16)) % 16 = 12 := by
  decide

theorem residue7_not_square_mod8 : ∀ n : Fin 8, n.val ^ 2 % 8 ≠ 7 := by decide

theorem residue12_not_square_mod16 : ∀ n : Fin 16, n.val ^ 2 % 16 ≠ 12 := by decide

theorem no_two_summands_from_fermat_three
    (flt3 : ∀ x y z : Nat, 0 < x → 0 < y → 0 < z → x ^ 3 + y ^ 3 ≠ z ^ 3)
    (a b f : Nat) (ha : 0 < a) (hb : 0 < b) (hf : 0 < f) :
    a ^ 6 + b ^ 6 ≠ f ^ 6 := by
  have h := flt3 (a ^ 2) (b ^ 2) (f ^ 2)
    (Nat.pow_pos ha) (Nat.pow_pos hb) (Nat.pow_pos hf)
  simpa only [← Nat.pow_mul] using h

end Euler6.Round1
