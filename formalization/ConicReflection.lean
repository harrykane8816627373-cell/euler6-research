import Std.Tactic

/- The finite last step of geometry/conic_reflection.md. The polynomial
   differentiation and the valuation argument are outside this file. -/
namespace Euler6.ConicReflection

abbrev F := Fin 3

def xKernel (a b c d : F) : Prop :=
  2*c + d = 0 ∧ 2*a + 2*c = 0 ∧ 2*a + b + c = 0

def yKernel (e f g h : F) : Prop :=
  2*e + h = 0 ∧ e + f = 0 ∧ e + 2*f + g = 0

def mixed (a b c e f g : F) : F := (a + 2*b)*e + c*(f + 2*g)

theorem xLine : ∀ a b c d : F, xKernel a b c d →
    a = 2*d ∧ b = d ∧ c = d := by
  unfold xKernel
  decide

theorem yLine : ∀ e f g h : F, yKernel e f g h →
    e = h ∧ f = 2*h ∧ g = h := by
  unfold yKernel
  decide

theorem obstruction (a b c d e f g h : F)
    (hx : xKernel a b c d) (hy : yKernel e f g h)
    (hq : mixed a b c e f g = 0) :
    (a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0) ∨
    (e = 0 ∧ f = 0 ∧ g = 0 ∧ h = 0) := by
  obtain ⟨ha, hb, hc⟩ := xLine a b c d hx
  obtain ⟨he, hf, hg⟩ := yLine e f g h hy
  rw [ha, hb, hc, he, hf, hg] at hq ⊢
  clear hx hy ha hb hc he hf hg a b c e f g
  revert hq
  revert d h
  decide

end Euler6.ConicReflection
