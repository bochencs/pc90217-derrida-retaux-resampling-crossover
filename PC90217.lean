import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Normed.Ring.InfiniteSum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
The pair generating function, including its absolute-convergence requirement,
and the quantitative loss used in the dyadic uniqueness argument.
The parameters can be complex. Multiplication by uv avoids any convention
about division at the axes. Here n - 1 is truncated subtraction on naturals.
-/
noncomputable section
namespace PC90217

theorem cost (u : ℂ) (n : ℕ) :
    u * u^(n-1) = u^n + (u-1) * (0:ℂ)^n := by
  cases n with
  | zero => simp
  | succ k => simp [pow_succ, mul_comm]

def atom (w : ℕ × ℕ → ℂ) (u v : ℂ) (k : ℕ × ℕ) :=
  w k * u^k.1 * v^k.2

def pairAtom (w : ℕ × ℕ → ℂ) (u v : ℂ)
    (k : (ℕ × ℕ) × (ℕ × ℕ)) :=
  w k.1 * w k.2 * u^(k.1.1+k.2.1-1) * v^(k.1.2+k.2.2-1)

theorem square_sum {ι : Type} {f : ι → ℂ} {a : ℂ} (h : HasSum f a) (hf : Summable (fun i => ‖f i‖)) :
    HasSum (fun p : ι × ι => f p.1 * f p.2) (a^2) := by
  rw [pow_two]
  exact h.mul h (hf.mul_norm hf).of_norm

theorem pgf_step {w : ℕ × ℕ → ℂ} {u v a b c d : ℂ}
    (ha : HasSum (atom w u v) a) (hb : HasSum (atom w 0 v) b)
    (hc : HasSum (atom w u 0) c) (hd : HasSum (atom w 0 0) d)
    (hA : Summable (fun i => ‖atom w u v i‖)) (hB : Summable (fun i => ‖atom w 0 v i‖))
    (hC : Summable (fun i => ‖atom w u 0 i‖)) (hD : Summable (fun i => ‖atom w 0 0 i‖)) :
    HasSum (fun p => u*v * pairAtom w u v p)
      (a^2 + (u-1)*b^2 + (v-1)*c^2 + (u-1)*(v-1)*d^2) := by
  have H := (((square_sum ha hA).add ((square_sum hb hB).mul_left (u-1))).add
    ((square_sum hc hC).mul_left (v-1))).add ((square_sum hd hD).mul_left ((u-1)*(v-1)))
  convert H using 1
  funext p
  unfold pairAtom atom
  rw [show u*v * (w p.1 * w p.2 * u^(p.1.1+p.2.1-1) * v^(p.1.2+p.2.2-1)) =
       w p.1 * w p.2 * (u * u^(p.1.1+p.2.1-1)) * (v * v^(p.1.2+p.2.2-1)) by ring]
  rw [cost, cost]
  simp only [pow_add]
  ring

/-- Section 7.2. Transport a tilted threshold diagonal h by the critical
sibling weights w. The output position is k+i, so killing at zero costs
nothing in this sum. H is the input unshifted moment, V the input mass.
The output first moment before dividing by g is g times the input H+V. -/
theorem threshold_moment {h w : ℕ → ℝ} {H V g : ℝ}
    (hn : ∀ k, 0 ≤ h k) (wn : ∀ i, 0 ≤ w i)
    (hv : HasSum h V) (hh : HasSum (fun k : ℕ => (k:ℝ)*h k) H)
    (wg : HasSum w g) (critical : HasSum (fun i : ℕ => (i:ℝ)*w i) g) :
    HasSum (fun p : ℕ × ℕ => ((p.1:ℝ) + (p.2:ℝ)) * h p.1 * w p.2)
      ((H+V)*g) := by
  have a := hh.mul wg (hh.summable.mul_of_nonneg wg.summable
    (fun k => mul_nonneg (Nat.cast_nonneg k) (hn k)) wn)
  have b := hv.mul critical (hv.summable.mul_of_nonneg critical.summable hn
    (fun i => mul_nonneg (Nat.cast_nonneg i) (wn i)))
  rw [add_mul]
  convert a.add b using 1
  funext p
  ring

/-- A stationary first moment strictly below one forces zero mass.
This is the scalar implication of (27) used for the large-noise limit. -/
theorem stationary_mass {m a t : ℝ} (ht : 0 < t) (hm : m < 1)
    (h : 0 = (m-1)*a/t) : a = 0 := by
  have eq := (div_eq_zero_iff.mp h.symm).resolve_right ht.ne'
  exact (mul_eq_zero.mp eq).resolve_left (sub_ne_zero.mpr hm.ne)

/-- If P,Q are the two transported full envelopes, p,q their
    subkernel outputs, domination loses at least their common floor. -/
theorem overlap_loss {P Q p q m : ℝ}
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hpP : p ≤ P) (hqQ : q ≤ Q)
    (hmP : m ≤ P) (hmQ : m ≤ Q) : |p-q| ≤ P+Q-m := by
  rw [abs_le]
  constructor <;> linarith

/-- A positive uniform loss along all sufficiently early dyadic steps
    is incompatible with a nonnegative bounded normalized norm. -/
theorem no_dyadic_loss (f : ℕ → ℝ) (M δ : ℝ) (hδ : 0 < δ)
    (h0 : 0 ≤ f 0) (bound : ∀ i, f i ≤ M)
    (step : ∀ i, f i + δ ≤ f (i+1)) : False := by
  have grow : ∀ i : ℕ, (i : ℝ) * δ ≤ f i := by
    intro i
    induction i with
    | zero => simpa using h0
    | succ i ih =>
      rw [Nat.cast_succ, add_mul, one_mul]
      linarith [step i]
  obtain ⟨i, hi⟩ := exists_nat_gt (M / δ)
  exact (not_lt_of_ge ((grow i).trans (bound i))) ((div_lt_iff₀ hδ).mp hi)

end PC90217
