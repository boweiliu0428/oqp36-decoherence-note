module

public import Mathlib.Basic.Complex.BigOperators
public import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.Tactic.NormNum

/-!
# The exact two-copy minimum in the OQP 36 example

A one-copy history is a pair of bits, ordered 00, 01, 10, 11 in the paper.
For the specified complex matrix, only two entries in each row of the
Kronecker square have nonzero real part. This lets us minimize the event
weight one row at a time. The same even-parity event minimizes every row.
-/

public section

namespace OQP36

open scoped ComplexConjugate Kronecker

abbrev History := Bool × Bool
abbrev TwoHistory := History × History

/-- Flip the second outcome and stay in the same diagonal block of `D`. -/
def flip (s : History) : History := (s.1, !s.2)

/-- Parity of the two outcomes of one history. -/
def parity (s : History) : Bool := s.1 ^^ s.2

/-- In a row of `D`, the imaginary entry is +1/2 for even parity and −1/2 for odd. -/
private noncomputable def amplitude (s : History) : ℝ :=
  if parity s then -(1 / 2) else 1 / 2

/-- The normalized one-copy matrix of the note. Its diagonal is 1/4. -/
noncomputable def D : Matrix History History ℂ := fun s t =>
  ⟨if t = s then 1 / 4 else 0, if t = flip s then amplitude s else 0⟩

/-- The two-copy weight is the real part of the double event sum of `D ⊗ₖ D`. -/
noncomputable def twoCopyWeight (E : Finset TwoHistory) : ℝ :=
  (∑ s ∈ E, ∑ t ∈ E, (D ⊗ₖ D) s t).re

private theorem conj_D (s t : History) : conj (D s t) = D t s := by
  rcases s with ⟨h, u⟩
  rcases t with ⟨k, v⟩
  cases h <;> cases u <;> cases k <;> cases v <;>
    apply Complex.ext <;> norm_num [D, flip, amplitude, parity]

/-- Hermitian symmetry cancels the imaginary part for every event. -/
theorem twoCopyWeight_eq_eventSum (E : Finset TwoHistory) :
    (twoCopyWeight E : ℂ) = ∑ s ∈ E, ∑ t ∈ E, (D ⊗ₖ D) s t := by
  apply Complex.conj_eq_iff_re.mp
  simp only [map_sum, Matrix.kroneckerMap_apply, map_mul, conj_D]
  exact Finset.sum_comm

/-- The total parity is even exactly when the two one-copy parities agree. -/
def evenEvent : Finset TwoHistory :=
  Finset.univ.filter fun s => parity s.1 = parity s.2

theorem evenEvent_card : evenEvent.card = 8 := by decide

private def partner (s : TwoHistory) : TwoHistory := (flip s.1, flip s.2)

private theorem partner_mem (s : TwoHistory) : partner s ∈ evenEvent ↔ s ∈ evenEvent := by
  revert s
  decide

/-- The product of two entries supported at one index is supported at the pair. -/
private theorem mul_single (s t : TwoHistory) (a b : ℝ) :
    (if t.1 = s.1 then a else 0) * (if t.2 = s.2 then b else 0) =
      (if t = s then a * b else 0) := by
  by_cases h : t.1 = s.1 <;> by_cases k : t.2 = s.2 <;> simp [Prod.ext_iff, h, k]

private theorem amplitude_product (s : TwoHistory) :
    amplitude s.1 * amplitude s.2 = if s ∈ evenEvent then 1 / 4 else -(1 / 4) := by
  cases h : parity s.1 <;> cases k : parity s.2 <;> norm_num [amplitude, evenEvent, h, k]

private theorem tensor_re (s t : TwoHistory) :
    ((D ⊗ₖ D) s t).re =
      (if t = s then 1 / 16 else 0) -
      (if t = partner s then (if s ∈ evenEvent then 1 / 4 else -(1 / 4)) else 0) := by
  simp only [Matrix.kroneckerMap_apply, Complex.mul_re, D]
  erw [mul_single s t, mul_single (partner s) t, amplitude_product]
  norm_num

/-- A selected row contributes its diagonal and, if selected, its partner entry. -/
private noncomputable def rowWeight (E : Finset TwoHistory) (s : TwoHistory) : ℝ :=
  if s ∈ E then 1 / 16 -
    (if partner s ∈ E then (if s ∈ evenEvent then 1 / 4 else -(1 / 4)) else 0)
  else 0

private theorem weight_eq_sum (E : Finset TwoHistory) :
    twoCopyWeight E = ∑ s, rowWeight E s := by
  simp only [twoCopyWeight, Complex.re_sum, tensor_re, Finset.sum_sub_distrib,
    Finset.sum_ite_eq', rowWeight, Finset.sum_ite_mem, Finset.univ_inter, Finset.inter_self]

private theorem even_row (s : TwoHistory) :
    rowWeight evenEvent s = if s ∈ evenEvent then -(3 / 16) else 0 := by
  by_cases h : s ∈ evenEvent <;> norm_num [rowWeight, partner_mem, h]

/-- An even row can contribute as little as −3/16. An odd row contributes at least zero. -/
private theorem row_lower_bound (E : Finset TwoHistory) (s : TwoHistory) :
    rowWeight evenEvent s ≤ rowWeight E s := by
  rw [even_row, rowWeight]
  split_ifs <;> norm_num

theorem evenEvent_weight : twoCopyWeight evenEvent = -(3 / 2) := by
  rw [weight_eq_sum]
  simp [even_row, Finset.sum_ite_mem, evenEvent_card]
  norm_num

theorem twoCopyWeight_lower_bound (E : Finset TwoHistory) : -(3 / 2) ≤ twoCopyWeight E := by
  rw [← evenEvent_weight, weight_eq_sum, weight_eq_sum]
  exact Finset.sum_le_sum fun s _ => row_lower_bound E s

/-- The exact minimum over all subsets of the sixteen two-copy histories. -/
theorem twoCopyWeight_minimum : IsLeast (Set.range twoCopyWeight) (-(3 / 2)) :=
  ⟨⟨evenEvent, evenEvent_weight⟩, fun _ ⟨E, hE⟩ => hE ▸ twoCopyWeight_lower_bound E⟩

end OQP36
