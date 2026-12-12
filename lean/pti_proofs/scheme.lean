/-
PTI-KEM, machine-checked algebra.

Index types: `v` (complement coordinates) and `o` (the `d` coordinates of the planted space), so
`n = v ⊕ o`. Everything is over an arbitrary commutative ring `R` (in particular `F_q`), except
the zero-diagonal and rank lemmas, which need `2` invertible / a field.

What is proven:
* key generation yields *alternating* public forms on which `V = colspan [O'; I]` is totally
  isotropic (the planted model of Liu–Qiao–Tang–Zhang);
* the ciphertext error `X J Xᵀ` is alternating and its restriction to `V` has rank `≤ r`;
* restricting the ciphertext to `V` removes every public form;
* decapsulation's linear system is always satisfied by the sender's `s`, and `s` is its only
  solution when the system is injective.
-/
import Mathlib.Data.Matrix.Block
import Mathlib.Data.Matrix.ColumnRowPartitioned
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

open Matrix

set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

namespace PTI

variable {R : Type*} [CommRing R]
variable {v o r w ι : Type*} [Fintype v] [Fintype o] [Fintype r] [Fintype w]
variable [DecidableEq v] [DecidableEq o] [DecidableEq r]

/-! ## Key generation -/

/-- A public form in blocks: `[[P1, P2], [-P2ᵀ, P3]]` (alternating when `P1`, `P3` are). -/
def form (P1 : Matrix v v R) (P2 : Matrix v o R) (P3 : Matrix o o R) : Matrix (v ⊕ o) (v ⊕ o) R :=
  fromBlocks P1 P2 (-P2ᵀ) P3

/-- Basis `B = [O'; I]` of the planted subspace `V`. -/
def basisV (Op : Matrix v o R) : Matrix (v ⊕ o) o R := fromRows Op 1

/-- Decapsulation's change of basis `M = [[I, O'], [0, I]]`. -/
def M (Op : Matrix v o R) : Matrix (v ⊕ o) (v ⊕ o) R := fromBlocks 1 Op 0 1

/-- The block forced by key generation (SPEC §2): `P3 = -(O'ᵀ (P1 O' + P2) - P2ᵀ O')`. -/
def P3of (Op : Matrix v o R) (P1 : Matrix v v R) (P2 : Matrix v o R) : Matrix o o R :=
  -(Opᵀ * (P1 * Op + P2) - P2ᵀ * Op)

theorem congr_vo (Op : Matrix v o R) (P1 : Matrix v v R) (P2 : Matrix v o R) (P3 : Matrix o o R) :
    ((M Op)ᵀ * form P1 P2 P3 * M Op).toBlocks₁₂ = P1 * Op + P2 := by
  simp [M, form, fromBlocks_transpose, fromBlocks_multiply, Matrix.add_mul]

theorem congr_oo (Op : Matrix v o R) (P1 : Matrix v v R) (P2 : Matrix v o R) (P3 : Matrix o o R) :
    ((M Op)ᵀ * form P1 P2 P3 * M Op).toBlocks₂₂ = Opᵀ * (P1 * Op + P2) - P2ᵀ * Op + P3 := by
  simp [M, form, fromBlocks_transpose, fromBlocks_multiply, Matrix.mul_add, Matrix.add_mul,
    Matrix.mul_assoc, Matrix.neg_mul, sub_eq_add_neg]
  abel

theorem keygen_oo_zero (Op : Matrix v o R) (P1 : Matrix v v R) (P2 : Matrix v o R) :
    ((M Op)ᵀ * form P1 P2 (P3of Op P1 P2) * M Op).toBlocks₂₂ = 0 := by
  rw [congr_oo, P3of]; abel

theorem restrict_eq_block (Op : Matrix v o R) (A : Matrix (v ⊕ o) (v ⊕ o) R) :
    (basisV Op)ᵀ * A * basisV Op = ((M Op)ᵀ * A * M Op).toBlocks₂₂ := by
  rw [← fromBlocks_toBlocks A]
  simp [basisV, M, fromBlocks_transpose, fromBlocks_multiply, transpose_fromRows,
    fromCols_mul_fromBlocks, fromCols_mul_fromRows]

/-- **Planted isotropy.** Every public form vanishes on `V`. -/
theorem isotropic (Op : Matrix v o R) (P1 : Matrix v v R) (P2 : Matrix v o R) :
    (basisV Op)ᵀ * form P1 P2 (P3of Op P1 P2) * basisV Op = 0 := by
  rw [restrict_eq_block, keygen_oo_zero]

/-- The forced block is skew-symmetric whenever `P1` is. -/
theorem P3of_skew (Op : Matrix v o R) (P1 : Matrix v v R) (P2 : Matrix v o R) (h1 : P1ᵀ = -P1) :
    (P3of Op P1 P2)ᵀ = -P3of Op P1 P2 := by
  simp [P3of, Matrix.transpose_sub, Matrix.transpose_add, Matrix.transpose_mul, Matrix.mul_add,
    Matrix.mul_assoc, h1, Matrix.neg_mul, Matrix.mul_neg]
  abel

/-- **The public forms are skew-symmetric.** -/
theorem form_skew (Op : Matrix v o R) (P1 : Matrix v v R) (P2 : Matrix v o R) (h1 : P1ᵀ = -P1) :
    (form P1 P2 (P3of Op P1 P2))ᵀ = -form P1 P2 (P3of Op P1 P2) := by
  rw [form, fromBlocks_transpose, P3of_skew Op P1 P2 h1, h1, fromBlocks_neg]
  simp

/-- Skew-symmetric matrices have zero diagonal when `2` is invertible (so they are alternating:
`xᵀ A x = 0`). Over `F_q` with `q` odd this is automatic. -/
theorem diag_zero_of_skew [Invertible (2 : R)] {n : Type*} (A : Matrix n n R) (h : Aᵀ = -A) (i : n) :
    A i i = 0 := by
  have h1 : A i i = -A i i := by simpa using congr_fun (congr_fun h i) i
  have h2 : (2 : R) * A i i = 0 := by rw [two_mul]; nth_rewrite 2 [h1]; exact add_neg_cancel _
  simpa using congr_arg (⅟(2 : R) * ·) h2

/-! ## Encapsulation: the error -/

/-- With `Jᵀ = -J` (the symplectic matrix), the error `E = X J Xᵀ` is skew-symmetric. -/
theorem error_skew {n : Type*} [Fintype n] (X : Matrix n r R) (J : Matrix r r R) (hJ : Jᵀ = -J) :
    (X * J * Xᵀ)ᵀ = -(X * J * Xᵀ) := by
  simp [Matrix.transpose_mul, hJ, Matrix.mul_assoc, Matrix.neg_mul, Matrix.mul_neg]

/-- **Core identity.** Restricting `C = Σ s_k A_k + E` to `V` leaves only the error. -/
theorem projection_identity {n k : Type*} [Fintype n] [Fintype k]
    (B : Matrix n k R) (A : ι → Matrix n n R) (s : ι → R) (E : Matrix n n R) (S : Finset ι)
    (hiso : ∀ i ∈ S, Bᵀ * A i * B = 0) :
    Bᵀ * (∑ i ∈ S, s i • A i + E) * B = Bᵀ * E * B := by
  rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_sum, Matrix.sum_mul]
  have : ∀ i ∈ S, Bᵀ * (s i • A i) * B = 0 := fun i hi => by
    rw [Matrix.mul_smul, Matrix.smul_mul, hiso i hi, smul_zero]
  rw [Finset.sum_eq_zero this, zero_add]

/-- The restricted error has rank at most `r` (so `C|_V` has rank `≤ r` while `d > r`). -/
theorem restricted_error_rank {K : Type*} [Field K] {n k : Type*} [Fintype n] [Fintype k]
    [DecidableEq k] (B : Matrix n k K) (X : Matrix n r K) (J : Matrix r r K) :
    (Bᵀ * (X * J * Xᵀ) * B).rank ≤ Fintype.card r := by
  have : Bᵀ * (X * J * Xᵀ) * B = (Bᵀ * X) * (J * (Xᵀ * B)) := by simp [Matrix.mul_assoc]
  rw [this]
  exact (Matrix.rank_mul_le_left _ _).trans (Matrix.rank_le_card_width _)

/-! ## Decapsulation -/

section blocks
variable {a b c e : Type*}
lemma toBlocks₁₂_add (A B : Matrix (a ⊕ b) (c ⊕ e) R) :
    (A + B).toBlocks₁₂ = A.toBlocks₁₂ + B.toBlocks₁₂ := by ext; simp [toBlocks₁₂]
lemma toBlocks₂₂_add (A B : Matrix (a ⊕ b) (c ⊕ e) R) :
    (A + B).toBlocks₂₂ = A.toBlocks₂₂ + B.toBlocks₂₂ := by ext; simp [toBlocks₂₂]
lemma toBlocks₁₂_sum (S : Finset ι) (s : ι → R) (A : ι → Matrix (a ⊕ b) (c ⊕ e) R) :
    (∑ i ∈ S, s i • A i).toBlocks₁₂ = ∑ i ∈ S, s i • (A i).toBlocks₁₂ := by
  ext; simp [toBlocks₁₂, Matrix.sum_apply]
lemma toBlocks₂₂_sum (S : Finset ι) (s : ι → R) (A : ι → Matrix (a ⊕ b) (c ⊕ e) R) :
    (∑ i ∈ S, s i • A i).toBlocks₂₂ = ∑ i ∈ S, s i • (A i).toBlocks₂₂ := by
  ext; simp [toBlocks₂₂, Matrix.sum_apply]
end blocks

lemma error_blocks (Zv : Matrix v r R) (Zo : Matrix o r R) (D : Matrix r r R) :
    (fromRows Zv Zo * D * (fromRows Zv Zo)ᵀ).toBlocks₁₂ = Zv * D * Zoᵀ ∧
    (fromRows Zv Zo * D * (fromRows Zv Zo)ᵀ).toBlocks₂₂ = Zo * D * Zoᵀ := by
  simp [transpose_fromRows, fromRows_mul, toBlocks₁₂, toBlocks₂₂]
  exact ⟨rfl, rfl⟩

/-- **Key step.** If `Zo` has a left inverse and `D` is invertible, then the kernel of the
restricted error `Zo D Zoᵀ` also kills the mixed error block `Zv D Zoᵀ`. -/
theorem kernel_transfer (Zv : Matrix v r R) (Zo : Matrix o r R) (D Dinv : Matrix r r R)
    (L : Matrix r o R) (N : Matrix o w R) (hL : L * Zo = 1) (hD : Dinv * D = 1)
    (hN : Zo * D * Zoᵀ * N = 0) : Zv * D * Zoᵀ * N = 0 := by
  have h1 : Zoᵀ * N = 0 := by
    calc Zoᵀ * N = (Dinv * ((L * Zo) * D)) * (Zoᵀ * N) := by
            rw [hL, Matrix.one_mul, hD, Matrix.one_mul]
      _ = Dinv * L * (Zo * D * Zoᵀ * N) := by simp only [Matrix.mul_assoc]
      _ = 0 := by rw [hN, Matrix.mul_zero]
  rw [Matrix.mul_assoc, h1, Matrix.mul_zero]

theorem decaps_system (S : Finset ι) (s : ι → R) (F : ι → Matrix (v ⊕ o) (v ⊕ o) R)
    (hF : ∀ i ∈ S, (F i).toBlocks₂₂ = 0)
    (Zv : Matrix v r R) (Zo : Matrix o r R) (D Dinv : Matrix r r R) (L : Matrix r o R)
    (N : Matrix o w R) (hL : L * Zo = 1) (hD : Dinv * D = 1)
    (hN : (∑ i ∈ S, s i • F i + fromRows Zv Zo * D * (fromRows Zv Zo)ᵀ).toBlocks₂₂ * N = 0) :
    (∑ i ∈ S, s i • F i + fromRows Zv Zo * D * (fromRows Zv Zo)ᵀ).toBlocks₁₂ * N =
      ∑ i ∈ S, s i • ((F i).toBlocks₁₂ * N) := by
  obtain ⟨e12, e22⟩ := error_blocks Zv Zo D
  have hsum : ∑ i ∈ S, s i • (F i).toBlocks₂₂ = 0 :=
    Finset.sum_eq_zero fun i hi => by rw [hF i hi, smul_zero]
  rw [toBlocks₂₂_add, toBlocks₂₂_sum, hsum, zero_add, e22] at hN
  rw [toBlocks₁₂_add, toBlocks₁₂_sum, e12, Matrix.add_mul,
    kernel_transfer Zv Zo D Dinv L N hL hD hN, add_zero, Matrix.sum_mul]
  simp [Matrix.smul_mul]

/-- **Decapsulation correctness, end to end.** For honestly generated alternating public forms,
a ciphertext `C = Σ s_i A_i + X J Xᵀ` (`J` invertible), and the decapsulation change of basis:
if the rows of `Mᵀ X` belonging to `V` have full column rank, every `N` in the kernel of the
restricted ciphertext satisfies `C'_vo N = Σ s_i F_i N` with the secret `F_i = P1_i O' + P2_i`. -/
theorem decaps_finds_s (Op : Matrix v o R) (S : Finset ι) (s : ι → R)
    (P1 : ι → Matrix v v R) (P2 : ι → Matrix v o R)
    (X : Matrix (v ⊕ o) r R) (J Jinv : Matrix r r R) (L : Matrix r o R) (N : Matrix o w R)
    (hL : L * ((M Op)ᵀ * X).toRows₂ = 1) (hJ : Jinv * J = 1)
    (hN : ((M Op)ᵀ * (∑ i ∈ S, s i • form (P1 i) (P2 i) (P3of Op (P1 i) (P2 i)) + X * J * Xᵀ)
            * M Op).toBlocks₂₂ * N = 0) :
    ((M Op)ᵀ * (∑ i ∈ S, s i • form (P1 i) (P2 i) (P3of Op (P1 i) (P2 i)) + X * J * Xᵀ)
        * M Op).toBlocks₁₂ * N = ∑ i ∈ S, s i • ((P1 i * Op + P2 i) * N) := by
  set Z := (M Op)ᵀ * X
  have hC : (M Op)ᵀ * (∑ i ∈ S, s i • form (P1 i) (P2 i) (P3of Op (P1 i) (P2 i)) + X * J * Xᵀ)
        * M Op = ∑ i ∈ S, s i • ((M Op)ᵀ * form (P1 i) (P2 i) (P3of Op (P1 i) (P2 i)) * M Op)
          + fromRows Z.toRows₁ Z.toRows₂ * J * (fromRows Z.toRows₁ Z.toRows₂)ᵀ := by
    rw [fromRows_toRows, Matrix.mul_add, Matrix.add_mul, Matrix.mul_sum, Matrix.sum_mul]
    congr 1
    · exact Finset.sum_congr rfl fun i _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
    · simp [Z, Matrix.transpose_mul, Matrix.mul_assoc]
  rw [hC] at hN ⊢
  rw [decaps_system S s _ (fun i _ => keygen_oo_zero Op (P1 i) (P2 i)) _ _ J Jinv L N hL hJ hN]
  simp [congr_vo]

/-- **Uniqueness.** If the system is injective (the code checks rank `= m`), `s` is its only
solution, so decapsulation returns exactly the sender's `s`. -/
theorem decaps_unique {G : ι → Matrix v w R} (S : Finset ι) (s t : ι → R) (b : Matrix v w R)
    (hinj : ∀ a a' : ι → R, ∑ i ∈ S, a i • G i = ∑ i ∈ S, a' i • G i → ∀ i ∈ S, a i = a' i)
    (hs : ∑ i ∈ S, s i • G i = b) (ht : ∑ i ∈ S, t i • G i = b) : ∀ i ∈ S, t i = s i :=
  hinj t s (ht.trans hs.symm)

/-- Why the parameters need `m ≤ n - d`: for `x ∈ V`, every `A_k x` is orthogonal to `V`. -/
theorem images_orthogonal {n k : Type*} [Fintype n] [Fintype k]
    (B : Matrix n k R) (A : Matrix n n R) (hiso : Bᵀ * A * B = 0) (y : k → R) :
    Bᵀ *ᵥ (A *ᵥ (B *ᵥ y)) = 0 := by
  rw [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, hiso, Matrix.zero_mulVec]

end PTI
