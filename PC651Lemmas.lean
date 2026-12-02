/-
  PC651Lemmas.lean
  Standalone Lean 4 (v4.36.0) machine-checked algebraic and order lemmas
  supporting the partial resolution of Physics Commons PC-651
  ("Monotonicity of the Ising heat-bath spectral gap in ferromagnetic couplings").

  Zero external dependencies; compiles directly with:
    lean PC651Lemmas.lean
-/

namespace PC651

/-! ### 1. Theorem 1: Kernel Numerator Factorization and Positivity -/

/-- Algebraic factorization of the numerator of `d/dX psi_Y(X)`:
    `[u(1 + c*u) + c(u^2 - 1)] * (u + c) - 2*(u^2 - 1)*(1 + c*u)`
    equals `(2*c^2 - 1)*u^2 + 2*c*u - c^2 + 2`. -/
theorem psi_deriv_num_eq (u c : Int) :
    (u * (1 + c * u) + c * (u * u - 1)) * (u + c) - 2 * (u * u - 1) * (1 + c * u) =
      (2 * c * c - 1) * u * u + 2 * c * u - c * c + 2 := by
  have lhs_exp :
      (u * (1 + c * u) + c * (u * u - 1)) * (u + c) - 2 * (u * u - 1) * (1 + c * u) =
        u * u + u * c + u * (c * u) * u + u * (c * u) * c +
          c * (u * u) * u + c * (u * u) * c - c * u - c * c -
          (2 * (u * u) + 2 * (u * u) * (c * u) - 2 - 2 * (c * u)) := by
    simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul, Int.mul_one]
    omega
  have m1 : u * (c * u) * u = c * (u * u * u) := by ac_rfl
  have m2 : c * (u * u) * u = c * (u * u * u) := by ac_rfl
  have m3 : 2 * (u * u) * (c * u) = 2 * (c * (u * u * u)) := by ac_rfl
  have m4 : u * (c * u) * c = c * c * u * u := by ac_rfl
  have m5 : c * (u * u) * c = c * c * u * u := by ac_rfl
  have m6 : c * u = u * c := by ac_rfl
  have m7 : (2 * c * c - 1) * u * u = 2 * (c * c * u * u) - u * u := by
    simp only [Int.sub_mul, Int.one_mul]
    have : 2 * c * c * u * u = 2 * (c * c * u * u) := by ac_rfl
    rw [this]
  have m8 : 2 * c * u = 2 * (u * c) := by ac_rfl
  rw [lhs_exp, m1, m2, m3, m4, m5, m6, m7, m8]
  omega

/-- Excess over `(c + 1)^2` factors as `(2*c^2 - 1)*(u^2 - 1) + 2*c*(u - 1)`. -/
theorem psi_deriv_num_excess (u c : Int) :
    (2 * c * c - 1) * u * u + 2 * c * u - c * c + 2 - (c + 1) * (c + 1) =
      (2 * c * c - 1) * (u * u - 1) + 2 * c * (u - 1) := by
  have h1 : (c + 1) * (c + 1) = c * c + 2 * c + 1 := by
    simp only [Int.mul_add, Int.add_mul, Int.mul_one, Int.one_mul]
    omega
  have h2 : (2 * c * c - 1) * (u * u - 1) = (2 * c * c - 1) * u * u - (2 * c * c - 1) := by
    simp only [Int.mul_sub, Int.mul_one, Int.mul_assoc]
  have h3 : 2 * c * (u - 1) = 2 * c * u - 2 * c := by
    simp only [Int.mul_sub, Int.mul_one]
  have h4 : 2 * c * c = 2 * (c * c) := by ac_rfl
  rw [h1, h2, h3, h4]
  omega

/-- For `u ≥ 1` and `c ≥ 1`, the kernel derivative numerator satisfies
    `(2*c^2 - 1)*u^2 + 2*c*u - c^2 + 2 ≥ (c + 1)^2 > 0`. -/
theorem psi_deriv_num_ge (u c : Int) (hu : 1 ≤ u) (hc : 1 ≤ c) :
    (c + 1) * (c + 1) ≤ (2 * c * c - 1) * u * u + 2 * c * u - c * c + 2 ∧
      0 < (2 * c * c - 1) * u * u + 2 * c * u - c * c + 2 := by
  have hc2 : 1 ≤ c * c := by
    have : 1 * 1 ≤ c * c := Int.mul_le_mul hc hc (by omega) (by omega)
    omega
  have h2c2 : 1 ≤ 2 * c * c - 1 := by
    have : 2 * c * c = 2 * (c * c) := Int.mul_assoc 2 c c
    omega
  have hu2 : 0 ≤ u * u - 1 := by
    have : 1 * 1 ≤ u * u := Int.mul_le_mul hu hu (by omega) (by omega)
    omega
  have hu1 : 0 ≤ u - 1 := by omega
  have hc0 : 0 ≤ 2 * c := by omega
  have hp1 : 0 ≤ (2 * c * c - 1) * (u * u - 1) := Int.mul_nonneg (by omega) hu2
  have hp2 : 0 ≤ 2 * c * (u - 1) := Int.mul_nonneg hc0 hu1
  have hex := psi_deriv_num_excess u c
  have hge : (c + 1) * (c + 1) ≤ (2 * c * c - 1) * u * u + 2 * c * u - c * c + 2 := by omega
  have hcp1 : 0 < (c + 1) * (c + 1) := Int.mul_pos (by omega) (by omega)
  exact ⟨hge, by omega⟩


/-! ### 2. Theorem 2: Uniform-Star Algebraic Pillars -/

/-- Exact rearrangement of `B(r) + B(k - 1 - r)` under `p + q = s` (normalized `s = 1`):
    `(p*g_r1 + q*g_r) + (p*g_kr + q*g_k1r) = q*(g_r1 + g_k1r) + q*(g_r + g_kr) + (p - q)*(g_r1 + g_kr)`. -/
theorem star_B_sum_identity (p q g_r1 g_r g_kr g_k1r : Int) :
    (p * g_r1 + q * g_r) + (p * g_kr + q * g_k1r) =
      q * (g_r1 + g_k1r) + q * (g_r + g_kr) + (p - q) * (g_r1 + g_kr) := by
  simp only [Int.mul_add, Int.sub_mul]
  omega

/-- Pairing positivity lemma for Theorem 2:
    if `w1 > w2 > 0`, `B1 > 0`, and `B1 + B2 > 0`, then `w1*B1 + w2*B2 > 0`. -/
theorem star_pairing_pos (w1 w2 B1 B2 : Int)
    (hw : w2 < w1) (hw2 : 0 < w2) (hB1 : 0 < B1) (hBsum : 0 < B1 + B2) :
    0 < w1 * B1 + w2 * B2 := by
  have hid : w1 * B1 + w2 * B2 = (w1 - w2) * B1 + w2 * (B1 + B2) := by
    simp only [Int.sub_mul, Int.mul_add]
    omega
  rw [hid]
  have h1 : 0 < (w1 - w2) * B1 := Int.mul_pos (by omega) hB1
  have h2 : 0 < w2 * (B1 + B2) := Int.mul_pos hw2 hBsum
  omega

/-- Strict positivity of `B_r - A_r` in Step 3 of Theorem 2 (cleared by scale factor `S > 0`):
    if `t > 0`, `p > q`, `0 < cbar < S`, `e_pos > S`, `e_neg < S`, then
    `t*(p - q) + (S - cbar)*(S - e_neg) + cbar*(e_pos - S) > 0`. -/
theorem star_Br_sub_Ar_pos (t p q cbar S e_pos e_neg : Int)
    (ht : 0 < t) (hpq : q < p)
    (hc1 : 0 < cbar) (hc2 : cbar < S)
    (hep : S < e_pos) (hen : e_neg < S) :
    0 < t * (p - q) + (S - cbar) * (S - e_neg) + cbar * (e_pos - S) := by
  have h1 : 0 < t * (p - q) := Int.mul_pos ht (by omega)
  have h2 : 0 < (S - cbar) * (S - e_neg) := Int.mul_pos (by omega) (by omega)
  have h3 : 0 < cbar * (e_pos - S) := Int.mul_pos hc1 (by omega)
  omega

/-- Completing-the-square identity for diagonal dominance in Theorem 2 (for scale `S`, e.g. `S = 1`):
    if `x1^2 = kmp * p`, `y1^2 = r * q`, `x2^2 = km1p * p`, `y2^2 = (r + S) * q`,
    `kmp = km1p + S`, and `p + q = S`, then
    `2 * ((r + S) * q + kmp * p - x1 * y1 - x2 * y2) = (x1 - y1)^2 + (x2 - y2)^2 + S^2`. -/
theorem star_complete_square_identity
    (p q r kmp km1p S x1 y1 x2 y2 : Int)
    (hx1 : x1 * x1 = kmp * p)
    (hy1 : y1 * y1 = r * q)
    (hx2 : x2 * x2 = km1p * p)
    (hy2 : y2 * y2 = (r + S) * q)
    (hk : kmp = km1p + S)
    (hpq : p + q = S) :
    2 * ((r + S) * q + kmp * p - x1 * y1 - x2 * y2) =
      (x1 - y1) * (x1 - y1) + (x2 - y2) * (x2 - y2) + S * S := by
  have hsq1 : (x1 - y1) * (x1 - y1) = x1 * x1 + y1 * y1 - 2 * (x1 * y1) := by
    simp only [Int.sub_mul, Int.mul_sub, Int.mul_comm y1 x1]
    omega
  have hsq2 : (x2 - y2) * (x2 - y2) = x2 * x2 + y2 * y2 - 2 * (x2 * y2) := by
    simp only [Int.sub_mul, Int.mul_sub, Int.mul_comm y2 x2]
    omega
  have hkmp : km1p * p = kmp * p - S * p := by
    rw [hk]
    simp only [Int.add_mul]
    omega
  have hrq : r * q = (r + S) * q - S * q := by
    simp only [Int.add_mul]
    omega
  have hxsum : x1 * x1 + x2 * x2 = 2 * (kmp * p) - S * p := by
    rw [hx1, hx2, hkmp]
    omega
  have hysum : y1 * y1 + y2 * y2 = 2 * ((r + S) * q) - S * q := by
    rw [hy1, hy2, hrq]
    omega
  have hS : S * p + S * q = S * S := by
    rw [← Int.mul_add, hpq]
  rw [hsq1, hsq2]
  omega


/-! ### 3. Theorem 3: Bridge-Edge Hyperbolic Identity -/

/-- Algebraic core of the Theorem 3 bridge-edge identity:
    given `ch^2 - sh^2 = 1` and `cJ^2 - sJ^2 = 1`, we have
    `(ch * cJ)^2 - (sh * sJ)^2 = ch^2 + sJ^2` and `ch^2 ≤ ch^2 + sJ^2`. -/
theorem bridge_denom_identity (ch sh cJ sJ : Int)
    (h1 : ch * ch - sh * sh = 1) (h2 : cJ * cJ - sJ * sJ = 1) :
    (ch * cJ) * (ch * cJ) - (sh * sJ) * (sh * sJ) = ch * ch + sJ * sJ ∧
      ch * ch ≤ ch * ch + sJ * sJ := by
  have hc2 : cJ * cJ = 1 + sJ * sJ := by omega
  have hs2 : sh * sh = ch * ch - 1 := by omega
  have hprod1 : (ch * cJ) * (ch * cJ) = (ch * ch) * (cJ * cJ) := by ac_rfl
  have hprod2 : (sh * sJ) * (sh * sJ) = (sh * sh) * (sJ * sJ) := by ac_rfl
  have heq : (ch * cJ) * (ch * cJ) - (sh * sJ) * (sh * sJ) = ch * ch + sJ * sJ := by
    rw [hprod1, hprod2, hc2, hs2]
    simp only [Int.mul_add, Int.sub_mul, Int.mul_one, Int.one_mul]
    omega
  have hsJ2 : 0 ≤ sJ * sJ := by
    rcases Int.le_total 0 sJ with hpos | hneg
    · exact Int.mul_nonneg hpos hpos
    · have := Int.mul_nonneg (Int.neg_nonneg.mpr hneg) (Int.neg_nonneg.mpr hneg)
      simpa [Int.neg_mul, Int.mul_neg, Int.neg_neg] using this
  exact ⟨heq, by omega⟩

end PC651
