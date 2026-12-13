import M102_Shift
import M146_Quiet
import M261_Endpoint

namespace VerifiedMaxFlow.DualBarrier

open Classical Finset
open Route1
open Route1.Coarea Route1.SpanCut Route1.Scan Route1.Endpoint Route1.Quiet
open Route1.Isolation Route1.Fibers Route1.TransportTie

noncomputable section

variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}

-- M102 truncated logarithmic barrier L_τ(s).
def Ltau (tau s : ℝ) : ℝ :=
  if tau ≤ s then Real.log s else Real.log tau + s / tau - 1

-- True reciprocal response f_τ(s) = 1 / max(s, τ).
def resp (tau s : ℝ) : ℝ := 1 / max s tau

-- Barrier objective Q_λ(y) = λ * (d · y) + ∑_e L_τ(slack_e(y)).
def Qval (tau lam : ℝ) (a b : E → V) (d : V → ℝ) (c : E → ℝ) (x : Seed E r)
    (y : V → ℝ) : ℝ :=
  lam * dot d y + ∑ e : E, Ltau tau (slack a b c x y e)

theorem Ltau_le_self {tau s : ℝ} (htau0 : 0 < tau) (htau1 : tau ≤ 1) :
    Ltau tau s ≤ max 0 s := by
  unfold Ltau
  split_ifs with h
  · have hs : 0 < s := lt_of_lt_of_le htau0 h
    have hlog : Real.log s ≤ s - 1 := Real.log_le_sub_one_of_pos hs
    have hms : s ≤ max 0 s := le_max_right 0 s
    linarith
  · have hlog : Real.log tau ≤ 0 := Real.log_nonpos htau0.le htau1
    rcases le_total s 0 with hs | hs
    · have hdiv : s / tau ≤ 0 := div_nonpos_of_nonpos_of_nonneg hs htau0.le
      have h0 : 0 ≤ max 0 s := le_max_left 0 s
      linarith
    · have hst : s / tau ≤ 1 := (div_le_one htau0).mpr (le_of_not_ge h)
      have h0 : 0 ≤ max 0 s := le_max_left 0 s
      linarith

theorem Ltau_neg_le {tau s : ℝ} (htau0 : 0 < tau) (htau1 : tau ≤ 1) (hs : s ≤ 0) :
    Ltau tau s ≤ s / tau := by
  unfold Ltau
  rw [if_neg (by linarith)]
  have hlog : Real.log tau ≤ 0 := Real.log_nonpos htau0.le htau1
  linarith

theorem Ltau_le_two_b {tau s S : ℝ} {b : ℕ}
    (htau0 : 0 < tau) (htau1 : tau ≤ 1) (hb : 4 ≤ b)
    (hS : S = (2 : ℝ)^b) (hs : s ≤ 4 * S) :
    Ltau tau s ≤ 2 * (b : ℝ) := by
  unfold Ltau
  split_ifs with h
  · have hSpos : 0 < S := by rw [hS]; positivity
    have hspos : 0 < s := lt_of_lt_of_le htau0 h
    have h1 : Real.log s ≤ Real.log (4 * S) := Real.log_le_log hspos hs
    have h4S : 4 * S = (2 : ℝ)^(b + 2) := by rw [hS, pow_add]; norm_num; ring
    rw [h4S, Real.log_pow] at h1
    have hlog2 : Real.log 2 ≤ 1 := by
      have := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 2)
      linarith
    have hb' : (4 : ℝ) ≤ b := by exact_mod_cast hb
    push_cast at h1
    nlinarith
  · have hlog : Real.log tau ≤ 0 := Real.log_nonpos htau0.le htau1
    have hst : s / tau ≤ 1 := (div_le_one htau0).mpr (le_of_not_ge h)
    have hb' : (0 : ℝ) ≤ b := by positivity
    linarith

theorem Ltau_ge_neg {tau s : ℝ} {b : ℕ}
    (htau : tau = 1 / ((2 : ℝ)^b)^32) :
    -(32 * (b : ℝ) + 1) - max 0 (-s) / tau ≤ Ltau tau s := by
  have htau0 : 0 < tau := by rw [htau]; positivity
  have hlogtau : -(32 * (b : ℝ)) ≤ Real.log tau := by
    rw [htau, one_div, Real.log_inv, ← pow_mul, Real.log_pow]
    have hlog2 : Real.log 2 ≤ 1 := by
      have := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 2)
      linarith
    push_cast
    nlinarith [show (0 : ℝ) ≤ b by positivity]
  unfold Ltau
  split_ifs with h
  · have h1 : Real.log tau ≤ Real.log s := Real.log_le_log htau0 h
    have h2 : 0 ≤ max 0 (-s) / tau := div_nonneg (le_max_left 0 (-s)) htau0.le
    linarith
  · have hs : -s ≤ max 0 (-s) := le_max_right 0 (-s)
    have hdiv : -s / tau ≤ max 0 (-s) / tau := div_le_div_of_nonneg_right hs htau0.le
    have hneg : s / tau = -(-s / tau) := by ring
    linarith

-- Key M102 Section 1 bound: nonnegative Q_λ(y) implies max(-slack)_+ ≤ 1 / S^16.
theorem slack_floor {S lam opt : ℝ} {a b : E → V} {d : V → ℝ} {c : E → ℝ}
    {x : Seed E r} {y : V → ℝ}
    (hS : 16 ≤ S) (hm : (Fintype.card E : ℝ) ≤ S)
    (hlam0 : 0 ≤ lam) (hlam : lam ≤ S^8)
    (hopt : opt ≤ 2 * S^2)
    (hQ : 0 ≤ Qval (1 / S^32) lam a b d c x y)
    (hdual : ∀ V_ : ℝ, 0 ≤ V_ → (∀ e, -V_ ≤ slack a b c x y e) → dot d y ≤ (1 + V_) * opt)
    (hspan : ∀ V_ : ℝ, 0 ≤ V_ → (∀ e, -V_ ≤ slack a b c x y e) →
      ∀ e, slack a b c x y e ≤ 3 * S + 2 * V_) :
    ∀ e, -(1 / S^16) ≤ slack a b c x y e := by
  intro e0
  by_contra hlt
  push_neg at hlt
  let tau := 1 / S^32
  have hSpos : 0 < S := by linarith
  have htau0 : 0 < tau := by positivity
  have htau1 : tau ≤ 1 := by
    rw [div_le_one (by positivity)]
    have : (1 : ℝ) ≤ S := by linarith
    exact one_le_pow₀ this
  -- Let V = max_e (-slack e)_+ > 1 / S^16 > 0, attained at some e*
  let negs : E → ℝ := fun e => max 0 (-(slack a b c x y e))
  have hne : (univ : Finset E).Nonempty := ⟨e0, mem_univ e0⟩
  obtain ⟨eStar, _, hmax⟩ := exists_max_image univ negs hne
  let V_ := negs eStar
  have hV_gt : 1 / S^16 < V_ := by
    have h1 : 1 / S^16 < -(slack a b c x y e0) := by linarith
    exact lt_of_lt_of_le (lt_of_lt_of_le h1 (le_max_right 0 _)) (hmax e0 (mem_univ e0))
  have hV_pos : 0 < V_ := lt_trans (by positivity) hV_gt
  have hfloorV : ∀ e, -V_ ≤ slack a b c x y e := by
    intro e
    have h1 : -(slack a b c x y e) ≤ V_ := (le_max_right 0 _).trans (hmax e (mem_univ e))
    linarith
  have hslack_star : slack a b c x y eStar = -V_ := by
    have hne0 : negs eStar ≠ 0 := hV_pos.ne'
    dsimp [V_, negs] at hne0 ⊢
    rcases max_choice 0 (-(slack a b c x y eStar)) with h | h
    · exact absurd h hne0
    · linarith
  -- Upper bound on lam * dot d y:
  have hdy : lam * dot d y ≤ 2 * S^10 * (1 + V_) := by
    have h1 := hdual V_ hV_pos.le hfloorV
    have h2 : dot d y ≤ (1 + V_) * (2 * S^2) :=
      h1.trans (mul_le_mul_of_nonneg_left hopt (by linarith))
    have h3 := mul_le_mul_of_nonneg_left h2 hlam0
    have h4 : lam * ((1 + V_) * (2 * S^2)) ≤ S^8 * ((1 + V_) * (2 * S^2)) :=
      mul_le_mul_of_nonneg_right hlam (by positivity)
    linarith [h3.trans h4, show S^8 * ((1 + V_) * (2 * S^2)) = 2 * S^10 * (1 + V_) by ring]
  -- Upper bound on sum of Ltau:
  have hsum : ∑ e : E, Ltau tau (slack a b c x y e) ≤
      (Fintype.card E : ℝ) * (3 * S + 2 * V_) - V_ * S^32 := by
    have hstar_term : Ltau tau (slack a b c x y eStar) ≤ -V_ * S^32 := by
      have h1 := Ltau_neg_le htau0 htau1 (by linarith [hslack_star] : slack a b c x y eStar ≤ 0)
      rw [hslack_star] at h1 ⊢
      have hdiv : (-V_) / tau = -V_ * S^32 := by
        dsimp [tau]; field_simp
      linarith
    have hother : ∀ e : E, e ≠ eStar → Ltau tau (slack a b c x y e) ≤ 3 * S + 2 * V_ := by
      intro e _
      have h1 := Ltau_le_self (s := slack a b c x y e) htau0 htau1
      have h2 := hspan V_ hV_pos.le hfloorV e
      exact h1.trans (max_le (by linarith) h2)
    rw [← add_sum_erase _ _ (mem_univ eStar)]
    have hrest : ∑ e ∈ univ.erase eStar, Ltau tau (slack a b c x y e) ≤
        ((univ.erase eStar).card : ℝ) * (3 * S + 2 * V_) := by
      calc
        _ ≤ ∑ _e ∈ univ.erase eStar, (3 * S + 2 * V_) :=
            sum_le_sum fun e he => hother e (mem_erase.mp he).1
        _ = ((univ.erase eStar).card : ℝ) * (3 * S + 2 * V_) := by
            rw [sum_const, nsmul_eq_mul]
    have hcard : ((univ.erase eStar).card : ℝ) ≤ (Fintype.card E : ℝ) := by
      exact_mod_cast (card_erase_le (s := univ) (a := eStar))
    have h3pos : 0 ≤ 3 * S + 2 * V_ := by linarith
    nlinarith [mul_le_mul_of_nonneg_right hcard h3pos]
  -- Combine with 0 ≤ Qval:
  unfold Qval at hQ
  have hcomb : V_ * S^32 ≤ 2 * S^10 * (1 + V_) + S * (3 * S + 2 * V_) := by
    have h3pos : 0 ≤ 3 * S + 2 * V_ := by linarith
    have hm1 := mul_le_mul_of_nonneg_right hm h3pos
    linarith
  -- Show 2*S^10*(1+V) + S*(3S+2V) < V * S^32 when V > 1/S^16 and S ≥ 16:
  have hS10 : S^2 ≤ S^10 := pow_le_pow_right₀ (by linarith) (by decide)
  have hS1 : S ≤ S^10 := by
    have : S^1 ≤ S^10 := pow_le_pow_right₀ (by linarith) (by decide)
    simpa using this
  have hS16_mul : S^16 < V_ * S^32 := by
    have h1 := mul_lt_mul_of_pos_right hV_gt (by positivity : (0 : ℝ) < S^32)
    have h2 : (1 / S^16) * S^32 = S^16 := by field_simp; ring
    linarith
  have hS6 : (6 : ℝ) ≤ S^6 := by
    have := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 16) hS 6
    linarith
  have hS16_big : 6 * S^10 ≤ S^16 := by
    have := mul_le_mul_of_nonneg_right hS6 (by positivity : (0 : ℝ) ≤ S^10)
    linarith [show S^6 * S^10 = S^16 by ring]
  have hS32_big : 6 * S^10 * V_ ≤ V_ * S^32 / 2 := by
    have hS22 : (12 : ℝ) ≤ S^22 := by
      have := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 16) hS 22
      linarith
    have := mul_le_mul_of_nonneg_right hS22 (by positivity : (0 : ℝ) ≤ S^10 * V_)
    linarith [show S^22 * (S^10 * V_) = V_ * S^32 by ring]
  have hbound1 : 2 * S^10 + 3 * S^2 ≤ 5 * S^10 := by nlinarith
  have hbound2 : (2 * S^10 + 2 * S) * V_ ≤ 4 * S^10 * V_ := by nlinarith
  have hhalf1 : 5 * S^10 < V_ * S^32 / 2 := by
    have h1 : 5 * S^10 ≤ S^16 / 2 := by
      have h10 : (10 : ℝ) ≤ S^6 := by
        have := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 16) hS 6
        linarith
      have := mul_le_mul_of_nonneg_right h10 (by positivity : (0 : ℝ) ≤ S^10)
      linarith [show S^6 * S^10 = S^16 by ring]
    linarith
  linarith

-- Per-edge cache bound => Quiet.Input.edge: h_e * (x_a - x_b) ≤ 16 / 15.
theorem cache_edge_bound {tau J h s sStar : ℝ}
    (hJ : 8 ≤ J) (htau : 0 < tau) (hh0 : 0 ≤ h) (hsStar : 0 ≤ sStar)
    (hcache : |resp tau s - h| ≤ h / (16 * J)) :
    h * (s - sStar) ≤ 16 / 15 := by
  rcases le_total s 0 with hs | hs
  · have : s - sStar ≤ 0 := by linarith
    have : h * (s - sStar) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hh0 this
    linarith
  · have hmax_pos : 0 < max s tau := lt_of_lt_of_le htau (le_max_right s tau)
    have hfs : resp tau s * s ≤ 1 := by
      unfold resp
      rw [one_div_mul_eq_div, div_le_one hmax_pos]
      exact le_max_left s tau
    have hlow : (1 - 1 / (16 * J)) * h ≤ resp tau s := by
      have habs := abs_le.mp hcache
      linarith [show (1 - 1 / (16 * J)) * h = h - h / (16 * J) by ring]
    have h1516 : (15 / 16 : ℝ) * h ≤ resp tau s := by
      have h1 : 1 / (16 * J) ≤ 1 / 16 := by
        rw [div_le_div_iff₀ (by linarith) (by norm_num)]
        linarith
      nlinarith
    have hhs : h * s ≤ 16 / 15 := by
      have hmul := mul_le_mul_of_nonneg_right h1516 hs
      linarith
    have hsub : h * (s - sStar) ≤ h * s := by nlinarith
    linarith

-- Negative slack penalty bound: max 0 (-s) / tau ≤ 2 * h * |s - sStar|.
theorem neg_slack_penalty {tau J h s sStar : ℝ}
    (hJ : 8 ≤ J) (htau : 0 < tau) (hh0 : 0 ≤ h) (hsStar : 0 ≤ sStar)
    (hcache : |resp tau s - h| ≤ h / (16 * J)) :
    max 0 (-s) / tau ≤ 2 * h * |s - sStar| := by
  rcases le_total 0 s with hs | hs
  · rw [max_eq_left (by linarith), zero_div]
    exact mul_nonneg (by linarith) (abs_nonneg _)
  · rw [max_eq_right (by linarith)]
    have hresp : resp tau s = 1 / tau := by
      unfold resp
      rw [max_eq_right (by linarith)]
    rw [hresp] at hcache
    have habs := abs_le.mp hcache
    have hup : 1 / tau ≤ (1 + 1 / (16 * J)) * h := by
      linarith [show (1 + 1 / (16 * J)) * h = h + h / (16 * J) by ring]
    have h2 : 1 / tau ≤ 2 * h := by
      have h1 : 1 / (16 * J) ≤ 1 := by
        rw [div_le_one (by linarith)]; linarith
      nlinarith
    have habs_s : -s ≤ |s - sStar| := by
      have : -(s - sStar) ≤ |s - sStar| := neg_le_abs _
      linarith
    have hmul := mul_le_mul h2 habs_s (by linarith) (by linarith)
    linarith [show (-s) / tau = (1 / tau) * (-s) by ring]

-- Construct Quiet.Input and Quiet.Remote directly from M102 barrier state.
def mkQuietInput {tau : ℝ} {a b : E → V} {c : E → ℝ} {x : Seed E r}
    {d y yStar : V → ℝ} {h w : E → ℝ} {lam J : ℝ}
    (hJ : 8 ≤ J) (htau : 0 < tau) (hne : 1 ≤ (Fintype.card E : ℝ))
    (hfeasStar : ∀ e, 0 ≤ slack a b c x yStar e)
    (hcost : ∀ e, 0 ≤ h e ∧ h e ≤ w e ∧ w e ≤ 2 * h e)
    (hcache : ∀ e, |resp tau (slack a b c x y e) - h e| ≤ h e / (16 * J)) :
    Quiet.Input V E where
  a := a
  b := b
  w := w
  h := h
  x := fun v => yStar v - y v
  d := fun v => lam * d v
  g := fun v => lam * d v - Route1.Terminal.net a b h v
  J := J
  cost := hcost
  edge := by
    intro e
    have hdiff : (yStar (a e) - y (a e)) - (yStar (b e) - y (b e)) =
        slack a b c x y e - slack a b c x yStar e := by
      unfold slack SpanCut.diff; ring
    rw [hdiff]
    exact cache_edge_bound hJ htau (hcost e).1 (hfeasStar e) (hcache e)
  adjoint := by
    intro z
    unfold dot
    have hsub : ∑ v : V, (lam * d v - Route1.Terminal.net a b h v) * z v =
        (∑ v : V, lam * d v * z v) - ∑ v : V, Route1.Terminal.net a b h v * z v := by
      simp_rw [sub_mul]; rw [sum_sub_distrib]
    rw [hsub]
    congr 1
    exact Route1.Terminal.adjoint a b h z
  nonempty := hne

theorem mkQuietRemote {S lam opt : ℝ} {bN : ℕ} {a b : E → V} {c : E → ℝ}
    {x : Seed E r} {d y yStar : V → ℝ} {h w : E → ℝ} {J : ℝ}
    (hb : 4 ≤ bN) (hS : S = (2 : ℝ)^bN)
    (hJ : 8 ≤ J) (hne : 1 ≤ (Fintype.card E : ℝ))
    (hopt_eq : dot d yStar = opt)
    (hfeasStar : ∀ e, 0 ≤ slack a b c x yStar e)
    (hcost : ∀ e, 0 ≤ h e ∧ h e ≤ w e ∧ w e ≤ 2 * h e)
    (hcache : ∀ e, |resp (1 / S^32) (slack a b c x y e) - h e| ≤ h e / (16 * J))
    (hG_lo : -1 ≤ lam * (opt - dot d y))
    (hfar : 48 * (bN : ℝ) * (Fintype.card E : ℝ) <
      lam * opt - Qval (1 / S^32) lam a b d c x y) :
    Quiet.Remote
      (mkQuietInput (d := d) (lam := lam) hJ (by rw [hS]; positivity) hne hfeasStar hcost hcache)
      (bN : ℝ) (lam * opt - Qval (1 / S^32) lam a b d c x y) := by
  have htau0 : 0 < 1 / S^32 := by rw [hS]; positivity
  have hdot : dot (fun v => lam * d v) (fun v => yStar v - y v) = lam * (opt - dot d y) := by
    rw [← hopt_eq]
    unfold dot
    rw [← sum_sub_distrib, mul_sum]
    apply sum_congr rfl; intro v _; ring
  refine ⟨by exact_mod_cast hb, ?_, ?_, hfar⟩
  · dsimp [mkQuietInput]
    linarith
  · dsimp [mkQuietInput, Qval]
    rw [hdot]
    have hsum : -(∑ e : E, Ltau (1 / S^32) (slack a b c x y e)) ≤
        (32 * (bN : ℝ) + 1) * (Fintype.card E : ℝ) +
        2 * tv a b h (fun v => yStar v - y v) := by
      rw [← sum_neg_distrib]
      have hterm : ∀ e : E, -(Ltau (1 / S^32) (slack a b c x y e)) ≤
          (32 * (bN : ℝ) + 1) +
          2 * h e * |(yStar (a e) - y (a e)) - (yStar (b e) - y (b e))| := by
        intro e
        have h1 := Ltau_ge_neg (tau := 1 / S^32) (s := slack a b c x y e) (b := bN) (by rw [hS])
        have h2 := neg_slack_penalty hJ htau0 (hcost e).1 (hfeasStar e) (hcache e)
        have hdiff : (yStar (a e) - y (a e)) - (yStar (b e) - y (b e)) =
            slack a b c x y e - slack a b c x yStar e := by
          unfold slack SpanCut.diff; ring
        rw [hdiff]
        linarith
      calc
        _ ≤ ∑ e : E, ((32 * (bN : ℝ) + 1) +
              2 * h e * |(yStar (a e) - y (a e)) - (yStar (b e) - y (b e))|) :=
            sum_le_sum fun e _ => hterm e
        _ = (32 * (bN : ℝ) + 1) * (Fintype.card E : ℝ) +
              2 * tv a b h (fun v => yStar v - y v) := by
            rw [sum_add_distrib, sum_const, card_univ, nsmul_eq_mul, mul_comm (Fintype.card E : ℝ)]
            congr 1
            unfold tv
            rw [mul_sum]
            apply sum_congr rfl; intro e _; ring
    linarith

-- Construct Endpoint.Stage directly at the final stage λ = S^8.
def mkEndpointStage {S : ℝ} {bN : ℕ} {a b : E → V} {d : V → ℝ} {c f : E → ℝ}
    {x : Seed E r} {y : V → ℝ}
    (hb : 4 ≤ bN) (hS : S = (2 : ℝ)^bN)
    (hm : (Fintype.card E : ℝ) ≤ S) (hne : 1 ≤ (Fintype.card E : ℝ))
    (hmass : ∀ U, dot d (ind U) ≤ S)
    (hopt : cost c x f ≤ 2 * S^2)
    (hQ : 0 ≤ Qval (1 / S^32) (S^8) a b d c x y)
    (hdual : ∀ V_ : ℝ, 0 ≤ V_ → (∀ e, -V_ ≤ slack a b c x y e) → dot d y ≤ (1 + V_) * cost c x f)
    (hspan : ∀ V_ : ℝ, 0 ≤ V_ → (∀ e, -V_ ≤ slack a b c x y e) →
      ∀ e, slack a b c x y e ≤ 3 * S + 2 * V_)
    (htarget : S^8 * cost c x f - Qval (1 / S^32) (S^8) a b d c x y ≤
      48 * (bN : ℝ) * (Fintype.card E : ℝ)) :
    Endpoint.Stage S a b d c x f y where
  bscale := (bN : ℝ) * (Fintype.card E : ℝ)
  logs := ∑ e : E, Ltau (1 / S^32) (slack a b c x y e)
  pos := by
    have hbpos : (0 : ℝ) < bN := by exact_mod_cast (show 0 < bN by omega)
    positivity
  size := by
    have h16 : (16 : ℝ) ≤ S := by
      rw [hS]
      exact_mod_cast (show 16 ≤ 2^bN from le_trans (by decide : 16 ≤ 2^4)
        (Nat.pow_le_pow_right (by decide) hb))
    have hb_le_S : (bN : ℝ) ≤ S := by
      rw [hS]
      exact_mod_cast (Nat.lt_two_pow_self (n := bN)).le
    have hmul := mul_le_mul hb_le_S hm (by positivity) (by linarith)
    linarith [sq S]
  large := by
    rw [hS]
    exact_mod_cast (show 16 ≤ 2^bN from le_trans (by decide : 16 ≤ 2^4)
      (Nat.pow_le_pow_right (by decide) hb))
  arcs := hm
  mass := hmass
  logBound := by
    have h16 : (16 : ℝ) ≤ S := by
      rw [hS]
      exact_mod_cast (show 16 ≤ 2^bN from le_trans (by decide : 16 ≤ 2^4)
        (Nat.pow_le_pow_right (by decide) hb))
    have htau0 : 0 < 1 / S^32 := by positivity
    have htau1 : 1 / S^32 ≤ 1 := by
      rw [div_le_one (by positivity)]; exact one_le_pow₀ (by linarith)
    have hfl := slack_floor h16 hm (by positivity) le_rfl hopt hQ hdual hspan
    have hle4S : ∀ e, slack a b c x y e ≤ 4 * S := by
      intro e
      have h1 := hspan (1 / S^16) (by positivity) hfl e
      have h2 : 2 * (1 / S^16) ≤ S := by
        have h16p : (2 : ℝ) ≤ S^17 := by
          have := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 16) h16 17
          linarith
        rw [mul_one_div, div_le_iff₀ (by positivity)]
        linarith [show S * S^16 = S^17 by ring]
      linarith
    calc
      ∑ e : E, Ltau (1 / S^32) (slack a b c x y e)
          ≤ ∑ _e : E, (2 * (bN : ℝ)) :=
            sum_le_sum fun e _ => Ltau_le_two_b htau0 htau1 hb hS (hle4S e)
      _ = 2 * ((bN : ℝ) * (Fintype.card E : ℝ)) := by
            rw [sum_const, card_univ, nsmul_eq_mul]; ring
  target := by
    unfold Qval at htarget
    linarith
  floor := by
    have h16 : (16 : ℝ) ≤ S := by
      rw [hS]
      exact_mod_cast (show 16 ≤ 2^bN from le_trans (by decide : 16 ≤ 2^4)
        (Nat.pow_le_pow_right (by decide) hb))
    exact slack_floor h16 hm (by positivity) le_rfl hopt hQ hdual hspan

-- Stage doubling transition: E_λ ≤ 48 b m => E_{2λ} ≤ 100 b m (either keeping y or resetting to 0).
theorem stage_doubling {lam opt bm logs : ℝ} (hlam : 0 < lam)
    (hlogs : logs ≤ 2 * bm) (hbm : 0 ≤ bm)
    (hprev : lam * opt - (lam * dy + logs) ≤ 48 * bm)
    (hzero_logs : 0 ≤ logs0) :
    (0 ≤ dy → 2 * lam * opt - (2 * lam * dy + logs) ≤ 100 * bm) ∧
    (dy < 0 → 2 * lam * opt - (2 * lam * 0 + logs0) ≤ 100 * bm) := by
  constructor
  · intro _; linarith
  · intro hdy
    have h1 : lam * dy < 0 := mul_neg_of_pos_of_neg hlam hdy
    linarith

end
end VerifiedMaxFlow.DualBarrier
