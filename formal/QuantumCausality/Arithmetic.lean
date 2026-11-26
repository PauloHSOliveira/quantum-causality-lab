import Mathlib

namespace QuantumCausality

-- These are exact scalar statements; matrix and physical premises remain separate.
def archivedShift : ℚ := -294628837633219 / 36028797018963968
def archivedRhsUpper : ℚ := -633919536866199228485367 / 1208925819614629174706176
def archivedMargin : ℚ := 1208925819614404382455 / 1208925819614629174706176
def spectralSlack : ℚ :=
  3322974860722529146439829928390649 / 8777029500849526996097864511505249075200
def centerLower : ℚ :=
  412646679761716699228119109375 / 1368983420083973489278845917855744
def closedRadius : ℚ := 1 / 20000

theorem archived_margin_identity :
    64 * archivedShift - archivedRhsUpper = archivedMargin := by
  norm_num [archivedShift, archivedRhsUpper, archivedMargin]

theorem archived_margin_positive : (999 / 1000000 : ℚ) < archivedMargin := by
  norm_num [archivedMargin]

theorem spectral_slack_positive : 0 < spectralSlack := by
  norm_num [spectralSlack]

theorem perturbation_margin_positive (delta alpha mu b : ℚ)
    (h : 64 * max 0 (alpha - mu) + b < delta) :
    0 < delta - 64 * max 0 (alpha - mu) - b := by
  linarith

theorem adjusted_scalar_slack (alpha mu : ℚ) :
    0 ≤ mu - alpha + max 0 (alpha - mu) := by
  have h := le_max_right (0 : ℚ) (alpha - mu)
  linarith

theorem fixed_shift_example :
    0 < archivedMargin - 64 * max 0 (spectralSlack / 2 - spectralSlack) -
      archivedMargin / 2 := by
  have h : spectralSlack / 2 - spectralSlack ≤ 0 := by
    linarith [spectral_slack_positive]
  rw [max_eq_left h]
  linarith [archived_margin_positive]

theorem closed_noise_radius_inside :
    closedRadius < 2 * centerLower / 9 := by
  norm_num [closedRadius, centerLower]

theorem closed_noise_bound_identity :
    centerLower - (9 / 2 : ℚ) * closedRadius =
      65390881401764165087736736160911 / 855614637552483430799278698659840000 := by
  norm_num [centerLower, closedRadius]

theorem closed_noise_bound_positive :
    0 < centerLower - (9 / 2 : ℚ) * closedRadius := by
  norm_num [centerLower, closedRadius]

-- Abstract scalar consequence of the trace recursion, not a proof of CP flow.
theorem terminal_trace_arithmetic (s0 s1 s2 s3 s4 : ℝ)
    (h0 : s0 = 4) (h1 : s1 = 2 * s0) (h2 : s2 = 2 * s1)
    (h3 : s3 = 2 * s2) (h4 : s4 = 2 * s3) : s4 = 64 := by
  linarith

end QuantumCausality
