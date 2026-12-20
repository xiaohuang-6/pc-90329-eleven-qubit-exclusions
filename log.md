# PC-90329 Work Log

## 1. Duplicate and Literature Checks
- Checked `OpenRSI-Foundation/physics-commons` (all states) for `PC-90329`, `11-qubit`, `eleven-qubit`, `((11,`, `Rains`, and `d=3`. Found accepted partial result **Issue #3428** (closed 2026-12-19, grade B) covering: checks of weight `>= 5` (`A_3+A_4 <= 742/747`), `K_CWS <= 40`, at most 2 independent checks, no 9 translates of a 4D stabilizer code, and a rank-32 witness. Scoped this work strictly beyond `#3428` and `arXiv:2603.19901`.
- Crossref-verified DOIs for CRSS (`10.1109/18.681315`), Shor–Laflamme (`10.1103/PhysRevLett.78.1600`), Rains shadow enumerators (`10.1109/18.796376`), Rigby–Olivier–Jarvis (`10.1103/PhysRevA.100.062303`), Cross–Smith–Smolin–Zeng (`10.1109/TIT.2008.2008136`), and Youla (`10.4153/CJM-1961-059-8`). Avoided citing an unverified Springer DOI returned by Crossref for `arXiv:2408.10323`; verified exact titles and HTTP 200 status for all 5 arXiv abs pages, Issues `#3037` and `#3428`, and the rational-certificate repository.
- Independently audited `11_43_3.jl` from `ganglesmunne/SDP_bounds_on_quantum_codes_rational_certificates` via exact `Q(sqrt(3))` `LDL^T` replay (all 42 blocks symmetric, 203 strictly positive pivots, 0 zero pivots, all 180 dual constraint classes exact 0, objective `1 + 0*sqrt(3)`).

## 2. Job Data Audit
- Audited all 8 shards (`256` greedy random-graph CWS samples each at `p = 0.2..0.9`, `2048` total): `1843` valid CWS codes, `205` empty (`K = 0`), `0` invalid, `446` distinct `K = 32` codes (`126` stabilizer, `320` nonadditive, `210` enumerator classes; `9` with 2 independent checks across 3 profiles; `446/446` pure and satisfying exact combinatorial shadow identity modulo 2048).

## 3. Abandoned Explorations
- Bare Terwilliger SDP (`arXiv:2603.19901`) augmented with `f - 1 <= u` and `K S_0 + K S_1 / mu <= 1`: `K = 42` unrestricted remained numerically feasible (`u in [0.10, 0.40]`, `A_1 = 0`, `A_2 = u^2/2`, `S_0 = 0`), matching the remark in `arXiv:2603.19901`.
- Pure CWS `[[11,0,3]]` self-dual `min H(N)`: LP minimum is exactly `342`, attained by random graph states, so `K_CWS <= 40` is not tightened by `H(N)` alone (`39*(416-390) = 1014 >= 342`).
- Dense CWS Schrijver `theta'(G)` LP (`2048 x 1500`): cancelled as too slow for exact certification in HiGHS.

## 4. Self-Audit Bugs Caught and Fixed Before Finalizing
1. **Theorem 1 `A_1, A_2` maximization:** Replaced an invalid endpoint check `max(A_1, A_1/11 + (20/11) A_2)` with the exact Gram-matrix separated proof (`Q = [V, mu_sub^{-1/2} (e - c_e I)V]`), exact `gamma_K`-weighted Cauchy–Schwarz for `A_3+A_4` and `A_5+A_6+A_11`, and exact closed-form unimodal maximization over `r in [1/11, 1]` for `A_1` (yielding exact rational `146/2145` at `K=42` and exact `1` at `K=34`) and `A_2` (monotone in `sqrt(1-r)`, maximized at `r = 1/11`).
2. **Theorem 2 odd-`w` active sector:** Caught missing `A_1^{(-)} = A_{(1,0,0)}` (since `X_j Y_j = i Z_j` commutes with `Z^w I^{11-w}`). Fixed both generator and verifier to enforce `u^2 <= A_{(1,0,0)} + 2 A_{(0,2,0)}` with exact multiplicity assertions (`w` and `4*C(w,2)`). Re-verified that `w=5` unrestricted at `K >= 38` (12 subintervals) and `w=3` unrestricted at `K >= 32` (12 subintervals) remain certified; `w=5` unrestricted at `K=37` is LP-feasible.
3. **Theorem 3 `pred2` syndrome orientation:** Caught swapped `ax`/`az` condition between `sigma = (1,0)` and `(0,1)`. Fixed both generator and verifier and added exact multiplicity assertions (`cnt_p1 == exp_p1`, `cnt_p2 == exp_p2`) using column 0 of the exact character matrices.
4. **Phase-I Farkas extraction & `c_S in E_1` check:** Added explicit `s_+, s_- >= 0` slacks on equalities and `u >= 0` slacks on inequalities for HiGHS Phase-I stability; corrected `K f = K` (not `1`) when `c_S in E_1` in Proposition 4.2 (`K^2 S_1 = K => f = 1 => K f = K`).
5. **Verifier hardening:** Caught `K=34` strict `A_1 <= 1.00001` rounding vs `1`, added exact `s_hi^2 > 20/11` rational certificate for `A_2`, confirmed pure Python 3.10+ stdlib only, single-threaded, `-IS -W error`, refusing `-O`.

## 5. Final Regeneration and Verification
- Regenerated `data/pc90329_certs.json.gz` (25.3 KB, SHA-256 `ea06e53f4201200004792dabb7739235b30d6f0bf50b2dc8050603d98d7bf9b9`) in 5m11s: 6 one-check exclusions (42 subintervals), 76 pure + 76 general (761 subintervals) two-check exclusions across 86 profiles.
- Ran `sh verify.sh > check_output.txt`: exited `0` in `28.002s`, `SUMMARY_JSON "status": "PASS"`.
- Verified 7/7 external tamper tests (flipping dual coeff, negative `y_ub`, dropping cover subinterval, flipping `rhs`, truncating cover endpoint, flipping witness word bit, altering summary count) all exit non-zero (`rc=1`, `AssertionError`).

## 6. Referee Remediation
- Fixed `proof.md` `c_S in E_1` count for audited `K=32` codes: `14/446` satisfy `c_S in E_1` (all with `(32S_0, 32S_1) = (0, 32)`), while `288/446` attaining `(0, 32)` have `c_S not in E_1` (permitted for even `K=32`).
- Fixed normalization/variable wording in `proof.md`: `B_i >= A_i` (noting `K B_i^(AH) >= A_i^(AH)` in `[4]`'s normalization), full type-sum `x_ov = A_t = sum_{E in t} c_E^2`, `B_tau = x_tau` / `B_tau >= x_tau` (clearing to `K * row_comb(tau) = D x_tau` / `>= D x_tau`), and explicit `row_comb(tau) = (D/K) B_tau`.
- Fixed Lemma 1.2 sign: `G_{XY} = +i c_Z` gives `v_j^dag (G_{jj} - I) v_j = c^(j) . (i (conj(v_j) x v_j))` (norm bound unchanged).
- Credited Issue `#3428` explicitly at `L_i`, `g_i`, the `f - 1` identity, and `H(A) <= (416 - 10K)/K`.
- Cleaned and hardened `verify.py` (stale comments, unused `r_lo` and `val`, `type(yi) is int`, and `key`/`p86_set` checks in Theorem 3); re-ran `sh verify.sh` -> `check_output.txt`.
