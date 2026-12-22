# PC-90329: Structural Exclusions and Certified Weight-Enumerating Bounds for Eleven-Qubit Distance-Three Quantum Codes

**Claim type:** `partial_result` — The unrestricted existence question for an `((11, 33, 3))_2` quantum error-correcting code remains **open** (`32 <= K_max^(2)(11, 3) <= 42`, `K_max,pure^(2)(11, 3) <= 41`, and `K_CWS <= 40`).

This package goes strictly beyond the previously accepted partial result [Issue #3428](https://github.com/OpenRSI-Foundation/physics-commons/issues/3428) (which excluded checks of weight `<= 4`, excluded `>= 3` independent checks, excluded `9` translates of a 4D stabilizer code, and proved `K_CWS <= 40`) and complements the rational Terwilliger SDP upper bounds of Anglès Munné and Huber ([arXiv:2603.19901](https://arxiv.org/abs/2603.19901)).

## Main Verified Results

1. **Theorem 1 (Gram-matrix separated shadow-overlap inequality & closed-form `A_1, A_2` bounds, unrestricted):**
   Proves the self-contained Gram inequality `(1 + ||c_{E_sigma}||_2^2 / mu_sub) K S_0 + K S_1 / mu_sub <= 1` (hence `K S_0 + K S_1 / mu <= 1` and `f = K(S_0 + S_1) <= mu = lambda_max(G_1^(sigma))`), the weighted 11-site Cauchy–Schwarz bound with optimal `gamma_K = (3K - 16) / (6K - 64)`, and exact closed-form unimodal maximization over `r in [1/11, 1]` for `A_1` and `A_2`. Highlights (outward-rounded via `Fraction`/`Decimal`):
   - `K >= 33`: `A_3 + A_4 <= 5989282/6055929` (`<= 0.98900`, tighter than `#3428`'s `742/747 ≈ 0.99331`), `A_5 + A_6 + A_11 <= 5989282/2018643` (`<= 2.96699 < 3`, at most 2 checks of weight in `{5,6,11}`), `A_2 <= 1.05665` (2.54x tighter than `51/19 ≈ 2.68421`), `A_1 <= 1.15511`.
   - `K >= 34`: `A_2 <= 0.92943 < 1` (excludes weight-2 checks directly); `A_1 <= 1` exactly (outward strict certificate `<= 1.00001`).
   - `K >= 35`: `A_1 <= 0.85813 < 1` (excludes weight-1 checks directly on 11 qubits without reducing to 10 qubits).
   - `K >= 36`: `A_5 + A_6 + A_11 <= 80194/43263` (`<= 1.85364 < 2`, at most 1 check of weight in `{5,6,11}`).
   - `K >= 38` (pure, incl. all CWS): `H(A) <= (416 - 10K)/K = 18/19 < 1` (no Pauli check of weight `{1,2,3,4,5,6,11}`).
   - `K >= 39` (unrestricted): `A_5 + A_6 + A_11 <= 3377422/3682965` (`<= 0.91704 < 1`) — **no Pauli check of weight `{1, 2, 3, 4, 5, 6, 11}` exists in any unrestricted `((11, K, 3))_2` code**; every check has weight in `{7, 8, 9, 10}`.
   - `K = 42`: `A_1 <= 146/2145` (`<= 0.06807`), `A_2 <= 0.11990`, `A_3 + A_4 <= 2014/51183` (`<= 0.03935`), `A_5 + A_6 + A_11 <= 2014/17061` (`<= 0.11805`), `u <= 0.510601`.

2. **Theorem 2 (Check-sector 1-check MacWilliams/shadow LP with exact integer Farkas certificates):**
   Restricts `G_1` to the active sector `G_1^(+-)` of a single Pauli check of weight `w` (retaining `A_{(1,0,0)}` for odd `w`, since `X_j Y_j = i Z_j` commutes with `Z^w I^{11-w}`). Certifies **6 exclusions** with **42 exact arbitrary-precision integer Farkas dual certificates** on contiguous rational covers of `[0, 2]` (dominating `u_max(K) <= 1.474022`):
   - `w = 5` **unrestricted** excluded at `K >= 38` (12 subintervals; `K = 37` remains LP-feasible),
   - `w = 5, 6, 11` pure excluded at `K >= 38` (1 subinterval each; `w = 6, 11` unrestricted remain LP-feasible at `K = 38`),
   - `w = 4` unrestricted excluded at `K >= 33` (15 subintervals; sharp at `K = 32` witness),
   - `w = 3` unrestricted excluded at `K >= 32` (12 subintervals).

3. **Theorem 3 (Complete 86-profile classification of 2 independent Pauli checks):**
   Enumerates all **86** unordered profiles `(a, b_1, b_2, b_3, c)` with `a` even, `w_1, w_2, w_3 >= 5`, `a+b_1+b_2+b_3+c = 11`, and certifies exact 5-block MacWilliams/shadow LP infeasibility with **76 pure + 76 general (761 subinterval) = 837 exact integer Farkas dual certificates**:
   - **Pure excluded (/86):** `K=33: 54`, `34: 54`, `35: 56`, `36: 58`, `37: 58`, `38: 68`, `39: 68`, `40: 71`, `41: 76`.
   - **Unrestricted excluded (/86):** `K=33: 45`, `34: 45`, `35: 45`, `36: 50`, `37: 55`, `38: 57`, `39: 67`, `40: 70`, `41: 76`, `42: 76`.
   - All **31/31** profiles with `c >= 2` (2+ idle qubits) are excluded for pure `K >= 33` (sharp at `K = 32`, witnessed by `[4,1,2,2,2]` and `[6,1,1,1,2]`), and for unrestricted codes at `K >= 41`.
   - **15/16** CSS-like (`a = 0`) profiles are excluded at `K >= 33` (both pure and unrestricted); the sole survivor `[0,3,4,4,0]` (`[7,7,8]`, witnessed at `K = 32`) is excluded at `K >= 41`.
   - Only **10/86** profiles survive at `K = 41` pure / `K = 42` unrestricted.

4. **Theorem 4 (Odd-`K` skew-symmetric shadow bound, graph-state CWS shadow specialization, parity dichotomy, & reproducible 2048-sample audit):**
   - For every odd `K` on `n = 11`, `M_0 = V^T Y^{otimes 11} V` is skew-symmetric and singular with singular values in `[0, 1]`, giving `K S_0 <= (K-1)/K` unconditionally.
   - Specializing the unnormalized coset-distance count of Lai, Tseng, and Yu ([arXiv:2311.07111v2](https://arxiv.org/abs/2311.07111v2), Theorem 32 and Eq. (53)) to standard-form graph-state CWS codes yields `K^2 S_0 = |C cap (C + c_S)|` and `K^2 S_1 = sum_{e in E_1} |C cap (C + c_S + syn(e))|` (integer pairs `(K^2 S_0, K^2 S_1)`; divide by `K` to obtain `(K S_0, K S_1)`). Separately, on odd `n = 11`, the handshaking lemma gives `c_S != 0` and `wt(g_x) = x . c_S (mod 2)`, so for any `K >= 33` CWS code (pure by `#3428`), `K f = K^2(S_0 + S_1) in [0, K]` is an even integer whenever `c_S not in E_1`, and `K f = K` (`K^2 S_0 = 0`, `K^2 S_1 = K`, `K^2 H(A) = K(416 - 10K)`) whenever `c_S in E_1`.
   - All 8 scrubbed random-graph greedy CWS sample shards (`p = 0.2..0.9`, 256 per `p`, 2048 total) are bundled in `data/pc90329_cws_shards.json.gz` (136.5 KiB) and re-audited from scratch inside `verify.py`: `1843` valid CWS codes, `205` empty (`K = 0`), `0` invalid, `446` `K = 32` codes — verified to be `446` distinct labeled graphs `G`, `446` distinct word sets `C`, and **`446` distinct exact code subspaces (orthogonal projectors `P_Q`)** (`126` stabilizer, `320` nonadditive, `210` distinct `(A_enumerator, #checks, is_linear)` invariant classes; `9` with 2 independent checks across 3 profiles; `446/446` pure and passing the graph-state shadow overlap identity; `14/446` with `c_S in E_1` and `288/446` others attaining `(K^2 S_0, K^2 S_1) = (0, 32)`, i.e., `(32 S_0, 32 S_1) = (0, 1)`). All 5 scrubbed `K = 32` sharpness witnesses in `data/pc90329_certs.json.gz` match entries in the shards and are re-verified directly inside `verify.py`.

## Verification

Requires **Python 3.10+ standard library only** (no external packages, no solver, single-threaded, refuses `-O`):

```sh
sh verify.sh
```

Expected: exit code `0`, runtime ~31 s, output byte-identical to `check_output.txt`, ending with `SUMMARY_JSON {..., "status": "PASS", ...}`.

## Files

- `README.md` — this summary and reproduction instructions
- `proof.md` — complete self-contained proofs, full 86-profile table, audit summary, and references
- `verify.py` — pure-stdlib exact rational/integer certificate, witness, and 2048-sample shard verifier
- `verify.sh` — single-threaded strict launcher (`python3 -IS -W error`)
- `check_output.txt` — exact stdout of `sh verify.sh`
- `data/pc90329_certs.json.gz` — scrubbed certificate & `K = 32` witness bundle (25.3 KB, SHA-256 `ea06e53f4201200004792dabb7739235b30d6f0bf50b2dc8050603d98d7bf9b9`)
- `data/pc90329_cws_shards.json.gz` — scrubbed 8-shard greedy random-graph CWS sample bundle (139,773 bytes, SHA-256 `af6b0c5fd8c372ff3accf353024292efabbd8dbf0d206d427bfd67dc0f45ad56`)
- `log.md` — derivation, self-audit fixes, literature verification, and validation log
- `candidate.json` — structured result metadata

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
