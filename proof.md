# PC-90329: Certified Structural Exclusions for Eleven-Qubit Distance-Three Quantum Codes

## 1. Problem Statement, Scope, and Relation to Prior Work

Let $n = 11$, $D = 2^{11} = 2048$, and let $P$ be an orthogonal projector of rank $K \ge 1$ on $(\mathbb{C}^2)^{\otimes 11}$ with encoding isometry $V \in \mathbb{C}^{D \times K}$ ($V^\dagger V = I_K$, $P = VV^\dagger$). The code is an $((11, K, 3))_2$ quantum error-correcting code if it satisfies the Knill–Laflamme conditions $V^\dagger E V = c_E I_K$ ($c_E \in \mathbb{R}$) for every Hermitian Pauli operator $E \in \mathcal{P}_{11}$ of weight $\operatorname{wt}(E) \le 2$ (all $1 + 33 + 495 = 529$ operators). No stabilizer (additivity), codeword-stabilized (CWS), or purity ($c_E = 0$ for $1 \le \operatorname{wt}(E) \le 2$) assumption is made.

The normalized Shor–Laflamme weight enumerators and Rains quantum shadow enumerators are
$$A_i = \sum_{\operatorname{wt}(E)=i} c_E^2, \qquad B_i = \frac{1}{K}\sum_{\operatorname{wt}(E)=i} \operatorname{Tr}(PEPE), \qquad S_j = \frac{1}{D}\sum_{i=0}^{11} (-1)^i K_j(i; 11) A_i,$$
where $c_E = K^{-1}\operatorname{Tr}(PE)$ and $K_j(i; m) = \sum_{a=0}^j (-1)^a 3^{j-a}\binom{i}{a}\binom{m-i}{j-a}$ is the quaternary Krawtchouk polynomial. Note $A_0 = B_0 = 1$, $\sum_{i=0}^{11} A_i = D/K$, $B_i = A_i$ for $i \le 2$, $B_i \ge A_i$ for all $i$ (by Cauchy–Schwarz on $P E P$, i.e. $K B_i^{(\mathrm{AH})} \ge A_i^{(\mathrm{AH})}$ in the $A_i^{(\mathrm{AH})} = K^2 A_i$, $B_i^{(\mathrm{AH})} = K B_i$ normalization of [4]), and $S_j \ge 0$ for all $j$. A **Pauli check** is a nonidentity Hermitian Pauli $s$ with $sV = V$ (after choosing the sign); it contributes $c_s^2 = 1$ to $A_{\operatorname{wt}(s)}$.

**Scope (`partial_result`).** The existence of an unrestricted $((11, 33, 3))_2$ code remains **open**. Known bounds are $32 \le K_{\max}^{(2)}(11,3) \le 42$ (with $K = 32$ achieved by the $[[11,5,3]]_2$ stabilizer code of Calderbank–Rains–Shor–Sloane [1] and $K \le 42$, $K_{\mathrm{pure}} \le 41$ certified over $\mathbb{Q}(\sqrt{3})$ by Anglès Munné and Huber [4]).

**Relation to accepted Issue #3428.** Prior accepted submission [Issue #3428](https://github.com/OpenRSI-Foundation/physics-commons/issues/3428) (Huai-Ming Yu & Qingyun Qian, closed 2026-12-19) proved for all $K \ge 33$: (i) every Pauli check has weight $\ge 5$ (via $A_3 + A_4 \le 742/747 < 1$, $A_2 \le 51/19 < 3$, a singular-$G_1$ argument for weight 2, and a 10-qubit LP for weight 1); (ii) $K_{\mathrm{CWS}} \le 40$ (via odd-$K$ parity and $H(N) \ge 342$); (iii) at most two independent Pauli checks (equivalently every enclosing stabilizer code has dimension $\ge 512$, and every CWS code with $K \ge 33$ has affine dimension $\ge 9$); (iv) no 9 distinct Pauli translates of a common 4D stabilizer code; and (v) a rank-32 witness with 6 independent checks including $I^{\otimes 7} X^{\otimes 4}$. None of Theorems 1–4 below are proved in Issue #3428 or [4]:

- **Theorem 1** strengthens the shadow-overlap inequality to the separated Gram inequality $K S_0 + K S_1 / \mu \le 1$, introduces the optimal $\gamma_K$-weighted 11-site Cauchy–Schwarz bound and exact closed-form unimodal bounds on $A_1, A_2$, tightens $K=33$ bounds (e.g., $A_2 \le 1.05665$ vs. $51/19 \approx 2.68421$), excludes weight-2 ($K \ge 34$) and weight-1 ($K \ge 35$) checks directly from the 11-qubit inequality, and proves that **no unrestricted code with $K \ge 39$ (or pure code with $K \ge 38$) can have any Pauli check of weight $\{1, 2, 3, 4, 5, 6, 11\}$**.
- **Theorem 2** refines $G_1$ to the active check sector $G_1^{(\pm)}$ and uses exact integer Farkas dual certificates over contiguous rational covers to prove that **no unrestricted code with $K \ge 38$ can have a weight-5 Pauli check** (closing the gap below Theorem 1's $K \ge 39$; $K=37$ stays LP-feasible), alongside pure $K \ge 38$ exclusions for $w \in \{5, 6, 11\}$ and unrestricted exclusions for $w=4$ ($K \ge 33$) and $w=3$ ($K \ge 32$).
- **Theorem 3** performs a complete exact classification of all **86** unordered two-check profiles $(a, b_1, b_2, b_3, c)$ with $w_1, w_2, w_3 \ge 5$ via 5-block MacWilliams/shadow LPs with 4-way sector bounds $G_1^{(\sigma^*)}$, certifying **76 pure** and **76 unrestricted (761 subintervals)** exclusions — ruling out **all 31/31** two-check profiles with $c \ge 2$ idle qubits for pure $K \ge 33$ (sharp at $K=32$) and unrestricted $K \ge 41$, and **15/16** CSS-like ($a=0$) profiles for both pure and unrestricted $K \ge 33$.
- **Theorem 4** proves the unconditional odd-$K$ bound $K S_0 \le (K-1)/K$ from skew-symmetry of $V^T Y^{\otimes 11} V$, specializes the unnormalized coset-distance count of Lai, Tseng, and Yu [9] (`arXiv:2311.07111v2`, Theorem 32 and Eq. (53)) to graph-state CWS codes to obtain the overlap identity for $(K^2 S_0, K^2 S_1)$, derives the additional odd-$n$ nonvanishing and $K f$ parity dichotomy results, and bundles/reproduces a full 2048-sample audit of greedy random-graph CWS codes (`data/pc90329_cws_shards.json.gz`; `446` distinct labeled `(G, C)` representations and `446` distinct exact code subspaces/projectors at $K=32$, with explicit sharpness witnesses for $w=4$, $w=5$, and two-check $c=2$ and $a=0$ profiles).

---

## 2. Theorem 1: Separated Shadow-Overlap Inequality and Closed-Form Bounds

Let $\mathcal{E}_1$ be the 33 weight-1 Hermitian Paulis, and let $S_{\mathrm{chk}}$ be any abelian group of Pauli checks of $P$ (possibly trivial, $S_{\mathrm{chk}} = \{I\}$). Define the active weight-1 error sector
$$\mathcal{E}_\sigma = \big\{ e \in \mathcal{E}_1 : \chi(s, e) = (-1)^{\operatorname{wt}(s)} \;\forall s \in S_{\mathrm{chk}} \big\},$$
where $s e = \chi(s,e) e s$ ($\chi \in \{+1, -1\}$), and let $G_1^{(\sigma)}$ be the $|\mathcal{E}_\sigma| \times |\mathcal{E}_\sigma|$ principal submatrix of the error Gram matrix with entries $G_{e,e'} = K^{-1}\operatorname{Tr}(P e e')$. (For $S_{\mathrm{chk}} = \{I\}$, $\mathcal{E}_\sigma = \mathcal{E}_1$ and $G_1^{(\sigma)} = G_1$.) Let $c_\sigma = (c_e)_{e \in \mathcal{E}_\sigma} \in \mathbb{R}^{|\mathcal{E}_\sigma|}$ and set $\mu = \lambda_{\max}(G_1^{(\sigma)})$ and $\mu_{\mathrm{sub}} = \lambda_{\max}(G_1^{(\sigma)} - c_\sigma c_\sigma^T)$ (with the convention $0$ if $\mathcal{E}_\sigma = \emptyset$).

### Lemma 1.1 (Separated Gram shadow-overlap inequality)
For any $((n, K, 3))_2$ code (arbitrary $n$, odd or even) and any check subgroup $S_{\mathrm{chk}}$:
$$\left(1 + \frac{\|c_\sigma\|_2^2}{\mu_{\mathrm{sub}}}\right) K S_0 + \frac{K S_1}{\mu_{\mathrm{sub}}} \le 1 \qquad (\text{if } \mu_{\mathrm{sub}} > 0),$$
and in all cases (including $\mu_{\mathrm{sub}} = 0$ and $\mathcal{E}_\sigma = \emptyset$, setting $\mu = 1$ when $\mathcal{E}_\sigma = \emptyset$):
$$K S_0 + \frac{K S_1}{\mu} \le 1, \qquad f := K(S_0 + S_1) \le \mu.$$

**Proof.** Let $W = Y^{\otimes n}\bar{V} \in \mathbb{C}^{2^n \times K}$, so $W^\dagger W = I_K$ and $\widetilde{P} := WW^\dagger = Y^{\otimes n} P^T Y^{\otimes n}$. Because $Y^{\otimes n} E^T Y^{\otimes n} = (-1)^{\operatorname{wt}(E)} E$ for every Hermitian Pauli $E$, we have
$$M_0 := W^\dagger V = V^T Y^{\otimes n} V, \qquad \|M_0\|_F^2 = \operatorname{Tr}(P\widetilde{P}) = \frac{K^2}{2^n}\sum_{i=0}^n (-1)^i A_i = K^2 S_0.$$
For each $e \in \mathcal{E}_1$, put $M_e := W^\dagger e V = V^T Y^{\otimes n} e V$. Then $\|M_e\|_F^2 = \operatorname{Tr}(P e \widetilde{P} e) = \frac{K^2}{2^n}\sum_E c_E^2 (-1)^{\operatorname{wt}(E)} \chi(E, e)$. Summing over all $3n$ weight-1 Paulis gives $\sum_{e \in \mathcal{E}_1} \chi(E, e) = 3n - 4\operatorname{wt}(E) = K_1(\operatorname{wt}(E); n)$, so $\sum_{e \in \mathcal{E}_1} \|M_e\|_F^2 = K^2 S_1$. Moreover, for every check $s \in S_{\mathrm{chk}}$, $sV = V$ and $s^T Y^{\otimes n} = (-1)^{\operatorname{wt}(s)} Y^{\otimes n} s$, hence
$$M_e = V^T s^T Y^{\otimes n} e s V = (-1)^{\operatorname{wt}(s)} \chi(s, e) M_e.$$
Thus $M_e = 0$ for every $e \notin \mathcal{E}_\sigma$, so $\sum_{e \in \mathcal{E}_\sigma} \|M_e\|_F^2 = K^2 S_1$.

Next, check transposes: $M_0^T = (-1)^n M_0$, while $e^T Y^{\otimes n} = -Y^{\otimes n} e$ gives $M_e^T = (-1)^{n-1} M_e$. Because one matrix is symmetric and the other skew-symmetric, $\operatorname{Tr}(M_0^\dagger M_e) = 0$ identically, so $\|M_e - c_e M_0\|_F^2 = \|M_e\|_F^2 + c_e^2 \|M_0\|_F^2$ for all $e \in \mathcal{E}_\sigma$.

Now form $Q_0 = V$ and the block matrix $Q_1 = [(e - c_e I)V]_{e \in \mathcal{E}_\sigma}$. By Knill–Laflamme, $Q_0^\dagger Q_0 = I_K$, $Q_0^\dagger Q_1 = 0$, and $Q_1^\dagger Q_1 = (G_1^{(\sigma)} - c_\sigma c_\sigma^T) \otimes I_K \succeq 0$.
- If $\mu_{\mathrm{sub}} = 0$ (or $\mathcal{E}_\sigma = \emptyset$), then $(e - c_e I)V = 0$ for all $e \in \mathcal{E}_\sigma$, so $M_e = c_e M_0$; orthogonality forces $M_e = 0$ and $c_e M_0 = 0$, giving $S_1 = 0$ and $K S_0 = \|M_0\|_F^2/K \le \|W\|_F^2/K = 1$.
- If $\mu_{\mathrm{sub}} > 0$, set $Q = [Q_0,\; \mu_{\mathrm{sub}}^{-1/2} Q_1]$. Then $Q^\dagger Q \preceq I$, so $QQ^\dagger \preceq I_{2^n}$ and $W^\dagger QQ^\dagger W \preceq W^\dagger W = I_K$. Taking traces gives
  $$\|M_0\|_F^2 + \frac{1}{\mu_{\mathrm{sub}}}\sum_{e \in \mathcal{E}_\sigma} \big(\|M_e\|_F^2 + c_e^2\|M_0\|_F^2\big) \le K.$$
  Dividing by $K$ yields $(1 + \|c_\sigma\|_2^2/\mu_{\mathrm{sub}}) K S_0 + K S_1 / \mu_{\mathrm{sub}} \le 1$.

Since $c_\sigma c_\sigma^T \succeq 0$, we have $\mu_{\mathrm{sub}} \le \mu$, and $\|c_\sigma\|_2^2 \ge 0$, so $K S_0 + K S_1/\mu \le 1$. Every diagonal entry of $G_1^{(\sigma)}$ is $1$, so $\mu \ge 1$ whenever $\mathcal{E}_\sigma \neq \emptyset$. Multiplying by $\mu$ gives $f = K S_0 + K S_1 \le \mu - (\mu - 1) K S_0 \le \mu$. $\square$

### Lemma 1.2 (Sector spectral-radius bound and $\gamma$-weighted Cauchy–Schwarz)
Let $m_\sigma \ge 1$ be the number of qubits carrying at least one Pauli in $\mathcal{E}_\sigma$. Let $A_1^{(\sigma)} = \sum_{f} c_f^2$ over distinct weight-1 Paulis $f$ occurring (up to phase) as $ee'$ for distinct $e, e' \in \mathcal{E}_\sigma$, and let $A_2^{(\sigma)} = \sum_{q} c_q^2$ over distinct weight-2 Paulis $q$ occurring (up to phase) as $ee'$ for $e, e' \in \mathcal{E}_\sigma$ on different qubits. Then for every $\gamma \in (0, 1]$:
$$(\mu - 1)^2 \le \max_{r \in [1/m_\sigma, 1]} \Big(\sqrt{A_1^{(\sigma)} r} + \sqrt{2 A_2^{(\sigma)}(1-r)}\Big)^2 \le \frac{m_\sigma - 1 + \gamma}{m_\sigma}\left(\frac{A_1^{(\sigma)}}{\gamma} + 2 A_2^{(\sigma)}\right).$$
In particular:
1. For every code and every sector (even when $A_1^{(\sigma)} > 0$), $(\mu - 1)^2 \le A_1^{(\sigma)} + 2 A_2^{(\sigma)}$ (take $\gamma = 1$).
2. Whenever $A_1^{(\sigma)} = 0$ structurally (each active qubit supports at most one Pauli in $\mathcal{E}_\sigma$), $(\mu - 1)^2 \le \frac{2(m_\sigma - 1)}{m_\sigma} A_2^{(\sigma)}$.

**Proof.** Take a unit vector $v$ partitioned by active qubit $j$ into blocks $v_j$ with $p_j = \|v_j\|_2^2$, $\sum_j p_j = 1$, and $r = \sum_j p_j^2 \in [1/m_\sigma, 1]$. For the same-site block $G_{jj} - I$ padded to $\{X_j, Y_j, Z_j\}$ with vector $c^{(j)} = (c_{X_j}, c_{Y_j}, c_{Z_j}) \in \mathbb{R}^3$ (keeping only entries arising as $\pm i e e'$ for distinct $e, e' \in \mathcal{E}_\sigma$ on site $j$), since $G_{XY} = K^{-1}\operatorname{Tr}(PXY) = +i c_Z$ (and cyclic), the quadratic form is $c^{(j)} \cdot (i(\bar{v}_j \times v_j)) \le \|c^{(j)}\|_2 \|v_j\|_2^2 = p_j \sqrt{A_{1,j}^{(\sigma)}}$ (writing $v_j = x + iy$ gives $2\|x \times y\|_2 \le \|x\|_2^2 + \|y\|_2^2 = p_j$). For distinct active sites $j \ne k$, $|v_j^\dagger G_{jk} v_k| \le \|G_{jk}\|_F \sqrt{p_j p_k} = \sqrt{A_{2,\{j,k\}}^{(\sigma)} p_j p_k}$, where each unordered pair $\{j,k\}$ appears twice in $\sum_{j \ne k}$. Cauchy–Schwarz yields
$$v^\dagger (G_1^{(\sigma)} - I) v \le \sqrt{A_1^{(\sigma)} r} + \sqrt{2 A_2^{(\sigma)}(1-r)}.$$
For any $\gamma \in (0, 1]$, Cauchy–Schwarz on $(\sqrt{A_1^{(\sigma)}/\gamma}, \sqrt{2 A_2^{(\sigma)}})$ and $(\sqrt{\gamma r}, \sqrt{1-r})$ gives the square bounded by $(A_1^{(\sigma)}/\gamma + 2 A_2^{(\sigma)})(\gamma r + 1 - r)$. Since $1 - \gamma \ge 0$ and $r \ge 1/m_\sigma$, $\gamma r + 1 - r \le 1 - (1-\gamma)/m_\sigma = (m_\sigma - 1 + \gamma)/m_\sigma$. $\square$

### Theorem 1 (Exact rational and outward-rounded bounds for $n = 11$)
For $n = 11$ and any $((11, K, 3))_2$ code, define $L_i = 34 - 4i = 1 + K_1(i; 11)$ and $g_i = (-1)^i L_i - 3 + L_i^2/4$. As already derived in Issue #3428 [8, Eq. (3)] (and re-verified identically in `verify.py`):
$$(g_0, g_1, \dots, g_{11}) = (320, 192, 192, 96, 96, 32, 32, 0, 0, 0, 0, 32)$$
and $L_i^2 = 34 K_0(i;11) + 4 K_1(i;11) + 2 K_2(i;11)$, yielding the exact identity
$$f - 1 = c_0 + c_1 A_1 + c_2 A_2 + c_3(A_3 + A_4) + c_5(A_5 + A_6 + A_{11}),$$
where
$$c_0 = -\frac{13}{2} + \frac{320K}{2048}, \quad c_1 = -1 + \frac{192K}{2048}, \quad c_2 = -\frac{1}{2} + \frac{192K}{2048}, \quad c_3 = \frac{96K}{2048}, \quad c_5 = \frac{32K}{2048}.$$
For $32 \le K \le 42$, $c_1, c_2, c_3, c_5 > 0$ and $\gamma_K := c_2 / (2 c_1) = (3K - 16)/(6K - 64) \in (1/2, 1)$. Applying Lemma 1.1–1.2 with $m_\sigma = 11$ and $\gamma = \gamma_K$ (so $\alpha_K = (10+\gamma_K)/11$ and $c_K = c_2/(2\alpha_K)$ satisfies $c_1 A_1 + c_2 A_2 = c_K X^2$ with $X = \sqrt{\alpha_K(A_1/\gamma_K + 2A_2)}$):
$$c_3(A_3 + A_4) + c_5(A_5 + A_6 + A_{11}) \le -c_0 + \frac{1}{4 c_K}.$$
Furthermore, completing the square in $\sqrt{A_2}$ gives $c_1 x^2 - \sqrt{r}\, x + c_0 - (1-r)/(2c_2) \le 0$ ($x = \sqrt{A_1}$); setting $q = 2c_1/c_2 > 1$, the upper root $h(\sqrt{r})$ is strictly unimodal on $[1/\sqrt{11}, 1]$ with stationary point $r_* = (q - 4c_1 c_0)/(q(q-1))$: for $32 \le K \le 41$, $r_* > 1$ so $A_1 \le h(1)^2$; for $K = 42$, $r_* \in (1/11, 1)$ gives the exact rational ceiling $A_1 \le (1 - 2c_2 c_0)/(c_2(2c_1 - c_2)) = 146/2145$. Completing the square in $\sqrt{A_1}$ gives $c_2 y^2 - \sqrt{2(1-r)}\, y + c_0 - r/(4c_1) \le 0$ ($y = \sqrt{A_2}$), whose discriminant $(2 - c_2/c_1)(1-r) + (c_2/c_1 - 4c_2 c_0)$ has positive slope and positive constant for $32 \le K \le 42$, so $A_2$ is maximized strictly at $r = 1/11$. Finally, $u = \sqrt{A_1 + 2A_2}$ satisfies $\min(c_1, c_2/2) u^2 - u + c_0 \le 0$, giving $u \le u_{\max}(K)$.

All exact rationals and outward-rounded (`ROUND_CEILING`) `Decimal` bounds verified by `verify.py` (with pure-code $H(A) = 3(A_3+A_4)+A_5+A_6+A_{11} \le (416-10K)/K$, from [8, §1.1]):

| $K$ | $A_1 \le$ | $A_2 \le$ | $A_3+A_4 \le$ (exact / ceil) | $A_5+A_6+A_{11} \le$ (exact / ceil) | $u \le$ |
|---:|---:|---:|---:|---:|---:|
| 33 | 1.15511 | 1.05665 | `5989282/6055929` (0.98900) | `5989282/2018643` (2.96699) | 1.474022 |
| 34 | 1.00001 (exact 1) | **0.92943** | `241398/281435` (0.85774) | `724194/281435` (2.57322) | 1.383120 |
| 35 | **0.85813** | 0.81097 | `157426/214401` (0.73426) | `157426/71467` (2.20278) | 1.292744 |
| 36 | 0.72757 | 0.70011 | `80194/129789` (0.61788) | `80194/43263` (**1.85364**) | 1.202039 |
| 37 | 0.60663 | 0.59579 | `310342/610907` (0.50801) | `931026/610907` (1.52401) | 1.109936 |
| 38 | 0.49372 | 0.49696 | `46274/114513` (0.40410) | `46274/38171` (1.21229) | 1.014985 |
| 39 | 0.38721 | 0.40245 | `3377422/11048895` (0.30568) | `3377422/3682965` (**0.91704**) | 0.915003 |
| 40 | 0.28506 | 0.31075 | `334/1573` (0.21234) | `1002/1573` (0.63700) | 0.806211 |
| 41 | 0.18368 | 0.21926 | `1629266/13174161` (0.12368) | `1629266/4391387` (0.37102) | 0.680530 |
| 42 | `146/2145` (0.06807) | 0.11990 | `2014/51183` (0.03935) | `2014/17061` (0.11805) | 0.510601 |

*Note on $K=34$, $A_1$:* At $K=34$, $c_0 + c_1 - 1 = -19/16 + 35/16 - 1 = 0$, so exact $A_1 \le 1$; `quad_upper_root_ceil` enforces strict positivity of the quadratic, giving the strict certificate $A_1 < 1.00001$.

**Immediate corollaries:**
1. At $K \ge 33$: at most **2** Pauli checks of weight in $\{5, 6, 11\}$ exist, and $A_2 \le 1.05665$ (improving $51/19 \approx 2.68421$ in `#3428` by $2.54\times$).
2. At $K \ge 34$: $A_2 < 1$ excludes weight-2 checks directly without invoking singularity of $G_1$.
3. At $K \ge 35$: $A_1 < 1$ excludes weight-1 checks directly from the 11-qubit inequality without reducing to 10 qubits.
4. At $K \ge 36$: at most **1** Pauli check of weight in $\{5, 6, 11\}$ exists.
5. For **pure** codes (hence all CWS codes) at $K \ge 38$: $H(A) \le (416 - 380)/38 = 18/19 < 1$, excluding all Pauli checks of weight $\{1, 2, 3, 4, 5, 6, 11\}$.
6. For **unrestricted** codes at $K \ge 39$: $A_5 + A_6 + A_{11} \le 3377422/3682965 < 1$, so **every Pauli check has weight in $\{7, 8, 9, 10\}$**.

---

## 3. Theorem 2: One-Check Sector LP and Exclusion of Weight-5 Checks at $K \ge 38$

Suppose an $((11, K, 3))_2$ code admits a Pauli check $s$ of weight $w$. By local Clifford equivalence, set $s = Z^{\otimes w} I^{\otimes (11-w)}$ and let $m = 11 - w$. A Pauli $E$ commutes with $s$ iff it has an even number $v$ of $\{X, Y\}$ factors on the first $w$ qubits; write its block type as $t = (u, v, r)$ where $u$ counts $Z$ on $[w]$, $v$ counts $\{X, Y\}$ on $[w]$, and $r$ counts $\{X, Y, Z\}$ on $\{w+1,\dots,11\}$. Multiplying by $s$ maps $(u, v, r) \mapsto (w-u-v, v, r)$ while preserving $c_E^2$ and hence the full type-sum $A_t := \sum_{E \in t} c_E^2$, so we collapse to orbits with representative $\tau = (\min(u, w-u-v), v, r)$ and introduce one nonnegative variable $x_{\mathrm{ov}} = A_t \ge 0$ shared by every type $t$ in orbit $\mathrm{ov}$ (avoiding division by orbit size so every constraint is an exact integer row after clearing $D = 2048$).

Using the exact integer product character matrix $M_w$ (for block `b`: $I \mapsto (1, 1, 2)$, $Z \mapsto (1, 1, -2)$, $X,Y \mapsto (1, -1, 0)$) times the quaternary Krawtchouk matrix $K_m$ on the $m$ idle qubits, we have $M[t'][t] = \sum_{E' \in t'} \chi(E', E)$ ($E \in t$), so `row_comb(tau)` equals $(D/K) B_{\tau}$ (for the uncollapsed type representative $\tau$), and every valid $((11, K, 3))_2$ code with check $s$ satisfies:
- $x_{(0,0,0)} = 1$, $K \sum_{\mathrm{all\;types}\;t} x_{\mathrm{ov}(t)} = D$ (and $x_{\mathrm{ov}} = 0$ for $1 \le \operatorname{wt} \le 2$ when pure);
- $B_{\tau} = x_{\tau}$ for commuting orbits with $\min \operatorname{wt}(\tau) \le 2$, and $B_{\tau} \ge x_{\tau}$ for all other commuting orbits (cleared to exact integers $K \cdot \mathrm{row\_comb}(\tau) = D x_{\tau}$ and $K \cdot \mathrm{row\_comb}(\tau) \ge D x_{\tau}$, respectively);
- $S_{\tau} \ge 0$ for all orbits $\tau$ with $w + v'$ even (since $s \widetilde{P} = (-1)^w \widetilde{P}$ kills all odd-parity shadow components), plus $K S_0 \le 1$ (Lemma 1.1; since `row_comb` computes $D S_\tau$ without dividing by $D$, this clears to $K(D S_0) \le D$), and $K(S_0 + S_1) \le 1$ when pure (since $\mu = 1$, cleared to $K(D S_0 + D S_1) \le D$).

In the active sector $\mathcal{E}_\sigma$ of $s$ ($\sigma = (-1)^w$):
- **Odd $w$:** $\mathcal{E}_{(-)} = \{X_j, Y_j : j \in [w]\}$. Since $X_j Y_j = i Z_j$ **commutes** with $s$, $A_1^{(-)} = A_{(1,0,0)}$ (nonzero in general!) and $A_2^{(-)} = A_{(0,2,0)}$, so Lemma 1.2 gives $(\mu - 1)^2 \le A_{(1,0,0)} + 2 A_{(0,2,0)}$. (Note also $S_0 = 0$.)
- **Even $w$:** $\mathcal{E}_{(+)} = \{Z_j : j \in [w]\} \cup \{X_k, Y_k, Z_k : k > w\}$. Then $A_1^{(+)} = A_{(0,0,1)}$ and $A_2^{(+)} = A_{(2,0,0)} + A_{(1,0,1)} + A_{(0,0,2)}$, giving $(\mu - 1)^2 \le A_1^{(+)} + 2 A_2^{(+)}$.

Partitioning $[0, 2]$ (which strictly contains $u_{\max}(K) \le 1.474022$ for all $32 \le K \le 42$) into rational subintervals $[t_0, t_1]$, on each subinterval we enforce $t_0^2 \le u_\sigma^2 \le t_1^2$ and the normalized Lemma 1.1 inequality $K(S_0 + S_1/(1+t_1)) \le 1$ (cleared to exact integers as $K(p_1 D S_0 + q_1 D S_1) \le p_1 D$, where $1 + t_1 = p_1/q_1$). Each subinterval's infeasibility is certified by an exact sparse integer Farkas dual vector $(y_{\mathrm{eq}}, y_{\mathrm{ub}})$ with $y_{\mathrm{ub}} \ge 0$, $y_{\mathrm{eq}}^T A_{\mathrm{eq}} + y_{\mathrm{ub}}^T A_{\mathrm{ub}} \ge 0$ componentwise, and $y_{\mathrm{eq}}^T b_{\mathrm{eq}} + y_{\mathrm{ub}}^T b_{\mathrm{ub}} < 0$ (verified in arbitrary-precision Python integer arithmetic by `verify.py`).

### Theorem 2 (Certified one-check exclusions)
The bundled certificates in `data/pc90329_certs.json.gz` (42 exact integer Farkas dual vectors) rigorously prove:

| Check weight $w$ | Class | Excluded $K$ | Subintervals | Sharpness / LP note |
|---:|---|---:|---:|---|
| 3 | unrestricted | $K \ge 32$ | 12 | Already excluded for $K \ge 33$ by Theorem 1; matches audited $K=32$ min check weight $\ge 4$ |
| 4 | unrestricted | $K \ge 33$ | 15 | Sharp at $K=32$ (explicit audited $w=4$ witness) |
| **5** | **unrestricted** | **$K \ge 38$** | **12** | **Closes gap below Theorem 1's $K \ge 39$; $K=37$ remains LP-feasible** |
| 5 | pure (incl. CWS) | $K \ge 38$ | 1 | Consistent with Theorem 1 pure bound |
| 6 | pure (incl. CWS) | $K \ge 38$ | 1 | Unrestricted $K=38$ remains LP-feasible |
| 11 | pure (incl. CWS) | $K \ge 38$ | 1 | Unrestricted $K=38$ remains LP-feasible |

*(Monotonicity: any $((11, K, 3))_2$ code with $K > K_0$ contains a $K_0$-dimensional subcode satisfying the same Knill–Laflamme conditions and fixing the same Pauli check $s$ pointwise, with the same purity property if pure. Hence nonexistence of an $((11, K_0, 3))_2$ code with check $s$ immediately implies nonexistence for every $K \ge K_0$; the same subcode argument applies to every two-check profile in Theorem 3.)*

---

## 4. Theorem 3: Complete 86-Profile Classification of Two Independent Checks

By Issue #3428 Part 2, any $((11, K, 3))_2$ code with $K \ge 33$ has at most two independent Pauli checks $\{s_1, s_2\}$ (generating a 4-element group $\{I, s_1, s_2, s_3 = s_1 s_2\}$). Up to qubit permutation and local Cliffords, $(s_1, s_2)$ partitions the 11 qubits into five blocks of sizes $(a, b_1, b_2, b_3, c)$ with $a + b_1 + b_2 + b_3 + c = 11$:
- block $a$: $s_1 = Z, s_2 = X$ ($a$ must be **even** so $s_1$ and $s_2$ commute),
- block $b_1$: $s_1 = Z, s_2 = I$; block $b_2$: $s_1 = I, s_2 = Z$; block $b_3$: $s_1 = Z, s_2 = Z$,
- block $c$: $s_1 = I, s_2 = I$ (idle qubits).

Thus $w_1 = a + b_1 + b_3$, $w_2 = a + b_2 + b_3$, $w_3 = a + b_1 + b_2$. By Theorem 1 (and `#3428` Part 1), $\min(w_1, w_2, w_3) \ge 5$ for all $K \ge 33$. Sorting $b_1 \le b_2 \le b_3$ yields **exactly 86** unordered profiles (independently enumerated and asserted in `verify.py`).

### Formulation
A Pauli state is indexed by $((a_x, a_y, a_z), (u_1, v_1), (u_2, v_2), (u_3, v_3), (r,))$, with commutation syndrome
$$(c_1, c_2) = \big((a_x + a_y + v_1 + v_3) \bmod 2,\; (a_y + a_z + v_2 + v_3) \bmod 2\big).$$
Multiplying by $\{I, s_1, s_2, s_3\}$ gives a 4-element symmetry group collapsing commuting block types $t$ into orbits, with one nonnegative variable $x_{\mathrm{ov}} = A_t = \sum_{E \in t} c_E^2 \ge 0$ shared by every type $t$ in orbit $\mathrm{ov}$ (so $B_{\tau} = x_{\tau}$ for $\min\operatorname{wt}(\tau) \le 2$ and $B_{\tau} \ge x_{\tau}$ otherwise, cleared to $K \cdot \mathrm{row\_comb}(\tau) = D x_{\tau}$ and $\ge D x_{\tau}$). The exact integer MacWilliams/shadow tensor product character matrix uses `mode='a'` (Klein-four character table on $\{I, X, Y, Z\}$), `mode='b'` on $b_1, b_2, b_3$, and `mode='c'` on $c$. Shadow components satisfy $S_\tau \ge 0$ whenever $(w_1 + c_1, w_2 + c_2) \equiv (0, 0) \pmod 2$. Since `row_comb` computes $D S_\tau$ without dividing by $D$, the normalized Lemma 1.1 constraints $K S_0 \le 1$, $K(S_0 + S_1) \le 1$ (pure), and $K(S_0 + S_1/(1+t_1)) \le 1$ (unrestricted, with $1 + t_1 = p_1/q_1$) clear to $K(D S_0) \le D$, $K(D S_0 + D S_1) \le D$, and $K(p_1 D S_0 + q_1 D S_1) \le p_1 D$, respectively.

The active weight-1 error sector $\mathcal{E}_{\sigma^*}$ with $\sigma^* = (w_1 \bmod 2, w_2 \bmod 2)$ has $m_{\sigma^*}$ active sites, with exact multiplicities asserted in `verify.py`:
- $\sigma^* = (0, 0)$: $m = b_1 + b_2 + b_3 + c$; $A_1^{(0,0)}$ counts the $3c$ weight-1 Paulis on block $c$ (zero if $c = 0$); $A_2^{(0,0)}$ counts $\binom{b_1+b_2+b_3}{2} + 3(b_1+b_2+b_3)c + 9\binom{c}{2}$ weight-2 Paulis.
- $\sigma^* = (1, 0)$: $m = a + b_1$; $A_1^{(1,0)}$ counts the $b_1$ $Z$-type Paulis on $b_1$ (zero if $b_1 = 0$); $A_2^{(1,0)}$ counts $\binom{a}{2} + 2 a b_1 + 4\binom{b_1}{2}$ weight-2 Paulis (using $X$ on block $a$, syndrome $(1,0)$).
- $\sigma^* = (0, 1)$: symmetric with $b_2$ and $Z$ on block $a$ (syndrome $(0,1)$).
- $\sigma^* = (1, 1)$: symmetric with $b_3$ and $Y$ on block $a$ (syndrome $(1,1)$).

By Lemma 1.2, when $A_1^{(\sigma^*)} = 0$ structurally, $u_{\sigma^*}^2 \le \frac{2(m-1)}{m} A_2^{(\sigma^*)}$ (or $0$ if $m \le 1$); otherwise $u_{\sigma^*}^2 \le A_1^{(\sigma^*)} + 2 A_2^{(\sigma^*)}$. Subcode monotonicity again implies that excluding profile $p$ at dimension $K_0$ excludes $p$ for all $K \ge K_0$.

### Summary Counts (out of 86 profiles)

| $K$ | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 41 | 42 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pure excluded | **54** | 54 | 56 | 58 | 58 | 68 | 68 | 71 | **76** | — |
| Unrestricted excluded | **45** | 45 | 45 | 50 | 55 | 57 | 67 | 70 | **76** | **76** |

**Key structural corollaries:**
1. **Idle-qubit bound ($c \ge 2$):** All **31/31** two-check profiles with $c \ge 2$ are excluded for pure codes (hence all CWS codes with affine dimension 9) at **$K \ge 33$** — sharp at $K = 32$, witnessed by audited samples `[4,1,2,2,2]` (`[7,7,8]`) and `[6,1,1,1,2]` (`[8,8,8]`). For unrestricted codes, `c >= 2` exclusion counts by minimum $K$ are: 22 at $K=33$, 24 at $K=36$, 28 at $K=37$, 29 at $K=38$, 30 at $K=39$, and **31/31 at $K \ge 41$**.
2. **CSS-like two-check bound ($a = 0$):** Of the **16** profiles with $a = 0$, **15/16** are excluded at **$K \ge 33$** for **both pure and unrestricted** codes; the sole survivor `[0,3,4,4,0]` (weights `[7,7,8]`, witnessed by 3 audited $K=32$ samples) is excluded at $K \ge 41$ (pure and unrestricted).
3. **Ten surviving profiles** (at $K = 41$ pure and $K = 42$ unrestricted): `[2,2,3,4,0]` (`[7,8,9]`), `[2,3,3,3,0]` (`[8,8,8]`), `[4,1,2,3,1]` (`[7,8,9]`), `[4,1,3,3,0]` (`[8,8,10]`), `[4,2,2,2,1]` (`[8,8,8]`), `[4,2,2,3,0]` (`[8,9,9]`), `[6,0,2,2,1]` (`[8,8,10]`), `[6,1,1,2,1]` (`[8,9,9]`), `[6,1,2,2,0]` (`[9,9,10]`), `[8,0,1,1,1]` (`[9,9,10]`).

### Complete 86-Profile Table

(`kp` / `kg` = smallest $K$ certified infeasible for pure / unrestricted; `—` = LP-feasible through $K=41$ pure / $K=42$ unrestricted; all 76 pure and 76 general certificates, covering 761 subintervals, are verified exactly by `verify.py`.)

| Profile `[a,b1,b2,b3,c]` | Weights | `kp` | `kg` | Profile `[a,b1,b2,b3,c]` | Weights | `kp` | `kg` |
|---|---|---:|---:|---|---|---:|---:|
| `[0,0,5,5,1]` | `[5,5,10]` | 33 | 33 | `[4,0,1,6,0]` | `[5,10,11]` | 33 | 33 |
| `[0,0,5,6,0]` | `[5,6,11]` | 33 | 33 | `[4,0,2,2,3]` | `[6,6,8]` | 33 | 33 |
| `[0,1,4,4,2]` | `[5,5,8]` | 33 | 33 | `[4,0,2,3,2]` | `[6,7,9]` | 33 | 37 |
| `[0,1,4,5,1]` | `[5,6,9]` | 33 | 33 | `[4,0,2,4,1]` | `[6,8,10]` | 38 | 39 |
| `[0,1,4,6,0]` | `[5,7,10]` | 33 | 33 | `[4,0,2,5,0]` | `[6,9,11]` | 33 | 33 |
| `[0,1,5,5,0]` | `[6,6,10]` | 33 | 33 | `[4,0,3,3,1]` | `[7,7,10]` | 40 | 40 |
| `[0,2,3,3,3]` | `[5,5,6]` | 33 | 33 | `[4,0,3,4,0]` | `[7,8,11]` | 38 | 39 |
| `[0,2,3,4,2]` | `[5,6,7]` | 33 | 33 | `[4,1,1,1,4]` | `[6,6,6]` | 33 | 33 |
| `[0,2,3,5,1]` | `[5,7,8]` | 33 | 33 | `[4,1,1,2,3]` | `[6,7,7]` | 33 | 33 |
| `[0,2,3,6,0]` | `[5,8,9]` | 33 | 33 | `[4,1,1,3,2]` | `[6,8,8]` | 33 | 37 |
| `[0,2,4,4,1]` | `[6,6,8]` | 33 | 33 | `[4,1,1,4,1]` | `[6,9,9]` | 38 | 39 |
| `[0,2,4,5,0]` | `[6,7,9]` | 33 | 33 | `[4,1,1,5,0]` | `[6,10,10]` | 33 | 33 |
| `[0,3,3,3,2]` | `[6,6,6]` | 33 | 33 | `[4,1,2,2,2]` | `[7,7,8]` | 33 | 39 |
| `[0,3,3,4,1]` | `[6,7,7]` | 33 | 33 | `[4,1,2,3,1]` | `[7,8,9]` | — | — |
| `[0,3,3,5,0]` | `[6,8,8]` | 33 | 33 | `[4,1,2,4,0]` | `[7,9,10]` | 41 | 41 |
| `[0,3,4,4,0]` | `[7,7,8]` | 41 | 41 | `[4,1,3,3,0]` | `[8,8,10]` | — | — |
| `[2,0,3,3,3]` | `[5,5,8]` | 33 | 33 | `[4,2,2,2,1]` | `[8,8,8]` | — | — |
| `[2,0,3,4,2]` | `[5,6,9]` | 33 | 33 | `[4,2,2,3,0]` | `[8,9,9]` | — | — |
| `[2,0,3,5,1]` | `[5,7,10]` | 36 | 36 | `[6,0,0,0,5]` | `[6,6,6]` | 33 | 33 |
| `[2,0,3,6,0]` | `[5,8,11]` | 33 | 33 | `[6,0,0,1,4]` | `[6,7,7]` | 33 | 33 |
| `[2,0,4,4,1]` | `[6,6,10]` | 35 | 36 | `[6,0,0,2,3]` | `[6,8,8]` | 33 | 33 |
| `[2,0,4,5,0]` | `[6,7,11]` | 35 | 36 | `[6,0,0,3,2]` | `[6,9,9]` | 33 | 33 |
| `[2,1,2,2,4]` | `[5,5,6]` | 33 | 33 | `[6,0,0,4,1]` | `[6,10,10]` | 33 | 33 |
| `[2,1,2,3,3]` | `[5,6,7]` | 33 | 33 | `[6,0,0,5,0]` | `[6,11,11]` | 33 | 33 |
| `[2,1,2,4,2]` | `[5,7,8]` | 33 | 33 | `[6,0,1,1,3]` | `[7,7,8]` | 33 | 36 |
| `[2,1,2,5,1]` | `[5,8,9]` | 38 | 38 | `[6,0,1,2,2]` | `[7,8,9]` | 33 | 37 |
| `[2,1,2,6,0]` | `[5,9,10]` | 33 | 33 | `[6,0,1,3,1]` | `[7,9,10]` | 41 | 41 |
| `[2,1,3,3,2]` | `[6,6,8]` | 33 | 33 | `[6,0,1,4,0]` | `[7,10,11]` | 33 | 33 |
| `[2,1,3,4,1]` | `[6,7,9]` | 38 | 39 | `[6,0,2,2,1]` | `[8,8,10]` | — | — |
| `[2,1,3,5,0]` | `[6,8,10]` | 38 | 39 | `[6,0,2,3,0]` | `[8,9,11]` | 38 | 39 |
| `[2,1,4,4,0]` | `[7,7,10]` | 40 | 40 | `[6,1,1,1,2]` | `[8,8,8]` | 33 | 41 |
| `[2,2,2,2,3]` | `[6,6,6]` | 33 | 33 | `[6,1,1,2,1]` | `[8,9,9]` | — | — |
| `[2,2,2,3,2]` | `[6,7,7]` | 33 | 33 | `[6,1,1,3,0]` | `[8,10,10]` | 41 | 41 |
| `[2,2,2,4,1]` | `[6,8,8]` | 38 | 39 | `[6,1,2,2,0]` | `[9,9,10]` | — | — |
| `[2,2,2,5,0]` | `[6,9,9]` | 38 | 39 | `[8,0,0,0,3]` | `[8,8,8]` | 33 | 38 |
| `[2,2,3,3,1]` | `[7,7,8]` | 41 | 41 | `[8,0,0,1,2]` | `[8,9,9]` | 33 | 37 |
| `[2,2,3,4,0]` | `[7,8,9]` | — | — | `[8,0,0,2,1]` | `[8,10,10]` | 36 | 37 |
| `[2,3,3,3,0]` | `[8,8,8]` | — | — | `[8,0,0,3,0]` | `[8,11,11]` | 33 | 33 |
| `[4,0,1,1,5]` | `[5,5,6]` | 33 | 33 | `[8,0,1,1,1]` | `[9,9,10]` | — | — |
| `[4,0,1,2,4]` | `[5,6,7]` | 33 | 33 | `[8,0,1,2,0]` | `[9,10,11]` | 38 | 39 |
| `[4,0,1,3,3]` | `[5,7,8]` | 33 | 33 | `[8,1,1,1,0]` | `[10,10,10]` | 40 | 40 |
| `[4,0,1,4,2]` | `[5,8,9]` | 33 | 36 | `[10,0,0,0,1]` | `[10,10,10]` | 33 | 33 |
| `[4,0,1,5,1]` | `[5,9,10]` | 33 | 33 | `[10,0,0,1,0]` | `[10,11,11]` | 33 | 33 |

---

## 5. Theorem 4: Odd-$K$ Shadow Bound, CWS Combinatorial Shadow Identity, and 2048-Sample Audit

### Proposition 4.1 (Unconditional odd-$K$ Kramers/Youla bound)
For every odd-dimension $((11, K, 3))_2$ code (no purity or stabilizer assumption), $K S_0 \le (K - 1)/K$.

**Proof.** From Lemma 1.1, $M_0 = V^T Y^{\otimes 11} V \in \mathbb{C}^{K \times K}$ is skew-symmetric ($M_0^T = -M_0$; equivalently, Youla's normal form [7] splits its singular values into pairs plus a zero for odd $K$). Because $K$ is odd, $\det(M_0) = \det(M_0^T) = (-1)^K \det(M_0) = -\det(M_0)$, so $\det(M_0) = 0$ and $\operatorname{rank}(M_0) \le K - 1$. Meanwhile, $M_0^\dagger M_0 = V^\dagger \widetilde{P} V \preceq V^\dagger V = I_K$, so every singular value $\sigma_j$ of $M_0$ lies in $[0, 1]$. Hence $K^2 S_0 = \|M_0\|_F^2 = \sum_{j=1}^{K-1} \sigma_j^2 \le K - 1$, giving $K S_0 \le (K-1)/K$. $\square$

### Proposition 4.2 (CWS graph-state shadow specialization and additional $n=11$ parity results)
For any $((n, K, d))_2$ CWS code with CWS group $S$, word-operator set $W$, stabilizer state $|S\rangle$, and $\overline{|S\rangle} = \zeta |S\rangle$ ($\zeta \in \mathcal{P}^n$), **Lai, Tseng, and Yu [9, Theorem 32 and Eq. (53)]** established the underlying unnormalized coset-distance count
$$f_{\mathrm{LTY}}(j) := \sum_{\beta \in \mathcal{E}_j^n} \operatorname{Tr}(\beta P \beta \widehat{P}) = \frac{\big|\{(\alpha, \beta) \in WS \times W \sigma_y^{\otimes n} \zeta S : \operatorname{wt}(\alpha\beta) = j\}\big|}{|S|}.$$
(We use $f_{\mathrm{LTY}}(j)$ to distinguish it from $f := K(S_0 + S_1)$ in Lemma 1.1; note that $f_{\mathrm{LTY}}(j) = K^2 S_j$ in our normalization, independently of the separate $\operatorname{Tr}(P\widehat{P})$ normalization branch in [9, Eq. (53)].)

Now let $(G, C)$ be any standard-form graph-state CWS code [5, 6] on $n = 11$ qubits with adjacency matrix $A_G \in \mathbb{F}_2^{11 \times 11}$, classical word set $C \subset \mathbb{F}_2^{11}$ of size $K$ (so $W = \{Z^w : w \in C\}$ and $S = \{g_x : x \in \mathbb{F}_2^{11}\}$ with $g_x = \prod_i (X_i \prod_{j \in N(i)} Z_j)^{x_i}$, $|S| = 2^{11}$), and single-site error-syndrome set $E_1 = \{e_i, A_G e_i, e_i + A_G e_i : i \in [11]\}$. Define $c_S \in \mathbb{F}_2^{11}$ by $(c_S)_i = (1 + \deg_G(i)) \bmod 2$.

- **Graph-state specialization of [9, Theorem 32, Eq. (53)]:**
  $$K^2 S_0 = |C \cap (C + c_S)|, \qquad K^2 S_1 = \sum_{e \in \mathcal{E}_1} |C \cap (C + c_S + \operatorname{syn}(e))|.$$
  *Derivation.* A graph state $|G\rangle$ has real computational-basis amplitudes, so $\overline{|G\rangle} = |G\rangle$ and $\zeta = I^{\otimes 11}$. Writing $Y_i = -i Z_i X_i$, we have $\sigma_y^{\otimes 11} \propto Z^{\mathbf{1}} X^{\mathbf{1}} \propto Z^{c_S} g_{\mathbf{1}} \in Z^{c_S} S$ up to global phase (since $g_{\mathbf{1}}$ has $X$-part $X^{\mathbf{1}}$ and $Z$-part $Z^d$ with $d_i = \deg_G(i) \bmod 2$). Thus up to phases, $W \sigma_y^{\otimes 11} S = \{Z^{w' + c_S} s' : w' \in C, s' \in S\}$. Setting $s'' = s s' \in S$ cancels the $|S|$ denominator in $f_{\mathrm{LTY}}(j)$, yielding $K^2 S_j = f_{\mathrm{LTY}}(j) = |\{(w, w', s'') \in C \times C \times S : \operatorname{wt}(Z^{w + w' + c_S} s'') = j\}|$. For $j = 0$, this requires $s'' = I$ and $w' = w + c_S$. For $j = 1$, every $e \in \mathcal{E}_1$ decomposes uniquely as $e \propto Z^{\operatorname{syn}(e)} s''$ ($s'' \in S$, with $\operatorname{syn}(e) \in E_1$), giving $w' = w + c_S + \operatorname{syn}(e)$ and summing over all $e \in \mathcal{E}_1$. (Equivalently, by Fourier inversion on $\mathbb{F}_2^{11}$, $\operatorname{wt}(g_x) \equiv x \cdot c_S \pmod 2$ yields the same two counts.)

- **Additional results specific to this submission:**
  1. $c_S \ne 0$ for every 11-vertex graph $G$ (by the handshaking lemma, $\sum_{i=1}^{11} \deg_G(i)$ is even, so not all 11 degrees can be odd).
  2. For every graph-state stabilizer element $g_x$, $\operatorname{wt}(g_x) = |x| + |A_G x| - |x \cap A_G x| \equiv x \cdot c_S \pmod 2$ (since $|x \cap A_G x|$ counts twice the number of edges inside $\operatorname{supp}(x)$ and is therefore even).
  3. For any $((11, K, 3))_2$ CWS code with $K \ge 33$ (pure by `#3428` Part 1; the same algebraic identity holds for any pure code, including $K = 32$), $K f = K^2(S_0 + S_1) = (K^2 H(A) + 10 K^2 - 352 K)/64 \in [0, K]$ is an integer satisfying:
     - If $c_S \in E_1$ (say $c_S = \operatorname{syn}(e_*)$): Knill–Laflamme disjointness forces $K^2 S_0 = 0$, $K^2 S_1 = K$, $f = 1$, $K f = K$, and $K^2 H(A) = K(416 - 10K)$.
     - If $c_S \notin E_1$: every involution $u \mapsto u + c_S$ and $u \mapsto u + c_S + \operatorname{syn}(e)$ is fixed-point-free (by (1) and $c_S \notin E_1$), so $K^2 S_0$, $K^2 S_1$, and $K f$ are all **even integers**. In particular, at $K = 40$, $K^2 H(A) \ge 0$ yields $K f \in \{30, 32, 34, 36, 38, 40\}$; at $K = 39$, $K^2 H(A) \ge H(N) \ge 342$ (`#3428` §1.1) yields $K f \ge 1824/64 = 28.5$, so $K f \in \{30, 32, 34, 36, 38\}$ when $c_S \notin E_1$ (or $K f = 39$ iff $c_S \in E_1$, with $K^2 H(A) = 1014$).

*(Remark: for odd $n=11$, the graph-state CWS representation covers all CWS codes up to local Cliffords [6]. The above results do not by themselves exclude $K = 39$ or $40$, since $K(416-10K) \ge 342$ holds at both.)*

### Reproducible Audit of 2048 Random-Graph Greedy CWS Samples
All 8 scrubbed output shards are bundled in `data/pc90329_cws_shards.json.gz` (139,773 bytes / 136.5 KiB, SHA-256 `af6b0c5fd8c372ff3accf353024292efabbd8dbf0d206d427bfd67dc0f45ad56`): edge probabilities $p = 0.2, 0.3, \dots, 0.9$ (`task = 0..7`), 256 samples per `p` (each seeded via `numpy.random.default_rng([90329, task, j])` and taking the best of 64 random graphs $G(11, p)$ with 96 randomized greedy clique restarts from $C = \{0\}$, evaluating up to 16 free candidates per step). Every single one of the 2048 samples is re-audited from scratch inside `verify.py` for symmetric hollow adjacency, uniqueness of the 33 single-site syndromes, and disjointness of all $34 K$ translated syndromes ($529/529$ Knill–Laflamme conditions):

| Edge prob. $p$ | Samples | Empty ($K=0$) | Min nonzero $K$ | Median nonzero $K$ | Max $K$ | $K=31$ | $K=32$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.2 | 256 | 112 | 23 | 26.0 | 29 | 0 | 0 |
| 0.3 | 256 | 0 | 25 | 27.0 | 32 | 0 | 24 |
| 0.4 | 256 | 0 | 25 | 28.0 | 32 | 1 | 68 |
| 0.5 | 256 | 0 | 26 | 30.0 | 32 | 4 | 114 |
| 0.6 | 256 | 0 | 25 | 30.0 | 32 | 1 | 103 |
| 0.7 | 256 | 0 | 26 | 29.0 | 32 | 2 | 95 |
| 0.8 | 256 | 0 | 25 | 28.0 | 32 | 3 | 40 |
| 0.9 | 256 | 93 | 24 | 26.0 | 32 | 2 | 2 |
| **Total** | **2048** | **205** | **23** | — | **32** | **13** | **446** |

Global $K$ distribution: `{0: 205, 23: 2, 24: 20, 25: 109, 26: 298, 27: 312, 28: 346, 29: 190, 30: 107, 31: 13, 32: 446}`; `1843` valid CWS codes, `0` invalid. Among the **`446`** $K=32$ samples:
- **Graph-representation and subspace (projector) uniqueness:** `verify.py` verifies `446` distinct labeled graph adjacency matrices $G$, `446` distinct sorted word sets $C$, and **`446` distinct exact code subspaces** (distinct orthogonal projectors $P_Q = \sum_{w \in C} Z^w |G\rangle\langle G| Z^w$). Uniqueness of $P_Q$ is checked via its exact orthogonal Pauli-basis expansion: writing $g_x = (-1)^{q_G(x)} Z^{A_G x} X^x$, we have $\operatorname{Tr}(P_Q Z^b X^x) = \big(\sum_{w \in C} (-1)^{x \cdot w}\big) (-1)^{q_G(x)} \delta_{b, A_G x}$, so the tuple of nonzero entries $(x, A_G x, q_G(x) \bmod 2, \sum_{w \in C} (-1)^{x \cdot w})$ uniquely determines $P_Q$ (with Parseval check $\sum_x y(x)^2 = D K = 65536$). Full local-Clifford and qubit-permutation equivalence classes were **not** exhaustively deduplicated; `210` distinct `(A_enumerator, #checks, is_linear)` invariant classes occur, giving a lower bound of `210` inequivalent $K = 32$ codes.
- `446/446` are pure and pass the exact graph-state overlap identity (with exact divisibility by $D = 2048$).
- `126` are additive (stabilizer) and `320` are nonadditive CWS.
- Independent check dimensions: `{2: 9, 3: 8, 4: 64, 5: 239, 6: 126}`. Minimum check weight: `{4: 31, 5: 25, 6: 94, 7: 238, 8: 58}`. Two-check profile counts (9 total): `[0,3,4,4,0]: 3`, `[6,1,1,1,2]: 5`, `[4,1,2,2,2]: 1`.
- Top 10 integer overlap pairs $(K^2 S_0, K^2 S_1) = (1024 S_0, 1024 S_1)$ (dividing by $K = 32$ gives $(32 S_0, 32 S_1) = (K S_0, K S_1)$): `(0,32): 302`, `(0,16): 57`, `(0,0): 35`, `(0,24): 11`, `(16,16): 10`, `(8,24): 7`, `(12,20): 4`, `(14,18): 2`, `(0,20): 2`, `(6,26): 2` (`432/446` codes; `21` distinct pairs occur in total, all even integer pairs summing to $\le K = 32$, so $K(S_0 + S_1) \le 1$ consistent with Lemma 1.1 for pure codes). Here `14/446` satisfy $c_S \in E_1$, all with $(K^2 S_0, K^2 S_1) = (0, 32)$ (i.e., $(32 S_0, 32 S_1) = (0, 1)$), while the remaining `288/446` attaining $(0, 32)$ have $c_S \notin E_1$, which is permitted for even $K = 32$.
- Five scrubbed $K=32$ witnesses (one $w=4$, one $w=5$, and one per distinct 2-check profile) are stored in `data/pc90329_certs.json.gz`, matched inside `data/pc90329_cws_shards.json.gz`, and re-verified directly inside `verify.py`:
  - `w=4` witness: $(K^2 S_0, K^2 S_1) = (0, 32)$, i.e., $(32 S_0, 32 S_1) = (0, 1)$ ($c_S \notin E_1$),
  - `w=5` witness: $(K^2 S_0, K^2 S_1) = (0, 32)$, i.e., $(32 S_0, 32 S_1) = (0, 1)$ ($c_S \notin E_1$),
  - `[0,3,4,4,0]`, weights `[7,7,8]`, $(K^2 S_0, K^2 S_1) = (0, 16)$, i.e., $(32 S_0, 32 S_1) = (0, 1/2)$ (excluded at $K \ge 41$ pure/unrestricted),
  - `[6,1,1,1,2]`, weights `[8,8,8]`, $(K^2 S_0, K^2 S_1) = (0, 30)$, i.e., $(32 S_0, 32 S_1) = (0, 15/16)$ (excluded at $K \ge 33$ pure, $K \ge 41$ unrestricted),
  - `[4,1,2,2,2]`, weights `[7,7,8]`, $(K^2 S_0, K^2 S_1) = (0, 16)$, i.e., $(32 S_0, 32 S_1) = (0, 1/2)$ (excluded at $K \ge 33$ pure, $K \ge 39$ unrestricted).

*(Cross-check with literature: we also downloaded the exact $\mathbb{Q}(\sqrt{3})$ Terwilliger-SDP certificate `11_43_3.jl` from the repository accompanying [4] (`ganglesmunne/SDP_bounds_on_quantum_codes_rational_certificates`), confirming independently that the published $K \le 42$ unrestricted upper bound is sound. Separately, numerical experiments adding $f - 1 \le u$ and $K S_0 + K S_1/\mu \le 1$ to the bare Terwilliger SDP still left $K = 42$ unrestricted feasible, consistent with the remark in [4] that adding $KB_i^{(\mathrm{AH})} \ge A_i^{(\mathrm{AH})}$ — i.e., $B_i \ge A_i$ in our normalization — and $S_i \ge 0$ does not tighten $n \le 19$.)*

---

## 6. Independent Verification and Open Gap

Running `sh verify.sh` (pure Python 3.10+ standard library, single-threaded, `-IS -W error`, refusing `-O`) completes in ~31 s and independently checks:
1. Theorem 1 exact gap vector, Krawtchouk identity, exact rational bounds, closed-form unimodal `A_1, A_2` bounds, outward-rounded `Decimal` ceilings, $u_{\max}(K) \le 2$ for all $32 \le K \le 42$, and pure CWS arithmetic checks at $K=39, 40, 41$.
2. Theorem 2 exact integer Farkas dual verification of all 6 one-check exclusions (42 subintervals) over exact contiguous rational covers of $[0, u_{\max}(K)]$, including exact multiplicity assertions for $A_1^{(\pm)}$ and $A_2^{(\pm)}$.
3. Theorem 3 independent enumeration of all 86 profiles and exact integer Farkas dual verification of all 76 pure + 76 unrestricted (761 subintervals) certificates, with exact multiplicity assertions for $A_1^{(\sigma^*)}$ and $A_2^{(\sigma^*)}$ and exact count consistency.
4. Theorem 4 exact 529/529 Knill–Laflamme disjointness, stabilizer check rank, minimum check weight, Parseval check, and graph-state shadow overlap identity on all 5 scrubbed $K=32$ witnesses (reporting both $(K^2 S_0, K^2 S_1)$ and $(32 S_0, 32 S_1)$), **plus** the complete reproducible audit of all 8 bundled CWS shards in `data/pc90329_cws_shards.json.gz` (all 2048 samples, per-`p` table, global $K$ distribution, exact uniqueness of all 446 graphs, 446 word sets, and 446 orthogonal code-subspace projectors $P_Q$, `126/320/210`, check ranks, min check weights, two-check profiles, all 21 $(K^2 S_0, K^2 S_1)$ pairs, `14/288` `c_S in E_1` split, and matching of all 5 witnesses).

**Open gap.** Determining whether any $((11, K, 3))_2$ code exists for $33 \le K \le 42$ unrestricted ($33 \le K \le 41$ pure, $33 \le K \le 40$ CWS) remains open. Any such code must have at most two independent Pauli checks, weight in $\{7, 8, 9, 10\}$ for every check when $K \ge 39$ unrestricted (or $K \ge 38$ pure, or $w \ge 6$ unrestricted at $K = 38$), and—if it has two independent checks—must fall into one of the unexcluded profiles above (at most 10 profiles at $K = 41$ pure / $K = 42$ unrestricted, none with $c \ge 2$ or $a = 0$).

---

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *Quantum Error Correction via Codes over GF(4)*, IEEE Trans. Inf. Theory **44**, 1369–1387 (1998), [doi:10.1109/18.681315](https://doi.org/10.1109/18.681315), [arXiv:quant-ph/9608006](https://arxiv.org/abs/quant-ph/9608006).
2. P. Shor and R. Laflamme, *Quantum Analog of the MacWilliams Identities for Classical Coding Theory*, Phys. Rev. Lett. **78**, 1600–1602 (1997), [doi:10.1103/PhysRevLett.78.1600](https://doi.org/10.1103/PhysRevLett.78.1600).
3. E. M. Rains, *Quantum shadow enumerators*, IEEE Trans. Inf. Theory **45**, 2361–2366 (1999), [doi:10.1109/18.796376](https://doi.org/10.1109/18.796376), [arXiv:quant-ph/9611001](https://arxiv.org/abs/quant-ph/9611001).
4. G. Anglès Munné and F. Huber, *SDP bounds on quantum codes: rational certificates*, [arXiv:2603.19901](https://arxiv.org/abs/2603.19901); rational certificates at [ganglesmunne/SDP_bounds_on_quantum_codes_rational_certificates](https://github.com/ganglesmunne/SDP_bounds_on_quantum_codes_rational_certificates). (Building on G. Anglès Munné, A. Nemec, and F. Huber, *SDP bounds on quantum codes*, [arXiv:2408.10323](https://arxiv.org/abs/2408.10323).)
5. A. Rigby, J. C. Olivier, and P. Jarvis, *Heuristic construction of codeword stabilized codes*, Phys. Rev. A **100**, 062303 (2019), [doi:10.1103/PhysRevA.100.062303](https://doi.org/10.1103/PhysRevA.100.062303), [arXiv:1907.04537](https://arxiv.org/abs/1907.04537).
6. A. Cross, G. Smith, J. A. Smolin, and B. Zeng, *Codeword Stabilized Quantum Codes*, IEEE Trans. Inf. Theory **55**, 433–438 (2009), [doi:10.1109/TIT.2008.2008136](https://doi.org/10.1109/TIT.2008.2008136).
7. D. C. Youla, *A Normal Form for a Matrix under the Unitary Congruence Group*, Can. J. Math. **13**, 694–704 (1961), [doi:10.4153/CJM-1961-059-8](https://doi.org/10.4153/CJM-1961-059-8).
8. H.-M. Yu and Q. Qian, *PC-90329 — exact exclusions at the dimension-33 threshold*, [OpenRSI-Foundation/physics-commons Issue #3428](https://github.com/OpenRSI-Foundation/physics-commons/issues/3428) (accepted partial result, 2026-12-19).
9. C.-Y. Lai, P.-C. Tseng, and W.-H. Yu, *Semidefinite Programming Bounds on the Size of Entanglement-Assisted Codeword Stabilized Quantum Codes*, IEEE Trans. Inf. Theory **70**(11), 7867–7881 (2024), [doi:10.1109/TIT.2024.3433550](https://doi.org/10.1109/TIT.2024.3433550), [arXiv:2311.07111v2](https://arxiv.org/abs/2311.07111v2) (Theorem 32 and Eq. (53); revised 2 Aug 2024).
