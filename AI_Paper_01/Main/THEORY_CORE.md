# THEORY_CORE — 研究の核となる数式・理論枠組み

本ファイルは **AI_Paper_01**（3次元準結晶ハイドレート・非 Frank–Kasper 骨格の安定性予測とゲスト逆設計）の理論的骨格を集約したものである。既存成果（`M2026F`, `M2026`, `M2026B`, `M2026C`, `M2026D`, `KMT2026`）の厳密な数式と、本研究で拡張・統合する目標方程式を明確に区別して記す。

---

## 1. 空クラスレート骨格の幾何制約と双調和グラフ弾性（基盤：`M2026F` / `KMT2026`）

### 1.1 Frank–Kasper (FK) 骨格の YK 線形制約と Coxeter 理想環サイズ
5員環と6員環のみで構成される FK 双対クラスレート骨格（12, 14, 15, 16 面体ケージ個数 $N_{12}, N_{14}, N_{15}, N_{16}$）は、整数線形関係（Yeh–Kuo / YK 制約）を満たす：

$$-6 N_{12} + 2 N_{14} + 7 N_{15} + 12 N_{16} = 0$$

したがって任意の FK 骨格のケージ組成比は、3つの基本構造（`CS-I` [A15], `CS-II` [C15], `HS-I` [Z]）が張る 2 次元 YK 平面（$x_{\mathrm{YK}} + y_{\mathrm{YK}} + z_{\mathrm{YK}} = 1$）上に拘束される。

理想正四面体の二面角を $\theta_T = \arccos(1/3) \approx 70.5288^\circ$ とすると、3次元ユークリッド空間で歪みなく正四面体を辺周りに詰める理想環サイズ（Coxeter ideal mean ring size）は

$$q_0 = \frac{2\pi}{\theta_T} \approx 5.10430$$

である。FK 骨格の平均環サイズ $\bar{q}$ は `CS-II` ($5.1000$)・`HS-I` ($5.1064$)・`CS-I` ($5.1111$) と $q_0$ のごく近傍に張り付くため、大域的な 5/6 員環比のみでは空骨格エネルギー $E^0$ を説明できない。

### 1.2 離散 Regge 角欠損と頂点スカラー曲率
$q$ 員環（ほぼ平面：$z_{\mathrm{rms}} < 0.08\,\text{\AA}$）を双対正四面体充填の辺に対応させ、離散 Regge 角欠損（angular deficit）を次式で定義する：

$$\delta_q = 2\pi - q\,\theta_T = (q_0 - q)\,\theta_T$$

4配位水分子頂点 $i$ において、6つの $\mathrm{O\text{--}O\text{--}O}$ 結合角を張る 6 本の最短経路環（King 1967 環）サイズを $q_{i,a}$ ($a=1,\dots,6$) とし、頂点スカラー曲率 $\kappa_i$ と中心化曲率 $\kappa_{c,i}$ を定義する：

$$\kappa_i = \frac{1}{6} \sum_{a=1}^{6} \delta_{q_{i,a}}, \qquad \kappa_{c,i} = \kappa_i - \bar{\kappa} = -\theta_T \left(\bar{q}_i - \bar{q}_{\mathrm{ang}}\right)$$

*(注意：$\bar{\kappa}$ を引く中心化により $q_0$ は恒等的に相殺される。)*

### 1.3 グラフラプラシアン・スペクトル弾性族と双調和ピーク ($m=2$)
周期水素結合グラフ（頂点数 $N_w$）の組み合わせグラフラプラシアンを $L = D - A$、Moore–Penrose 擬似逆行列を $L^+$ とすると、非遮蔽・遮蔽スペクトル弾性エネルギー族は次式で与えられる：

$$S^{(m)}(\infty) = \frac{1}{N_w} \boldsymbol{\kappa}_c^\top \left(L^+\right)^m \boldsymbol{\kappa}_c, \qquad S^{(m)}(\xi) = \frac{1}{N_w} \boldsymbol{\kappa}_c^\top \left(L + \xi^{-2} I\right)^{-m} \boldsymbol{\kappa}_c$$

- $m = 1$：調和（$\nabla^{-2}$、静電アナロジー）カーネル $S_{\mathrm{el}}$
- **$m = 2$：双調和（$\nabla^{-4}$、連続体転傾線弾性）カーネル $S_{\mathrm{bih}}$** — 75種の FK 骨格（mW, TIP4P/Ice）において $m=2$ で鋭い最大相関（$r = 0.916\text{–}0.953$）を示し、14群 LOGO-CV で零ハイパーパラメータ RMSE $136.5\text{–}138.3\,\mathrm{J\,mol^{-1}}$ を達成（30-VOP の $349.4\text{–}402.3\,\mathrm{J\,mol^{-1}}$ を圧倒）。
- **大単位胞（$N_w \le 10^4$）の高速計算**: 密行列固有値分解を避け、疎線形方程式
  $$(L + \mathbf{e}_1\mathbf{e}_1^\top)\mathbf{u} = \boldsymbol{\kappa}_c, \qquad \mathbf{u} \leftarrow \mathbf{u} - \bar{u}\mathbf{1}, \qquad S_{\mathrm{bih}}(\infty) = \frac{1}{N_w}\|\mathbf{u}\|_2^2$$
  を `scipy.sparse.linalg.spsolve` で解くことでミリ秒オーダーで厳密評価できる。

---

## 2. 本研究（Phase 1）で突破すべき非FK骨格の2大破綻機構と拡張定式化

`M2026F`（`EXPLORATION.md` / `claims.yaml`）により、平面環仮定に基づく $S_{\mathrm{bih}}$ は非FK骨格・欠陥領域で以下の **2つの明確な物理機構** により破綻することが判明している。

1. **破綻機構 I — 頂点内符号相殺（Intra-vertex Sign Cancellation）**:
   - 例：`SOD`（$4^6 6^8$）では各頂点が 4員環 2個（$\delta_4 > 0$）と 6員環 4個（$\delta_6 < 0$）を共有するため、線形平均 $\kappa_i \approx 0 \Rightarrow S_{\mathrm{bih}}(\infty) = 0$ となり、実際の不安定化（$+4.82\,\mathrm{kJ\,mol^{-1}}$ vs `CS-II`）を大幅に過小評価する。
   - **局所2次モーメント項（角度平均）**: 相殺されない局所角欠損分散は
     $$\langle \delta_q^2 \rangle_{\mathrm{ang}} = \frac{1}{6 N_w} \sum_{i=1}^{N_w} \sum_{a=1}^{6} \delta_{q_{i,a}}^2, \qquad \mathrm{Var}_{\mathrm{intra}}(i) = \frac{1}{6}\sum_{a=1}^{6} \left(\delta_{q_{i,a}} - \kappa_i\right)^2$$
     で捕捉される（環平均ではなく6結合角平均で標準化することが必須）。
2. **破綻機構 II — 6/7員環の3次元パッカリング（3D Ring Puckering）**:
   - 平面環近似の適用限界は $z_{\mathrm{rms}} < 0.08\,\text{\AA}$（FK 75種＋QC 7種はすべて $\le 0.075\,\text{\AA}$）。
   - 氷 $\mathrm{Ih}$ ($0.573\,\text{\AA}$), $\mathrm{Ic}$ ($0.448\,\text{\AA}$), `CRN1/2` ($0.495\text{–}0.498\,\text{\AA}$), WWW 4/7員環欠陥 ($0.38\text{–}0.66\,\text{\AA}$) では、$q \ge 6$ 環が3次元的に折り畳まれて（chair / boat 型パッカリング）角過剰を逃がすため、平面角欠損 $\delta_q$ を使うと欠陥エネルギーを約 4 倍過大評価する。

### 2.1 Phase 1 で発見・検証した一般化空骨格エネルギー理論（第一原理パッカリング緩和曲げ＋双調和グラフ弾性）

任意の $q$ 員環（平衡 $\mathrm{O\text{--}O}$ 結合長 $r_0$、面外 RMSD 振幅 $z_q$）の3次元パッカリングによる実効内部結合角 $\alpha_q^{\mathrm{eff}}(z_q)$ は、交互上下変位幾何から**自由パラメータ零**で次式により与えられる：

$$\cos\alpha_q^{\mathrm{eff}}(z_q) = -\cos\!\left(\frac{2\pi}{q}\right) + \frac{4 z_q^2}{r_0^2}\left(1 + \cos\!\left(\frac{2\pi}{q}\right)\right)$$

- **$q \le 5$（4員環・5員環）**: 平面角（$90^\circ, 108^\circ$）がすでに正四面体角 $\theta_{\mathrm{tet}} = \arccos(-1/3) \approx 109.4712^\circ$ 以下であるため、パッカリングは角歪みを増大させるのみ（4員環は平面拘束・歪み緩和不可）。
- **$q \ge 6$（6/7/8員環）**: 平面角（$120^\circ, 128.6^\circ, 135^\circ$）が $\theta_{\mathrm{tet}}$ より大きいため、3次元パッカリングにより $\cos\alpha_q^{\mathrm{eff}}$ が $\cos\theta_{\mathrm{tet}} = -1/3$ へ緩和する（緩和上限 $\cos\alpha_q^{\mathrm{eff}} \le -1/3$）。特に6員環の理想いす型（`Ic`）では
  $$z_6^{\mathrm{chair}} = \frac{r_0}{6} \quad \left(\text{mW: } r_0 = 2.6855\,\text{\AA} \implies z_6^{\mathrm{chair}} = 0.44758\,\text{\AA}\text{、MD実測 } 0.44758\,\text{\AA}\text{ と5桁一致}\right)$$
  で歪みが厳密に零となる。

これより、6結合角平均の**局所パッカリング緩和角曲げ歪み** $B_{\mathrm{eff}}$ を定義する：

$$B_{\mathrm{eff}}(\mathcal{G}) \equiv \sum_{q} f_{q,\mathrm{ang}} \left(\cos\alpha_q^{\mathrm{eff}}(z_q) + \frac{1}{3}\right)^2$$

さらに、面外パッカリングによる長距離双調和剛性の軟化係数（Föppl–von Kármán 型の幾何軟化、特性振幅は自由パラメータ零の $z_c \equiv r_0 / 6$）を結合した **統一空骨格エネルギー式（`P0` / `P0b`）** を得る：

$$E^0(\mathcal{G}) = E_{\mathrm{Ih}} + K_{3b}\,B_{\mathrm{eff}}(\mathcal{G}) + k_{\mathrm{bih}}\,\frac{S_{\mathrm{bih}}(\mathcal{G})}{1 + \left(\frac{z_{\mathrm{rms}}}{r_0 / 6}\right)^2}$$

- **Stillinger–Weber mW の解析的剛性**: $K_{3b}^{\mathrm{mW}} = 6 \lambda \epsilon \exp\!\left(\frac{2\gamma}{r_0/\sigma - a}\right) = 104.12\,\mathrm{kJ\,mol^{-1}}$（85構造 OLS 傾き $98.25\text{–}99.18\,\mathrm{kJ\,mol^{-1}}$ と5%以内で第一原理一致）。
- **検証実績（`scripts/02_phase1_unified_model.py`, 全85構造 = 74 FK + 11 non-FK＋未学習7準結晶近似）**:
  - ハイパーパラメータ零・フィット定数わずか1個（$k_{\mathrm{bih}}$）で、全85構造 $R^2 = 0.916\text{–}0.928$、厳密な20群 LOGO-CV RMSE = $0.190\text{–}0.205\,\mathrm{kJ\,mol^{-1}}$（`M2026F` $0.652$ の 3.4倍改善）、FK 14群 LOGO-CV = $122.5\text{–}133.8\,\mathrm{J\,mol^{-1}}$（`M2026F` $138.3$ を上回る）、未学習7準結晶近似 MAE = $20.4\text{–}35.8\,\mathrm{J\,mol^{-1}}$、Laves 5多型単調性および Stampfli 12回対称順序を厳密保持。
- **Phase 1B 外部検証と適用限界の確定（`scripts/03_phase1b_expanded_and_www.py`, 重複除外済み新規21非FK骨格）**:
  - **2体 vs 3体分解（`mw_relax.py`：LAMMPS 10構造と `0.0000 kJ/mol` 一致）**: クラスレート／通常ゼオライト領域では $E_{2b} \approx -51.75\text{–}-51.85\,\mathrm{kJ\,mol^{-1}}$ でほぼ一定であり、多型間エネルギー差の 95–100% が純粋な3体角曲げ $E_{3b}$ に由来する。
  - **適用領域（クラスレート適合非FK・単4員環ゼオライト）**: 未学習の新規 `GenIce3` 骨格（`sV`, `dtc`, `IWV`, `c2te`, `MAR`, `LTA`）に対し、再フィット零の `P0b` が誤差 `-0.008`〜`-0.533 kJ/mol` で外挿成功（一方 `M2026F` 平面1pは全21構造で RMSE `5.685 kJ/mol`, $\rho=-0.108$ に崩壊）。未緩和座標 `Raw P0` でも順位相関 $\rho = 0.789$（4/5 Top-5一致）を示し、Phase 2 のゼロMD一次選抜器として十分な性能を確認。
  - **明確な物理的適用限界（`non_claims` 候補）**:
    1. **高密度氷・非結合第2近接侵入領域**（`ice2`, `ice12`, `c1te`, `PCOD8007225`, `PCOD8301974`）：非水素結合第2近接分子が mW カットオフ（$r_{\mathrm{cut}}=4.3065\,\text{\AA}$）内へ侵入し、$E_{2b} \approx -58\text{〜}-66\,\mathrm{kJ\,mol^{-1}}$・$E_{3b} \approx +10\text{〜}+19\,\mathrm{kJ\,mol^{-1}}$ となる領域。
    2. **二重4員環（D4R 立方体）高歪みゼオライト**（`FAU`, `EMT`, `RHO`, `BSV`, `ACO`）：4員環対角線 $\sqrt{2}r_0 \approx 3.80\,\text{\AA} < 4.31\,\text{\AA}$ が頂点あたり3本集積し、2体伸縮（$+1\text{〜}+2\,\mathrm{kJ\,mol^{-1}}$）と極端な3体歪み（$+7\text{〜}+11\,\mathrm{kJ\,mol^{-1}}$）が生じる（いずれも `Ih` より $+8\text{〜}+13\,\mathrm{kJ\,mol^{-1}}$ 高く、ハイドレート候補圏外）。
    3. **環平均角近似の天井（`ice17`/`PCOD8204698`）**: ねじれた大環（8〜10員環）では平均角が $\theta_{\mathrm{tet}}$ でも環内個々の結合角分散が残るため $+0.5\text{〜}+0.8\,\mathrm{kJ\,mol^{-1}}$ の残差が残る。
  - **個別環パッカリング曲率 $\tilde{S}_{\mathrm{bih}}$ の棄却**: WWW 4/7員環欠陥で7員環曲率のみを緩和すると 4/7 双極子相殺が壊れて**非遮蔽正モノポール**が生成され、誤差が `P0_scalar` (`1.13–2.15x`) より悪化 (`2.89–5.62x`) することを実証。スカラー幾何軟化 `P0` / `P0b` を Phase 1 最終モデルとして確定。

### 2.2 Phase 2：3次元正20面体準結晶近似の6次元カット＆射影と二段階 Pachner 双対生成理論

3次元正20面体準結晶（$I_h$ 対称、5回回転軸）に対応する4配位クラスレート水骨格を構成するため、本研究では **ケージ中心点集合 $\mathcal{P} \subset \mathbb{T}^3$ の周期ボロノイ／ラゲール双対** を用いる。任意の非縮退3次元周期ドロネー四面体分割 $\mathcal{T}(\mathcal{P})$ は厳密な **4正則周期双対グラフ** $\mathcal{G}_{\mathrm{dual}} = (V, E)$ を与える（各四面体 $t \in \mathcal{T}$ が水分子酸素頂点 $v_t \in V$、共有三角形面 $f$ が水素結合辺 $e_f \in E$、ドロネー辺 $e_{\mathrm{Del}}$ の周囲に集まる四面体数 $q(e_{\mathrm{Del}})$ が双対 $q$ 員水環サイズとなる）。

1. **6次元超立方格子カット＆射影（6D Cut-and-Project, Fibonacci $p/q$ 近似）**:
   正20面体基底行列 $\mathbf{B}_\parallel, \mathbf{B}_\perp \in \mathbb{R}^{3\times 6}$ を黄金比 $\tau = (1+\sqrt{5})/2$ および有理近似比 $\tau_{p/q} = F_{n+1}/F_n \in \{1/1, 2/1, 3/2, \dots\}$（$\mathrm{P/I/F}$ 型6次元格子）で構成し、垂直空間球窓 $\|\mathbf{x}_\perp\| < R_\perp$ 内の格子点を物理空間 $\mathbb{R}^3$ の周期セルへ射影する：
   $$\mathbf{x}_\parallel = \mathbf{B}_\parallel \mathbf{n}, \qquad \mathbf{x}_\perp = \mathbf{B}_\perp \mathbf{n}, \qquad \mathbf{n} \in \mathbb{Z}^6_{\mathrm{P/I/F}},\quad \|\mathbf{x}_\perp\| < R_\perp$$
   また、既知の3次元正20面体近似結晶クラスター（Bergman 1/1 [$Im\bar{3}$, 81ケージ], Mackay 1/1, Tsai 1/1）も BCC 原始胞へ還元して同一枠組みで扱う。
2. **二段階ビステラー Pachner アニーリング（$3\to 2$ フリップによる $q=3$ 水環の厳密消去と $q=4$ 低減）**:
   一般の6次元射影点集合や LJ 緩和充填には $q(e_{\mathrm{Del}}) = 3$ のドロネー辺が混入し、双対に極端な角歪み（$60^\circ$ 三角水環）を生じて mW で4配位崩壊する。そこでケージ中心座標 $\mathbf{c}_m$ に対し、ドロネー辺次数 $q(e_{\mathrm{Del}})$ に応じた幾何学的緩和力を作用させて周期ドロネー分割上で $3\to 2$ Pachner フリップを誘発する：
   - **Stage A（TCP 指向アニーリング）**: $q=3$ 辺を強く伸長・$q=4$ 辺を中程度伸長・$q\ge 7$ 辺を収縮させ、4員環密度を低減しつつ正20面体局所秩序（Steinhardt $Q_6$）を高める。
   - **Stage B（純 $q=3$ 消去クリーンアップ）**: $q=4$ 斥力を遮断し $q=3$ 辺のみを伸長させることで、低い4員環密度を保ったまま $n(q=3)=0$ を保証する（不収束時は LJ 充填からの純 $q=3$ 消去へフォールバック）。
3. **Stage 0 調和双対プリインフレーション → 精密 mW 0 K 緩和 → 氷則無分極検証**:
   周期ドロネー双対の厳密4正則トポロジー $E_{\mathrm{dual}}$ を保存したまま、短すぎるボロノイ辺（$0.2\text{–}1.8\,\text{\AA}$）を調和結合・正四面体角ポテンシャル（$r_0=2.70\,\text{\AA}, \cos\theta_{\mathrm{tet}}=-1/3$）で滑らかに膨張（Stage 0）した後、三斜晶 mW 0 K 緩和（`mw_relax.py`）へ渡す。さらに全頂点4配位（`ok_4coord`）・Euler 閉路分解＋有向閉路反転による **厳密 Bernal–Fowler 2-in/2-out 無分極氷則配置**（$\|\mathbf{P}\|/N_w < 10^{-3}$）および各ケージの **最大内接球半径（Chebyshev $R_{\mathrm{inscr}}$）** を自動検証して Phase 3 (`vdwp.cage`) へ引き渡す。

---

## 3. 多成分 vdWP 理論・大ポテンシャル定式化（基盤：`M2026` / `M2026B` / `vdwp`）

### 3.1 大ポテンシャルと相安定性のスカラー不等式
結晶構造 $\alpha$（単位水分子あたりのケージ種 $i$ の個数 $\alpha_i$、空骨格水化学ポテンシャル $\mu_w^{\beta,\alpha}$）に対し、$M$ 成分ゲストのフガシティベクトル $\mathbf{f} = (f_1, \dots, f_M)$（化学ポテンシャル $\mu_k$）のもとでの単一占有 vdWP 水化学ポテンシャル（＝大ポテンシャル密度 $\omega^\alpha$）は

$$\omega^\alpha(T, P, \boldsymbol{\mu}) = \mu_w^\alpha(T, P, \mathbf{f}) = \mu_w^{\beta,\alpha}(T, P) - RT \sum_{i} \alpha_i \ln\left(1 + \sum_{k=1}^{M} C_{i,k}^\alpha(T) f_k\right)$$

多重占有（ケージ種 $i$ に最大 $n_{\max,i}$ 個のゲストを収容、大分配関数 $\Xi_i^\alpha(T, \mathbf{f})$）を含む一般化では：

$$\mu_w^\alpha(T, P, \mathbf{f}) = \mu_w^{\beta,\alpha}(T, P) - RT \sum_{i} \alpha_i \ln \Xi_i^\alpha(T, \mathbf{f}), \qquad \Xi_i^\alpha(T, \mathbf{f}) = 1 + \sum_{\mathbf{n} \neq \mathbf{0}} Z_{i,\mathbf{n}}^\alpha(T) \prod_{k=1}^{M} \left(\frac{f_k}{k_B T}\right)^{n_k}$$

液相水（$L$）と氷（$\mathrm{ice}$）の自動切替基準ポテンシャルを $\mu_w^W(T,P) = \min[\mu_w^L(T,P), \mu_w^{\mathrm{ice}}(T,P)]$ とし、相対大ポテンシャルを

$$\Phi^\alpha(T, P, \mathbf{f}) \equiv \mu_w^\alpha(T, P, \mathbf{f}) - \mu_w^W(T, P) = \Delta\mu_w^{\beta,\alpha-W}(T, P) - RT \sum_i \alpha_i \ln \Xi_i^\alpha(T, \mathbf{f})$$

と定義すると、流体相許容領域 $\mathbf{f} \in \mathcal{D}_F(T,P)$（Peng–Robinson EOS ＋ 下凸包 VLE クリップ）のもとで、**候補相 $\alpha^*$ が熱力学的に最安定となる必要十分条件**は次式に帰着する：

$$\Phi^{\alpha^*}(T, P, \mathbf{f}) \le 0 \quad \text{かつ} \quad \Phi^{\alpha^*}(T, P, \mathbf{f}) \le \min_{\alpha' \in \mathcal{C}_{\mathrm{comp}}} \Phi^{\alpha'}(T, P, \mathbf{f})$$

ここで競合相集合 $\mathcal{C}_{\mathrm{comp}} = \{\mathrm{CS\text{-}I}, \mathrm{CS\text{-}II}, \mathrm{HS\text{-}I}, \mathrm{TS\text{-}I}, \mathrm{sH}, \text{既知高圧氷/水和物}\}$ である。

### 3.2 空骨格化学ポテンシャル差の接続（Phase 1 → Phase 3 ブリッジ）
`vdwp` における空骨格基準値 $\Delta\mu_w^{\beta,\alpha-W}(T,P)$ は、既知の基準骨格（例：`CS-II`）からの差として空骨格エネルギー差 $\Delta E^0(\alpha) = E^0(\alpha) - E^0(\mathrm{CS\text{-}II})$、体積差 $\Delta v^0(\alpha)$、振動・残余エントロピー差 $\Delta s^0(\alpha)$ で結ばれる：

$$\Delta\mu_w^{\beta,\alpha-W}(T,P) = \Delta\mu_w^{\beta,\mathrm{CS\text{-}II}-W}(T,P) + \Delta E^0(\alpha) + P\,\Delta v^0(\alpha) - T\,\Delta s^0(\alpha)$$

これにより、**Phase 1 の一般化グラフ弾性モデルが予測する $\Delta E^0(\alpha)$** を直接 Phase 3 の大ポテンシャルスクリーニングへ投入できる。

---

## 4. 全原子6Dケージ自由エネルギー積分（基盤：`M2026C` / `M2026D` / `vdwp.cage`）

非球対称な非FKケージや3D準結晶近似の多面体ケージ（Wyckoff サイト分裂を含む）では、球対称1-shell LJD 近似が破綻するため、`vdwp.cage` による全原子6次元配位積分を用いる：

1. **ゲスト非依存3Dポテンシャル場分解**: ホスト水骨格の固定座標に対し、LJ 斥力場 $\Phi_{12}(\mathbf{r})$、LJ 引力場 $\Phi_6(\mathbf{r})$、および 3D 周期 Ewald 静電場 $\Phi_{\mathrm{elec}}(\mathbf{r})$ を事前計算し、有効距離変換（$s_{12}, s_6$）上で3重3次 B-スプライン補間する。
2. **2段階層化 6D Sobol 準モンテカルロ状態密度 $g_1(w)$**: ケージ内部の並進3D＋回転3D空間でゲスト–ホスト相互作用エネルギー $w(\mathbf{r}, \boldsymbol{\Omega})$ の状態密度 $g_1(w)$ を構築し、任意温度 $T$ の Langmuir 定数 $C_{i,k}^\alpha(T)$ をリウェイティングで高速評価する：
   $$C_{i,k}^\alpha(T) = \frac{1}{k_B T} \int_{\Omega_i} \frac{d\mathbf{r}\,d\boldsymbol{\Omega}}{8\pi^2} \exp\left[-\frac{w_{i,k}(\mathbf{r}, \boldsymbol{\Omega})}{k_B T}\right] = \frac{V_i}{k_B T} \int g_{1,i,k}(w)\,e^{-w/(k_B T)}\,dw$$
3. **プロトン無秩序アンサンブル平均**: `GenIce3` で生成した $M$ 個（例：$M=16$）の無分極プロトン無秩序配置についてケージ自由エネルギー平均・分散を評価。
4. **多重占有拡張**: 必要に応じて 3D FFT 畳み込み（$n=2,3$）・IS-Histo・SIS（$n_{\max}\le 6$）および2次 Feynman–Hibbs 量子補正（$\mathrm{H_2}, \mathrm{Ne}$ 等）を適用。

---

## 5. ゲスト分子逆設計と安定性ギャップ最適化の定式化（Phase 3 核方程式）

対象とする 3D 準結晶近似または非FK骨格 $\alpha^*$ に対し、競合相全体に対する最小自由エネルギーギャップ（負ならば $\alpha^*$ が熱力学的最安定、正ならば最小の準安定ペナルティ）を定義する：

$$\Delta\Phi_{\mathrm{comp}}(\alpha^*; \mathbf{g}, T, P, \mathbf{y}) \equiv \Phi^{\alpha^*}(T,P,\mathbf{f}(\mathbf{g},T,P,\mathbf{y})) - \min\left(0,\; \min_{\alpha' \in \mathcal{C}_{\mathrm{comp}}} \Phi^{\alpha'}(T,P,\mathbf{f}(\mathbf{g},T,P,\mathbf{y}))\right)$$

逆設計問題は以下の2段階で解く：
1. **連続仮想ゲスト逆設計**: ゲスト特徴パラメータ $\mathbf{g} = \{(\sigma_k, \varepsilon_k, \text{形状異方性}, \text{双極子})\}$ および熱力学状態 $(T, P, \mathbf{y})$ について $\min \Delta\Phi_{\mathrm{comp}}$ を探索し、$\alpha^*$ を安定化させるために必要な **理論的ゲスト要件（サイズ比・立体選択性・臨界温度 $T_c$ 制約）** を抽出する。
2. **実在低反応性分子スクリーニング**: `M2026D` の低 $T_c$ 分子ライブラリ＋小型ヘルパーガス群＋大型 `sH`/クラスラシルゲスト群（全26実在分子・全325二成分組合せ）上で PR-EOS VLE 下凸包込みで $\Delta\Phi_{\mathrm{comp}}$ を評価し、**実験的に合成可能な候補系と相安定ウィンドウ**を特定する（あるいは No-Go 境界を定量証明する）。

### 5.1 Phase 3 で証明・検証した YK 重心 No-Go 定理と非FK脱出則

1. **純 FK 3D 正20面体準結晶の YK 重心 No-Go 定理（`Bergman_1_1_FK` 厳密証明）**:
   任意の純 FK 骨格のケージ組成ベクトル $\boldsymbol{\alpha} = (\alpha_{12}, \alpha_{14}, \alpha_{15}, \alpha_{16})$ は基本結晶 $\{\mathrm{CS1}, \mathrm{CS2}, \mathrm{HS1}\}$ の凸結合（YK 単体）に拘束される。特に 3D 正20面体近似 `Bergman_1_1_FK`（$Im\bar{3}$, $N_w=460$, 81ケージ）は厳密に `CS2`–`HS1` 辺上に位置する：
   $$\boldsymbol{\alpha}(\mathrm{Bergman}) = \frac{17}{23}\,\boldsymbol{\alpha}(\mathrm{CS2}) + \frac{6}{23}\,\boldsymbol{\alpha}(\mathrm{HS1})$$
   したがって、**ケージ移行可能性（cage transferability）近似のもとでは**、任意成分数・任意 $(T, P)$・任意力場に対し、占有安定化項も同一の凸結合となる：
   $$\Delta\mu_{\mathrm{occ}}^{\mathrm{trans}}(\mathrm{Bergman}) = \frac{17}{23}\,\Delta\mu_{\mathrm{occ}}(\mathrm{CS2}) + \frac{6}{23}\,\Delta\mu_{\mathrm{occ}}(\mathrm{HS1})$$
   一方、空骨格化学ポテンシャル $\mu_e(\mathrm{Bergman})$ は Phase 1 の双調和転傾歪み $S_{\mathrm{bih}}$ により弦 $\frac{17}{23}\mu_e(\mathrm{CS2}) + \frac{6}{23}\mu_e(\mathrm{HS1})$ より **`+0.356 kJ/mol`** 高い。ゆえに移行可能近似では全熱力学空間で **厳密 No-Go** である。
2. **異方性ゲストによる 6D Wyckoff 分裂（唯一の FK 脱出レバー）**:
   全原子 6D `vdwp.cage` 検証（`scripts/10`・`11`）の結果、**球対称仮想ゲスト**（$\sigma = 3.2\text{–}6.8\,\text{\AA}$）の Wyckoff 分裂利得 $\delta\mu_{\mathrm{split}} = \Delta\mu_{\mathrm{occ}}^{\mathrm{6D}}(\mathrm{Bergman}) - [\frac{17}{23}\Delta\mu_{\mathrm{occ}}^{\mathrm{6D}}(\mathrm{CS2}) + \frac{6}{23}\Delta\mu_{\mathrm{occ}}^{\mathrm{6D}}(\mathrm{HS1})]$ は厳密に $\ge 0.000\,\mathrm{kJ/mol}$（No-Go 定理を 4 桁で確認）。対照的に、**棒状回転楕円体ダイマー（`VDIM_L3.4`）** は `Bergman` の異方性 $5^{12}6^4$ 軌道を選択的に安定化して $\delta\mu_{\mathrm{split}} = -0.566\,\mathrm{kJ/mol}$ と弦ペナルティを突破し、全球競合ギャップを `+0.438 → +0.195 kJ/mol` まで半減させる。ただし端点結晶（`CS2` または `HS1` 単独）には及ばず、全26実在分子・325二成分 PR-EOS+VLE 探索でも最小ギャップは `+0.325 kJ/mol`（`Ar + cC6H12`, 250 K で `+0.309 kJ/mol`）に留まる。
3. **非FK 骨格による YK 単体脱出と例外なき巨大ケージ密度・真球度設計則（v2.0.0 確定）**:
   4員環を含む非FK 骨格は YK 単体の外へ脱出できるが、空骨格の4員環角曲げ税（直接 TIP4P/Ice で $\Delta U^0 \approx +0.76\text{〜}+1.83\,\mathrm{kJ/mol}$；mW 比で `NON` `-0.786`・`SGT` `-0.504 kJ/mol` 軟化）をヘルパー無しで返済するためには、**4員環が FK 競合相を立体排除する超大型ケージ（$R_{\mathrm{inscr}} \ge 4.7\,\text{\AA}$）を高密度（$\alpha_{\mathrm{giant}} \ge 0.06\,\text{ケージ}/\mathrm{H_2O}$）で形成すること**が例外なき必須条件である：
   - **成功（$\Delta\Phi_{\mathrm{comp}} < 0$）**:
     - `SGT`（唯一のヘルパー不要非 FK 基底状態：$4^3 5^6 6^{11}$ 型真球 20 面体 $R_{\mathrm{inscr}}=5.28\,\text{\AA}$, 真球度 $R_{\mathrm{shell}}/R_{\mathrm{inscr}}=1.018$, $\alpha_{\mathrm{giant}}=4/64=0.0625$；直接 TIP4P/Ice 仮想 `-1.814 kJ/mol`、完全液体 `PF223TMB` [$T_m\approx 180\,\mathrm{K}$] 250 K `-0.252 kJ/mol`、`2233TMP` [$T_m=263.4\,\mathrm{K}$] 273 K `+0.048` / 250 K `-0.307 kJ/mol`；GROMACS 2000 bar 異方性 NPT-MD で正方晶完全保持・膨潤 `+4.22%`）。
     - `HS3/sH`（ヘルパー必須：$R_{\mathrm{inscr}}=4.97\,\text{\AA}$, $\alpha_{\mathrm{giant}}=1/34=0.0294$ を 5/34 の小型ケージで救済；273 K 完全液体 `Ar+2244TMP` `-0.590`, `Ar+11DMCH` `-0.471`, `Ar+cisDec` `-0.422 kJ/mol`）。
   - **準安定／No-Go**: `NON`（IZA 厳密値 $4/88=0.0455 < 0.06$, 38 頂点 $[5^8 6^{12}]$ ケージ：直接 TIP4P/Ice 仮想 `+0.572 kJ/mol`；ただし GROMACS 1500 bar NPT-MD では `NON+16×22DMB` が速度論的に保持 [4 配位 97.4%, O-RMSD `0.956 Å`]）、`DDR`（$6/120=0.0500 < 0.06$：仮想 `+0.791` / 実在 `+1.224 kJ/mol`）、および中径ケージ非 FK 3D 準結晶近似（`AI_Paper_02` へ独立移管：`Icos21`/`Mackay`, $R_{\mathrm{inscr}}\le 4.16\,\text{\AA}$, `+1.53`〜`+3.22 kJ/mol`）。
