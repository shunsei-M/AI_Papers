# EXPLORATION.md — 探索ログ・仮説・死路・検証ロードマップ

本ファイルは [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) の **Native-First Mode (Phase 2A)** に従い、研究開始時から仮説・試行錯誤・死路（dead ends）・数値的落とし穴・パラメータ閾値を逐次記録する一次ログである。

> **Native-First 運用ルール**: 探索初期（Phase 2A）では `claims.yaml` や `CITATION.cff` を早まって固定しない。主要な定量的発見が2〜5件結晶化した段階（Phase 2B）で `claims.yaml` と `tests/test_claims.py` へ昇格させ、敵対的AI査読を通したうえで論文執筆（Phase 2C）へ進む。

---

## 1. 初期仮説（Phase 0 時点）

- **H1（非FK歪み理論）**: `M2026F` の双調和グラフ弾性 $S_{\mathrm{bih}}(\infty)$ が非FK骨格で破綻する2要因——①頂点内4/6員環の符号相殺（`SOD` 型過小評価）と②6/7員環の3次元パッカリング（`Ih`/WWW欠陥型過大評価）——を、角度平均局所分散 $\langle \mathrm{Var}_{\mathrm{intra}} \rangle$ とパッカリング緩和項（またはトポロジカル非平面性指標）で補正すれば、FK 75構造の精度を保ちつつ非FK・4/7員環・3D準結晶近似まで統一予測できる。
- **H2（3D正20面体準結晶近似の低歪み領域）**: 6次元超立方格子 $\mathbb{Z}^6 \to \mathbb{R}^3$ カット＆射影や Bergman/Mackay クラスター充填の双対から生成される 3D 準結晶クラスレート近似骨格の中に、FK 近似（2D Stampfli/Cockayne）と同等あるいは競合しうる低歪み骨格が存在する（あるいは存在する下界を定量化できる）。
- **H3（多成分ゲスト逆設計による安定化ウィンドウ）**: 複数サイズの非等価ケージを持つ3D準結晶近似または非FK骨格に対し、大ポテンシャル $\Phi^\alpha$ を最小化する多成分ゲスト組（例：大型主ゲスト＋中/小ケージ選択的ヘルパーガス）を `vdwp.cage` で逆設計することで、sI/sII/sH/TS-I すべてに競合する安定（または到達可能な準安定）相ウィンドウを同定できる。

---

## 2. 先行研究（`M2026F` / `M2026` / `M2026C` / `M2026D`）から引き継いだ既知の死路・落とし穴

*(同じ轍を踏まないため、Phase 0 時点で先行リポジトリの `EXPLORATION.md` から引き継ぐ重要事項)*

1. **大域的 5/6 員環比や 30-VOP 回帰の採用は NG (`M2026F`)**: 30-VOP は YK 制約による 8–9 本の厳密線形従属を含み、Group LOGO-CV で $349\text{–}402\,\mathrm{J\,mol^{-1}}$ へ崩壊する。多変量ブラックボックス回帰ではなく低パラメータ物理記述子＋Group LOGO-CV を必須とする。
2. **多パラメータ FK フィットモデルをパッカリング領域へ外挿しない (`M2026F`)**: `M7_ReggeGreen_5p` は $q_{\mathrm{diff}}$ と $S_{\mathrm{glob}}$ の逆符号大係数が氷 Ih で発散する。非FK・パッカリング領域の評価は必ず外挿安定な物理項で行う。
3. **角度平均 vs 環平均の混同に注意 (`M2026F`)**: 局所角欠損の2次モーメントは必ず各頂点の 6 つの $\mathrm{O\text{--}O\text{--}O}$ 結合角に基づく角度平均 $\langle \delta_q^2 \rangle_{\mathrm{ang}}$ で定義する。
4. **重複構造・崩壊構造の事前除外 (`M2026F`)**: `GenIce3` の `HS2` は `C14` とトポロジカル同一。`Struct52`, `ice16`, `MEP` は mW で4配位崩壊する（`ok_4coord` 検証を必須化）。
5. **大単位胞での密行列固有値分解を避ける (`M2026F`)**: $N_w \sim 10^3\text{–}10^4$ の準結晶近似では `scipy.sparse.linalg.spsolve` によるピン止め疎解法 $(L+\mathbf{e}_1\mathbf{e}_1^\top)\mathbf{u}=\boldsymbol{\kappa}_c$ を使用する。
6. **球対称 LJD のみで非等価・異方ケージを判定しない (`M2026D`)**: Wyckoff 分裂（TS-I の `8i`/`8j` 等）や非球対称ケージは `vdwp.cage` の全原子 6D Sobol QMC＋3D Ewald＋プロトン無秩序アンサンブルで必ず確認する。
7. **macOS/Linux のロケール依存 (`agent-native-paper`)**: YAML/JSON/TeX の読み書きには常に `encoding="utf-8"` を明示する。

---

## 3. フェーズ別マイルストーンと検証ゲート

| Phase | 目標 | 完了・移行ゲート |
|---|---|---|
| **Phase 0（完了）** | `AI_Paper_01` 立ち上げ、核数式・引用リンク集約、先行リポジトリ（`M2026F`, `vdwp`, `M2026C/D`）の手元再現 | ✅ `fetch_refs.sh` 全10リポジトリ取得完了、`M2026F` `unittest` 7/7 PASS (0.059 s) |
| **Phase 1（完了 — 1A＋1B 停止線到達）** | 非FK・4/7員環・パッカリングを含む拡張空骨格ベンチマーク構築と一般化グラフ弾性モデル確立 | ✅ `P0`/`P0b`（1係数・零ハイパラ）で20群LOGO-CV 3.4倍改善＋新規21非FK骨格ゼロ再フィット外部検証完了＋`mw_relax.py` (0.0000 kJ/mol一致, 0.1–0.7 s/構造)＋Phase 2 スクリーニングゲート($\rho=0.789\text{–}0.919$)確認。これ以上の Phase 1 深掘りは行わず Phase 2 へ移行 |
| **Phase 2（完了）** | 3D正20面体準結晶近似骨格（6Dカット＆射影 / クラスター双対）＆新規非FK骨格の自動生成・選抜 | ✅ 全6種の4配位完全・厳密無分極（`Dip/N=0.0000`）3D正20面体骨格（純FK `Bergman_1_1_FK`＋非FK 6D 2/1 / Mackay / Tsai 5種）＋Phase 3 結晶競合プール10種を `data/phase2_master_catalog.json`・`data/phase2_structures/*.json` へ格納完了 |
| **Phase 3（完了）** | `vdwp.cage` による6Dケージ自由エネルギー計算・仮想＆実在ゲスト逆設計・全競合相との大ポテンシャル比較 | ✅ 12骨格×42対称軌道×50ゲスト×4温度の6D積分完了。YK重心No-Go定理＋異方ダイマー分裂（`Bergman`）、非FK超大型ケージ脱出（`HS3`/`NON`/`SGT` 安定化ウィンドウ確定＋$\pm 0.20$ kJ/mol 感度検証）、非FK 3D準結晶の定量No-Go境界を確定 |
| **Phase 4（完了 — v1.0.0）** | `claims.yaml`＋`tests/test_claims.py` 固定 → 敵対的自己査読 → 日英同期 LaTeX 論文レンダリング（`AI_Paper_01-en.tex` / `AI_Paper_01-ja.tex`）＆公式 `agent-native-paper` バリデーション通過 | ✅ `unittest` 7/7 PASS (0.04 s)、`swh_artifact_cli.py validate` PASS、日英30数値同期＆LaTeX構文検査全件通過（オプション：Phase 4B NPT-MD検証＆タグ付け・SWHIDアーカイブ） |

---

## 4. 実験・検討ログ（時系列）

- **2026-12-19 (Phase 0 初期化)**:
  - `shunsei-M/AI_Papers` 配下に `AI_Paper_01/` を作成。
  - `Main/THEORY_CORE.md` に `M2026F`・`M2026`・`M2026C`・`M2026D` の核数式と本研究の拡張方針を整理。
  - `references/` に全引用リンク集（`LINKS.md`）、BibTeX（`references.bib`）、リポジトリ固定マニフェスト（`REPOS_MANIFEST.yaml`）、一括取得スクリプト（`fetch_refs.sh`）を整備。
- **2026-12-19 (Phase 0 完了 → Phase 1 初回突破)**:
  - `fetch_refs.sh` で全10リポジトリを取得し、`M2026F` の `tests/test_claims.py` が **7/7 PASS (0.059 s)** であることを確認。
  - `scripts/01_phase1_nonfk_diagnostics.py` および `scripts/02_phase1_unified_model.py` を実装・実行（結果：`data/phase1_nonfk_analysis.json`, `data/phase1_unified_model.json`, `figures/fig1_phase1_unified_strain.png`）。
  - **発見1（第一原理パッカリング角と解析的 mW 剛性の一致）**: $q$ 員環のパッカリング角公式 $\cos\alpha_q^{\mathrm{eff}}(z_q) = -\cos(2\pi/q) + \frac{4z_q^2}{r_0^2}(1+\cos(2\pi/q))$ により、理想いす6員環振幅 $r_0/6 = 0.44758\,\text{\AA}$ が mW `Ic` 実測（$0.44758\,\text{\AA}$）と5桁一致。さらに $B_{\mathrm{eff}}$ の経験傾き（$98.3\text{–}99.2\,\mathrm{kJ/mol}$）が Stillinger–Weber mW の解析的3体剛性 $K_{3b}^{\mathrm{mW}} = 104.12\,\mathrm{kJ/mol}$ と 5% 以内で一致した。
  - **発見2（零ハイパーパラメータ・1フィット係数統一式 `P0`/`P0b`）**: 軟化特性長を自由パラメータ零の幾何定数 $z_c \equiv r_0/6$ に固定した $E^0 = E_{\mathrm{Ih}} + K_{3b}^{\mathrm{mW}} B_{\mathrm{eff}} + k_{\mathrm{bih}} S_{\mathrm{bih}} / [1 + (z_{\mathrm{rms}}/(r_0/6))^2]$ により、厳密な20群 LOGO-CV（14 FK群＋6 non-FK群）で全85構造 RMSE が `0.652 → 0.190 kJ/mol`（`P0b`）/ `0.205 kJ/mol`（`P0`）、non-FK 6群 LOGO-CV が `1.699 → 0.422 kJ/mol` へ4倍改善。同時に FK 14群 LOGO-CV (`122.5–133.8 J/mol` vs `M2026F` `138.3`)、未学習7準結晶近似 MAE (`20.4–35.8 J/mol`)、Laves 5多型単調性、Stampfli 12回対称順序をすべて保持。TIP4P/Ice (75 FK + 7 QC) でも 14群 LOGO-CV `135.4 J/mol`・QC MAE `25.0 J/mol` を確認。
  - **死路・負の知見（重要）**:
    1. **$\phi_{\ge 6}^2$ による $S_{\mathrm{bih}}$ の完全遮断は NG (`U2`)**: `CRN1`/`CRN2` では $\phi_{\ge 6} = 0$ となり長距離不均一歪みを過度に消し去るため $-1.8\,\mathrm{kJ/mol}$ 過小評価する。平均曲率緩和は $B_{\mathrm{eff}}$ が担い、長距離不均一歪みは $1/[1+(z_{\mathrm{rms}}/z_c)^2]$ の連続軟化とすべき。
    2. **$z_c$ のデータ駆動選択は `Amorphous_CRN` ホールドアウト時に不安定 (`P1`/`P3`)**: 平面FK群だけでは $z_c$ が拘束されず $z_c \to \infty$ へ逃げる。幾何定数 $z_c \equiv r_0/6$ の理論固定が不可欠。
    3. **残存誤差の所在（Phase 1B 課題）**:
       - `ice17`（5/8員環, $S_{\mathrm{bih}}=0$, 残差 $+0.84\,\mathrm{kJ/mol}$）および `DDR`/`NON`（7/8員環含む, 残差 $+0.52\text{–}0.72\,\mathrm{kJ/mol}$）に多孔・大環特有の結合伸縮／ねじれ残差が残る。
       - 16 WWW 4/7員環欠陥へのゼロショット外挿では過大評価が `6.02x → 2.98x`（RMSE `291 → 122 kJ/def`）へ半減したものの、依然約3倍残存。原因は `M2026F` 保存値の平面 `n_ds_bih_inf` を流用した点にあり、7員環の曲率源自体をパッカリング緩和してグラフ上で $\tilde{S}_{\mathrm{bih}}$ を直接再計算する必要がある。
  - *Next action*: ①（Phase 1B）大環残差の検証＋新規非FK骨格（ゼオライトIZA等）の追加検証、または② **Phase 2（3D正20面体準結晶ハイドレート近似骨格の6Dカット＆射影＋ボロノイ双対生成パイプライン）** へ進む。

- **2026-12-23 (Phase 1B 完了・停止線確定 → Phase 2 移行準備完了)**:
  - **ツール開発・検証 (`scripts/mw_relax.py`)**: 純 Python/NumPy/SciPy (`L-BFGS-B`＋解析的原子力＆ボックスビリアル勾配) による Stillinger–Weber mW 0 K 緩和器を構築。`M2026F` の LAMMPS 基準10構造（`Ih, Ic, CS2, CS1, HS3, SOD, ice17, DDR, SGT, NON`）すべてと **`0.0000 kJ/mol`** で厳密一致（0.1–0.7 秒/構造）。
  - **発見3（$E_{2b}$ vs $E_{3b}$ 正確分解と `ice17` 残差の正体）**: 通常クラスレート・ゼオライトでは $E_{2b} \approx -51.75\text{–}-51.85\,\mathrm{kJ/mol}$ でほぼ不変であり、`ice17`（$E_{2b}=-51.755, E_{3b}=1.130$）の `+0.84 kJ/mol` 残差は結合伸縮ではなく、8員環チャネル内の個別結合角分散（平均角 $\theta_{\mathrm{tet}}$ 付近でのピンチ／伸び）に由来することを実証。
  - **発見4（重複除外済み新規21 `GenIce3` 非FK 骨格へのゼロ再フィット外部検証）**: `scripts/03_phase1b_expanded_and_www.py` を実行（`sH==DOH==HS3`, `MTN==CS2==ice16`, `MEP==CS1`, `sIII==TS1`, `sIV==HS1`, `CS4==sVII==SOD` のエイリアスを除外）。クラスレート適合非FK・単4員環ゼオライト（`sV, dtc, IWV, c2te, MAR, LTA`）で `P0b` 誤差 `-0.008`〜`-0.533 kJ/mol` を確認（`M2026F` 平面1pは全21構造 RMSE `5.685 kJ/mol`, $\rho=-0.108$）。また未緩和 `Raw P0` で $\rho=0.789$（エイリアス含む32種では $\rho=0.919$, Top-5 5/5一致）を達成し、Phase 2 用の高速二段階スクリーニング（`Raw P0` 一次選抜 → `mw_relax.py` 0.2秒精密評価）を確定。
  - **重要な反証・死路（Phase 1B で棄却）**:
    1. **グラフ上個別環パッカリング曲率 `S_bih_ring` (`PerRing`) は WWW 4/7員環欠陥で反証**: `CS2` ($N=1088$)・`CS1` ($N=368$) の直接 WWW 緩和欠陥で、`P0_scalar` が `1.13–2.15x` と良好なのに対し、`PerRing` は `2.89–5.62x` へ悪化。理由：4/7員環のトポロジカル双極子から7員環曲率のみを減衰させると**非遮蔽正モノポール**が生まれ、周期系 $(L^+)^2$ が発散的に増大するため。`PerRing` を正式棄却し、スカラー幾何軟化 `P0`/`P0b` を確定モデルとする。
    2. **明確な適用限界の切り分け（深掘り停止線）**: 高密度氷（`ice2, ice12, c1te, PCOD`）での mW 第2近接侵入（$r < 4.31\,\text{\AA}$）および D4R 立方体ゼオライト（`FAU, EMT, RHO, BSV, ACO`：4員環対角 $\sqrt{2}r_0=3.80\,\text{\AA} < 4.31\,\text{\AA}$ が3本集積し `Ih` より $+8\text{〜}+13\,\mathrm{kJ/mol}$ 高エネルギー）は、いずれもハイドレート形成圏外であるため Phase 1 では深掘りせず `non_claims` として明記する。
  - *Next action*: **Phase 2（3次元正20面体準結晶ハイドレート近似骨格＆新規低歪み非FK骨格の生成・選抜パイプライン）** へ移行。具体的には `easy-voro` / `scipy.spatial.Voronoi`＋6Dカット＆射影（3D Ammann–Kramer–Neri / Bergman / Mackay 近似）→ 双対4配位水骨格化 → `Raw P0` 一次選抜 → `mw_relax.py` 精密緩和 → `cycless` ケージカタログ化。

- **2026-12-23 (Phase 2 完了 — 3D正20面体準結晶ハイドレート近似6骨格＋Phase 3 競合プール10骨格のカタログ化)**:
  - **実装パイプライン (`scripts/04`〜`09_phase2_twostage_and_catalog.py`)**: 6次元超立方格子（P/I/F型）カット＆射影（Fibonacci $1/1, 2/1$ 近似）および既知3次元正20面体近似クラスター（Bergman 1/1, Mackay 1/1, Tsai 1/1）から、①周期ボロノイ／ラゲール厳密4正則双対抽出 → ②二段階ビステラー Pachner アニーリング（Stage A: $q\le 4$ TCP 指向 → Stage B: 純 $q=3$ 消去、不収束時は純 $q=3$ フォールバック）→ ③Stage 0 調和双対プリインフレーション → ④三斜晶 mW 0 K 精密緩和（`mw_relax.py`）→ ⑤厳密4配位・無分極氷則（Euler 閉路分解＋有向閉路反転）・Chebyshev 最大内接球半径（$R_{\mathrm{inscr}}, R_{\mathrm{free}}=R_{\mathrm{inscr}}-1.40\,\text{\AA}$）を自動評価し、`data/phase2_master_catalog.json`・`data/phase2_structures/*.json`・`figures/fig3_phase2_3d_qc_landscape.png` を生成。
  - **発見5（3D正20面体純 FK 近似 `Bergman_1_1_FK` の厳密再現と低歪み確認）**: 空間群 $Im\bar{3}$（BCC 原始胞 $N_w=460$, 81ケージ, YK 組成厳密一致 $5^{12}:49, 5^{12}6^2:6, 5^{12}6^3:6, 5^{12}6^4:20$, Steinhardt $Q_6=0.480$）において、空骨格エネルギー $E^0_{\mathrm{mW}} = -50.8739\,\mathrm{kJ/mol}$（`CS2` 比 $+0.438\,\mathrm{kJ/mol}$, $V_w = 20.63\,\mathrm{cm^3/mol}$）を達成。Phase 1 ゼロ再フィット `P0` 予測誤差はわずか **`+0.035 kJ/mol`（35 J/mol）**、内接球半径 $R_{\mathrm{inscr}} = 3.54\text{–}4.30\,\text{\AA}$（$R_{\mathrm{free}}=2.14\text{–}2.90\,\text{\AA}$）、無分極氷則 `Dip/N = 0.0000`。
  - **発見6（新規3D正20面体非 FK 近似5骨格の創製と Phase 1 `P0` 外部検証）**: 二段階 Pachner アニーリングにより、これまで mW で4配位崩壊していた 6D 2/1 Fibonacci 射影・Mackay 1/1・Tsai 1/1 から **全5種の完全4配位・厳密無分極（`Dip/N = 0.0000`）3D正20面体非 FK 骨格** を創製した：
    - `Icos21_F_r1.35_2S` ($N_w=341, 58$ ケージ, $q_4=110$, $Q_6=0.321$, $E^0=-48.4930$, `CS2` 比 $+2.819\,\mathrm{kJ/mol}$, $V_w=21.43$, `P0_err=-0.444`, $R_{\mathrm{inscr}}=3.25\text{–}4.20\,\text{\AA}$)
    - `Icos21_F_r1.50_2S` ($N_w=396, 67$ ケージ, $q_4=158$, $Q_6=0.386$, $E^0=-48.2661$, `CS2` 比 $+3.046\,\mathrm{kJ/mol}$, $V_w=21.69$, `P0_err=+0.179`, $R_{\mathrm{inscr}}=3.26\text{–}4.21\,\text{\AA}$)
    - `Mackay_1_1_2S` ($N_w=445, 75$ ケージ, $q_4=200$, $Q_6=0.379$, $E^0=-47.8702$, `CS2` 比 $+3.442\,\mathrm{kJ/mol}$, $V_w=21.92$, `P0_err=-0.655`, $R_{\mathrm{inscr}}=3.28\text{–}4.18\,\text{\AA}$, $R_{\mathrm{shell}}$ 最大 $4.57\,\text{\AA}$)
    - `Icos21_P_r1.05_2S` ($N_w=334, 56$ ケージ, $q_4=182$, $Q_6=0.400$, $E^0=-47.7189$, `CS2` 比 $+3.593\,\mathrm{kJ/mol}$, $V_w=22.21$, `P0_err=-0.237`, $R_{\mathrm{inscr}}=3.45\text{–}4.17\,\text{\AA}$)
    - `Tsai_1_1_2S` ($N_w=376, 63$ ケージ, $q_4=186$, $Q_6=0.292$, $E^0=-47.2983$, `CS2` 比 $+4.013\,\mathrm{kJ/mol}$, $V_w=22.08$, `P0_err=+1.597`, $R_{\mathrm{inscr}}=3.42\text{–}4.20\,\text{\AA}$)
    - **物理的含意（Phase 3 への核心的示唆）**: 純 FK 3D 正20面体（`Bergman_1_1_FK`, $+0.44\,\mathrm{kJ/mol}$）と非 FK 3D 正20面体（$+2.82\text{〜}+4.01\,\mathrm{kJ/mol}$, 4員環 $10\text{–}18\%$ 含有）のあいだには約 $2.4\,\mathrm{kJ/mol}$ の明確な空骨格エネルギーギャップが存在する。一方、結晶性非 FK プールでは `sV` ($+0.036\,\mathrm{kJ/mol}$), `HS3/sH` ($+0.743$), `NON` ($+1.733$), `DDR` ($+2.166$), `SGT` ($+2.334$), `dtc` ($+3.889$, $V_w=28.32$) が連続的に埋めており、Phase 3 では「①`Bergman_1_1_FK` と競合 FK/2D-QC の超精密ゲスト逆設計」および「②非 FK 3D 準結晶・大型結晶非 FK（`HS3, NON, DDR, SGT, dtc`）のゲスト安定化ウィンドウ／No-Go 境界の定量確定」の二本立てで勝負できる。
  - **Phase 2 で記録した死路・技術的落とし穴（再発防止）**:
    1. **生のボロノイ外心を直接 mW へ投入すると全滅 (`04`/`05`)**: 短いボロノイ辺（$0.2\text{–}1.8\,\text{\AA}$）が mW 斥力コアで爆発する。解決：厳密4正則周期双対トポロジー上での Stage 0 調和プリインフレーション（`06`）。
    2. **ドロネー辺次数 $q=3$（三角水環）の存在は mW で不可避に4配位崩壊 (`06`)**: LJ 緩和や6次元射影では $q=3$ が必ず残存する。解決：$3\to 2$ ビステラー Pachner フリップを誘発する幾何アニーリング（`07`–`09`）。
    3. **Bergman `2a` 中心の単純削除 (`Bergman_1_1_hollow2a`) は共球退縮**: 正20面体12頂点が同一球面上に乗るため、20個の四面体外心がすべて原点 `(0,0,0)` に縮退して崩壊する。
    4. **同時 $q=4$ 斥力は終端で微小数の $q=3$ を残す (`08`)**: 解決：Stage A（$q\le 4$ TCP 指向）→ Stage B（純 $q=3$ 消去）の二段階分割＋不収束時純 $q=3$ フォールバック（`09`）。
    5. **緩和後ケージ中心のドリフトと Nelder–Mead 初期単体サイズ**: 未緩和ケージ中心をそのまま使うと最近接酸素距離が $2.06\,\text{\AA}$ と過小評価され、さらに `scipy.optimize.minimize(..., method="Nelder-Mead")` に原点 `np.zeros(3)` を無指定で渡すと初期ステップが $0.00025\,\text{\AA}$ に固定される。明示的 `initial_simplex`（$0.6\,\text{\AA}$）を与えて真の Chebyshev 内接球中心を再計算し、全6骨格の物理的内接半径（$3.25\text{–}4.30\,\text{\AA}$）を確定した。
  - *Next action*: **Phase 3（`vdwp.cage` 全原子6Dケージ自由エネルギー積分＆ゲスト逆設計）** へ移行。`vdwp` のインポートは既に検証済み。まずは `Bergman_1_1_FK`＋上位3D正20面体非FK（`Icos21_F_r1.35_2S`, `Mackay_1_1_2S`）＋上位結晶非FK（`sV, HS3, NON, DDR, SGT, dtc`）に対し、全競合相（`CS2, CS1, TS1, HS1`, 氷/液水）との大ポテンシャルギャップ $\Delta\Phi_{\mathrm{comp}}$ を連続仮想ゲスト＆`M2026D` 46種実在分子ライブラリで最適化する。

- **2026-12-23 (Phase 3 完了 — 全原子 6D `vdwp.cage` 逆設計・YK 重心 No-Go 定理検証・非FK 安定ウィンドウ確定)**:
  - **計算基盤 (`scripts/10_phase3_cage_library_6d.py`, `11_phase3_inverse_design.py`)**: 12骨格（FK 4種 `CS2, CS1, TS1, HS1`＋六方FK `sV`＋非FK結晶 4種 `HS3, NON, DDR, SGT`＋3D正20面体準結晶 3種 `Bergman_1_1_FK, Icos21_F_r1.35_2S, Mackay_1_1_2S`）の全42対称ケージ軌道に対し、0 K mW 緩和格子を厳密な273 K TIP4P/Ice スケール（$s=1.037062$）へ写像し、無分極 Bernal–Fowler TIP4P/Ice 水分子配置＋3D周期 Ewald＋6D Sobol QMC（`vdwp.cage`）で **50ゲスト（連続仮想球20種＋棒状ダイマー4種＋実在分子26種）×4温度（250, 260, 273.15, 285 K）** の厳密ケージ自由エネルギー行列を構築（`data/phase3_cage_free_energies_6d.json`, 551.9 s）。続いて全325二成分実在分子対の PR-EOS＋厳密下凸包 VLE 探索および感度検証を実施（`data/phase3_inverse_design_results.json`, `fig4`, `fig5`）。
  - **発見7（純 FK 3D 正20面体 `Bergman_1_1_FK` の YK 重心 No-Go 定理と異方性ダイマー分裂）**:
    - `Bergman_1_1_FK` は $\frac{17}{23}\mathrm{CS2} + \frac{6}{23}\mathrm{HS1}$ 上に位置し、空骨格の弦ペナルティは `+0.3560 kJ/mol`。
    - 球対称仮想ゲストでは 6D Wyckoff 分裂利得 $\delta\mu_{\mathrm{split}} \ge +0.0001\,\mathrm{kJ/mol}$（厳密 No-Go）。一方、**棒状回転楕円体ダイマー `VDIM_L3.4`** は異方性 $5^{12}6^4$ 軌道を選択的に安定化して $\delta\mu_{\mathrm{split}} = -0.5658\,\mathrm{kJ/mol}$ を叩き出し、全 FK 競合相に対するギャップを `+0.438 → +0.195 kJ/mol` まで半減させた。
    - 実在26分子・325二成分 PR-EOS+VLE 探索では最良の `Ar+cC6H12` でも `+0.325 kJ/mol`（250 K: `+0.309`, `-0.20` 感度でも `+0.125`）であり、**既知の低反応性単純分子では純 FK 3D 正20面体準結晶は熱力学的 No-Go（ただし強異方性ゲストによる `+0.20 kJ/mol` 級の準安定・速度論的合成圏）** であることを定量証明。
  - **発見8（非FK 骨格による YK 単体脱出：`HS3/sH`, `NON`, `SGT` の熱力学的基底状態ウィンドウ）**:
    - 連続仮想ゲスト逆設計（`CH4` 10 MPa ヘルパー併用）において、$\sigma_{\mathrm{large}} = 3.2\text{–}6.8\,\text{\AA}$ の1枚の相図上に **7つの結晶相（`CS1, CS2, HS1, sV, HS3, NON, SGT`）** が熱力学的基底状態として整然と現れることを実証（`fig5(a)`）。
    - **`HS3` (`sH`)**: ヘルパーガス必須（純 `+0.508` → `+CH4` `-0.783 kJ/mol`）。実在液体/気体二成分でも `Ar+22DMB` (`-0.113`), `Ar+MCH` (`-0.069`), `Ar+adamantane` (`-0.424 kJ/mol`, $\pm 0.20$ 感度で `-0.624`〜`-0.224` 全域安定) と実験事実を完全再現。
    - **`NON`（非FK クラスラシル、$\Delta E^0 = +1.733\,\mathrm{kJ/mol}$, 巨大20面体密度 `0.0909` = `sH` の 3.1倍）**: 仮想 `-1.311 kJ/mol`、さらに **実在液体 `22DMB`（ネオヘキサン, $T_m=174\,\mathrm{K}$）単独でヘルパーガス無しに `-0.459 kJ/mol`（2000 bar, 273 K）／`-0.231 kJ/mol`（1500 bar, $\pm 0.20$ 感度全域安定）／`-0.538 kJ/mol`（250 K）** を達成！ ヘルパーガスを加えると `HS3` が勝つ一方、**純液体ネオヘキサン高圧系では `NON` が `sH`・全 FK・水/氷すべてに勝つ** という明確な予測を得た。
    - **`SGT`（非FK クラスラシル、$\Delta E^0 = +2.334\,\mathrm{kJ/mol}$, 超大型20面体 $R_{\mathrm{inscr}}=5.28\,\text{\AA}$, 密度 `0.0625` = `sH` の 2.1倍）**: 仮想 $\sigma=6.8\,\text{\AA}$ で **`-1.310 kJ/mol`** の広大な安定ウィンドウを開き、実在 `CH4+adamantane`（250 K, 1500 bar）で `-0.026 kJ/mol` に到達（ただし下記注意点あり）。
  - **発見9（非FK 3D準結晶近似 `Icos21`・`Mackay` の No-Go 境界と構造設計則）**:
    - `Icos21_F_r1.35_2S`（仮想 `+1.533`, 実在 `+2.460 kJ/mol`）および `Mackay_1_1_2S`（仮想 `+2.123`, 実在 `+3.222 kJ/mol`）は明確な No-Go。原因は4員環が中径ケージ（$R_{\mathrm{inscr}}\le 4.16\,\text{\AA}$）に分散するのみで FK 相を立体排除する超大型ケージを形成しない点にあり、「**非FK 4員環コストを回収する設計則：$R_{\mathrm{inscr}} \ge 4.6\text{–}5.3\,\text{\AA}$ かつ $\alpha_{\mathrm{giant}} \ge 0.06\,\text{ケージ}/\mathrm{H_2O}$**」を定量確立した。
  - **重要な注意点・誠実な限界（`non_claims` 候補として明記）**:
    1. **固体ゲストの融解フガシティ補正**: `adamantane`（$T_m = 543\,\mathrm{K}$）は 273 K で結晶固体であるため、PR-EOS 液体枝フガシティは真の固体フガシティを過大評価する。したがって `SGT` の実験的実現には、同等サイズ（$\sigma \approx 6.5\text{–}6.8\,\text{\AA}$）かつ低融点の液状球状ゲスト（例：分岐パーフルオロアルカンや低融点ビシクロ／アダマンタン誘導体）の選定、または超臨界・高圧溶媒条件での評価が不可欠（一方 `NON` の `22DMB` [$T_m=174\,\mathrm{K}$] および `HS3` の `22DMB`/`MCH` [$T_m=147\,\mathrm{K}$] は273 Kで完全な液体でありこの問題はない）。
    2. **剛体格子・空骨格 $\mu_e$ の外挿**: 新規非FK・3D準結晶の空骨格 $\mu_e$ は mW 0 K 差分から TIP4P/Ice へ写像しており、$\pm 0.20\,\mathrm{kJ/mol}$ の感度解析で `HS3`・`NON` の安定性と `Bergman`/`Icos21`/`Mackay` の No-Go が不変であることを確認済み。最終確認には Phase 4 での直接 TIP4P/Ice NPT-MD 緩和およびゲスト包接による格子膨張評価が望ましい。
  - *Next action*: **Phase 4（Phase 2B 仕様固定 `claims.yaml`＋`tests/test_claims.py` 作成 → オプションで最有望候補 `NON+22DMB` / `Bergman` の TIP4P/Ice NPT-MD 検証 → 敵対的AI査読 → 日英論文執筆＆SWHIDアーカイブ）** へ移行可能。

- **2026-12-23 (Phase 4 完了 — Native-First Phase 2B→2C 完遂・v1.0.0 論文形到達)**:
  - **Phase 2B 仕様固定**: `claims.yaml`（仮定 `A1`–`A6`、モデル3種、定量主張 `C1`–`C6`、明示的非主張 `NC1`–`NC6`）、`AGENTS.md`、`CITATION.cff`、`codemeta.json`、デュアル `LICENSE`（MIT / CC-BY-4.0）、`.github/ISSUE_TEMPLATE/`、`Makefile`、および標準ライブラリのみの自動検証スイート `tests/test_claims.py` を整備。
  - **Phase 2C 日英同期 LaTeX 論文ドラフト**: `paper/AI_Paper_01-en.tex`（`article`）・`paper/AI_Paper_01-ja.tex`（`ltjsarticle`）・`paper/references.bib`（24件引用全一致、図5枚・表2枚・定理1件完全同期）を作成。
  - **敵対的自己査読で発見・修正した不具合**: 初稿 `.tex` に残存していた Markdown 記法（`**...**` およびバッククォート `` ` `` 計11箇所）を自己監査で検出し、すべて正規の `\textbf{...}` / `\texttt{...}` へ修正したうえで、`tests/test_claims.py` に再発防止回帰テストを追加。
  - **全検証ゲート通過**: `python3 -m unittest discover -s tests -v` **7/7 PASS (0.04 s)**、`swh_artifact_cli.py validate` **`passed: true`**、LaTeX 引用・参照・図・環境バランス全件 PASS。なお本ローカル Mac には TeX Live が未導入のため PDF コンパイルは Overleaf / TeX Live 環境向け `Makefile` で即時実行可能な状態とした。

- **2026-12-24 (v1.0 内部向け PDF ビルド完了)**:
  - MacTeX 2026 を導入し、`AI_Paper_01-en.pdf`（11頁）・`AI_Paper_01-ja.pdf`（10頁、Overfull 0 件）をビルド・全ページ目視検証してコミット `7b1a7ec` にアーカイブ。

- **2026-12-25 (Open Peer Review Issue #1 対応 — 2報分離構成改訂 `v1.1.0-dev`＆v2.0 補強計画登録)**:
  - `@vitroid`（松本先生＋AI）より Open Peer Review Issue #1 にて、①非 FK 統一歪み理論＋`NON`/`SGT` 発見＋巨大ケージ密度設計則を **Paper 1 (`AI_Paper_01`)** の主軸へ絞り、②3D 正 20 面体準結晶パート（旧 `C3, C4, C6`）を次報 **Paper 2 (`AI_Paper_02`)** へ分離する構成案、および Paper 1 向け 2 大補強項目（補強 A: `NON + 純 22DMB` 直接 TIP4P/Ice ＆ NPT-MD、補強 B: `SGT` 向け 273 K 液状超大型ゲスト追加スクリーニング）の提案を受領。
  - **決定方針**:
    1. 先に Agent-Native に **2 報分離（`AI_Paper_01` v1.1.0-dev ＋ `AI_Paper_02` v0.5.0-dev）** を完遂し、両プロジェクトの `claims.yaml`・`AGENTS.md`・`tests/test_claims.py`・図・日英原稿を 100% 同期させた。
    2. `AI_Paper_01` の `claims.yaml` (`planned_v2_reinforcements`)・`AGENTS.md`・`README.md` に **補強 A（`NC3` 解消）** と **補強 B（`NC2` 解消）** を今後の予定として明示登録した（`AI_Paper_01` v2.0 正式版は補強 A・B 完了後に作成）。
    3. `AI_Paper_02` には旧 3D 準結晶資産（`C1`–`C3`）を独立移管し、Paper 1 の巨大ケージ密度設計則を適用した「巨大ケージ内蔵型 3D 正 20 面体準結晶の創製」を中核とする補強計画（P1–P3）を登録した。
    4. *(技術的精密化)*: `SGT` の超大型ケージは `HS3` ($5^{12}6^8$) と異なり 4 員環を含む 20 面体（$4^3 5^6 6^{11}$ 相当, $R_{\mathrm{inscr}}=5.28\,\text{\AA}$）であることを `claims.yaml` および日英原稿で厳密表記した。

- **2026-12-25 (v2.0.0 完了 — Issue #1 補強 A・B 完遂・`NON` トポロジー監査修正・直接 TIP4P/Ice & GROMACS NPT-MD 実証)**:
  - **補強 A Part A1 (`scripts/13_reinforcement_a_non_tip4pice_md.py`, `data/reinforcement_a_tip4pice_md.json`)**: GROMACS 2025.3 により `CS2, CS1, HS3, NON, SGT` の直接 TIP4P/Ice 0 K 空骨格緩和（各 3 無分極シード, 全構造 4 配位 100.0%）を実行。`CS1-CS2` は `+0.1114 kJ/mol`（文献 `+0.112` に `0.001` 一致）、`HS3-CS2` は `+0.7561`（mW `+0.7434` に `+0.013` 一致）であった一方、4 員環含有非 FK 骨格では全原子 TIP4P/Ice の柔軟な水素結合曲げ＋長距離分散／静電遮蔽により **`NON` が `+0.9470`（mW 比 `-0.786 kJ/mol` 軟化）**、**`SGT` が `+1.8301`（mW 比 `-0.504 kJ/mol` 軟化）** となる重要な水モデル間物理差を発見。
  - **重大な監査発見・修正（`NON` 2 極二重計上の検出と除去）**: `NON` の GROMACS 初期配置時に `22DMB` 分子間の原子衝突（`0.07 Å`）が発生したことを契機に全 12 骨格のケージ間距離を監査。他 11 骨格（`CS2, CS1, TS1, HS1, sV, HS3, DDR, SGT`, 3D QC 3 種）はすべて 100% 正確であったが、`NON`（`Fmmm`, $N_w=88$）のみ細長い 38 頂点 $[5^8 6^{12}]$ ケージ（半長 $5.93\times 5.40\times 4.89\,\text{\AA}$）の 2 つのボロノイ極（$2.11\,\text{\AA}$ 離間）が単位胞あたり 8 ケージとして 2 重計上されていたことを発見。`10_phase3_cage_library_6d.py` に Chebyshev 後マージ（`< 3.0 Å`）を実装し、正確な IZA 化学量論（4 ケージ／88 水, $\alpha_{\mathrm{giant}}=0.04545$, `z_wall=38`）へ修正・全再計算を完了。その結果、`NON` は $\alpha_{\mathrm{giant}} < 0.06$ のため熱力学的に準安定（仮想 `+1.136` mW / `+0.572` 直接 TIP4P/Ice）となり、**巨大ケージ密度設計則（$\alpha_{\mathrm{giant}}\ge 0.06$）が例外なく厳密化**された。
  - **補強 B (`scripts/12_reinforcement_b_sgt_liquids.py`, `12b_reinforcement_b_sgt_spherical.py`, Round 1–3 計 22 種の 273 K 完全液体)**:
    - 第 1 弾（10 種：`223TMB, 11DMCH, tBuCH, cisDec, 13DMA, 1EA, C6F12, C7F14, C8F16, C10F18`）により、`SGT` 20 面体は真球度 $R_{\mathrm{shell}}/R_{\mathrm{inscr}}=5.374/5.280=1.018$ のほぼ真球であり、長軸を持つ超大型分子は扁平・偏長な `HS3` ($1.079$) / `DDR` ($1.089$) に優先配分される**形状選択則**を発見。
    - 第 2・3 弾（12 種のコンパクト真球液体：`JP10, 2233TMP, 2244TMP, 33DEP, 113TMCH, cC7H14, PF22DMB, PF2MP, 223TMP, 233TMP, 2234TMP, PF223TMB`）により、直接 TIP4P/Ice 下で **`SGT` 単独の完全液体安定化**（`PF223TMB` [$T_m\approx 180\,\mathrm{K}$]: 250 K **`-0.252 kJ/mol`** / 273 K `+0.150`; `2233TMP` [$T_m=263.4\,\mathrm{K}$]: 273 K **`+0.048`** / 250 K **`-0.307 kJ/mol`**; 純アダマンタン: 273 K `-0.388` / 250 K `-0.712`）および **`HS3` の 273 K 完全液体最高記録**（`Ar+2244TMP` `-0.590`, `Ar+11DMCH` `-0.471`, `Ar+cisDec` `-0.422 kJ/mol`）を達成。
  - **補強 A Part A2 (`scripts/13b_reinforcement_a_md_sgt_and_non.py`)**: 異方性 Parrinello–Rahman NPT-MD により、273.15 K・2000 bar で空 `SGT` が崩壊（4 配位 `24.3%`, O-RMSD `4.28 Å`）する一方、**ヘルパー不要 `SGT + 36×2233TMP` が正方晶完全保持（$a=b=9.275\,\text{\AA}$, 4 配位 `87.7%` [250 K `89.1%`], O-RMSD `0.633 Å`, ゲスト最大変位 `0.68 Å`, 空 50 bar 比膨潤 $\Delta V/V=+4.22\%$）**されることを直接実証。修正 `NON + 16×22DMB`（1500 bar）も速度論的保持（4 配位 `97.4%`, O-RMSD `0.956 Å` vs 空崩壊 `26.7%`）を確認し、速度論的安定性と大域熱力学的安定性の分離を明確化した。

- **2026-12-26 (`v2.0.1` — Open Peer Review Issue #2 対応・表現穏健化および Sub-Issue #3 分離反映)**:
  - `@vitroid` より Issue #2 にて、`AI_Paper_01` の $P_0/P_{0\mathrm{b}}$・`C4` 位置づけの穏健化（指摘 2）および `AI_Paper_02` の T 相命名・`M2026F` 転傾線理論・既存直接 TIP4P/Ice データ（`+0.3702 kJ/mol`）接続（指摘 1）を受領。
  - 指摘 1（`AI_Paper_02`）は Sub-Issue #3 へ独立分離し、`AI_Paper_02` ロードマップへ `R0` として登録。
  - 指摘 2（`AI_Paper_01`）を `v2.0.1` に全面反映：① $P_0/P_{0\mathrm{b}}$ を「半経験的スクリーニングモデル」へ穏健化し、`NON` (`-0.810`)・`DDR` (`-0.789`) 残差と外部 21 構造 RMSE `3.12 kJ/mol` ($R^2=0.03$) を本文・`claims.yaml` に明記；② `C4` を「$\Delta U^0\sim 1\text{–}2\,\mathrm{kJ/mol}$ 級・ヘルパー非依存非 FK クラスラシルに対する経験的設計指針（empirical heuristic）」へ穏健化し、4 員環比率と歪みの非比例性（`NON` `3.03%` vs `HS3` `5.88%`）を明記；③ `tests/test_claims.py` に過剰主張語句（`Exception-Free` / `例外なき`）の再発防止テストを追加。
