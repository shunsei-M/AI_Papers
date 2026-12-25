# THEORY_CORE — AI_Paper_02 核数式集（3D 正20面体準結晶クラスレート）

本ファイルは **AI_Paper_02**（3次元正20面体準結晶クラスレートハイドレートの創製・YK 重心 No-Go 定理・巨大ケージ安定化経路）の核となる数式をまとめたものである。空骨格歪み理論 $P_0/P_{0\mathrm{b}}$ および非 FK 巨大ケージ密度設計則の導出は姉妹論文 [`../AI_Paper_01/Main/THEORY_CORE.md`](../AI_Paper_01/Main/THEORY_CORE.md) に準拠する。

---

## 1. 6次元超立方格子カット＆射影と周期ラゲール双対

正20面体基底行列 $\mathbf{B}_\parallel, \mathbf{B}_\perp \in \mathbb{R}^{3\times 6}$（黄金比近似 $\tau_{p/q}=F_{n+1}/F_n$）による 6D カット＆射影：

$$\mathbf{x}_\parallel = \mathbf{B}_\parallel \mathbf{n}, \qquad \mathbf{x}_\perp = \mathbf{B}_\perp \mathbf{n}, \qquad \mathbf{n} \in \mathbb{Z}^6_{\mathrm{P/I/F}},\quad \|\mathbf{x}_\perp\| < R_\perp$$

ケージ中心集合 $\mathcal{P} = \{(\mathbf{c}_m, w_m)\} \subset \mathbb{T}^3 \times \mathbb{R}_{\ge 0}$ の重み付き周期ドロネー分割（Power diagram）は 4D 持ち上げ $z_m = \|\mathbf{c}_m\|^2 - w_m$ の下凸包で定義され、その双対は厳密な 4 正則水素結合グラフ $\mathcal{G}_{\mathrm{dual}} = (V, E)$ を与える。

## 2. 二段階ビステラー Pachner アニーリング

- **Stage A（TCP 指向）**: $q(e_{\mathrm{Del}}) = 3, 4$ 辺に伸長力、$q \ge 7$ 辺に収縮力を課し、4 員環密度を低減しつつ正 20 面体 Steinhardt $Q_6$ を高める。
- **Stage B（純 $q=3$ 消去）**: $q=4$ 斥力を遮断し $3\to 2$ Pachner フリップのみで $n(q=3)=0$ を保証する。
- **Stage 0 調和プリインフレーション**: 厳密 4 正則トポロジー $E_{\mathrm{dual}}$ を保存して $r_0=2.70\,\text{\AA}, \cos\theta_{\mathrm{tet}}=-1/3$ へ滑らかに膨張したのち、三斜晶 mW 0 K 緩和および Euler 閉路分解無分極化（$\|\mathbf{P}\|/N_w < 10^{-4}$）を行う。

## 3. 純 FK 3D 正20面体 `Bergman 1/1` の YK 重心 No-Go 定理

$Im\bar{3}$ 純 FK 近似 `Bergman_1_1_FK`（$N_w=460$, $49\times 5^{12} + 6\times 5^{12}6^2 + 6\times 5^{12}6^3 + 20\times 5^{12}6^4$）は `CS2`–`HS1` 辺上の厳密凸結合を満たす：

$$\boldsymbol{\alpha}(\mathrm{Bergman}) = \frac{17}{23}\,\boldsymbol{\alpha}(\mathrm{CS2}) + \frac{6}{23}\,\boldsymbol{\alpha}(\mathrm{HS1}) \quad (340 + 120 = 460\;\mathrm{H_2O})$$

空骨格弦ペナルティは $\Delta\mu_{\mathrm{chord}} = \mu_e(\mathrm{Bergman}) - [\frac{17}{23}\mu_e(\mathrm{CS2}) + \frac{6}{23}\mu_e(\mathrm{HS1})] = +0.356\,\mathrm{kJ\,mol^{-1}}$ であり、6D Wyckoff 分裂利得

$$\delta\mu_{\mathrm{split}}(T,\mathbf{f}) \equiv \Delta\mu_{\mathrm{occ}}^{\mathrm{6D}}(\mathrm{Bergman}) - \left[\frac{17}{23}\Delta\mu_{\mathrm{occ}}^{\mathrm{6D}}(\mathrm{CS2}) + \frac{6}{23}\Delta\mu_{\mathrm{occ}}^{\mathrm{6D}}(\mathrm{HS1})\right]$$

は等方球ゲストで $\delta\mu_{\mathrm{split}} \ge 0$（厳密 No-Go）、棒状ダイマー `VDIM_L3.4` で $\delta\mu_{\mathrm{split}} = -0.566\,\mathrm{kJ\,mol^{-1}}$（ギャップを $+0.438 \to +0.195\,\mathrm{kJ\,mol^{-1}}$ へ半減）となる。

## 4. 次段階目標：巨大ケージ内蔵型 3D 正20面体準結晶の安定化条件

`AI_Paper_01` の巨大ケージ密度設計則に基づき、非 FK 4 員環コスト（$\Delta E^0 \sim 1.5\text{–}3.0\,\mathrm{kJ\,mol^{-1}}$）を回収して 3D 正 20 面体準結晶を熱力学基底状態（$\Delta\Phi_{\mathrm{comp}} < 0$）へ押し下げるための設計ターゲットは：

$$R_{\mathrm{inscr}}^{\mathrm{giant}} \ge 4.6\text{–}5.3\,\text{\AA}, \qquad \alpha_{\mathrm{giant}} \ge 0.06\,\text{cages}/\mathrm{H_2O}$$

を満たす重み付きラゲール／クラスター装飾 3D 正 20 面体双対骨格の創製である。
