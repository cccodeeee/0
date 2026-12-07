# 零｜原創候選證明與方法論總紀錄

更新：2026-12-07　版本：5.05（Z-001–1664；統一研究庫 v5.05）

> **V2.72 勘誤：** V2.69 單勢能107/18僅為偶階小計；原始對稱一階項補回63/64，現行候選3991/576。V2.72 當時 E q0 已知小計−829/192；V2.73 更新見最新 Z-569。保留歷史結算以供追溯。

> **V1.79 勘誤：** Z-207、Z-216 及沿用其接觸項的歷史殘數已由 Z-251～252 修正。現行條件候選 EE −469/2160、EM −1813/2160、五區塊 −1475/432；V1.91 再加入 even −1843/4320，六區塊 −5531/1440。保留舊記錄以供追溯，非現行結論。

> **V2.14 勘誤：** V2.10 漏算外部截面 Hessian 的 −Γ1·A1；Z-311 補回 G=11/32。V2.13 第七通道及七區塊候選值作廢，現行指定局部 lift 條件值為 −25457/17280、−91829/17280。六區塊舊值沿用，未經同等新審計。

## 使用規則

本檔是本專案的單一原創候選紀錄。後續以同一檔案追加或修訂，不另建平行證明庫。`PROVED` 表示在明列前提下的數學推導；`KNOWN` 表示既有工具或結果；`CANDIDATE` 表示具體組合或應用尚未確認學術優先權；`OPEN` 表示未證明。不得把符號／數值檢查等同一般證明。本版只整理目前可取得的對話主線，不宣稱涵蓋原始長對話全部內容。與其他「100」及超流體專案證明庫分開。

## Z-001｜最低質量反射點的譜截斷剛性（v1.0）

狀態：PROVED（指定有限正權重樹級振幅族）；CANDIDATE（首創性未確認）。

### 前提與定義

取 a>0，s+t+u=0，提出共同螺旋度與引力正規化的 Virasoro–Shapiro 振幅

$$f_a(s,t,u)=\frac1{stu}\prod_{z=s,t,u}\frac{\Gamma(1-az)}{\Gamma(1+az)}.$$

取有限混合 $f_\mu=\sum_i w_i f_{a_i}$，$w_i>0$，$\sum_iw_i=1$，$A=\max a_i$。其最低有質量交換極點位於 $m_*^2=1/A$。以下只談此振幅族，不假定它具有完整 UV 完備性或可延伸至所有高點。

在 $s=n/a$ 的孤立有質量 s 通道極點，固定一般 t，

$$-\operatorname{Res}_{s=n/a}f_a=r_{a,n}(t)=\frac{a^2}{(n!)^2}\prod_{j=1}^{n-1}(j+at)^2.$$

此式由 Gamma 函數留數與遞迴直接得出。若固定 $t=-b<0$，只考慮 $s>b$ 的極點，便排除 u 通道極點重合；不同尺度同一 s 極點的 s 通道留數同號，因此不能抵消。

### 定理 1：共通截斷格點

固定 b>0，混合振幅的 s 通道有質量極點在充分大的 s 上全部消失，當且僅當每一個 $a_i b$ 皆為正整數。

證明：$r_{a,n}(-b)$ 是非負平方乘積。若 $ab=k\in\mathbb N_{>0}$，則所有 n>k 的留數消失；否則全部 n 的留數皆正。有限正權重混合不存在同號留數相消。若某尺度不滿足整數條件，則有任意高 s 的非零極點。反向直接由各尺度截斷得出。QED。

推論：存在共同截斷點 iff 所有尺度比為有理數。若 $b=1/A$，則 $0<a_i b\leq1$，正整數只能為 1；故全部尺度必須等於 A。這是額外的物理截斷假設，並非普通 Regge 界、BRST 或因子化的必然結果。

### 定理 2：反射點零值與定量穩定性（允許連續尺度分布）

令 $\mu$ 為 $[a_-,A]$ 上任意機率測度，$0<a_-\leq A$。選 $q=1/A$，固定 $s=-q,t=q/2+iR,u=q/2-iR$，R>0。定義 $G_\mu(R)=-R^2 f_\mu(s,t,u)$。Gamma 遞迴給出

$$G_a(R)=(1-a/A)H_R(a),$$
$$H_R(a)=\frac{R^2}{q(R^2+q^2/4)}\frac{\Gamma(1+qa)}{\Gamma(2-qa)}\left|\frac{\Gamma(1-a(q/2+iR))}{\Gamma(1+a(q/2+iR))}\right|^2.$$

R>0 時，H 在閉區間連續且嚴格正，故 $0<H_{\min}\leq H\leq H_{\max}<\infty$。由積分正性與 $W_1(\mu,\delta_A)=\int(A-a)d\mu$，

$$\frac{H_{\min}}{A}W_1(\mu,\delta_A)\leq G_\mu(R)\leq\frac{H_{\max}}{A}W_1(\mu,\delta_A).$$

故單一精確反射點零值 iff $\mu=\delta_A$。若觀測絕對誤差至多 ε 且 $|\widehat G|\leq\eta$，則 $W_1\leq A(\eta+\epsilon)/H_{\min}$。固定已知 A 與 R；若 A 未知，必須另行估計，不能直接沿用零值判準。

反射端點 $a=A$ 時，$H_R(A)=\frac{R^2}{q(R^2+q^2/4)}\frac1{1/4+A^2R^2}$，由 $\Gamma(3/2+iy)=(1/2+iy)\Gamma(1/2+iy)$ 與共軛性得出。此因子在大 R 時衰減，故此處不宜盲目提高能量。

### 實際驗證（本輪）

mpmath 55 位計算，A=1，$\mu=(\delta_1+\delta_{1-d})/2$，$W_1=d/2$。以下為 G/W1：

| R | d=.1 | d=.01 | d=.001 | d→0 精確極限 |
|---:|---:|---:|---:|---:|
|1|0.772060429542|0.653147989210|0.641312815857|0.64|
|10|0.0192698822585|0.0106443470878|0.0100176506067|0.00995018687695|
|100|0.000306951667025|0.000112013337515|0.000101137750110|0.0000999950001875|

有理數平方乘積檢驗：尺度 (1,1/2)、(1,2/3)、(1,3/4) 的共同截斷 b 分別為 2、3、4 的正整數倍。實際測試 b∈{1,2,3,4,6,8,12}、n=1…15。有限數值檢查不是定理的依據。

可重現核心（Python/mpmath）：

```python
import mpmath as m
m.mp.dps=55
A=m.mpf(1); q=1/A
for R in [1,10,100]:
    R=m.mpf(R)
    def H(a):
        z=a*(q/2+1j*R)
        return R**2/(q*(R**2+q*q/4))*m.gamma(1+q*a)/m.gamma(2-q*a)*abs(m.gamma(1-z)/m.gamma(1+z))**2
    for d in map(m.mpf,['.1','.01','.001']):
        print(R,d,H(A-d))
```

### 下一道物理障礙

OPEN：最低質量反射點的截斷／零值能否由純引力所有高點因子化及高能因果性推出？現有文獻只支持帶額外假設的唯一性，不能直接認定一般引力滿足該條件。另須檢查圈圖與連續切割是否改變這個樹級條件。

## Z-002｜可重用的方法論：先辨識資訊核，再尋找物理消失條件

CANDIDATE（方法組合；基礎工具多為既有）。對資料映射 P，先刻畫 ker P。只有在演化與等價關係相容時才可商去；投影不可見不等於物理不存在。對高點振幅，P(contact)=0 與 P(exchange)≠0 不足以固定耦合；還須獨立物理原理強制 P(full)=0。先以一般協變局部 EFT 反例篩掉不必要條件，再以全域高能或多點額外條件縮小候選族。明確區分完整理論、形式 EFT、四點樹級振幅與玩具模型。

## Z-003｜近期主線索引（由可見前文整理，非全面獨立重審）

- 正連續譜摧毀有限 Hankel 秩：$H_N=(\int x^{i+j}d\nu)$，非零多項式在無限支撐正測度上平方積分嚴格正。r 個原子加入 ε 正連續譜時，N≥r 的行列式量級 ε^(N+1-r)。有限秩不等於有限參數。KNOWN 工具：矩問題、Gram 矩陣。
- 正算子秩一重求和：均勻初譜 $F_0=-\log(1-z)/z$，$F_\lambda=F_0/(1-\lambda zF_0)$。孤立譜 $E=1/(1-e^{-1/\lambda})$，權重 $e^{-1/\lambda}/[\lambda^2(1-e^{-1/\lambda})^2]$；全矩仍為耦合多項式。KNOWN Aronszajn–Krein；非微擾不可見與物理不確定需分開。
- BV/BRST 局部反例：$\int C_+^2\Box^m C_-^2$ 產生線性獨立在殼混合螺旋度接觸項；單靠局部對稱性不能固定全部匹配。固定四點動量階 $8+2k$ 的指定基底 $s^{k-2j}(tu)^j$，前向角度 jet L 的核維數 max(0,floor(k/2)-L)。純引力局部 N 點接觸多項式動量次數至少 2N（四維旋量多項式前提）。
- 有限低能矩匹配：偶／奇二項權重構造不同弦尺度測度，前 k-1 次矩相同；即使共同最小尺度與領先 Regge 係數相同仍不唯一。不能由四點樹級相容性聲稱完整 UV 完備。
- 直接混合高點振幅的六點缺陷：$\sum_iw_iL_iR_i-(\sum_iw_iL_i)(\sum_iw_iR_i)=\frac12\sum_{ij}w_iw_j(L_i-L_j)(R_i-R_j)$。在共軛通道為變異量。只排除直接線性混合，並未排除重新構造混合交換圖。
- 固定負轉移正測度色散模型：若 $f(R)=\int d\nu(x)/(R^2+x)-W/(R^2+h^2)$ 且前兩矩匹配，則 $\lim R^6 f=\int(x-h^2)^2d\nu$；非零振幅不能 o(R^-6)。僅在正測度假設下成立；交叉通道符號可改變。
- 緊緻弦尺度譜反演：$G(T)=-e^{2T}f(e^T)$ 的首項是加權 Laplace 變換，Gamma 比值的 O(e^-2T) 修正若與原譜區間分離，則 Cauchy 反演可唯一恢復原譜。一般逆問題病態；有限矩匹配給對數級障礙。
- 有限 K 原子精確取樣：正規化核 $K_j(a)=G_a(T_0+jh)/G_a(T_0)$ 在 $x=e^{-2qha}$ 座標中 C^r 接近 x^j；除差矩陣可逆時，2K 個取樣（含正規化常數）唯一恢復最多 K 原子；W1 最壞誤差為 Θ(δ^(1/(2K-1)))，固定非退化參數集可達線性精度。需固定 T0 足夠大、緊緻區間及 qA<1。前文數值結果未在本版全部重跑；首創性未確認。

## 文獻歸屬

- *Uniqueness criteria for the Virasoro-Shapiro amplitude*, Phys. Rev. D 111, 086034 (2025), https://doi.org/10.1103/PhysRevD.111.086034 ：高能與 level truncation 條件，不能宣稱 Z-001 首創整個截斷思想。
- *Higher-Spin and Higher-Point Constraints on Stringy Amplitudes*, arXiv:2603.04485 (2026), https://arxiv.org/abs/2603.04485 ：指定 Koba–Nielsen 類及最小簡併假設下的高點限制。
- *Multiparticle Factorization and the Rigidity of String Theory*, Phys. Rev. Lett. 132, 091601 (2024), https://doi.org/10.1103/PhysRevLett.132.091601 ：多點因子化既有研究。
- *On the number of Regge trajectories for dual amplitudes*, JHEP 02 (2025) 103, https://arxiv.org/abs/2405.21057 ：指定對偶模型下有限 Regge 軌跡不可能性；不可混淆有限生成參數與有限 Regge 軌跡。

本版文獻檢索只確認相關性，未完成全面優先權審查。


## Z-004｜反射零值的量子破壞與固定零面不可能性（v1.1，2026-12-02）

狀態：PROVED（指定十維 Type II 一迴圈四重力子振幅，利用已發表精確雙極點）；CANDIDATE（下列零面移動排除及獨立切割分解的組合首創性未確認）。不適用於未指定的四維純引力完整量子振幅。

### 1. 直接反例

採 α′=4 的無因次 Mandelstam 變數（a=1）。樹級 f0 為 Z-001，固定 t=-1，u=1-s，除孤立運動學奇點外 f0(s,-1)=0。第二有質量 s 極點的留數 r2(t)=(1+t)^2/4，故在 t=-1 消失。

Baccianti–Eberhardt–Mizera, *One-loop four-graviton string amplitude at finite α′*, SciPost Phys. 20, 052 (2026), DOI https://doi.org/10.21468/SciPostPhys.20.2.052 ，arXiv:2507.22105，式 (4.12b) 給出提出偏振與耦合後、其論文規範下的全一迴圈雙極點：

$$\operatorname{Im}\operatorname{DRes}_{s=2}A_1=\frac{\pi^2(207t^2+414t+272)}{166320}.$$

DRes 是 (s-2)^(-2) 的係數。代 t=-1，得到 65π²/166320=13π²/33264>0。此時 u=-1，遠離交叉通道的質量零或有質量極點，故不是交叉極點相撞造成的假象。樹級零值及第二階譜截斷均未被迴圈保護。式 (4.12c) 在 s=3,t=-1 亦給出 26197π²/318427200>0。這些完整雙極點多項式是既有文獻結果，不宣稱首創。

### 2. 獨立計算質量零切割的雙極點貢獻

依同一論文式 (4.6) 的 Baikov 正規化，亦見 Eberhardt–Mizera, *Unitarity Cuts of the Worldsheet*, SciPost Phys. 14, 015 (2023), https://arxiv.org/abs/2208.12233 ，式 (61),(91),(196)。質量零兩粒子切割在固定 s,t,u 的吸收部分為（提出偏振）

$$\frac{16\pi s^4}{15\sqrt{stu}}\int_{P>0}dt_Ldt_R\,P^{5/2}f_0(s,t_L,u_L)f_0(s,t_R,u_R).$$

此式是完整超引力質量零多重態的切割，不只是兩重力子極化。對 s=2,t=u=-1，用單位圓盤座標 x,y：

$$t_{L/R}=-1+(x\pm y)/\sqrt2,\qquad P=(1-x^2-y^2)/2,$$
$$|\partial(t_L,t_R)/\partial(x,y)|=1.$$

取雙極點係數後，樹級留數乘積等於 $(x^2-y^2)^2/64$；因此

$$C_{00}=\frac\pi{30}\int_{x^2+y^2\le1}(1-x^2-y^2)^{5/2}(x^2-y^2)^2dxdy$$
$$=\frac{\pi^2}{30}\int_0^1 r^5(1-r^2)^{5/2}dr=\frac{4\pi^2}{10395}=\frac{64\pi^2}{166320}.$$

相對完整文獻結果，質量零切割貢獻為 64/65，其餘切割的合計由差值得 π²/166320。這不是宣稱獨立求出其餘各種粒子切割。使用雙極點留數多項式計算，並非在共振處直接代入發散樹振幅；十維角度積分對質量零交換的平方可積，D>6 時端點冪次足夠。

實際檢驗：SymPy 精確徑向積分 8/693，SciPy 數值積分 C00=0.0037978275713517824，解析值 0.0037978275713667566；完整 C=0.0038571686271693622，差值=0.00005934105580260557。相對積分誤差約 4e-12。完整雙極點值引用文獻，未獨立執行整個 genus-one 積分。

### 3. 不存在共同的微擾移動零面

對一般非整數 s，Gamma 遞迴給出精確樹級導數

$$\partial_t f_0(s,-1)=-\frac1{s^2(1-s)^2}.$$

證明：令 t=-1+η，Γ(2-η)/Γ(η)=η+O(η²)，u=1-s-η；其餘 Γ 比值在 η=0 的乘積為 1/[s(1-s)]，除以 stu=-s(1-s)。故上述導數成立，且在 s=2 附近解析。mpmath 50 位對 s=1.3,1.7,2.3,3.1 驗證，最大絕對差約 1.1e-50。

設提出共同耦合後的振幅為 f=f0+λ f1+O(λ²)，其中 λ 為圈圖計數參數，f1 與文獻 A1 相差固定非零實正規化（或符號）。假設存在與能量無關的共同零面 t_*(λ)=-1+λτ+O(λ²)。則必要條件為

$$f_1(s,-1)+\tau\,\partial_t f_0(s,-1)=0.$$

因 f1(s,-1) 在 s=2 具有非零吸收雙極點，而導數在該處解析，任何固定 τ（即使複數）皆不能令此式在整個 s 區域恆成立。一般局部實反項也不會消除該吸收雙極點。對固定避開奇異點的 s，局部複零點若由解析隱函數存在，第一階移動量為 τ(s)=-f1(s,-1)/∂t f0(s,-1)=s²(1-s)² f1(s,-1)，通常為複數且依 s 而變。未證明全域零點軌跡存在或圈圖展開在共振附近一致收斂；結論是形式微擾係數層次的必要條件失敗。共振附近需重求和，不能把雙極點當完整理論的真實物理極點。

### 4. 研究決策

Z-001 保留為樹級正譜族的精確識別定理，但不可直接當作量子一致性公理。可重用方法：對候選零面，先以已知圈圖的非局部吸收資訊檢驗；若非零雙極點/切割不能由允許的參數切向變化或局部項抵消，就排除該零面在量子階的保護。此方法使用既有么正性與解析結構，具體組合的學術首創性待查。

OPEN：改研究「量子修正是否由同一有限參數族生成」，而非「量子修正是否為零」。下一步優先檢驗已知圈圖的譜資訊能否由樹級譜及全高點耦合唯一生成，並區分切割可計算部分與獨立 UV 邊界資料。四點樹級資料不足以自動決定所有含有質量態的樹振幅；不把本反例當作有限參數引力的不可能定理。


## Z-005｜樹級不可見的物質耦合與量子切割資訊階層（v1.2）

狀態：PROVED（局部微擾 EFT 的反例與圖論下界）；CANDIDATE（專案的資訊核組合判準，首創性未確認）。

### 1. 相同全部純重力子樹振幅，仍具有不同一迴圈吸收譜

四維、平坦背景、正常動能實標量 m>0、精確 Z2。取

$$S_P=S_{EH}+\int\sqrt{-g}\,[-(\nabla\phi)^2/2-m^2\phi^2/2+\phi^2\,P(\Box)(C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma})].$$

P 為任意有限實多項式；各係數具有相應質量維數，以下吸收共同非零 κ 與符號正規化到在殼 P(s)。使用相同 EH 耦合、標量質量與真空，固定 EFT 截止能量高於 2m；不宣稱 UV 完備。純重力子樹圖若含標量內部線，標量子圖每頂點度數至少 2，故含圈，矛盾。於是任意 n 的純重力子樹振幅、純重力樹譜、粒子質量及最低階三點重力耦合皆不變。曲率平方從兩個重力子開始，卻改變同螺旋度 gg→φφ 的樹接觸振幅

$$\Delta M_P=[12]^4P(s),\qquad |[12]^4|^2=s^4$$

（選擇對應螺旋度；共軛通道同理）。非零在殼接觸項不是冗餘算符。

用 S=1+iT 的通常振幅正規化，定義 R_P=2 Im M^(1)|_{φφ,forward} 為指定標量對的物理切割，而非含有引力前向紅外極點的完整總振幅。四維二體相空間 ∫dΦ2=β/(8π)，β=√(1-4m²/s)，另有相同粒子 1/2!。設 M_min 為固定最小耦合振幅，

$$R_P=\frac12\int d\Phi_2 |M_{min}+[12]^4P(s)|^2.$$

在 s>4m² 的 EFT 有效開區間，對 P,-P,0 三個理論取二階中心差，消掉未知干涉：

$$\frac{R_P+R_{-P}-2R_0}{2}=\frac{\beta}{16\pi}s^4P(s)^2.$$

若 P 不恆為零，右側在開區間內不恆為零，故至少一個理論具有不同的一迴圈物理吸收部分，局部實反項不可消除閾值分支切割。這否定「全部純重力子樹振幅 + 全部粒子質量與自旋 + 普遍最低階引力耦合」普遍決定一迴圈的推論；不否定某個指定 UV 理論由有限基本參數生成混合振幅。此反例亦不要求每個 P 同時滿足額外 UV 正性或 Regge 約束。

### 2. 精確泡圖與低能 Taylor 資訊

定義減除後標量泡圖（選定正虛部的 i0 慣例）

$$B(s)=-\frac1{16\pi^2}\int_0^1\log[1-sx(1-x)/m^2-i0]dx.$$

$$\operatorname{Im}B(s)=\frac{\sqrt{1-4m^2/s}}{16\pi},\quad s>4m^2.$$

對 s=0 附近 |s|<4m²，逐項積分（Beta 積分）得到

$$B(s)=\frac1{16\pi^2}\sum_{n\ge1}\frac{(n!)^2}{n(2n+1)!}(s/m^2)^n.$$

前六係數依序 1/6,1/60,1/420,1/2520,1/13860,1/72072。兩個非最小接觸頂點組成的 s 通道一迴圈前向振幅非局部項為 s^4 P(s)^2 B(s)/2（外部相位選正；允許局部減除多項式），與上述光學定理吻合。不能將此特定泡圖當成完整引力一迴圈。

SymPy 精確積分上述六個係數；mpmath 35 位按兩根分段積分，在 m=1,s=5,8,20 的虛部分別為 0.008897031792714713,0.01406744243995478,0.01779406358542943，與解析值差 ≤1.2e-38。以 s=5,5.5,...,8.5 檢查八個多項式方向，Vandermonde rank=8, det=1913625/4096。數值是校驗，不是一般證明。

### 3. 任意有限維數的隱藏耦合與迴圈資訊可見性下界

令 P(s)=Σ_{k=0}^N p_k s^k。上式二階中心差譜除去已知正因子後為 P²；在 P=P0 非零常數附近，其微分為 2P0 δP。因此對任意 N，這個三理論診斷的非局部譜響應有 N+1 個線性獨立方向。這是診斷映射的秩，而非宣稱單一完整理論的全部吸收譜必定需要 N+1 個自由參數。所有方向均位於純重力子樹振幅映射的核中；不能在量子演化中直接商去。

更一般地，純重力外腿圖的標量子圖具有 V 個頂點、E 條邊、c 個非空連通分量，頂點 v 有 2r_v 條標量線。因無外部標量，E=Σr_v；其獨立圈數為

$$L_\phi=E-V+c=\sum_v(r_v-1)+c\le L_{full}.$$

因此含一個 φ^{2r} 頂點的純重力子圖至少需要 r 個迴圈；在固定裸頂點的微擾展開、相同低階重整化條件下，這類耦合不進入低於 r 階的純重力圖。此界是必要條件，並不保證第 r 階已有非局部效應：自收縮可以只是局部 tadpole。若選擇 φ^{2r} C² 接觸項，gg→2r φ 的樹振幅非零；將兩個這類樹振幅由 2r 條標量線縫合，圖的圈數為 2r-1，且在 s>(2rm)² 的有效區域有正的獨立末態機率貢獻。不可僅憑此斷言所有其他通道的總振幅差值均無抵消，亦不可將 2r-1 稱為首次可見的必然迴圈階數。

### 4. 可重用資訊閉合判準及文獻界線

樹級資料映射 P_g 的核若含有能改變混合振幅的耦合，則切割映射一般不在 P_g 的商空間上良定義。有限參數方案應檢查全粒子種類的混合在殼振幅，以及局部減除/UV 邊界資料，而非只檢查純重力譜。切割可算性不等於獨立參數已被消除。

KNOWN：Cutkosky/廣義么正性、二體相空間、Beta 積分、圖循環秩、潮汐非最小耦合的存在。參考 Bern, *Perturbative Quantum Gravity and its Relation to Gauge Theory*, Living Rev. Relativity (2002), https://doi.org/10.12942/lrr-2002-5；*Tidal effects in quantum field theory*, JHEP 12 (2020) 024, https://arxiv.org/abs/2008.04920；*Matching and positivity beyond minimal coupling in effective theories of photons and gravitons*, https://doi.org/10.1140/epjc/s10052-025-13879-7。反例與可見性階層的組合是原創候選，未確認優先權。

OPEN：尋找能限制所有含有質量態的混合振幅、而非僅純重力振幅的全域一致性條件；優先檢查非最小耦合在真實 UV 因果性、Regge 與高自旋譜約束下是否仍有獨立方向。不得將 EFT 反例誤稱完整 UV 量子引力反例。

---

## Z-006｜彈性譜的混合耦合歧義與矩陣正性界（2026-12-02）

狀態：條件式數學證明及局部 EFT 反例；原創候選的優先權未確認。**不是完整 UV 量子引力反例。**

### 1. 正譜矩陣所能確定的資訊

對共同總能量及角動量的兩個二粒子通道 I,J，以適當通量正規化定義吸收 Gram 矩陣 $d\Sigma_{IJ}=\sum_X A_{I\to X}A_{J\to X}^*d\Phi_X$。任何正權積分保持半正定性。令 $d\omega=d\Sigma_{11}+d\Sigma_{22}$，Radon–Nikodym 密度矩陣 a.e. 半正定，故

$$|d\Sigma_{12}/d\omega|^2\le (d\Sigma_{11}/d\omega)(d\Sigma_{22}/d\omega).$$

兩個對角譜不能單獨固定非對角譜；在純矩陣測度層級，任何可測相關係數 $r$，$|r|\le1$，皆可生成半正定密度 $\rho_{12}=r\sqrt{\rho_{11}\rho_{22}}$。不代表任意 r 皆符合完整交叉、解析或高能重力因果性。飽和等價於對應 Gram 向量線性相關（非零時），不等價於知道相對符號/相位。不得將非前向重力色散振幅任意視為正測度；此處是物理通道吸收矩陣或樹級交換留數。

### 2. 具有協變作用量的反例

在 EH 與實標量 φ 的低能理論引入兩個正常動能、同質量 M 的重標量 χ1,χ2。取 $X=C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}$，$Y=\phi^2$；線性源為 $J_1=g X+h\cos\theta Y$，$J_2=h\sin\theta Y$。重場二次作用量為 $-\sum_i\chi_i(M^2-\Box)\chi_i/2+\sum_i\chi_i J_i$，可另加保持 φ→−φ 的適當穩定相互作用（不影響本文四點樹級計算）。在平坦背景樹級交換，消去 χ 得

$$\Delta S=\tfrac12g^2 X D X+gh\cos\theta X D Y+\tfrac12h^2 Y D Y,\quad D=(M^2-\Box)^{-1}.$$

積分與度規因子隱含；交叉項用了 D 自伴。取 g,h>0 且 0≤θ≤π/2。剝除通道外部旋量因子與固定組合因子後的 s 通道留數 Gram 矩陣為

$$R=\begin{pmatrix}g^2&gh\cos\theta\\gh\cos\theta&h^2\end{pmatrix},\quad \det R=g^2h^2\sin^2\theta\ge0.$$

因此兩個彈性四點樹級振幅的重態交換資料保持固定，但混合 gg→φφ 可連續改變。全部純重力樹振幅也不依賴 θ：含 φ 的圖在無外部 φ 時必有標量子圖迴圈（Z-005）。重場交換已存在於純重力樹級資料；此處不是將它刪除，而是改變其未被測定的物質耦合。χ 的質量與譜留數是樹級資料，不宣稱有限耦合時完整不變。兩條混合頂點的一迴圈 φφ 切割隨 cos²θ 改變；用正負耦合中心差可消去與固定最小耦合的干涉，不能假定整個吸收矩陣沒有其他通道。此局部 EFT 具有標準樹級因子化，沒有證明任意 θ 滿足完整 UV/Regge 界限。

### 3. 多譜點與任意有限秩的歧義

取 N 組不同質量 M_i，每組兩重場，同樣固定 g_i,h_i 並變動 θ_i。令 $u_i=\cos\theta_i$。剝除外部因子，樹級交換的 Taylor 係數（s 通道）為

$$A_n=\sum_i g_i^2/M_i^{2n+2},\quad B_n=\sum_i h_i^2/M_i^{2n+2},\quad C_n=\sum_i g_i h_i u_i/M_i^{2n+2}.$$

$C_n^2\le A_nB_n$。A、B 全部矩固定仍有 N 個獨立 u 方向：對 n=0,…,N−1，$\partial C_n/\partial u_i=g_i h_i x_i^{n+1}$，$x_i=M_i^{-2}$；行列式是 $\prod_i g_ih_ix_i\prod_{i<j}(x_j-x_i)$，非零。這是任意有限 N 的局部匹配反例。SymPy 校驗 N=8、M=2,3,5,7,11,13,17,19 的矩陣秩為 8，行列式非零；另核對一般 Gram 行列式 $g^2h^2v^2$（u²+v²=1）。

### 4. 因果性檢查的範圍與下一步

局部 φ²C² 對 gφ→gφ 的兩個重力子同全出射 helicity 分量含 [13]^4 或 <13>^4；其物理散射絕對值與 t² 成比例，對角 helicity 接觸項為零（在殼四維）。所以嚴格前向接觸貢獻為零。有限階 t 多項式的橫向 Fourier 變換只支撐在 b=0；不能用非零 b 處的領先樹級 eikonal 接觸項來唯一固定此係數。完整重場傳播、其他通道、亞領先及 UV 修正仍需分析，這不是因果性豁免。對混合 EFT 應使用全交叉、非前向及適當處理無質量極點的正性約束。

KNOWN：Gram/Cauchy–Schwarz、多場正性、矩陣矩問題、重場樹級消去、Vandermonde。參考 *Positivity in Multifield Effective Field Theories*, Phys. Rev. Lett. 127,121601 (2021), https://doi.org/10.1103/PhysRevLett.127.121601 ；*Matrix moment approach to positivity bounds and UV reconstruction from IR*, JHEP 02 (2025) 168, https://link.springer.com/article/10.1007/JHEP02%282025%29168 ；*Causality bounds on scalar-tensor EFTs*, JHEP 10 (2023) 135, https://link.springer.com/article/10.1007/JHEP10%282023%29135 。

OPEN：一般引力的 UV 約束是否強制混合譜關聯係數，或存在不依賴此假設的有限參數 RG 不變流形。優先回到純引力已知反項與 RG 約化切向條件；區分純引力與含獨立物質參數的研究目標，不再把一般譜反演當成核心突破。完整量子引力重整化尚未解決，沒有可辯護完成百分比。


---

## Z-007｜純引力 Gaussian 共振與全域 RG 匹配的不可辨識性（2026-12-02）

狀態：PROVED（領先微擾共振、明列 ODE 模型）；CANDIDATE（研究方法組合，首創性未確認）。**非高斯 ODE 是示範模型，不是實際引力 beta 函數。**

### 1. 真實純引力的領先階共振

四維、平坦背景、零宇宙常數、質量獨立微擾方案，取 $g=\mu^2G$, $y=\mu^2c_6$，其中 $c_6$ 為本質 Weyl 三次作用量係數。Goroff–Sagnotti 兩迴圈本質尺度依賴非零；以 b 表示吸收迴圈因子及規範的係數，不把裸 UV 極點與物理 log 係數混同（逸逝算符可改變前者）。在領先階：$\dot g=2g,\dot y=2y+bg$, $b\ne0$。一參數 RG 圖 $y=F(g)$ 必須滿足 $2gF'=2F+bg$，故

$$F(g)=g(C+\tfrac b2\log g).$$

代入普通形式冪級數，一階係數方程為 0=b，矛盾；對允許 log 的解，C 仍未固定。有限解析重定義 $y'=y+kg$ 不改變 b，只移動 C；更一般的解析可逆座標變換保持此線性化的 Jordan 結構。此結論限於保持 Newton 耦合作為解析獨立座標的約化；不是排除額外參數、非解析約化或非高斯固定點。若用典範重力子振幅計數的 $Y=g^2 y$，則 $\dot Y=6Y+bg^3$，同一共振發生在三階，$Y=g^3(C+(b/2)\log g)$。此變換在 g=0 不可逆，故兩種計數分開說明。

### 2. 有限參數 RG 不變圖不等於物理唯一性

示意三角系統：$x_1=y/g$, $x_2=y_2/g^2$，$y_2=\mu^4 c_8$；若 $\dot x_1=b$, $\dot x_2=d+mx_1$，則

$$I_2=x_2-\frac d b x_1-\frac m{2b}x_1^2$$

為守恆量。任意常數 $I_2=C_2$ 均給出解析二參數不變圖 $y_2=(m/2b)y^2+(d/b)gy+C_2g^2$。僅是三角模型，未計算完整 C^4 螺旋度 beta 矩陣。有限改寫並不固定 $C_2$，需物理匹配或全域邊界條件。

### 3. 非高斯 UV 邊界可固定匹配的精確示範

令 $z=g/g_*$，$0<z<1$，$x=c_6/G$，取示範 RG 系統：

$$\dot z=2z(1-z),\qquad \dot x=b+2pz x+\eta f(z),\quad p>0,$$

$$f(z)=\exp[-1/z-1/(1-z)],\quad f(0)=f(1)=0.$$

f 是兩端 C∞ flat 函數，端點所有階導數為零，內部解析。故任意 η 的 beta 函數在兩端全部 Taylor jet 一致，UV 固定點 $(1,-b/(2p))$ 及線性化亦一致。x 的 UV 線性擾動本徵值 +2p（向 UV 增長），要求有界會排除其齊次模式。對 z 作變數分離，積分因子 $(1-z)^p$，唯一 UV 有界解：

$$x_\eta(z)=-\frac1{2(1-z)^p}\int_z^1 \frac{(1-u)^{p-1}}{u}[b+\eta f(u)]du.$$

齊次項 $C(1-z)^{-p}$ 在 z→1 發散；特解極限 $-b/(2p)$。IR 展開 $x_\eta(z)=(b/2)\log z+C_\eta+o(1)$，其中

$$C_\eta=\frac b2[\psi(p)+\gamma_E]-\frac\eta2\int_0^1\frac{(1-u)^{p-1}}u f(u)du.$$

利用 digamma 積分恆等式或正整數 p 的有限幾何和。積分嚴格正。結論：**全部 IR 與 UV beta Taylor jets、相同固定點及 UV 有界性，在允許光滑非解析流時，仍不足以決定 IR 匹配常數。** 必須知道全域 beta 流，或加入足以排除此種 flat 歧義的假設。這不代表實際引力必然存在這類歧義；也不意味兩條流的解的 IR 展開相同（C 本來就不同）。若 p<0，齊次項向 UV 衰減，單靠有界性無法固定其常數；不能用 UV 固定點存在直接推出有限參數。

### 4. 獨立數值核對（實際執行）

mpmath 40 位精度，b=1，η 從 0 改為 1：

| p | C_1-C_0 |
|---|---|
| 1 | -0.007706929763736415726761 |
| 2 | -0.004192000560431587607141 |
| 3 | -0.002434535958779173547330 |

可重現程式：

```python
import mpmath as m
m.mp.dps=40
for p in [1,2,3]:
    def f(u):
        return m.exp(-1/u-1/(1-u)) if 0<u<1 else m.mpf(0)
    J=m.quad(lambda u:(1-u)**(p-1)*f(u)/u if 0<u<1 else 0,[0,.5,1])
    print(p,-J/2)
```

### 5. 文獻與驗收門檻

KNOWN：Goroff–Sagnotti 本質兩迴圈反項、Bern 等人的物理尺度依賴與逸逝效應（https://arxiv.org/abs/1507.06118、https://arxiv.org/abs/1701.02422）；Anselmi infinite reduction（https://arxiv.org/abs/hep-th/0503131、https://arxiv.org/abs/hep-th/0509196）；常微分方程、共振、flat 函數與 digamma 積分均為已知工具。此組合不宣稱原創優先權。Gies 等人的含 Goroff–Sagnotti 項 FRG 截斷已有非高斯固定點證據（https://arxiv.org/abs/1601.01800），不是全理論證明。

OPEN：取得實際純引力全域 RG 方程；消去冗餘方向、驗證非高斯固定點與有限相關方向在擴大截斷時穩定；建立無限維流的適定性、非微擾選擇條件以及 Lorentzian 么正性。不能用示範 ODE 代替真實引力計算。下一步優先檢驗實際 FRG 的 $C^3$ 穩定方向及高階算符回饋，研究截斷是否具可驗證誤差界，而不是增加抽象譜反例。

## Z-008｜保持低階 RG 權重的任意高階 cutoff jet 修正（v0.34）

PROVED（指定 fixed nonnegative compact elliptic operators）：對 softplus base cutoff 的 $p=x+r$ 作 $\tilde p=p e^{\phi}$，則 $\tilde q-q=-2x\phi'$。選 φ 的原點有限 jet 並以兩個離原點的 smooth bumps 消去 zeroth/first moments，能保持全部 Q₂,Q₁,Q₀,Q₋₁ 不變，任意指定 Q₋₂ 至 Q₋N，且維持 cutoff 正性、單調性、UV rapid decay、IR removal。兩者精確流量差為 weighted trace $\partial_{\log k}\phi(D/k²)$；兩端均零，故全尺度積分差零。詳 P11-T39。此為 fixed EH/ghost Gaussian benchmark 的局部流量辨識障礙，不是 full running-Hessian scheme independence。CANDIDATE：精確同時保持低階權重與任意高階 jet 的證書及安全零應用；未確認首創。KNOWN：spectral-action Q functionals、bump functions/moment linear algebra、fixed-H log determinant integration。OPEN：完整引力物理 beta、規範/evanescent matching 與實際 UV 完備性。校驗：434 項精確算術（全輪，非獨立證明數）。另 P11-T37–38 的指定 J₁,J₂ leading-EOM lift 及 running-Λ 座標映射已證；四維純引力完整八導數基底是既有文獻結果，不列首創。

## Z-009｜逸逝 Laurent jet 與尺度矩最小資訊（v0.35）

PROVED：對極點階至多 p 的任意線性 Laurent 響應，保留 ε⁰ 至 εᵖ 的 jet 是通用最小資訊；特定運算可再取核。將指定 pole-free 振幅表示成不同尺度權重 exp(εwᵢL) 的 Laurent 和，極點消去等價於 Mⱼₖ=0（k<j），有限 logʲ 由 Mⱼⱼ/j! 決定。相異 m 個權重、極點深度 P、每個獨立振幅分量的對數映射秩恰 min(P,m−1)；生成 logʲ 的最小通道數為 j+1，Lagrange 權重構造達界。與 Bern 等人已發表 Tables I–III 做精確交叉校驗；三形式與純引力、二形式與標量的差都可分解為尺度安全核及當階局部 pole shift。指定 affine RG 模型亦證雙對數係數 ek/2 在有限三角重定義下不變。詳 P10-T33–T36。KNOWN：Laurent 展開、Vandermonde/Lagrange、evanescent finite renormalization、兩迴圈引力物理尺度依賴及 leading-log RG 方法。CANDIDATE：上述尺度矩秩及最小通道的安全零組合，首創性未核。OPEN：三圈 R⁴ 全實際物理 log、GB 全高點混合及 finite matching，完整非高斯固定點。1622 項精確算術檢查 PASS，未重新計算圈積分。


## Z-010｜在殼混合的交叉驗收與三圈四通道殘差（v0.36）

PROVED：指定 2021 在殼/IR subtraction 規約下，以直接方位角平均 Tq=P₂ 和 crossing 多項式重現已知 physical beta slope −2、低階 running +1/2；在閉合 affine local RG 假設下 S₄ basis 的雙 log 為 −1/2（log μ）或 −1/8（log μ²）。有限 O(ε) simple-pole insertion 不改變尺度 log，但 double-pole 可留下 log。四尺度權重(0,1,2,3)且最高極點3時，若無 L³ 且 pole-free，第三層必零，第二層為 q(1,−2,1,0)+h(−1,3,−3,1)；以最高權重實際 residue 與物理 q 可核對全部通道。詳 P10-T37–T39。KNOWN：Baratella 等 2021 Eq.(55),(57) 的 anomalous dimensions、Bern 2015 physical scale dependence、Dunbar 2018 single insertion、Legendre/finite differences/RG leading logs。CANDIDATE：明確規約下的交叉驗收與 residue 診斷接口；未核首創。OPEN：兩文表面倍數/符號規約差異、完整 D 維 GB/evanescent mixing、三圈真實 local RG closure、未知單 log 和有限匹配。1345 項精確算術 PASS，非重新計算圈積分。


## Z-011｜指定 GB×Riem³ 樹級交換的局部化與逸逝 jet（v0.37）

PROVED：在明列 D 維 Riem³ cyclic contraction、共同 EH 正規化及四維外部 on-shell states 的 tree-level subset，volume radion 的兩個 sources 為 αNJ 和 3βN□J/2；以四維 Lanczos identity 及 completing square 得 mixed local action coefficient −3αβN/[2(N+2)] 乘 J²，Weyl 方向 (2,1)。N=−2ε 後得到完整指定 Laurent jet，若 Riem³ 係數至多 simple pole 則此 mixed block 無 double pole。四點 J=3 的指定 skeleton class 可排除 GB³ 及 GB×E₆。詳 P10-T40–T42。KNOWN：Bonifacio–Hinterbichler–Johnson 2020 的雙 GB scalar exchange 與 N/(N+2) 因子、Lovelock/Lanczos identity、Einstein-frame reduction。CANDIDATE：指定混合 Riem³ 交換的局部係數及其反項 jet 接口，未核首創。OPEN：GB²/E₆ 一圈、GB 二圈、裸三圈及完整 D 維基底、physical closure、2018/2021 規約差。302 項精確算術 PASS，非 D 維 loop integral。

## Z-012｜三次 Lovelock 直積 Hessian 約化及逸逝圈跡（v0.38）

PROVED：在 Euclidean Ricci-flat M₄×Rᴺ、固定 EH/de Donder gauge 與 linear fluctuation 規約，E₆ 背景 EOM 零；rank-seven delta 使 δG³ 只剩 internal block，等於 3J δG¹_internal。用完整 D 維 trace-reversal 及 transverse symmetric tensor spectrum 得 T(N)=(N−1)(N−2)(N+4)/[2(N+2)]，所有正整數 trace powers 有明確二通道公式。單插入 determinant 精確約化至 weighted scalar heat trace，八導數局部 UV term 的 dimensional factor NT(N)/240=−ε/60−7ε²/120+…；有限 E₆ 無 J² UV pole，但 ζ=B/ε+ζ₀ 可留下 −B/60 simple pole 及指定 scale log（抽除 1/(4π)²，明列 MS-bar-like/IR mass 規約），Weyl 方向 (2,1)。更高插入內部 Gaussian moment 含 (N/2)_r，須配合 UV poles。另證 GB 背景 EOM 非零時 constant radion linear/exponential split Hessian 相差 2NJ，指出 GB² determinant 不能使用 E₆ 的簡化。詳 P10-T43–T45。KNOWN：Lovelock tensor、Euler product polynomial、de Donder trace reversal、Gaussian moments、scalar heat a₄。CANDIDATE：上述指定 E₆ determinant 的精確降維與 Laurent jet、GB² 驗收接口；未核首創。OPEN：真實兩圈 E₆ residue B、GB²、GB 二圈、裸三圈、完整 D 維基底及物理閉合；無完整 S-matrix 三迴圈計算。640 項精確算術檢查 PASS。


## Z-013｜GB² 子區塊假性最高極點及未投影 dimensional 零證書（v0.39）

PROVED：固定 Euclidean Ricci-flat M₄×Rᴺ、linear split、EH/de Donder 下，internal-only variation 的 mixed GB tensor variation 為零，但 nonzero background EOM 使 action Hessian 壓縮為 J(h−I tr h/2)。非零 q 的 transverse traceless internal block invariant，V₄,T=J I，d_T=N(N−1)/2−1，其八導數 local one-loop GB² coefficient 為 −d_T/4 乘 common Γ(ε) factor 與 J²。N=−2ε 後 standalone block 可有 A²/(4ε³)；未投影完整 local UV residue 由 analytic dimensional tensor/Gaussian contractions 與 4D topological Hessian zero 保證 O(N)，故其餘區塊必精確抵消最高極點，完整指定 GB² local block 至多 double pole。真正所需為 full O(N) coefficient，不可將 partial result 代入。詳 P10-T46–T48。KNOWN：Lovelock tensor、GB topological identity、scalar proper-time expansion、dimensional tensor trace。CANDIDATE：明確 internal block exact determinant 與 unprojected cancellation certificate、最低 jet 診斷；未核首創。OPEN：full O(N) coefficient、E₆ residue、三迴圈全部 diagrams 和 physical closure。341 項精確算術 PASS，非 full GB² heat coefficient 計算。


## Z-014｜GB² 未投影內部跡消去與外部熱核微分接口（v0.40）

PROVED：固定 Ricci-flat 直積、linear split、EH/de Donder 下，全 internal symmetric 的質量雙插入精確係數 B_I(N)=−[N(N+1)/2−1+((2−N)/(2+N))²]J²/4；常數 jet 相消、ε first jet −3J²/4，僅此區塊，非 full GB²。Rank-five Lovelock delta 使 external conformal trace 為完整 V₄ 的零方向、external-to-I 為純跡、mixed-to-I 零，故完整 internal traceless invariant 且 V_I 與 V_R 的 double-insertion cross trace 為零。V_EE=−4q²ℛ；其雙插入 integrated UV coefficient −4(N/2)(N/2+1) A₈''(0)，A₈ 為四維 traceless Lichnerowicz operator 加 θℛ 的熱係數。詳 P10-T49–T51。KNOWN：Lovelock delta、trace reversal、Duhamel、Gaussian moments。CANDIDATE：上述精確分塊及 dimensional jet 接口，未核首創。OPEN：A₈''(0) 本身、mixed vector 與 transition blocks、full GB² first jet、E₆ residue B、full three-loop physical closure。414 項精確算術 PASS，不是完整圈積分。


## Z-015｜矩陣熱核降階微分與 GB² 外部張量的八導數係數（v0.41）

PROVED（P10-T52–54 明列 Euclidean Ricci-flat 背景及 integrated divergence 規約）：對 $P_c=-\nabla^2-c\mathcal R$，Duhamel 以 matrix a₆ 降階計算 $\partial_c² A₈$；完整對稱四階導數 $S_4=\Delta²-[\Omega,[\Omega,\cdot]]/2$，矩陣插入保留 trace-only 公式容易漏掉的交換子。以 Derdziński 及 chiral spin-one 表示將六個 trace 化為 Weyl quartic；任意 c 的結果為 $(3c²/4-3c/4-1/30)(X²+Y²)+(3c²-6/5)XY$。在 c=2 時 A₈''=22/15 (X²+Y²)+54/5 XY（皆取積分）。外部 double insertion 的 ε first jet 為 88/15 (X²+Y²)+216/5 XY，與完整內部合計 −92/15 (X²+Y²)+96/5 XY。不是 full GB² residue。KNOWN：van de Ven matrix coefficient、Gilkey、Duhamel、Derdziński formula、SO(4) chiral representation。CANDIDATE：上述專門的熱係數 Hessian 與逸逝 jet 診斷；首創性未核。OPEN：mixed vector 及 transition blocks、full GB² jet、E₆ residue、完整三圈及 physical closure。435 exact checks PASS，非獨立 full heat parametrix。


## Z-016（v0.42）


PROVED within the specified Ricci-flat product / linear split / fixed de Donder model: rank-five principal symbol plus density Ward identity fixes the entire remaining GB action Hessian; $\mathcal M=4\delta C d=JI-2K^*\mathcal R K$; $V_{ME}=-4\partial_i T$, $V_{IE}=4I_ND$, normalized transition trace factors 64q² and 64N/(N+2). Full eight-derivative GB² local coefficient reduces exactly to T49 and T54 plus $-NC_M/4-8NC_T-16NC_D/(N+2)$; the three four-dimensional coefficients are heat parameter Hessians of a₄, a₆, a₄. Explicit first and second dimensional jets obtained in terms of them. KNOWN: Lovelock delta, Ward covariance, heat Duhamel and Gaussian moments. CANDIDATE: the particular complete reduction and exact jet interface, priority unchecked. OPEN: numeric/analytic values of C_M,C_T,C_D, E₆ pole, actual physical three-loop beta, UV completion. 271 exact checks PASS. This is to be appended to the existing single canonical methods file; no old records replaced.

## Z-017（v0.43）｜最小張量轉換的精確熱核降階

PROVED：T 的 off-diagonal first-order insertion 精確化為 metric connection deformation；integrated a₆ 的 curvature Bianchi identity 與 Ricci-flat Weyl Weitzenböck identity 降階。七組代數項化為 7S/120+2Z/3，三組 derivative invariants 唯一係數 −w/15，且 ∫w=∫S/2；故 C_T=∫(S/40+2Z/3)。另證連接的 linearized Yang–Mills divergence B₁=0，更新 full GB² c₁ 與 c₂。KNOWN：Gilkey/Vassilevich a₆、Bianchi/Weitzenböck、Spin(4) representation。CANDIDATE：特定張量轉換係數與導數不變量降階，首創性未核。OPEN：C_M,C_D、完整圈圖及物理重整化。252 項精確檢查及附加斷言通過。詳 P10-T58–60。


## Z-018（v0.44）｜手徵 Hodge 乘法不變與 Hessian 熱跡端點法

PROVED：指定四維 Ricci-flat GB² 的 C_M 分解成兩個單手徵 self-insertions 與 cross insertion；經 d± intertwiner 單手徵 family 為矩陣乘法乘 Hodge Laplacian，其積分 a₄ 在 smooth positive matrix multiplication 下不變，故 C_M 的 S 係數為零。超凱勒平行 quaternion frame 使 D 轉換的雙熱跡化為 A L² 的單手徵熱跡；減去乘法不變的兩 L 插入後，精確剩下 double commutator 的單熱跡，由 Weyl Weitzenböck 得 C_D 的 S 係數為 1/4。結合前輪完成 full specified GB² S direction 的 rational N dependence 與 ε jets −26/15、−628/15。KNOWN：Hodge theory、hyperkähler geometry、heat functorial variation、local EFT basis、Weitzenböck。CANDIDATE：上述 GB² chiral reduction 及 endpoint formula application；首創性未核。OPEN：兩個混合手徵係數 m_Z,d_Z 及所有未完成物理三迴圈資料。662 項代數檢查 PASS，非獨立 K3 譜數值或完整圈積分。詳 T61–63。


## Z-019（v0.45）｜手徵導數選擇與 Einstein 乘積譜分離

PROVED under the specified fixed model and auxiliary Einstein extensions: at curvature weight eight the Einstein Bianchi Spin(4) irreps eliminate mixed-chirality derivative scalar invariants after IBP; pure-chirality derivative invariants reduce without generating opposite Weyl factors. Hence mixed heat coefficients can be evaluated on parallel-Weyl Einstein backgrounds, with self-block mixed contamination isolated at fixed κ and identical A spectrum. Exact S²×S² coexact-vector and scalar-Hessian spectral sums yield m_Z=48/5 and cross d_Z=4/15; comparison with CP² proves the D self-block XY coefficient zero. Together with prior local sectors, full specified GB² one-loop local UV coefficient ℬ_S,ℬ_Z are the rational functions of T66, ε jets c₁=(-26S+584Z)/15,c₂=(-628S-1784Z)/15,c₃=−44S−1376Z/15. KNOWN: Einstein Bianchi/Weitzenböck, Hodge and Lichnerowicz commutation, Kähler Bochner, sphere spectra, Euler–Maclaurin. CANDIDATE: the derivative-selection / matched-Einstein spectral extraction method and its GB² residue, priority not checked. OPEN: independent full covariant parametrix audit, actual E₆ residue, GB two-loop, bare three-loop, finite nonlocal matching and physical β/UV completion. 553 checks PASS (533 exact plus 20 high-precision spectral/tail assertions). No new full D-dimensional loop amplitudes. 詳 T64–66。


## Z-020（v0.46）｜七維極化投影與反項殘數的最小辨識

PROVED：指定 E₆ normalization、三維動量子空間及四維正交 TT 極化，rank-seven Lovelock quartic vertex = 3 det Gram × mixed determinant = (3/4)stu D(H₁,…,H₄)；四個 H=diag(1,1,−1,−1) 得 18stu，unit-norm 得 9stu/8。四維 all-same 與此投影合成 rank-two E₆/I₃ 診斷，必須取得共同 D-regulated subtraction residue 且獨立核對 I₃ 在額外極化的值。E₆ 可能 B₂/ε²、B₁/ε 未由四維資料確定，basis shear E₆→E₆+ελI₃ 將 β 的 raw simple pole/finite part 分別移動 −λB₂/−λB₁。四尺度雙極點層已知完整 r₁=r 與 q 時，其餘為 (q−r)/3,−q−r,(r+2q)/3；缺 q 或其他權重實測時仍有自由方向。KNOWN：Lovelock quartic contact、兩迴圈 evanescent mixing、EFT pole equations。CANDIDATE：具體 TT mixed-determinant 投影及反項資訊診斷；首創性未核。OPEN：實際 E₆ B₂/B₁、I₃ 該極化的共同正規化值、GB 二圈、裸三圈、完整物理匹配。112 exact checks PASS，非圈積分。詳 T67–69。

## Z-021（v0.47）｜一般維數單插入的低階熱跡與逸逝最高極點

PROVED in the specified fixed-background 1PI local calculation: divergence-free rank-five principal symbol eliminates the integrated E derivative and scalar-trace parts of the off-diagonal heat coefficient; three remaining traces reduce to two Ricci-flat algebraic cubic invariants. B_diag=−(d−4)I₃/8+(d−4)E₆/8, B_Ω=(d+2)E₆/48, B_W=−3E₆/4; total B_GB=−(d−4)I₃/8+(7d−58)E₆/48. Invariant-basis and bounded-degree arguments plus exact padded-support tests determine formal d dependence, not a fit. Ricci EOM invariant insertion trace vanishes under the stated gauge identity. CONDITIONAL: in a complete consistently BRST-subtracted invariant 1PI scheme with no additional contributions, pole moments imply B₂=−5 A_pole/[8 M²(4π)²], or 53/[72 M⁴(4π)⁴] for the stated Euclidean EH pole. OPEN: independent BRST/subtraction audit; Bern all-plus amplitude benchmark differs under naive 1PI-only matching (53/3 magnitude vs 689/675), omitted 1PR/classical-saddle/finite matching not calculated; cannot assert reconciliation or complete physical B₂. Also B₁, GB two-loop, bare three-loop and full physical closure open. KNOWN: heat transport, Lovelock delta, Ricci-flat curvature Laplacian identity, cubic basis, EFT pole recurrence. CANDIDATE: specialized invariant trace and dimensional coefficient extraction, priority unchecked. 5983 exact assertions PASS; no full new scattering loop integration. 詳 T70–72。

## Z-022（v0.48）｜GB 單插入的 saddle 匹配與次階 Ricci 回應

PROVED: stationary tree envelope yields the 1PR UV term −2×double-GB tree, since Γ₀ pole is minus the cancelling GB counterterm and Ricci²/R² first variations vanish on EH shell. Under stated regular UV/IR matching, T71 1PI amplitude +30c and known double-tree 24c² give full GB residue 30c−48c², exactly reproducing Bern Tables I–III including matter dependence. Thus T72's 4D all-plus mismatch is resolved, not by fitting. Four-dimensional tests cannot identify E₆ coefficient; B₂ remains CONDITIONAL. At next order the −cF contribution to second saddle response equals −3λ_CT tree cubic coefficient and vanishes for four external legs; Ricci²/R² response is explicitly N(N+1)/(N+2)² and N²/(N+2)² times J², so off-shell EOM terms cannot simply be discarded. OPEN: Γ_(1)′u and consistent p,q/BRST compensation, physical GB² projection, independent E₆ residue B₂/B₁, GB two-loop, bare three-loop, full physical RG. KNOWN: envelope/stationary perturbation and Bern 2015 results. CANDIDATE: specialized matching identity and exact second-order Ricci response; academic priority not established. 857 exact algebra assertions PASS, no new loop integral. See T73–75.

## Z-023（v0.49）｜Ricci-linear 輔助曲率探針與 GB² 背景回應

PROVED within the fixed background determinant conventions: off-shell EH endomorphism including ordered gauge curvature reproduces the known d=4 weighted a₄; $p=-7/20,q=-1/120$ in the divergence convention. On $M_4^{RF}\times K_N(k)$ the exact linear internal-curvature heat coefficient K(N) separates $\ell_R$ from full $E_6$; four-dimensional topological vanishing fixes $\ell_T(4)=-4\ell_R(4)=3/2$, $\ell_R(4)=-3/8$. With T75's classical response, the missing local first jet is $3J²/8$, and the Ricci²/R² group adds $7J²/40$. Conditional on T66 and T71, the specified saddle-completed local first jet is $106(S+8Z)/15$. KNOWN: FKWC cubic basis, off-shell EH divergence, Lovelock product/variation and heat recursion. CANDIDATE: auxiliary internal curvature projector and specialized saddle first-jet calculation; priority unverified. OPEN: independent E₆ amplitude check, second jet, full BRST and redundant CT completion, GB two-loop and bare three-loop, physical scale matching. 3137 exact checks PASS, not independent loop integrals. See T76–78.

## Z-024（v0.50）｜第二 Ricci-linear 探針與指定 saddle 第二 jet

CANDIDATE / proved conditional on inherited T77 heat formula and T66/T71 coefficients: exterior Einstein curvature probe K_ext separates ℓ_T, giving ℓ_T'(4)=−1511/180; independent rank-one trace gives all-d weighted a4 and p'(ε=0)=29/24. Four-point I3 radion response contributes +3ε²J²/8. Combined local GB-only saddle addition (11ε/20+2101ε²/720)J²; c1=106(S+8Z)/15, c2=(217S−1150Z)/45. KNOWN: Einstein Weyl Laplacian, rank-one trace algebra, Lovelock product and radion reduction. OPEN: independent heat formula audit, full BRST/field-redefinition/IR matching, B₂/B₁, GB two-loop, bare three-loop. 306 exact assertions verified by short run; extended rerun timed out, not counted. This is not a full scattering amplitude or physical scale coefficient. Priority unverified. See T79–81.

## Z-025（v0.51）｜冗餘反項的權重三駐值定理與跨權重相消

PROVED within stated classical action sector: R_red[g_b]=O(t³), R_red'[g_b]=O(t²), hence its solution shift changes the stationary action only at O(t⁴); tree weight 3 induced action is α²(ρ\bar H²+σ(tr\bar H)²)−α(τ_T \bar H:K+τ_R J tr\bar H). On the RF product this is J²[α²(ρ f+σ g)−α h(τ_T/2+τ_R)]. Explicit lower-weight redefinition preserves β,ζ through weight 2; under matched quantum equivalence conditions the specified redundant loops can be represented by induced higher-weight vertices instead. T80's Ricci-loop response +7/(40ε²) cancels the induced MS tree −7/(40ε²); residual local simple pole −29/48+7(w1−w0)L/40 (units and scale convention T83). Different scale weights, not a physical log cancellation. KNOWN: perturbative field redefinitions and BRST canonical framework. CANDIDATE: specialized weight bound, exact product projection and cross-weight cancellation, priority unverified. OPEN: actual quantum BRST/antifield and six-derivative redundant poles, E6 B2/B1, full three-loop amplitude. 313 exact algebra assertions PASS, not new loop integration. See T82–84.

## Z-026（v0.52）｜規範商行列式與冗餘反項的物理不變組合

PROVED: finite Gaussian quotient det K/[det(BR)^2 det C]=det H_U/(det S)^2; gauge variation cancels FP variation, matched coordinate congruence cancels measure. T72 already had the Ricci-only Hessian identity. In covariant weight-two action, explicit F₂ generates arbitrary shifts x,y of Ric·K and RJ and compensating weight-three u₈ shift; J² coefficient u₈−αN(τ_T/2+τ_R)/(N+2) is invariant. Near-identity evanescent basis transformation shifts B1 and β1 by −vB2 and −uB2; the full one-insertion map is exactly unchanged. CONDITIONAL: under matched D-dimensional BRST representative, T71 and MMS pole recursion give previous B2=53/[72M⁴(4π)⁴]; its relative specified E6 insertion is −15(S+2Z)/106. No new independent two-loop residue calculation. KNOWN: Faddeev–Popov determinant, perturbative field redefinition, BV exact cohomology and leading-pole RG recursion. CANDIDATE: specialized gauge quotient test and explicit gravitational compensation/evanescent matching interface; priority unverified. OPEN: full actual D-regulated BRST subtraction, independent E6 leading-pole check, primitive B1 and physical three-loop closure. 615 exact assertions PASS. 詳 T85–87.

## Z-027（v0.53）｜雙形式交叉驗收及共同方向商

PROVED: full rank-five exterior-algebra variation −8 C₅(R∧δR) and general Weyl contraction checks reproduce T71; direct full nonlinear multiply warped metric E₆ density expansion independently verifies T67 for commuting diagonal TT quadruples. Q(aS+bZ)=b−2a annihilates precisely J², including specified E₆ local insertion and known redundant/saddle shifts in the fixed extension, giving projected GB² rational coefficient −2N(59N²+291N+318)/[15(N+2)] and first two ε jets 212/5,−176/5. KNOWN: Lovelock generalized delta, curvature decomposition, warped metric curvature, EFT pole hierarchy. CANDIDATE: specialized verification and use of the common-direction quotient for staged three-loop matching; academic priority unverified. CONDITIONAL: previous B₂ survives independent algebra check but requires full D-regulated BRST/IR verification. OPEN: actual B₁, matched R³ amplitude and full remaining diagrams, physical logs and finite-dimensional UV closure. 1024 exact assertions PASS; not a new primitive loop integral. 詳 T88–90。

## Z-028（v0.54）｜有限耦合 cut 的 Bose 正規化與物理密度匹配

PROVED within stated 4D leading cut: Bern LIPS symmetry 1/2! times two R³ placements gives positive unit pole/tree mixing in S₄ basis, consistent with independent two-loop physical log −1/4 and 2021 anomalous dimension. 2018 printed factor two remains a literature discrepancy, not falsely resolved. Direct linear-curvature contact normalization yields Q=4(y₊−y_mix) after specified Wick continuation; physical I₃ cancelling CT insertion gives Q_R3=−209/6 and previous GB² local result gives Q_GB²=595508/10125 in common g⁴ C³/ε² units, combined 485641/20250. CONDITIONAL: closed physical leading log gives q=−1/2 in Q; if r₁ exhausted and weights/moments complete, predicted double-pole targets T93, not evaluated bare amplitudes. KNOWN: Bern amplitudes/phase space, standard cuts, helicity contact expansion. CANDIDATE: specialized matching and pole certificate, priority unverified. OPEN: full D-dimensional/BRST/IR completion, remaining primitive simple poles, actual GB two-loop and EH three-loop, full physical UV closure. 665 exact assertions PASS, not new primitive loop integration. 詳 T91–93。

## Z-029（v0.55）｜有限逸逝耦合變分的尺度矩約化

PROVED algebraic parts: homogeneous k-fold GB term responds with kε times its previous Laurent expression; every nonconstant extra-dimensional two-loop Gaussian Gram moment has explicit N; finite-response simple-pole moment 2r₂+2b+δ_F and four-weight identity q=−r₁−r₂. Under stated regular physical matching and cut assumptions, f_A=u+2v=2R−k=53/3 from Bern's lower-loop results, so ℓ_GB=212/3 and r₂=106/3−b+(ξ−δ_F)/2; q=2k−δ₁+δ_F/2−ξ/2. CONDITIONAL: zero residuals give r₂=−237758/10125 and q=−1/2, independently of choosing q as input, but not by direct primitive integration; b cancels from q and cannot be independently tested this way. KNOWN: Gaussian integration, perturbative coupling differentiation, Bern's lower-loop amplitudes and 4D hard-scale cuts, finite evanescent matching. CANDIDATE: specialized finite-GB response certificate and uncertainty-cancellation relation; priority unverified. OPEN: actual complete BRST/IR finite-response residuals, independent b/r₂ integral, E6 B1/B2, bare three-loop and complete physical RG. 86 exact assertions PASS. See T94–96.

## Z-030（v0.56）｜逸逝森林有限匹配與 IR 反例證書

PROVED: exact scalar nested bubble G=ε b o exp(2εL), G−cB−(1/2−c)/ε→(1−c)L+5/2−2c; only c=1 removes its nonlocal log. Pure IR triangle εT=1/ε+L+O(ε) disproves extending UV locality to an unmatched IR-singular amplitude. Whole-vector homogeneous finite-deformation certificate and GB-only obstruction −vAB−2wB²; shear cancellation between I3/E6. CONDITIONAL: regular IR-safe forest restriction and local scheme matching imply no new nonlocal UV response beyond lower-order finite matching. Does not prove the actual massless hard-amplitude conversion or δ_F−2δ₁−ξ=0. KNOWN: BPHZ, finite evanescent redefinitions, standard scalar integrals, Laurent jets. CANDIDATE: use as staged gravity residual diagnostic; no verified academic novelty. OPEN: complete gravity soft-factor jets, full counterterm vector response, actual GB two-loop residue, E6 primitive simple pole, bare three-loop and UV closure. 36 exact +24 numerical checks pass; historical checks retained, not rerun. 詳 T97–99。

## Z-031（v0.57）｜實際引力軟尺度流分離證書

KNOWN: gravitational soft exponent and cancellation of collinear double poles. PROVED within explicit assumptions: S_tri=σ/ε+Lσ−KΣj j l_j²/2+..., finite IR convolution, finite GB response needs only one-loop ε¹ jet, finite soft convention conversion, and e^(−Lσ) removal of universal RG evolution for canonically running g. CANDIDATE METHOD: use this to isolate the local UV scale moment before applying Q; do not confuse finite nonlocal convention with a local action field redefinition. CONDITIONAL: regular one-loop grouping implies no L² from the two-loop linear finite-GB universal soft dressing. OPEN: first GB hard jet, UV/IR matching residual ξ beyond universal soft flow, complete vector δ_F−2δ₁, actual GB two-loop primitive residue, E6 B1, bare three-loop and UV closure. 53 exact checks pass, no new loop integral. 詳 T100–102。

## Z-032（v0.58）｜逸逝主積分正階資訊與切線核證書

KNOWN: transverse Gaussian dimension shift and Feynman parameter reduction. PROVED: general shifted scalar first jet (T103), closed massless box 6D/8D and arbitrary positive transverse powers (T104), crossing-symmetric counterexample to inferring the first jet from finite matching (T105). CANDIDATE METHOD: solve only the missing D-dimensional master coefficient interface before IR convolution; use box moment formula as an analytic integration oracle and explicit kernel examples as falsifiers of finite-matching-only reconstruction. OPEN: actual graviton GB cut coefficients, ordinary-master contributions and complete GB hard jet, full counterterm vector matching, GB two-loop UV residue, E6 B1, bare three-loop and all-order UV closure. 53 exact and 137 numerical checks run now; no full gravity loop amplitude computed.

## Z-033（v0.59）｜自旋傳輸商與最大切線消去

KNOWN: EH and GB on-shell cubic Y²/YF, physical traceless tensor projector, generalized unitarity. PROVED within explicit kinematics and common helicity: normalized vector transport closes to identity in Q(i)(x,z), spectator extension, and traceless tensor trace formula kills one GB replacement in ++++ independent box residue. Exact --++ sample refutes extension of zero to all helicities. CANDIDATE METHOD: perform physical spin transport trace before master integration, checking holonomy and trace defects to remove entire topologies. Priority unverified. OPEN: full mixed kinematic box residue, all-plus lower cuts, full GB O(ε), remaining genuine loop integrals and complete physical RG. 104 exact, 352 numerical checks run now. Not a complete quantum gravity solution.

## Z-034（v0.60）｜分母清除與切線反射商

KNOWN: physical-state sewing, generalized unitarity, reflection-spurious residue integration and transverse dimension shifts. PROVED in the stated stripped normalization: generic all-D mixed-helicity maximal cuts for three pairs, common three-trace representation, reflection-even cubic transverse-momentum representatives, analytic first-jet interface via T103–104. CANDIDATE METHOD: clear rational matrix denominators before spin-trace multiplication, quotient by cut-branch reflection-odd terms and use the resulting low-degree transverse polynomial directly with analytic shifted masters. This extends Z-033; priority unverified. OPEN: full physical normalization, lower cuts, complete GB hard jet, independent GB two-loop residue, E6 B1/B2 matching, bare three-loop and complete UV closure. 168 exact and 972 numerical checks run now.

## Z-035（v0.61）｜四點傳輸閉合與引用定理替代

KNOWN: He–Zhang CHY F³/YM construction and published numerical-unitarity amplitudes. PROVED/checked: explicit four-point stripped interface, exact restricted factorization and gauge checks, single-variable rational trace identities. CANDIDATE: reduce three-point single-GB insertions in an all-plus triangle to the relative traceless transfer after the four-point EH factor closes the cycle; use active/spectator split to reduce remaining tensor trace to two scalar shifted masters. Priority not established; general three-variable proof open. OPEN: generic triangle identity, bubble residuals, full normalization and comparison to corrected published ancillary GB data; mixed lower cuts; independent two-loop GB and primitive three-loop UV; full renormalizability not established.

## Z-036（v0.62）｜反項降階讀取與正階振幅資訊接口

KNOWN: counterterm coupling linearity, Abreu et al. amplitudes and soft exponent. VERIFIED from provided inputs: single CT pole and finite coefficients give exactly the first finite-coupling jet by multiplying ε, full common-scale shift and Bose checks; nonzero mixed ratio-log coefficient, explicit universal soft correction. This is an application of the existing Laurent information method, not a claim of new published amplitude or original theorem. CANDIDATE method use: extract required positive-dimensional jet from a known pole-weighted counterterm before redoing integrand reconstruction; track actual loop weights and full coupling derivative separately. OPEN: source byte identity to v2, complete response including double-tree jet, other helicity/physical region data, independent integrand audit, remaining UV/matching residuals and full renormalizability.

## Z-037（v0.63）｜物理零方向的 Laurent 提升與軟補償驗收

KNOWN: exact double-GB tree N/(N+2), Abreu physical coupling combination, soft factorization. VERIFIED in two supplied helicity channels: finite matched direction has zero leading response yet nonzero first jet with calculable common-scale derivative, and universal soft finite subtraction survives, with explicit symmetric-point values. CANDIDATE method: test kernel of leading physical observation against its higher Laurent jets before quotienting at next perturbative order; derive required nonlocal cancellation from the jet and soft pole. No new loop integration, not a claim of originality of known tree or coupling degeneracy. OPEN: complete weight-three matched amplitude, other helicity/multiplicity jets and UV closure. Preserve original input bytes and distinguish conditional consistency check from physical RG computation.

## Z-038（v0.64）｜切線零方向的端點驗收方法

KNOWN: gravitational helicity selection, GB topology in 4D, soft factorization, Abreu finite matching, RG. PROVED/VERIFIED with specified supplied data: analytic continuation to three endpoint types, absence of apparent power poles of the known first jet, generic four-dimensional cut closure and elementary endpoint residue for this jet. CANDIDATE METHOD: separate physical-cut interior, distinct singular directions and eikonal endpoint value before declaring an evanescent observation kernel to remain null at next order; isolate remaining beta-weighted slope in a complete physical quotient. OPEN: HV extra states and complete forest/soft overlap; actual GB two-loop and bare three-loop residues; no UV completion. The known first-jet endpoint cancellation is not a statement of zero full D-dimensional cut. Priority unverified.

## Z-039（v0.65）｜領先軟投影與維數角度矩的分離

KNOWN: leading spin-preserving gravitational eikonal coupling, complete symmetric traceless projector, beta distribution moments. PROVED: exact embedded projection trace difference; conserved traceless soft current removes the explicit trace-mode contribution; isolated forward EH leading hard-state residue excludes orthogonal polarizations; explicit minimal-rotation overlap angular average and its N jet; subtracted angular-average lemma under stated regularity. CANDIDATE METHOD: separate physical polarization projection at an endpoint from dimension-dependent angular averaging and UV-subgraph subtraction; test the latter independently using the amplified overlap model. OPEN: uniform finite-matched extra-polarization subamplitudes and multi-particle endpoints; actual HV residual, independent two-loop and three-loop UV residues. Not a claim of general IR or UV closure, no academic priority assertion.

## Z-040（v0.66）｜Lovelock 雙外腿 Gram 商與 UV 子圖極化辨識

KNOWN: Lovelock contact amplitude, CHY EH four-point representation, local forest subtraction. PROVED within specified conventions: rank-seven Gram reduction to W=q^⊥ extra tensor bilinear, helicity selection, complete ST eigenvalues/trace, exact specialized forward E₆×EH cut and its normalized angular O(N) coefficient. CANDIDATE METHOD: reduce the UV counterterm's polarization kernel before sewing, compute the regulated angular jet, then cancel the pole at operator level before projecting to the physical amplitude. Conditional on T71, finite δα requires explicit E₆ counterterm; raw amplification is removed by it in the specified local subgraph. OPEN: complete BRST, finite general HV matching, actual generic loop residues and physical q_Q; not an all-orders quantum gravity renormalization theorem. Priority unverified.

## Z-041（v0.67）｜共同極化核的相對旋轉消去與切線主積分替換

KNOWN: Lovelock contact, CHY Einstein amplitude, dimensionally regulated cuts, beta/Dirichlet integrals. PROVED in the stated conventions: E₆ compression depends only on q and common W, arbitrary relative COM scattering-axis extension, opposite-helicity EH azimuth selection, exact all-N cut angular moment and equivalent scalar triangle/bubble master, first ε jet. Verified amplitude magnitude and equal helicity-channel coefficients agree with earlier heat kernel finite local J²; common double-log coefficient from E₆ B₂ is in ker Q, not all nonlocal terms. CANDIDATE METHOD: factor out common spectator projector before the angular integral, use rotations separately on the other tree, and replace the sewn cut by the scalar-master ratio. Priority unknown. OPEN: independent full BRST/forest matching, complete GB two-loop and Einstein three-loop, primitive E₆ simple pole and absolute UV closure. No new fundamental coupling or claim of all-order renormalizability.

## Z-042（v0.68）｜非局部餘項容許的物理最高對數與有限規約商

KNOWN: finite evanescent compensation theorem, 4D gravity operator basis, Abreu and Baratella lower-order anomalous dimensions. PROVED under specified physical matching hypotheses: function-valued affine RG system yields a local highest UV log independent of nonlocal finite lower-order remainder; explicit finite-matching chain rule and counterexample distinguish MS trajectory curvature from physical amplitude coefficient. In the matched physical EFT q_+=−1/8,q_m=0,q_Q=−1/2. Candidate methodology: compute highest physical log directly on the finite-matched quotient, then use only independently computed UV residues to resolve the remaining Laurent directions. Priority not checked; not a new general theorem of evanescent renormalization. OPEN: explicit HV/BRST finite matching through J=3, independent GB two-loop residue and primitive physical single logs, bare Einstein three-loop, UV completion/all-order finite-parameter closure.

## Z-043（v0.69）｜Gram 維數提升與森林有限差額

KNOWN: Schwinger Gaussian integration, dimension recurrence, IR rearrangement, MS forest subtraction. PROVED for specified integral family: Gram power dimension shift, single-mass IR-safe two-loop benchmark, opposite bare/R' pole signs, explicit finite defect when transporting the scalar MS forest through the dimension shift. CANDIDATE reusable method: keep tensor subgraph residues as polynomial maps until contraction into the parent, compare to shifted scalar forest and retain finite defect. Academic priority unchecked. OPEN: actual full single-GB two-loop tensor integrand, all regulator-specific counterterms and vacuum master coefficients, physical single-log coefficient, full UV completion.

## Z-044（v0.70）｜圈動量平面反對稱商與跡反轉頂點壓縮

KNOWN: two-loop background 1PI Wick contractions, Lovelock delta variation, trace-reversed graviton propagator, tensor vacuum reduction. PROVED in stated conventions: five-term bare fixed-background single-GB generator; flat GB cubic support in the orthogonal complement of the two-momentum plane; exact off-shell GB–EH contracted numerator and common-mass two-master identity. CANDIDATE reusable method: compress the vertex by its antisymmetric momentum-plane support before sewing, then propagate the trace-reversed fields and compute ST completeness moments. Academic priority unchecked. OPEN: full curvature-four jet of generator, all regulator-dependent and BRST counterterms, independent GB two-loop R⁴ residue, physical single log, all-order UV completeness. No new physical coupling. Do not count this as a full two-loop graviton amplitude.

## Z-045（v0.71）｜合法背景的秩驗收與混合手徵差分

KNOWN: on-shell C⁴ basis, locally symmetric Einstein geometries and self-dual gravitational instantons. PROVED in stated scope: rank-three symmetric-probe limitation for five algebraic directions; mixed-chirality exact difference projector; explicit two-Ricci-flat-probe integrated projector with curvature and boundary checks. CANDIDATE methodology: perform identifiability test before expensive curved-background diagrams, use symmetric backgrounds for mixed direction and true nonflat Ricci-flat backgrounds for remaining direction; require agreement of alternative b extraction. OPEN: actual local UV coefficient of T139 in these backgrounds, complete forest/BRST and regulator removal, GB two-loop residue, primitive Einstein three-loop and physical single logs. No original loop result claimed and no arbitrary coupling added.

## Z-046（v0.72）｜純跡區塊的曲率重合熱核與雙極點降階

KNOWN: conformal GB transformation, minimal scalar heat kernel, 4D Lanczos identity, Gaussian Wick contractions. PROVED under stated conventions: full restricted GB quartic vertex, support of the mass-free two-derivative scalar logarithmic coincidence on extra flat directions, two exact trace-only bare bubble pole-product factors and their N² suppression. CANDIDATE reusable method: restrict to parallel invariant propagator blocks before sewing and track proper-time coefficients in D before taking Laurent residues; do not interpret vanishing bare poles as vanishing finite matching or forest corrections. OPEN: all mixed and traceless blocks, full BRST/forest, actual GB two-loop local residues, full UV completion. No new physical parameter.

## Z-047（v0.73）｜線性跡方向的 Weyl Ward 混合頂點約化

KNOWN: Lovelock trace identity, divergence-free curvature derivative, previous scalar heat coefficients and Hessian. PROVED under stated conventions: exact mixed quartic reduction, leading log×log residue of the mixed W_b GG block and its J² direction. CANDIDATE reusable method: distinguish the trace direction of the shifted metric from that of the original linear split, and recover mixed vertices by differentiating the trace identity with its field-direction derivative retained. OPEN: remaining WJG mixed blocks and complete forest, total GB two-loop simple pole and full UV completion. No new physical constant.

## Z-048（v0.74）｜規範散度與相對跡壓縮的混合插入方法

KNOWN: EH principal quadratic form, RF Lichnerowicz intertwining, trace Ward identity, lower heat coefficients. PROVED under inherited conventions: diagonal mixed WJG log×log factors via divergence and two inserted scalar heat traces; nonzero off-diagonal insertion with ordinary trace and its leading pole; all three in J_C² direction. CANDIDATE method: keep the distinction between ordinary and inserted propagators, reduce mixed vertices by fixed linear trace directions, use parallel projectors and relative trace before the Laurent limit, and do not infer forest cancellation from a bare pole-product. OPEN: ordinary-ST/off-diagonal insertion, full ST blocks, sunset and BRST/forest, independent GB two-loop physical coefficient and UV completion. No new physical parameter.

## Z-049（v0.75）｜共頂點雙泡的有限局部提升差額與 Ward 約化

KNOWN: BPHZ preparation, dimensional tensor rotation, evanescent finite scheme dependence, trace Ward identity. PROVED for stated factorized shared-vertex graph and regular local lifts: exact R' identity eliminates unknown regular nonlocal loop jets from poles; explicit local lift-difference formula; analytic massive tensor benchmark with opposite simple poles in two different subtraction prescriptions; conditional six-block gravity sum in the explicitly defined lift scheme. PROVED vertex interface for remaining off-diagonal trace–ST WJG and Q annihilation of its undifferentiated inserted subpart in that representation. CANDIDATE reusable method: compute pole-products and uncontracted subgraph counterterm lifts together, rather than assigning physical meaning to projected bare products; extract differentiated local jets using Ward identities. OPEN: HV MS actual partial lifts, differentiated off-diagonal jet, full ST graphs, curved sunsets/ghosts, regulator/BRST completion, actual GB two-loop residue and physical single log, UV completion. No new independent coupling. Priority not established.

## Z-050（v0.76）｜微分指標數選擇與既有熱跡回用

KNOWN: Ricci principal metric variation, heat transport first derivative, Bianchi identity, background Ward trace variation. PROVED for specified graph and local factors: first-derivative-each Wick contraction vanishes by index counting and RF Bianchi; exact quadratic-in-ordinary-field Ward principal coefficient −3N/2 times the T55 scalar conversion operator; existing integrated two-resolvent heat trace determines the entire doubly differentiated contribution without constructing its full local tensor jet. With regular lifts, the last mixed trace–ST block's projected prepared poles vanish in the explicit T154 lift prescription. CANDIDATE reusable method: contract the vertex before computing the differentiated heat jet, use index-count and dimensional Ward cancellations, identify the residual contracted operator with an already computed heat trace. Inherited C_D numeric result not independently reverified. OPEN: actual HV MS subgraph lifts/BRST, full ST double bubbles, curved sunsets/ghosts, independent GB two-loop R⁴ residue and physical single logs, all-order UV completion. No new physical coupling. Academic priority unchecked.

## Z-051（v0.77）｜先合併奇異極化，再收縮配對線

KNOWN: Lovelock order-two EOM; symmetric tensor projector and scalar heat coefficient. PROVED in stated graph/regular-lift scope: scalar-bundle projector combines the internal trace subtraction and relative trace with no artificial 1/N singularity; contracting an ordinary scalar-bundle pair first reduces its pole product to J² by Hessian order and curvature-weight selection; four-internal-index GB quartic pole product has the stated analytic P(c), with actual isolated 1/N and regular marginal −189N/16 asymptotics. CANDIDATE reusable method: keep projectors regular before dimensional continuation, use order of paired-line Hessian (not individual vertex derivative count), then eliminate a whole ordinary scalar-bundle family from Q. The computed isolated subblock is not a physical counterterm, and the regular internal marginal does not exhaust the full scalar sector. OPEN: E/E, E/M, M/M pole products; inserted scalar endpoints with ordinary E/M; actual HV lift differences, curved sunsets, ghosts, full independent GB two-loop residue and physical single logs, UV completion. No new coupling. Priority unchecked.


## Z-052（v0.78）｜配對微分分級與 chiral 熱核矩

KNOWN: Laplace-type a4, Weyl identity, Gauss curvature and Lovelock principal symbol. PROVED for stated local pole-product subblock using inherited conventions: q_ij, the two delta invariants, weighted Ebar/Mbar and nonzero quotient N(4−3N)/192. CANDIDATE method: group terms by number of paired derivatives in the flat factor; compute the corresponding residue matrix in a chiral orthonormal basis, compress determinant contractions by its row and column sums, and keep the separate finite-lift vs HV MS forest distinction. This supplies one nonzero coefficient for future independent integration, not a physical beta. Do not infer that all of the full E/E graph equals this isolated subblock. Priority unconfirmed.

## Z-053（v0.79）｜最大階 delta 行列式與非對角熱核表示商

KNOWN: maximal-rank determinant identity, connection difference formula, published off-diagonal heat formula (Ferrero–Fröb–Lima 2024), chiral SO(4) representations. PROVED under inherited conventions: reduction of the external two-y-derivative GB Hessian, disappearance of algebraic determinant term, trace-free Hessian selection, explicit polynomial F2 and F2+F4 pole-product quotient. CANDIDATE reusable method: apply maximal-rank delta before expanding inverse metrics, then project non-diagonal heat jets into the output curvature representation; compute only matching irreps. OPEN: E/M and M/M W_bGG, WJG, curved sunsets, ghosts, all HV/BRST forest differences and full UV completion. No new physical constant. Priority unconfirmed.

## Z-054（v0.80）｜Cartan 積與反對稱主符號商

KNOWN: generic-bundle heat coincidence, Lovelock principal antisymmetry, SO(4) irreducible decomposition. PROVED within inherited setup: ordinary mixed-vector external paired log jet belongs to Sym^4_0 V; rank-three double antisymmetry kills it before expanding the other field's metric; internal derivative jet factors J, killing mathcal Q of the weight-eight pole product. CANDIDATE reusable method: identify highest-weight heat jet before computing any higher-rank curvature vertices; apply alternating projectors at the covariance level to eliminate all incompatible components. OPEN: independent HV minimal-subtraction lift/BRST equivalence, inserted-line jets, WJG ordinary E, sunsets, ghosts, physical single logs and all-order UV completion. No new coupling; not a proof of novelty.

## Z-055（v0.81）｜插入線局部熱跡回用與純量束微分選擇律

KNOWN: Feynman parameter shift and scalar Gaussian moments, EH principal symbol, Duhamel trace derivative. PROVED within inherited setup: scalar-scalar insertion's quotient vanishes by covariant jet classification; external ST internal derivative vertex kernel and explicit contraction with ordinary Weyl heat weight; two selected E/E internally differentiated paired pole-products reduced to a previously computed A8'' trace. CANDIDATE reusable method: take the vertex-weighted contraction before computing differentiated inserted coincidence; use momentum moments and parameter derivatives of an existing heat trace. Numerical E/E coefficient conditional on historical A8'' and normalization; no claim of new full two-loop integral or priority. OPEN: E/E external derivative terms, inserted mixed vectors and transitions, actual HV/BRST subtraction and all other two-loop graphs. No new physical parameter.


## Z-056（v0.82）｜反對稱微分熱核與連接差壓縮

KNOWN: connection-difference EH action, Synge coincidence rules, Laplace heat coefficients. PROVED within stated inherited local pole-product setup: ordinary external differentiated covariance polynomial, purely antisymmetric weighted vertex kernel, algebraic part of differentiated insertion. CANDIDATE reusable method: combine all inverse metrics before Wick contraction, reduce the inserted heat jet by derivative-index symmetry, then integrate by parts to isolate the skew first derivative of the off-diagonal coefficient. This eliminates the need for a full symmetric second-derivative A2/A3 computation but leaves the skew derivative and mixed derivative distribution to calculate. Do not promote partial graph numerators to physical beta functions. Academic novelty not established.

## Z-057（v0.83）｜熱跡連接電流變分與混合微分選擇律

KNOWN: Duhamel, Gilkey/Vassilevich A6, integration by parts, RF Bianchi and Spin(4) representations. PROVED with inherited conventions: mixed c/connection derivative extracts the skew off-diagonal heat jet without a full off-diagonal parametrix; the specific T177 integrated residual vanishes; exact polarized density kernel and w contraction complete the specified E/E pole product. CANDIDATE reusable method: obtain selected off-diagonal skew jets by varying integrated heat invariants with respect to a free test connection, then project the resulting first-jet scalars by representation multiplicity. No academic novelty claim. OPEN: other insertion channels, HV/BRST, curved sunsets, ghost sector and physical single logs, full UV completion.

## Z-058｜先收縮頂點再回用熱跡：三種插入通道（v0.84）

**KNOWN**：EH connection-difference／Fierz–Pauli principal form、KK Maxwell kinetic term、Ricci-flat Bianchi、Spin(4) 表示、Duhamel 及 Gaussian moments。

**PROVED（條件式）**：P10-T181–184 在既定局部無質量 pole-product 規約下，普通 E 線加權消去其餘導數分配，將 M/M、E/M、E/relative-trace 的非平凡商方向分別約化為 −3N C_M/32、−3N C_T、−12N C_D/(N+4)。全 scalar 轉換正則合併為 −6N C_D/(N+2)，與 T159 原純跡部分一致。回用 T59、65–66 熱跡，指定雙泡兩個四點拓撲的 T154 lift-prepared 商簡單極點小計為 −2803/[120(4π)^4 ε]，非完整 HV/MS 或物理圈圖。

**CANDIDATE**：將普通線的局部熱核視為頂點加權張量，先用指標數與表示選擇律消除不匹配導數，再辨識加權主符號是否等於已求非最小 Hessian／轉換算子；若相等，整合後的高階雙端熱 jet 可由既有低階雙 resolvent 熱跡取代。這是本專案新增方法組合，首創性未確認。

**OPEN**：所有歷史熱跡獨立重驗、完整 unprojected double-bubble、curved sunset、ghost、HV/BRST forest lift differences、physical single logs、真正三圈與 all-order UV completion。210 項新增精確檢查已實際執行，非完整兩圈積分。不得把指定 lift 小計當作物理 beta function。詳 P10-T181–184。


## Z-059｜FP 主符號左因子化與雙鬼線局部反項（v0.85）

KNOWN：FP determinant、Laplace-type a4、Ricci-flat Bianchi/Bochner、dimensional regularization。PROVED（指定固定背景線性 de Donder、無質量局部規約）：M=m Mhat，提出 m 後基底度規不變；T186 的 H_gh 精確給出雙鬼線子圖的協變二次反項；T187 內部橫向 ST 壓縮 A_gh=L²/12，與 J_prop 縫合為局部無傳播子接觸跡，無質量對數 UV 極點為零。CANDIDATE：先消除非最小主符號再以 a4 二次變分生成完整子圖局部反項，免去直接雙端鬼場熱核計算。首創性未確認。OPEN：其餘模式縫合、兩個鬼–引力子圖、實際 HV/BRST、完整鬼場及夕陽圖。

## Z-060｜逸逝夕陽圖的端點局部化判準（v0.85）

KNOWN：leading pole recursion、BPHZ forest、Schwinger scale sectors。PROVED（條件式）：T188 在明列端點、正則性、IR 與局部縫合前提下，N 因子消去正則角積分的簡單極點，指定 lift 下剩餘為 −Σ_i d_i/(2ε²)，N=−2ε 後只需各順序局部 residue 的第一 N jet。CANDIDATE：用端點局部化避開完整非因子化積分的正則部分。這不是已完成的實際引力夕陽圖證明；需先驗證每個端點及實際 HV lift，有限 GB coupling 限制不可略。159 項精確檢查實際通過（含 T185–187 平坦基準及 T188 elementary benchmark），不代表全曲率積分已核對。


## Z-061｜鬼場五項不變式與純量張量叢的協變提升（v0.86）

KNOWN：T186 FP 熱核生成式、O(D) 張量收縮、純量 Bochner、平行投影。PROVED：T189 任意平坦 h 的五項二次不變式；T190 在 h_ab=f g_ab、h_ai=0、h_ij 任意的 RF 直積純量型子叢上，顯式 Riemann 乘積消失且 Hessian 配對可精確降成純量 Laplacian 多項式。CANDIDATE：先完整平坦收縮，再藉平行子叢和曲率交換子的可消性判準提升到曲率背景。不可對 E、M 或所有張量直接作此替換。首創性未確認。

## Z-062｜完整內部插入的未投影鬼場森林殘數與商核（v0.86）

KNOWN：trace reversal、scalar heat a4、Schwinger Gaussian moments、T50/T186。PROVED：T191–192 完整 internal-only GB 插入的指定 sequential ghost-pair residue 為 −N(N−6)J_C²/[17280(N+2)]，第一 N jet 為 J_C²/5760；Q(J_C²)=0。比 T187 單一 transverse-ST 排除更強，但非整體鬼場，也非未投影零。CANDIDATE：先保留完整 trace-reversal 與縫合殘數，最後才做資訊商，辨識可安全剔除的 lift 子圖。138 項新精確檢查實際通過；歷史測試未重跑；曲率提升是解析論證。OPEN：E/M/transition、另兩個 overlapping ghost–graviton forests、curved sunsets、HV/BRST、物理 single logs、全階；學術首創性未確認。

## Z-063｜鬼場共閉混合向量曲率壓縮與二形式 Hodge 熱跡降階（v0.87）

KNOWN：FP 生成式 T186、Ricci-flat Bianchi/Weitzenböck、Hodge 星號、熱跡循環性、Gaussian moments、van de Ven 未取跡矩陣 a6。PROVED（指定 RF 直積、線性 de Donder、無質量 local residue）：T193–194 在外部共閉向量上 A_gh,M,ij=δij[(L_V+q²)²/12−mathcal M/24]−q_iq_j(L_V+q²)/24，mathcal M=4δCd。GB 插入縫合消除 contact term，d_gh,M=N[B6(C)−C_M]/96；Tr_V(mathcal M exp(−sL_V))=−2∂s Tr_Λ²(C exp(−sL2))。CANDIDATE：先用插入算子的像空間壓縮曲率 Hessian，再用 Hodge 對偶把二微分單插入跡降為矩陣加權的普通熱核。不能對 longitudinal 或其他張量叢直接套用；首創性未確認。

## Z-064｜未取跡二形式 a6 的 Weyl 加權與非零鬼場商殘數（v0.87）

KNOWN：van de Ven (4.12),(5.11),(6.1),(6.3)、T52 矩陣熱核降階、T53/T59 手徵收縮。PROVED（指定規約）：T195–196 零位勢矩陣權重 B6(C;0)=−S/45，位勢差 13S/90+4Z/45，故 B6(C)=11S/90+4Z/45。條件沿用 C_M=48Z/5 時完整 M/M 指定雙鬼線森林 d_gh,M=N(11S/90−428Z/45)/96，Q d=−439N/4320，不為零。T188 尚未驗證之實際端點條件成立時才可讀作 lift-prepared simple pole −439/[4320(4π)^4 ε]。704 新精確檢查已實際通過，非獨立完整曲率迴圈；歷史未全部重跑，學術首創性未確認。OPEN：E/E 與轉換、另兩 ghost–graviton 森林、graviton sunsets、實際 HV/BRST、物理 logs、三圈及全階。

## Z-065｜外部 ST 鬼場反項的內部動量分離與逸逝階次抵消（v0.88）

KNOWN：T185–186、T51–53、RF Bianchi、Schwinger Gaussian moments。PROVED：T197 的完整 q-dependent Hessian A_E(z)−A_E(0)=z(L_E/6+5ℛ/6−𝒟†𝒟/12)+z² I/12。T198 中單插入熱係數 B_E 的兩項係數合併成 N²(N+2)/96，在有限 GB 的第一 N jet 消失。CANDIDATE：依內部動量次數拆分後，用 Gaussian 升階與傳播子恆等式直接排除高階逸逝項。A_E(0) 尚未求得，不得當作完整 E/E 結果；首創性未確認。

## Z-066｜散度夾心的 Maxwell 降階（v0.88）

KNOWN：Lichnerowicz 散度交換、RF Weyl Bianchi、四維 Weyl 平方恆等式、T194–196。PROVED：T199 𝒟ℛ𝒟†=(J_C I−𝓜)/8，讓 E/E 散度項回用向量熱跡及商核。沿用既有 A8''、B6(C)，正內部動量 Hessian 子區塊 Q d'(0)=−14167/4320。389 新檢查實際通過；歷史測試未重跑，實際 T188 端點、HV/BRST、零內部動量與其他森林未完成。CANDIDATE：把對稱張量散度縫合轉為低秩向量 Maxwell 插入；學術優先權未核實。

## Z-067｜零內部動量 E1 平方的矩陣加權 a4 與純散度縫合（v0.89）

KNOWN：T186、T197、T53、矩陣 a4、Duhamel、RF Lichnerowicz/Hodge 交換。PROVED（既定 lift、條件沿用歷史熱係數）：T200–202 將 E1 Hessian 精確分解；L² 與 LH 縫合第一 N jet 消失；D†dδD 的無質量局部對數極點為零（純量 a2=0）；純曲率子塊 Qd′(0)=−17/5。CANDIDATE：以 Gaussian moment 及固定矩陣權重 a4 的變分縮減四階微分插入。不可將 c=2 散度交換恆等式任意微分至其他 c。混合反交換子尚未求值。首創性未確認。

## Z-068｜束相似變換與鬼場連接的對稱／反對稱壓縮（v0.89）

KNOWN：熱跡相似不變、Yang–Mills 曲率平方二次變分、RF Bianchi。PROVED：T203 移除純梯度 ∇h/2，對稱與反對稱連接分離，純散度連接 Hessian 在第一 N jet 消失。完整 E/E 指定雙鬼線森林縮成 −28855/4320 的已計算小計與兩個明列的加權熱係數導數；兩導數 OPEN，不得稱完整 E/E。724 新精確檢查實際通過，歷史測試未重跑。實際夕陽積分、HV/BRST、物理閉合及學術優先權未確認。


## Z-069｜以 Gauss–Bonnet 與連接 Bianchi 變分精確降階鬼場 Hessian（v0.90）

KNOWN：四維 Euler 恆等式、Levi-Civita 正交標架變分、契約 Bianchi、RF Lichnerowicz 交換。PROVED（T204–205，既定 RF 外部 ST、q=0）：旋轉連接 A_rot=−L²/6+LH/3+A_rem，<h,A_rem h>/2=−M1(k+f)−M2。先前消去的兩個四階項不貢獻第一 N jet；剩餘 B=A_mix+A_rem 具有明列的一階二次型，並不依賴非交換算子交換假設。M2 純代數部分 B_alg=U/3，Q W′=−1/3，指定縫合新增 +1/6，E/E 小計 −5627/864，B_diff 未求值。CANDIDATE：用拓撲恆等式消去微分插入的最高階部分，再以低階 heat jets 求殘數；首創性未確認。不可將四維外部幾何恆等式解讀為 D 維 GB 作用量消失。

## Z-070｜二階微分插入的有限徑向 Taylor 熱核接口（v0.90）

KNOWN：標準測地 heat transport、矩陣有序 Duhamel、Synge rule。PROVED：T206 的固定算子 W′ 只需 ∂c b2 的 0–2 次 Taylor jets；公式由 r 到 4 階及 T0 到 2 階精確決定，a6 導數由 j=3 遞迴取得，亦可直接縫合一階二次型。CANDIDATE：先幾何降階再以有限徑向 recurrence 與二次型收縮避免完整高階非對角熱核。885 精確檢查實際通過（非獨立曲率雙迴圈計算）；B_diff 的完整 RF 數值縮約、實際端點、轉換、其他鬼場及引力森林、HV/BRST、物理重整化、學術優先權仍 OPEN。歷史測試未重跑。

## Z-071｜固定二階插入的位勢多項式與 Hessian 二次型縫合（v0.91）

KNOWN：T53、T59、T178、T206、Synge、標準熱核輸運與矩陣加權變分。PROVED（T207，既定背景及歷史規約）：將 T205 的 B_diff 直接寫成一階二次型 K,J，以梯度混合熱核收縮避免顯式形式伴隨算子，W′ 是 c 的二次多項式，非恆定部分為 (−3c²/4+5c/8)S+(−3c²+14c/3)Z。CANDIDATE：以獨立位勢參數分離不同曲率熱核來源、配合不變式基底精確求值；學術首創性未確認。

## Z-072｜徑向常數熱核與協變四階導數的有序交換縮約（v0.91）

KNOWN：Jacobi/Van Vleck、徑向規範、熱核互易、Ricci-flat Bianchi、Weyl Weitzenböck、分部積分。PROVED（T208–209，局部積分幾何）：保留基底指標曲率作用，將 R_(iiab) 的六種排列交換到 ∇_a∇_bΔR，所有交換項可分部積分至 C(∇C)²，再用 T59 的唯一不變式求值。固定 B_diff 全部熱係數 W′(2)=−103S/60−28Z/9；Q W′(2)=29/90；完整指定 E/E 雙鬼線局部森林 Qd′=−28831/4320，I/I+M/M+E/E 小計 −2927/432。420 新精確檢查實際通過，歷史未重跑。CANDIDATE：以高階導數排列交換及低階不變式代替顯式高階曲率 Taylor jets。轉換通道、其他重疊森林、實際 T188 端點與 HV/MS/BRST、完整曲率雙迴圈、全階物理閉合、學術優先權仍 OPEN。

## Z-073｜以協變不變式完備性與有序局部 jets 確定非對角鬼場 Hessian（v0.92）

KNOWN：T185–186 FP 熱核生成式、T189 平坦多項式、RF Bianchi、協變微分交換、形式伴隨。PROVED（T210–211，既定背景）：先固定主符號，再由 Weyl 指標與維度判斷限制低階曲率修正至唯一 T 或 D；以精確 adjoint contraction 確定 E/M 曲率係數 2/3，純量跡係數 A−t/3。保留內層微分指標的曲率作用，並以零完全對稱高階 jet 的有序交換重建。純量通道另有獨立解析連接變分證明。CANDIDATE：以不變式完備性加精確局部見證確定高階非對角反項而非完整非對角熱核。首創性未確認。

## Z-074｜非對角鬼場森林的完整跡反轉與向量／純量熱跡回用（v0.92）

KNOWN：T55–66、T194、T199、T202、Hodge/Lichnerowicz intertwining、Gaussian moment、完整 D 維 trace reversal。PROVED（T212，既定局部 lift，沿用歷史熱係數）：E/M Qd′=−881/2160；E/純量跡 Qd′=7/90（包括原始純跡）。指定雙鬼線森林全 GB 插入第一階商殘數 −1279/180。361 新檢查通過，歷史未重跑；其餘兩個重疊鬼場–引力森林、引力夕陽、實際 T188 端點、HV/MS/BRST、物理重整化與首創性仍 OPEN。不得將單一森林稱為完整鬼場圖。

## Z-075｜對稱插入協方差的鬼場切線等價及外部反鬼場因子（v0.93）

KNOWN：T139、T185–186、局部 BPHZ 森林、循環跡及形式伴隨。PROVED（T213）：兩個重疊鬼場–引力開放子圖的 B^{ij}U_i C_g U_j 與 B^{ij}U_j C_g U_i 由 B 對稱性精確相等；同一標籤交換不變減除下只需一個局部反項，縫合重數二，不能加入同時森林。U 的形式伴隨將外部反鬼場保留為 H(b)=sym∇b−g div b/2。CANDIDATE：利用開放切線等價與反鬼場因子減少非因子化夕陽圖局部反項計算；首創性未確認。

## Z-076｜純曲率純量插入的商核分類與未投影鬼場縫合（v0.93）

KNOWN：T49–55、T192、T194、T202、RF 局部不變式、Gaussian/spherical moments。PROVED（T214–215，既定質量自由 lift）：I/I 插入線性於 J_C，其八導數縫合經 IBP 只能產生 J_C²，Q 為零；以完整跡反轉及未投影鬼場主符號求出每一 mixed cut 的第一 N jet 13J_C²/6912，兩 cut 加 T192 的 I/I ghost pair 得 17J_C²/4320。外部 L 與 dδ 以及係數導數不產生指定 log；只需內動量平方的開放主符號。82 新精確檢查實際通過，歷史未全部重跑；a4 與 T192 沿用，非獨立完整曲率雙迴圈。CANDIDATE：先以局部不變式分類判定商核，再用開放主符號求未投影係數。其餘 V_R 混合 cut、實際端點、HV/MS/BRST、物理閉合及學術優先權 OPEN。

## Z-077｜開放鬼場主符號分類與維數化角矩（v0.94）

KNOWN：T55、T214、正交群球面矩、Weyl 無跡及反對稱。PROVED（T216，既定 RF 及正則 lift）：M/M mixed cut 四階開放主符號唯一為 [A(N)k²+B(N)q²]C_acbd k^c k^d；A=−4N(3N+8)/[(N+4)(N+6)(N+8)]，B=−4(3N²+4N−8)/[(N+4)(N+6)(N+8)]。先分類再用精確角矩決定係數；額外 spectator 只在單一中介鬼指標中出現，按維數計數而非擬合。CANDIDATE：此方法可重用於其他插入通道；首創性未確認。

## Z-078｜內動量分級的商核判定與共變主符號補全（v0.94）

KNOWN：T194–196、四維 Weyl 平方恆等式、RF Bianchi、Gaussian moment、局部熱跡。PROVED（T217，既定質量自由順序 lift）：扣除指定共變補全後，正內動量低階殘項縫合只在 J_C² 方向，Q 為零；B z M/4 縫合得每一 mixed cut 的正內動量 Qd′=7/4320，兩 cut 合計 7/2160。A 的 Laplacian 補全不貢獻第一 N jet。q=0 殘項降至至多三階，仍 OPEN。26 新精確檢查通過，歷史未重跑；B6(C) 沿用，未獨立重算。未求完整 M/M、其他 mixed 通道、T188 實際端點、HV/MS/BRST 或完整物理兩圈；學術優先權 OPEN。

## Z-079｜單鬼場傳播子二階對數投影的雙無跡恆等式（v0.95）

KNOWN：Avramidi–Buckman A.47–A.51（arXiv:1408.2265，PDF 第37頁索引）、標準 heat transport、RF Bianchi、四維 Weyl 平方及 Spin(4) 分解。PROVED（T218，質量自由局部 log、無邊界）：零及一階插入不產生指定 log；純量二階插入的 log 恆為零；向量二階插入的 log kernel 為 T_ij/6，T_ij=Ω_(i|k| Ω_j)k+J_C g_ij I/16，雙無跡。以 H_ur=P_u M_r 寫成 −A_uv B_rs H_ur⊗H_vs/2，T:T=4Z；純手徵背景上消失。CANDIDATE：以 co-graph 的局部 log 投影而非完整 open counterterm 消去大量不影響指定殘數的項。學術首創性未確認。

## Z-080｜以混合手徵不可約表示壓縮開放反項至單係數（v0.95）

KNOWN：形式伴隨、循環熱跡、Spin(4) Clebsch–Gordan、T65/T217。PROVED（T219，指定 RF、規則 lift）：M/M q^0 剩餘三階主符號在實形式伴隨熱跡中消去；內部純量 co-graph log 恆零。剩餘二階係數 B0 的 (2,2) 投影唯一為 kappa T；∇²C 與同手徵 C² 不貢獻，故每一 mixed cut Qd′=kappa/6，兩 cut kappa/3。CANDIDATE：自然多項式 Einstein 延拓上可用單個 S²×S² 見證抽取 kappa（尚未計算 B0）；不把 Einstein 的 co-graph 當作 RF。615 新精確檢查通過，歷史未重跑；kappa、E/E、轉換、實際端點、HV/MS/BRST、完整曲率雙迴圈、物理閉合及首創性均 OPEN。


## Z-081｜開放 FP 鬼場頂點的 Lie 導數分解與有限熱交換子（v0.96）

KNOWN：T55/T213/T216–219、Hodge intertwining、Duhamel expansion、球面 Gaussian moments、熱跡短時間階數。PROVED（T220–221，指定自然輔助延拓）：共閉混合向量 v 上 div Lie_c v=2 div(H(c)v)；開放迴圈分成純量 P_b*G_S P_c/2 與向量 V_b G_V F_c（內部 Gaussian 因子保留）；反鬼場共閉時向量路徑零，Killing 時兩者皆零。乘積球面 Maxwell 譜顯式；局部 open log 可由 n=0..2 純量路徑及 n=0..3 向量路徑的七個普通微分插入熱跡確定。平坦三個主符號見證復現 T216，未求曲率熱係數。CANDIDATE：以有限熱交換子替代非對角乘積熱核及模式三重耦合；首創性未確認。

## Z-082｜Einstein 乘積見證的低階模態差分與 Killing 定值（v0.96）

KNOWN：T65/T219、Spin(4) 投影、球面 Hodge 譜、O(2)×O(2) 不變張量。PROVED（T222，指定自然多項式輔助延拓）：R 的二階係數四基底投影 kappa=c−a+2(d−b)；用五個低階模態差分消去零階 eI 及不需要的係數。Killing 見證原 open 頂點零，扣除 T217 補全得 E_T(2,0)=2/9。其餘四個矩陣元未求值，kappa OPEN；已知鬼場小計 −15341/2160+kappa/3 不變，E/E 與兩轉換尚缺。251 新檢查通過，歷史未全部重跑，累計記錄 25918；曲率熱跡、實際 T188 端點、HV/MS/BRST、完整物理重整化及首創性均 OPEN。


## Z-083｜以球諧有限躍遷與精確譜矩生成開放鬼場熱跡（v0.97）

KNOWN：球面標量/向量譜、Euler–Maclaurin、T220–222 有限熱交換子。PROVED（T223–224，指定自然延拓）：用 z 與 (1−z²)∂z 的有限躍遷，把兩個球面的鬼場頂點矩陣元轉成有理譜矩與標量熱跡導數；E_T(6,0)=38/9，E_L(2,0)=−4/9，E_T(2,2)=11/9，E_X(2,2)=1/3。完整保留混合 Maxwell 非對角矩陣及同 l 的交叉偏振。CANDIDATE：用少量低階外模態的有限躍遷與係數抽取，直接求出不可約局部熱核投影。學術首創性未確認。

## Z-084｜混合手徵殘數的精確譜抵消（v0.97）

PROVED（T225，承接 T218–222 及其規約）：五個殘餘矩陣元代入 κ 得 0；每一 mixed cut 的 M/M q=0 商殘數為零，完整 M/M mixed cut Qd′=7/4320，兩 cut 合計 7/2160。已知 ghost 小計 −15341/2160，仍缺 E/E、兩轉換。精確符號譜和加 7 項最終算術及熱跡斷言，另 408 項浮點有限譜矩陣對照；歷史 25918 未重跑且不混計。未證物理極點、T188 實際端點、HV/MS/BRST、純引力夕陽、全階閉合、學術優先權。

## Z-085｜外部張量插入的完整角矩與正內動量商核（v0.98）

PROVED（T226–227，指定局部 lift）：以完整 FP 頂點、Weyl 對角及非對角對稱張量完備收縮、內部平方角矩遞迴求 A_E(D),B_E(D)。A_E′(4)=1/20，B_E(4)=−1/15；低階正內動量落 ker Q，沿用 T196 得每 cut 正內動量 Qd′=−7/10800，兩 cut 合計 −7/5400，已求 subtotal −25573/3600。CANDIDATE：利用內部角矩乘子與有限 spectator 指標解析延拓，減少維數擬合需求。未證未投影反項全數或物理極點，優先權未查。

## Z-086｜外部張量開放 FP 頂點、七項熱跡與 Killing 見證（v0.98）

PROVED（T228）：將 E/E 開放 cut 精確分成向量 F_c,Q_b 與純量 W_b,W_c 路徑，內動量 Gaussian 一階 N jet 產生 −2/s、−2/s²，合併成 4+3 項普通微分插入熱跡。S²×S² 的 ℛ 平行、三類本徵值 −2/3、1/3、4/3；Killing 模態原 open 為零，扣除主符號後 E^E_T(2,0)=−1/15。沿用 T218–222 的投影，κ_E/6 是每 cut q⁰ 商殘數；四個剩餘曲率譜矩陣元未算，不得把 M/M 的 κ=0 直接套入。504 新精確斷言，包括獨立四維 Gaussian 主符號復現；歷史未重跑，無新浮點比較。CANDIDATE：以分路熱跡與幾何零模測量混合手徵係數。學術優先權未確認，實際端點與 HV/MS/BRST、全階閉合仍 OPEN。

## Z-087｜九偏振共同譜與有理根式的張量球諧有限躍遷（v0.99）

KNOWN：spin-weighted spherical harmonics、Clebsch–Gordan product、T228 FP 頂點及 Weyl 特徵值。PROVED（T229）：S²×S² 上九個外部無跡 tensor spin lines 的 L_E 共同特徵值 λ+μ−8/3，分開排除禁止的低階模態；使用完整 Q,F,W 頂點、CG spin row、磁量子數求和與兩個 gap，避免逐模式直接積分。精確有理根式計算（不使用浮點擬合）；獨立 longitudinal 公式及 Killing 見證支持符號。CANDIDATE：將共同譜與完整頂點組裝延伸至非對角插入，需另證其 proper-time 權重；學術首創性未查。

## Z-088｜均質自旋線算子的多項式階數證明與 E/E 殘數求值（v0.99）

PROVED（T230）：以 SO(3)×SO(3) 平均保留磁殼層 trace，spin line End 為平凡表示；principal symbol 的 SO(2)×SO(2) 不變多項式由兩個切空間平方長度生成。逐階扣除兩個 rough Laplacian 的多項式，證明七個 shell moment 的階數上界 1,2,2,3;0,0,1。以三角節點精確重建、448 個獨立於重建節點的檢查；738 個縱向分量、37 個直接磁求和及 30 個 Killing 殼層比較，另有 Leibniz 檢查。T231 四個缺失矩陣元求值：−989/135、−58/45、−1793/540、331/540，κ_E=−199/180；指定每 cut E/E 商殘數 −1997/10800，兩 cut −1997/5400；鬼場目前小計 −80699/10800。兩轉換、純引力夕陽、T188 實際端點、HV/MS/BRST 及全階閉合仍 OPEN。原創候選是「已證明階數的精確譜矩重建」的特定應用，而非聲稱發明 CG 或均質空間不變算子理論；首創性未核實。歷史未重跑，沿用 T218–228 的投影及延拓，非獨立完整兩圈積分。


## Z-089｜非對角插入的異譜 proper-time 積分與有限雙指標截斷（v1.00）

KNOWN：Schwinger 參數、Beta 積分、Laplace 熱跡階數、T221、T229–230。PROVED（T232–233，指定自然多項式延拓）：完整 EM 與 transported trace ES FP 頂點的正反兩方向，包含 inverse trace reversal。由不同 graviton 譜差 δ 抽取 f(z)=(1−e^(−z))/z；Taylor 與 Beta 積分給係數 (−1)^(m+n)δ^m/(m+n+2)!，只需 2m+n≤3。四條 vector/scalar 路徑的正規化經 12 個獨立 flat Gaussian 檢查重現原 FP 角矩 A′。CANDIDATE：用證明的異譜差及有限雙指標熱跡公式求非對角高圈插入，而不是誤用共同譜。學術首創性未確認。

## Z-090｜混合 cut 轉換的精確球諧重建與指定鬼場局部森林閉合（v1.00）

PROVED（T234，在繼承的 T218–222 投影、regular lift 下）：精確 spin CG shell polynomial、有限異譜熱跡；κ_EM=83/180，κ_ES=59/45；每 mixed cut 完整 EM=211/2700，ES=173/800。三個指定 ghost sequential local forest 合計 Qd′=−413/60。6763 明列新增精確比較（10 角矩、12 Gaussian、1024 held-out、4992 longitudinal、720 Killing、5 算術）；歷史未重跑，舊 B6 及 T218–222 未獨立重證。CANDIDATE：在異譜、非對角插入的情況以有限球諧譜矩重建局部混合手徵係數。T188 實際端點、HV/MS/BRST、完整物理雙迴圈、未投影反項、純引力夕陽、全階閉合與首創性仍 OPEN。


## Z-091｜分割邊熱核 Fourier 降冪與三角 UV 端點（v1.01）

KNOWN：Schwinger/Symanzik、RNC 熱核、Taylor 局部減除。PROVED（T235–236，有限局部 jet）：測地線距離修正至少二次於端點差，Fourier Gaussian 微分抵消負個別時間冪；四邊 U=ab+(a+b)(c+d)，分割比 Beta 積分後只剩三個 UV 角點，角點冪次 Taylor 項完整保留。總時間與慢邊時間的 log 係數相等，閉合 N 因子保留；959 精確檢查包含 885 個兩座標 monomial 比較。CANDIDATE：特定 GB 鬼場及引力圖的有限 jet 端點接口。歷史開放 tensor lift 與端點 lift 的逐項同一性尚未獨立核查；不等於 HV/MS/BRST 或完整雙圈積分，首創性未確認。

## Z-092｜端點相容 lift 的局部極點與三個純引力開放核（v1.01）

PROVED（T236–237，指定局部規約）：fast/slow Taylor 的結構性 sewing、徑向 1/(2ε) 與端點 1/ε；沿用 T234 r=−413/60 預測 bare +413/60、lift CT +413/30、prepared −413/60（共通 (4π)^−4/ε），非新的獨立曲率求值。純引力 V_bVG³、VVJG² 三種獨立 open kernels 及總 cut 權重 −1/2,−1/4,−1/2，未求值。OPEN：全部舊開放反項的端點 lift 對照、實際 HV/MS 有限差額、BRST、完整物理積分與全階閉合。KNOWN：森林公式；CANDIDATE：此特定背景曲率局部端點與開放核組合，首創性未核實。


## Z-093｜純跡 Lovelock 三點頂點的 Laplace 交換子化與開放反項消去（v1.02）

KNOWN：T145–147、T218、純量乘積律、循環跡、Laplace 熱核。PROVED（T238–239，三條引力線全部投影至 D 維純跡；指定 regular local lift）：V(u)=e({L,M_u}+M_Lu)，V_b(u)=g_b(2{L,M_Lu}−[L,[L,M_u]]−M_L²u)+p_b M_J_Cu。先消去傳播子，再以 T218 純量 order≤2 單線 log=0；B_EE(0)=9L²/64，B_BE′(0)=3L³/64−3{L,M_J_C}/64。CANDIDATE：將 co-graph 的零殘數判準提前應用於 open 反項本身，避免高階曲率熱核展開。非完整張量反項；首創性未查。

## Z-094｜非恆定曲率純量插入的動量見證與全純跡三 cut 閉合（v1.02）

PROVED（T239–240）：保留插入 f 的外動量，兩種獨立 log 計算給 2u²+2v²−u·v；由權重及自然性補全為 (5/2){L,M_f}−M_Lf/2，唯一可能 RF 外曲率補項 Rf 在 RF 為零。B_JG′(0)=−9/512[(5/2){L,M_J_C}−M_LJ_C/2]。全純跡 BE、EE、JG 三切法的第一 N jet 未投影均為零；EE 用 cyclic contact，BE/JG 用 T218。159 新精確檢查，舊測試未重跑；未獨立重證 T218。不能推及混合跡/無跡線或完整夕陽。歷史 ghost −413/60 不變；全張量 open kernels、實際 lift 匹配、HV/MS/BRST、全物理積分、全階閉合和首創性 OPEN。


## Z-095｜純跡內線的 EH–EH 反項：純量行列式 Hessian 與接觸項（v1.03）

KNOWN：EH conformal metric variation、Laplace-type a4、determinant Hessian、T146/T218。PROVED（T241，指定 RF product regular lift）：兩純跡內線與無跡開放腿的 leading vertex V_h=∇(h∇)−div div h = δ(−Δ−R)；A4=F_GB/180+Ric²/60+27R²/40。開放 log 等於 a4 Hessian 加單線 contact J_C tr_I(hk+kh)/360。不能在 D 延拓前丟掉 GB Hessian 或 M contact。CANDIDATE：藉 scalar determinant Hessian 生成指定引力開放核，首創性未確認。非全部 D jet 或物理反項。

## Z-096｜兩純跡內線的三種張量插入縫合（v1.03）

PROVED（T242–243，在既有熱係數及局部 lift 規約下）：E/E、M/M、E↔M 開放塊由 T241 直接限制；用 intertwining、T199 Maxwell 降階、T212 縱向消去，求得未加權 Qd′=−317/57600、−151/172800、−47/28800。合計 −173/21600，T237 EE cut −1/4 權重後 +173/86400。121 項精確檢查已執行，歷史未重跑；B6,A8'',CM,CT 及 T146/T218 未獨立重算。M 接觸項僅證商核，不報未投影係數。純量/跡轉換、BE/JG cuts、其他內線偏振、HV/MS/BRST、完整物理積分、全階閉合及首創性 OPEN。CANDIDATE：結合 determinant Hessian 與向量 Maxwell 降階，避免全張量熱核展開。


## Z-097｜完整跡反轉的混合行列式 Hessian 與純量轉換（v1.04）

KNOWN：跡反轉、純量 Laplace a4、行列式變分、T218/T241。PROVED（T244–245，指定 RF product regular lift）：P_D^{-1}g_I=(−Ng_E+4g_I)/(N+4)−2N g_D/[(N+2)(N+4)]，必須同時保留 ST 與原純跡。混合純量 potential 變分給 −7𝒫/6，純跡頂點部分 B_tr,E=7L_S𝒫/64。普通雙散度在縫合時消去；只剩 GB Hessian −NB0 D_op/1440，兩方向閉合 Qd′=7/10800。96 新精確檢查（含完整 trace reversal 與獨立 Gaussian），首次 spectator 維度測試失敗後以正確 D 依賴修正重跑；C_D/T218/T241 未獨立重算。CANDIDATE：將 transported trace 拆解並以 potential 變分生成其 open kernel，首創性未確認。

## Z-098｜單次質量型曲率插入的普遍商核判準（v1.04）

PROVED（T245–246，指定 integrated local regular lift）：V_I=J_C times curvature-independent tensor matrix；先以任意權重四純量 f 取代 J_C，單次插入的八導數局部反項線性於 f。IBP 後為 ∫ f F4，RF parity-even 自然純量 F4 只能是 J_C 的倍數，故取 f=J_C 後 Q=0。可用於 VVJG² 的 EE/JG cuts，須保持 covariant regular polarizations、locality、無 inverse curvature 或 nonlocal projector；不適用於一般 GB cubic 或 derivative Weyl insertion，非未投影/非局部物理反項消失。選定兩純跡普通內線的整個 EE cut 五種插入合計未加權 −53/7200，乘 −1/4 得 +53/28800，取代 T243 舊小計 +173/86400。其餘 BE/JG derivative cuts、普通內線偏振、lift/HV/MS/BRST、物理積分、全階閉合與首創性 OPEN。CANDIDATE：在計算前利用純量因子、線性及自然不變式權重判定商核，非聲稱標準 IBP/不變式分類本身原創。


## Z-099｜移動跡方向的 GB 兩純跡 cubic 約化（v1.05）

KNOWN：Lovelock Weyl Ward 及線性 split 的移動跡方向。PROVED（T247）：完整 RF cubic 由 density variation D_h、H:h 與 N(4Ch−2(D−3)δG_Einstein) 梯度項構成，至多二階 scalar operator。60 項獨立平坦曲率 cubic exact tests；純跡與 homogeneity 一致。CANDIDATE：此特定開放核算子接口的應用，非聲稱基本 Ward 恆等式原創。

## Z-100｜混合 metric/potential 行列式變分與 BE 商核消去（v1.05）

PROVED（T248–249，依既有 local lift/T218/T199/T212/T241）：E outer 的 GB N-jet 等於 δ_kP+M_f，k=4ℛh+2δG_Einstein，f=8D_op h−(5/2)L_S𝒫h；混合 metric/potential heat Hessian，gauge/contact/longitudinal scalar sewing 全消去。M/內部相對跡 regular closed 顯式 N 項 O(N²)，H:h 獨立 scalar J_C 因子由 IBP 得 J_C² 商核；指定兩純跡普通內線 BE 全 outer Qd′=0。未投影內部 H:h 係數未算；EE +53/28800、ghost −413/60 不變。143 新精確檢查，曲率證明依既有定理，歷史未重跑。JG derivative、其餘內線偏振、lift/HV/MS/BRST、物理積分、全階及首創性 OPEN。


## Z-101｜純量外線的權重六開放算子主符號排除（v1.06）

PROVED（T250–251，在既有 regular local RF product lift）：JG 的 GB Hessian 平坦零，weight-six scalar operator 不含 order-six/five，order-four Weyl principal symbol 因 trace/antisymmetry 為零，real symmetric sewing 消去 order-three，故至多二階。T218 external derivative log 為零，internal derivative log=−J_C g_I/360；weight-four scalar coefficient 只可為 b(N)J_C，完整 ordinary-trace JG 的 Qd′=0，包括 derivative 插入與全部正反方向。未投影 b(0) 未求。CANDIDATE：以局部微分主符號和 scalar heat selection 一次排除多種內線偏振，首創性未確認。

## Z-102｜BE 平坦主符號扣除與純跡外線商核（v1.06）

PROVED（T252，完整 O(D)-equivariant 內線收縮）：flat α(N)U³，GB 四維拓撲性及 regularity 給 α(0)=0；contact 的 first N jet 無 log，剩餘 weight-six curvature operator 由 T250–251 得 Qd′=0。不可外推至任意 product-anisotropic BE 內線限制，亦不能消去 ST outer。1,420 新精確檢查；未重算 T218/歷史測試，未算完整 tensor kernels。EE;tr,tr +53/28800、ghost −413/60 不變；交疊已完成零區塊不可重複計入。HV/MS/BRST、full physical integrals、all-order 及首創性 OPEN。


## Z-103｜平行純量束先取纖維跡與 BE 接觸矩消去（v1.07）

PROVED（T253–254，在既有 RF product regular local lift）：P_s=I_sym,I+g_E⊗g_E/4，完整跡反轉及 scalar Laplacian 保持此束。先對 P_D^{-1}P_s B P_s 取 fiber trace，JG flat-zero 後 T250–251 直接適用。BE 完整 O(D) inner contraction 的五種 flat quadratic tensor invariants 壓縮成 U(c0 x²+c1 xz+c2 z²)，c0(0)=0。三個 contact heat weights N,−N²/2,(N/2)²(1+N/2)；first jet 全消去。兩 ordinary G co-graphs 的完整 scalar bundle Qd′=0，包括內部無跡與相對跡混合；不可外推任意 anisotropic BE inner restriction 或未投影反項。CANDIDATE：在計算 tensor open kernels 前以 parallel bundle trace + dimension contact moment 選擇消去，首創性未確認。

## Z-104｜JG 混合向量外線兩係數投影接口（v1.07）

PROVED（T255，條件式於 T194/T196/T217–219 regular local lift）：normalized M outer 先取 internal trace，四階 Weyl symbol [A(N)k²+B(N)z]K，A=O(N)。positive-z 部分 unweighted Qd′=7B(0)/180；q^0 residual 經 sym adjoint 與 T/6 projection 給 2κ/3；T237 −1/2 權重後 −7B(0)/360−κ/3。B(0)、κ 未求，不能視為完整 M 通道。205 新 exact checks（186 scalar covariance、16 contact/limit、3 arithmetic），歷史未重跑，未重算 T218/T219/B6。EE;tr,tr +53/28800、ghost −413/60 不變；BE/JG E、BE M、EE 其餘 inner polarizations、HV/MS/BRST、full physical integrals、all-order 和首創性 OPEN。CANDIDATE：將鬼場的 vector heat selection 移植到 ordinary mixed graviton co-graph。


## Z-105｜完整 EH–GB 偏振收縮的有限維度多項式證書（v1.08）

PROVED（T256，T55/T139/T255 規約）：raw symmetric basis 保留完整跡反轉、GB E/M 與 E/I 正反轉換、normalized mixed outer 與 J 的兩個 1/2。Feynman shift 將線性 Weyl 主符號 log 化為無 D-dependent angular denominator 的 Wick/Beta moments。三個 covariance 的 trace-reversal choices u、至多三個 Wick pairs r，free dimension loops ≤3+u+r；乘 (D−2)^3 後次數≤6+r≤9，十個正整數維度的 exact coefficients 即構成唯一多項式證書。KNOWN：Feynman/Gaussian/插值與 tensor completeness；CANDIDATE：此有限維度證書及應用，首創性未確認。

## Z-106｜JG 混合向量正內部動量殘數消失（v1.08）

PROVED（T257，條件式於 T255 的正則 lift 與選擇規則）：p=e0+e4、K11=1、outer i=4 與 i=5 的 difference 抽取 B(0)。Feynman difference ×(D−2)^3=−(D−4)(D−2)^2(7D²−46D+92)/480；formal D=4 1708 monomial checks 證明與 angular extraction 一致。B(0)=0，JG M positive-z Qd′=0，weighted full M=−κ/3；κ 仍 OPEN，不能從 flat principal result 推論其為零。1745 supplemental exact checks + 5 distinct trace normalization checks；10 正整數維度的 20 次偏振計算；歷史未重跑。長批次 D16 未完成，無 D16 聲稱。ghost −413/60、EE;tr,tr +53/28800 不變；完整曲率核、physical lift/HV/MS/BRST、全階及首創性 OPEN。


## Z-107｜JG 零外部內動量主符號與正規化補全（v1.09）

PROVED（T258–259，依 T255–257、T219/T222 regular local lift）：p=e0、固定 normalized mixed outer、10 正整數維度精確偏振，(D−2)^3 F_aux degree≤9，F_aux=−(D^4−55D^3+546D²−1484D+1224)/[960(D−2)]；新 1708 monomial comparisons at formal D=4，A′(0)=−19/48。4 held-out evaluations。S²×S² 的 principal completion F5(K_A)=−19/18，故 κ=F5(S_raw)+19/18；EH constant-vector cubic 有非零見證，不能沿用 FP Killing-zero。五個 raw curved modes 未求，κ 尚未完成。CANDIDATE：以固定標籤維度證書及混合手徵模式差分確定曲率核的正確補全，首創性未確認。

## Z-108｜三傳播子非交換雙差分熱跡有限公式（v1.09）

PROVED（T260，局部 UV 條件與 T55/T139/T255 規約下）：完整 W covariances、B=WV4、X=WV_c、Y=WV_b，保留兩個 spectral differences；simplex weight (−1)^(m+n)/[m!n!(m+1)(m+n+2)]；Gaussian degree 2r、external differential order≤6−2r+m+n，總 s-power≥−3+(m+n)/2，故僅 m+n≤4 的 15 pairs 可能有 log。這是曲率 S_raw 的明確有限公式，不是實際曲率數值。2399 exact checks、14 full polarization calculations；歷史未重跑。JG M weighted=−κ/3 仍 OPEN；ghost −413/60、EE;tr,tr +53/28800 不變。BE/JG E、BE M、EE 其餘內線偏振、physical lift/HV/MS/BRST、全階與學術首創性 OPEN。KNOWN：Duhamel、simplex beta moment、heat trace order bounds；CANDIDATE：此完整 EH/GB 非交換三傳播子應用。

## Z-109｜固定內部標籤的最高 Gaussian 動量階精確分離（v1.10）

PROVED（T261，指定 EH cubic／JG insertion）：兩內部導數的 normalized mixed–E–mixed 頂點為 1/2(ℓ²δ_ij−ℓ_iℓ_j)E(c,v)。r=3 唯一插入 EE，fixed-label Gaussian factor →+1；r=2 指定 MM 插入/E 中介與兩純內部二導數頂點 factor →−1/8（另乘 J_prop 1/2）。不能把 N→0 誤作 ℓ=0。1152 direct flat entries and independent Gaussian checks. CANDIDATE: partition by internal Gaussian degree then use reduced spectral maps, priority unverified.

## Z-110｜JG 五模態的實際最高內動量譜和（v1.10）

PROVED（T262，繼承 T259 自然延拓及局部 lift）：r=3 完整 raw 五模態 (113,41,113,77,0)/360，F5=0；r=2 指定 MM/E 子塊 raw (−362,−18,−292,−263,8)/4320，F5=1/64；包含完整 Maxwell exact-factor off-diagonal，3373 direct d contraction checks。κ=617/576+F5(S_rest)，仍 OPEN；19/18 補全不可重複計入。總 5385 明列新 exact checks，歷史未重跑。其餘 r=2 及 r=1,0 尚未求值；非完整 κ 或物理極點。ghost −413/60、EE;tr,tr +53/28800 不變；BE/JG E、BE M、EE 其餘、HV/MS/BRST、全階與首創性 OPEN。

## Z-111｜純量型完整張量叢的固定標籤 Gaussian 反轉縮併（v1.11）

PROVED（T263，繼承 T259–262 的 local lift 規約）：raw mixed–mixed–scalar cubic 對 g_E/2 為 −3P_ij/2，對內部 S 為 −P_ij trS+ℓ²Sij−ℓi(Sℓ)j−ℓj(Sℓ)i+δijℓᵀSℓ。包含完整 W 的 C(N)=9/4+3(N−2)/2−(N+1)²/(N+2)，marked Gaussian 與兩 mixed normalization/J 因子給 g(0)=5/64。8224 direct flat entries、66 covariance checks。CANDIDATE：完整跡叢與固定標籤先縮併再做譜和的應用；首創性未確認。

## Z-112｜完整 MM 四次內動量的跨偏振投影抵消（v1.11）

PROVED（T264，條件同 T262）：MM/s raw (50,−6,28,23,4)/864，F5=−1/64，與歷史 MM/E 的 +1/64 精確抵消；內部反射奇偶性保證兩純內部二導數頂點的 MM r=2 中介僅 E⊕scalar。全 r=3 及指定 MM r=2 的 F5 均為零，但不是未投影 counterterm 為零。κ=19/18+F5(S_remaining) 仍 OPEN；保留 E/E、E/M、E/I r=2 及 r=1,0，19/18 只計一次。本輪 8663 明列精確檢查；歷史未重跑、T262 舊結果沿用。ghost −413/60、EE;tr,tr +53/28800 不變；physical lift/HV/MS/BRST、全階與首創性 OPEN。

## Z-113｜E/I 轉換的完整跡反轉與固定標籤縮併（v1.12）

PROVED（T265，繼承 T55/T259–264）：r=2 E/I 的普通中介必為 M；Wg_I=(−Ng_E+2g_I)/(N+2)，兩內部導數 raw vertex 對 Wg_I 的係數為 (N+4)/(N+2)；完整 normalized Gaussian prefactor g_EI(N)=(N+4)(N−1)/8，g_EI(0)=−1/2。720 原頂點檢查及兩項代數檢查，首次少算內部純跡的一項已修正。CANDIDATE：在非對角插入前先完成整個跡反轉，首創性未確認。

## Z-114｜不同張量叢的雙譜差熱跡與 E/I 實際求值（v1.12）

PROVED（T266，既定 natural Einstein witness / local lift 下）：雙獨立 simplex 變量權重 (−1)^(m+n)/(m+n+2)!，δ_S=8/3，兩方向均包含，raw 五模態 (31,−5,3,−9,12)/540，F5=−1/60。κ=187/180+F5(S_rest)，加權 JG M=−187/540−F5(S_rest)/3；補全只計一次。1141 明列新精確檢查（含 400 held-out），歷史未重跑；r=2 EE/EM、r=1,0 仍 OPEN。既有自然延拓、球面熱核和 spin-CG 為依賴，非完整物理極點。KNOWN：Gaussian 矩、simplex beta integral、譜熱跡。CANDIDATE：指定 JG 非對角應用；首創性未確認。ghost −413/60、EE;tr,tr +53/28800 不變。HV/MS/BRST、全階仍 OPEN。

## Z-115｜KK block split 與外部 EH 三點頂點（v1.13）

PROVED（T267–268，指定 T259 natural witness）：γ=g+h−AAᵀ，EH cubic = 2 δ_h(√g G^{ab}) c_a v_b/√g + h^{ab}(dc)_{ad}(dv)_b{}^d。X=S²×S² 上背景 Ricci-density 的 h,c,v 三次係數恰好消去；正確保留 L_E+8/3。EE ordinary M r=2 的 V2×V0 雙向 raw (857,1397,305,935,−150)/720，F5=−7/48。**EE ordinary even 的 1+1 仍 OPEN**。KNOWN：KK 零模態分解；CANDIDATE：此特定 EH 譜核約化及應用，首創性未確認。

## Z-116｜非對角 EM 的固定標籤縱向消去及完整 r=2 譜和（v1.13）

PROVED（T269–270，繼承 local lift/T259）：P_ij ℓ_k 選出 triple mixed vertex 的 ℓ_k δ_ij 結構，B(c,u)=d(c·u)−∇_u c−2c div u+∇_c u；ordinary even intermediate 在 M endpoint 的二內部導數頂點對插入 ℓ_k 橫向，故完全消去。EM raw (418,226,444,303,99)/2160，F5=−1/80；已求 r=2 小計−7/40，κ=317/360+F5(S_rest)，weighted JG M=−317/1080−F5(S_rest)/3，S_rest 含 EE even 1+1 及 r=1,0。1540 明列精確檢查，歷史未重跑。ghost −413/60、EE;tr,tr +53/28800 不變。physical lift/HV/MS/BRST、全階及首創性 OPEN。

## Z-117｜單內部微分偶張量中介的完整跡反轉降階（v1.14）

PROVED within T259 natural derivative extension (T271): B_ab as in正文，tr B=2U，內部 S 頂點 ℓ_i tr S U+(Sℓ)_i V；完整 scalar-type W contraction = −ℓ_i² U_bU_c+[ℓ²/2+(1/2−1/(N+2))ℓ_i²]V_bV_c。marked Gaussian 在 N→0 只剩 −U_bU_c/2；E tracefree 反號相對。192 direct flat comparisons, 150 independent W matrices, 18 Gaussian sums, 2 symbolic and 2 rank checks. CANDIDATE: this reduction for the specified EH/GB loop, priority unverified; standard Gaussian and trace reversal are KNOWN.

## Z-118｜EE 偶中介實際譜和及四次內動量微分插入閉合（v1.14）

CONDITIONAL on T219/T259 natural witness, T262 heat and spin-CG rules (T272): E-even F5=−3/40，scalar-type F5=+1/24，合計−1/30。全部 r=2 derivative insertion F5=−5/24，r=3=0；κ=61/72+F5(S_{r=1,0})，JG M weighted=−61/216−F5(S_{r=1,0})/3。補全只計一次，質量插入沿用 T246 商核而非未投影零。1170 明列新 exact checks（含 800 held-out shells），歷史未重跑；r=1,0 仍 OPEN，無完整 κ 或物理極點。ghost −413/60、EE;tr,tr +53/28800 不變；其餘 BE/JG/EE、physical lift/HV/MS/BRST、全階與首創性 OPEN。

## Z-119｜固定內部標籤的單微分三混合頂點消去（v1.15）

PROVED under T259/T273 regular natural lift: r=1 EE 的兩個零內部導數頂點選 δ_ij，剩餘 Gaussian N/(2s)，故 fixed-label 第一 jet 為零。r=1 EM ordinary M：j=i 時同標籤 k=i 的六個外部 invariant 係數全部為零；k≠i 由 T269 的 B_flat 決定，Σℓ_k V=(ℓ²−ℓ_i²)B_flat，N=0 Wick = −1/2。不得把固定標籤 ℓ_i² 一併刪除。CANDIDATE: specific use of the marked-label elimination, priority unverified; Wick/metric-invariant tools KNOWN.

## Z-120｜r=1 EM ordinary M 精確球面譜和（v1.15）

CONDITIONAL on T219/T259/T267/T262 (T274): differential order ≤4+n，degree ≤floor((4+n)/2)，−1/4 prefactor，heat coefficient [s^(−2−m−n)]。raw (−5/72,277/540,−221/432,59/1440,19/864)，F5=−17/120。κ=127/180+F5(S_rest)，weighted JG M=−127/540−F5(S_rest)/3。1021 actual exact assertions incl. 400 held-out. EM even, MM/EI r=1 and r=0 remain OPEN. No full physical pole, historical all-test rerun or priority claim. Ghost −413/60 and EE;tr,tr +53/28800 unchanged. HV/MS/BRST/full physical and all-order closure OPEN.

## Z-121｜三混合向量固定標籤 Gram 降階（v1.16）

PROVED within T259 natural derivative extension (T275): V1=ℓ_i δ_jk A+ℓ_j δ_ik B+ℓ_k δ_ij C，A+B+C=0，Gaussian Gram = [(N−1)I+11ᵀ]/(2s)。在零和空間保留 (N−1)/(2s)，三向量映射獨立縫合，非 Weyl 加權正定性聲明。固定標籤不得先設 ℓ=0。KNOWN：Wick contraction；CANDIDATE：此指定 EH/GB 核降階，優先權未確認。

## Z-122｜r=1 MM ordinary M/E 譜和與 simplex 基準稽核（v1.16）

CONDITIONAL on T219/T259/T262/T267 (T276)：M-base 插入線為兩段、普通線一段，權重 (−1)^n/(n+2)!；E-base 普通線為基準時權重 (−1)^n/[n!(n+2)]。最終 M F5=11/720，E F5=−1/360，合計1/80；κ=517/720+F5(S_rest)，weighted JG M=−517/2160−F5(S_rest)/3。1680 明列成功檢查，含600 held-out及624獨立Maxwell項。初版 Gram 對角和 M-base 權重已修正，未計失敗檢查。MM scalar、EM even、EI r=1及r=0仍 OPEN；ghost −413/60、EE;tr,tr +53/28800不變。歷史未重跑，物理 lift/HV/MS/BRST、全階及首創性 OPEN。


## Z-123｜完整純量型跡反轉與 EH 二階映射（v1.17）

PROVED within T259 natural derivative extension (T277)：r=1 MM scalar-type 的 V2×V0 全 W 縮併在 N=0 給 C0=−E0/2+2T0−U0/2，固定標籤 Gaussian→−1/2，整體 −1/16 每個交叉方向。六個一階導數乘積不變式完整決定 C0，分部積分後的 C(c,f) 有兩個精確等價式；完整梯度項也交叉檢查。KNOWN：Wick、W trace reversal、分部積分；CANDIDATE：指定 EH/GB 核之縮約，首創性未確認。

## Z-124｜r=1 MM 完整譜和（v1.17）

CONDITIONAL on T219/T259/T262 (T278)：scalar-base simplex weight (−1)^n/[n!(n+2)]，raw (1095,3683,211,1335,−256)/2160，F5=71/720；r=1 MM 全部 derivative insertion F5=1/9。κ=49/60+F5(S_rest)，weighted JG M=−49/180−F5(S_rest)/3；1353 新精確檢查，含 768 兩種映射振幅比對、100 held-out shells。EM even、EI r=1、r=0 仍 OPEN；ghost −413/60、EE;tr,tr +53/28800 不變。歷史未重跑，物理 lift/HV/MS/BRST、全階及首創性 OPEN。


## Z-125｜E/I 轉換低階純量端的完整跡反轉（v1.18）

PROVED within T259 derivative extension (T279)：Wg_I 的零內部導數頂點為 (−2N E0+2N T0+2U0)/(N+2)，極限 U0；二內部導數端為 2P_ij(c·v)。U(c,f)=−f div dc−∇f·∇c−(Δf)c+div(c⊗df)。標記 Wick 與完整正規化給 −1/4，雙向一次計入。256 項直接局部頂點及分部積分比較通過。KNOWN：分部積分、Wick；CANDIDATE：此指定核之應用，首創性未確認。

## Z-126｜r=1 EI 普通混合向量譜和（v1.18）

CONDITIONAL on T219/T259/T262/T267 (T280)：兩時間比例與完整交叉頂點權重，raw (143/270,56/27,31/180,109/360,77/360)，F5=77/360；κ=371/360+F5(S_rest)，weighted JG M=−371/1080−F5(S_rest)/3。680 新精確檢查（400 held-out shells）；歷史未重跑。r=1 EM/EI even、r=0 MM/EI 仍 OPEN；ghost −413/60、EE;tr,tr +53/28800 不變。未證完整物理 lift/HV/MS/BRST、全階或首創性。


## Z-127｜零內動量完整 scalar-type W 雙線性（v1.19）

PROVED within T259/T277 (T281)：完整跡反轉先作有限 N marked-label sum，再延拓 N=0。其配對為 −E_bE_c+(T_b−E_b)U_c+U_b(T_c−E_c)，U_bU_c 係數恰消失，不能以 tracefree projector 代替 W。I2−I6 由 product rule 化為 J,Q4,Q5,Q6，E=Q4/2−Q5+Q6/2、T−E=J/2、U=−J+Q5−Q6。127 W、864 local/IBP 斷言通過。KNOWN：Wick、W、IBP；CANDIDATE：指定核的約化應用，首創性未確認。

## Z-128｜r=0 三種曲率譜和與完整 derivative 分級關閉（v1.19）

CONDITIONAL on T219/T246/T259/T262/T267/T279 (T282)：MM ordinary E/s 各 −2/9，EI ordinary M −4/9，F5(r=0)=−8/9。保留兩種 simplex 權重與正確 V0 V0 normalizations，heat coefficient [s^(−3−n−m)]。κ=17/120+F5(S_rest)，weighted JG M=−17/360−F5(S_rest)/3；S_rest 僅 r=1 EM/EI even。1923 checks（900 held-out、1 count、1022 audit），未重跑歷史測試。ghost −413/60、EE;tr,tr +53/28800 不變。未證物理 lift/HV/MS/BRST、全階及首創性。


## Z-129｜偶反射交叉端點的完整 W 與 KK 伴隨映射（v1.20）

PROVED within T259/T267/T271/T277 (T283–284)：外部跡 e、內部跡 t、標記矩陣 u 與 E-side U,V 配對，N→0 後除去 Wick 1/2 為 −Ue+V(t−e)。EI 用 e=3X/2、t−e=Y/2；EM 用 e=E0、t−e=D0。普通無跡張量由 KK cubic 的伴隨映射生成，第一項必須使用普通 shell j。600 raw EH、120 W 及 24 algebra 精確檢查。KNOWN：伴隨、完整跡反轉、分部積分、Wick；CANDIDATE：指定核的縮約應用，學術首創性未確認。

## Z-130｜JG 混合向量完整譜和抵消（v1.20）

CONDITIONAL on T219/T246/T255/T259/T262/T267 (T284)：r=1 EI even E/s=13/360,−1/24，合計 −1/180；EM even E/s=−17/144,−13/720，合計 −49/360。1600 held-out exact shells，744 audit；全部剩餘 derivative channel 相加給 κ=17/120−1/180−49/360=0，weighted JG M=0。只在既定局部 lift 與自然延拓下成立；非未投影物理發散消失。JG E、BE M/E、EE 其餘內線、physical lift/HV/MS/BRST、全階、首創性 OPEN。ghost −413/60、EE;tr,tr +53/28800 不變。歷史未重跑。


## Z-131｜外部無跡主符號的 Schouten 降維（v1.21）

PROVED within T256/T285–286: q²k² 線性 Weyl 的宇稱偶雙線性由 I1,I2,I3 張成，四維 I1=2I2+4I3；解析 3+1 分解證明。十維度精確多項式證書分別實算 z² 與兩個混合見證，a=b=19/48,c=0。KNOWN：三維曲率分解、Wick、維度多項式；CANDIDATE：本指定開放核的組合應用，首創性未確認。

## Z-132｜正內部動量主符號形成逆傳播子接觸項（v1.21）

CONDITIONAL on regular local lift (T286): K_pr=(19/96)z{U_E,R}，循環局部殘數跡給 (19/48)z Tr R，無質量對數殘數為零，不需資訊商。不能刪除剩餘 z 低階曲率算子（外部階數≤1）或 q=0 first jet。2169 新精確審核、30 main +10 held-out full contractions；歷史未重跑。JG E 尚 OPEN，BE M/E、EE 其餘、physical HV/MS/BRST、全階與首創性 OPEN；ghost −413/60、EE;tr,tr +53/28800 不變。


## Z-133｜一階 skew 連接電流的手徵選擇消去（v1.22）

PROVED under T58/T59/T178/T286 regular local conditions (T287)：外線 E 的正 z 剩餘自伴一階算子 K∇+div K/2，K 的 ∇C 表示唯一落於相反手徵 skew 因子。a6 連接變分在 pure chiral witness 只作用於原手徵；混合標量由 T59 排除，故 ∫tr(K V)=0。不是原開放 K=0。KNOWN：SU(2) tensor product、連接變分；CANDIDATE：指定 JG E 應用，首創性未確認。

## Z-134｜零階矩陣熱跡的兩方向抽取（v1.22）

CONDITIONAL on T53/T163/T237/T286–287 (T288)：H=aW I+bU0+cM，a4=U/3+4M+16W I/45；Q traces 為 0,−1/3,4，JG 權重與 z first jet 給 b/12−c。b,c 仍 OPEN，不能以平坦主符號或單一 Einstein witness 猜測；c mixed witness 不受 scalar Ricci 污染，b 則需獨立 Ricci subtraction 或 RF jets。755 exact checks；歷史未重跑。其餘物理積分及首創性未證。


## Z-135｜零內動量角積分一階維度 jet 的四方向抽取（v1.23）

PROVED under T256/T285 angular local lift (T289)：J1=x²<h,Rh>, J2=x tr(Kh²), J3=(k h k)tr(Kh), J4=(hk)K(hk) 以 3+1 分解形成四維獨立基。角分母乘 (D−2)^3∏_{j=0}^4(D+2j) 後 degree≤11，直接精確重建再求 D=4 derivative 得 −29/240,−17/60,−31/120,−1/24。獨立 Feynman 重建在此四方向 first jets 一致，非任意 D 一致。56 full contractions（48 reconstruction, 8 held-out），335 audit assertions。KNOWN：Wick、代數曲率分解、插值；CANDIDATE：本核 first-jet 重建與組合，首創性未確認。

## Z-136｜零內動量主符號的接觸商降至兩方向（v1.23）

CONDITIONAL on T289 and cyclic regular local residue (T290)：J1,J2 可選自伴二階 D2 之 {L_E,D2}/2 covariant contact completion，Res Tr(G_E contact)=Res Tr D2=0。扣除後主符號 −31J3/120−J4/24；低階差必須保留。未求 T288 b,c 或完整 q=0 曲率殘數，不新增 sewn numerical subtotal。JG E、BE M/E、EE 其他、physical lift/HV/MS/BRST、全階與首創性 OPEN；歷史未重跑。


## Z-137｜四階主符號的散度 Ward 零殘數補全（v1.24）

PROVED under T199/T202/T290 RF cyclic mass-free local residue (T291)：C_J3={P†P,R}/2、C_J4=−2 D†K_V D 的主符號分別 J3,J4。利用 D L_E=L_V D、P L_E=L_S P、D D†=L_V/2+dδ/4，把兩者縫合降為 scalar Res Tr(G_S δJ_C d) 的 1/8、−1/16 倍（另 differential contact）。δJ_Cd={L_S,J_C}/2+ΔJ_C/2 且 scalar a2=0，兩者皆零。J1,J2 contact 已由 T290 完成，故全 q=0 四階可減去零殘數補全，剩階數≤3 的原始低階差。不是整個 q=0 核消失。KNOWN：intertwining、scalar heat identity、cyclic local residue；CANDIDATE：四方向統一 Ward completion，首創性未確認。

## Z-138｜零階代數 Weyl 三次項的部分跡抽取（v1.24）

PROVED for derivative-free cubic component in specified completion (T292)：a2^E=2R，只有 spin (2,0)/(0,2) 有熱跡。兩方向 p3(X A⊗I+Y I⊗B)、r3(Y A⊗I+X I⊗B)，trace=6p3 S+12r3 Z，weighted Q=6(p3−r3)。p3,r3 未求；所有曲率導數及低階微分算子保留，正 z b,c 仍 OPEN。965 新精確檢查，歷史未重跑。JG E、BE M/E、其他 EE、physical lift/HV/MS/BRST、完整雙迴圈、全階及首創性 OPEN，未增加數值 subtotal。KNOWN：SU(2) multiplicity、Cayley–Hamilton、partial trace；CANDIDATE：本核抽取方法。


## Z-139｜奇階無跡張量熱跡消去（v1.25）

PROVED under T287/T291 RF regular cyclic local lift (T293)：三階 skew 主係數 K^{abc} 線性 ∇C，Sym³V × Bianchi jet 不含 fiber Lie algebra (1,0)/(0,1)；徑向 A1 skew source 全在 Lie algebra，故三階 A1 配對零，Gaussian trace 之 A2 first jet 由 T287 消去。一階任意 skew 由 A4 connection variation 和 ∇Ω=0 消去。保留所有正式自伴補全低階差。KNOWN：radial transport、Spin(4)、connection variation；CANDIDATE：本 E 核奇階統一消去，首創性未確認。

## Z-140｜二階普通 E 熱張量與有效零階配對（v1.25）

PROVED conditional on inherited T218/T237/T287 (T294)：D_ab=T_ab/6+2(∇_(a∇_b)R−g_ab ΔR/4)/3−g_ab R²，T_ab=Ω_(a|k|Ω_b)k−g_ab Ω²/4；norm² T=64Z。B2 係數 B^{ab}、P0=gB、B_tf=B−gP0/4，有效 H_eff=H−{R,P0}/4+∇_b∇_a B_tf^{ab}/3。Qd′=b/12−c−Q tr(2R H_eff)/2−16τ/3，τ=tr(B T)/(64Z)。697 新精確檢查；未實算原始 B,H,b,c,τ，無新數值小計，歷史未重跑；物理 lift/HV/MS/BRST、全階及首創性 OPEN。KNOWN：heat coefficients、IBP、representation；CANDIDATE：本 E 核完整低階縫合投影。


## Z-141｜無跡外線最高內動量 EH 頂點及跡反轉（v1.26）

PROVED under T55/T259 regular local lift (T295)：V(h,e,F)=u tr(he F_E)−(h:e)[u(tr F_E+tr F_I)−ℓ^T F_Iℓ]/2。E 普通線 A_h=Π_tf{h,e}/2；scalar W contraction=−u²(h_b:e)(h_c:e)/(4(N+2))。first N Gaussian g_E′=−2, g_s′=1/4。三傳播子一隙權重 (−1)^k/[k!(k+1)(k+2)]。KNOWN：Gamma–Gamma、Wick、Duhamel；CANDIDATE：此 r3 頂點約化。

## Z-142｜無跡外線 r3 輔助譜實算及接觸差（v1.26）

PROVED within T259 natural S²×S² continuation (T296)：11 raw diagonal modes；relative branch x=λ+μ，E=x²/90+x/15−38/135，scalar=x²/360−7x/108+433/810。RF principal invariant tr_E(R A_h²)=−h:Rh/2，r3 σ4=J1/96；subtract {L_E²,R}/192, relative diagonal=41x/540+25/162。4047 checks; not RF τ/H_eff, b,c still open; non-diagonal r3 and remaining r also OPEN. No new sewn numerical subtotal. KNOWN：spin harmonics、heat traces、cyclic residue；CANDIDATE：本核 r3 spectral reduction，首創性未確認。


## Z-143｜r3 無跡張量全譜及自旋選擇律（v1.27）

PROVED within T259/T295 natural S²×S² extension (T297)：r3 endpoints exterior multiplication，固定插入 e 時普通 f 的 spin=s_h+s_e，不同外線 spin 的配對精確零；三種 diagonal spectra 如 T297。spin2 sum=−x²/144+179x/1080−2209/1620；cross sum=x²/288−7x/432−287/3240；relative 同 T296。完整 auxiliary r3 matrix，不能推廣到有 exterior derivatives 的其他 r。KNOWN：characters、invariant differential symbols、spin harmonics；CANDIDATE：此開放核的全譜。

## Z-144｜r3 混合手徵二階投影消去（v1.27）

PROVED conditional on T259/T294 natural extension and specified {L_E²,ℛ}/192 contact (T298)：三分支餘量 a_i x+d_i，a_i=(41/540,139/1080,1/432)，B^{ab}=−g^{ab}Σ a_i P_i，故 tr(B T)=0。Einstein scalar Ricci contaminants orthogonal to (2,2)，RF ∇²C likewise，τ_r3=0。Auxiliary H_eff=(289/810,−1573/1620,−347/3240)，不得當 RF H_eff；仍有 Ricci/derivative separation，r3 sewn residue未求。9832 executed assertions；歷史未重跑。positive z b,c、其他 r、τ_total、RF H_eff、JG E、BE M/E、其他 EE、physical lift/HV/MS/BRST、完整雙迴圈、全階、首創性 OPEN。KNOWN：Spin(4) orthogonal projection；CANDIDATE：本 r3 混合投影消去。


## Z-145 — 無標記 Gaussian 矩與 r2 MM/M 對角譜（v1.28）

【既定規約下證明／原創候選，首創性未確認】T299：完整標籤和導出 g′(0)=−1/16，三類輔助對角譜見 P10-T299；未取得完整 RF 殘數。

## Z-146 — Maxwell 插入的非對角自旋耦合（v1.28）

【既定規約下證明／原創候選，首創性未確認】T300：relative/+2 非對角矩陣元 D_L[(λ+μ)/1440−1/216]，在 (2,0) 非零。不可將 r3 無外部微分頂點的選擇律直接套入非對角 Maxwell 插入。其他偏振及物理匹配仍開放。


## Z-147 — r2 MM/M 非對角譜的階梯因子重建（v1.29）

【既定規約下證明／原創候選，首創性未確認】T301：三個新增代表 (0,4),(4,5),(4,8) 的 S/D 分別為 x/2880−11/4320、x/1440−1/216、0；D 見正文。三獨立外線模態定係數，兩保留模態驗證。初始 √2 正規化修正後通過。KNOWN：CG、自旋階梯、微分階數。

## Z-148 — 非對角矩陣軌道完備性（v1.29）

【既定規約下證明／原創候選，首創性未確認】T302：36 對中 16 結構零，其餘 20 為四軌道（8,4,4,4），其中一軌道求和零；球面反射與交換符號見正文。完整 auxiliary MM/M 譜，947 本輪精確檢查。尚未進行 contact 後 τ/H_eff 抽取及物理匹配。歷史測試未重跑。


## Z-149 — r2 MM/M 階梯次領先展開與混合手徵投影（v1.30）

【既定規約下證明／原創候選，首創性未確認】T303：全譜 t^4、t^2 分離須保留 dyad 階梯因子次領先展開；σ4=J2/240，指定 D2 自伴補全 {L_E,D2}/480。扣除後以 S³ 四階矩得 B:T=−8/405、τ=−1/1440；τ-sector=+1/270，不是完整殘數。T294 自然延拓與混合表示排除 Ricci scalar 污染為前提。KNOWN：spin ladders, cyclic residue, angular moment；CANDIDATE：此開放核投影。

## Z-150 — 獨立張量極化及等手徵範數辨識障礙（v1.30）

【既定規約下證明／原創候選，首創性未確認】T304：Cartesian polarization 直接重建全部 B^{ab} 再得 τ=−1/1440；五組有限 L 精確梯度重建 H_eff,aux=(−49/1080,−37/1080,−5/216)。X=Y 時 S−2Z=0 但 Q=−4，且 T292 的兩個三次曲率方向合併，故單靠等半徑雙球面的全譜無法分離 RF 有效零階商殘數。需要非等手徵 RF jet 或獨立解析分解。628 精確檢查，歷史未全部重跑；完整 JG E 等物理匹配與首創性 OPEN。


## Z-151 — 真正 Ricci-flat 雙見證與曲率導數校準（v1.31）

【既定規約下證明／應用候選，首創性未確認】T305：EH 與 Euclidean Schwarzschild 的正交標架曲率、Ricci、兩手徵區塊、完整 ∇Riem 和 ΔRiem 直接實算，兩背景均驗證 |ΔRiem|²/4=6S。KNOWN：兩度規、Cartan、Weitzenböck。不可將背景導數設零；不宣稱新度規或新普遍恆等式。

## Z-152 — 真正 RF 局部殘數雙積分商抽取（v1.31）

【既定規約下證明／應用候選，首創性未確認】T306：I/π²=[[2304/(5a⁴),0],[1/(2m⁴),1/(4m⁴)]] 可逆；Q(F)=[4m⁴I_Sch−5a⁴I_EH/576]/π²。限局部 RF parity-even weight-eight、既有在殼/IBP basis，端點光滑、正則多項式 divergence 衰減；非全域非緊熱跡。1684 exact checks。實際 JG E 的兩個局部殘數積分仍 OPEN，無新完整數值殘數。歷史未重跑，物理匹配及首創性未確認。


## Z-153 — r3 勢能分級與順序熱時間 Gaussian 縫合（v1.32）

【既定規約下證明／應用候選，首創性未確認】T307：所有 E 勢能標 ηℛ（原規約 η=2；GB 插入不變），逐級局部縫合，先 s 再 t。η³ 的 W3=∫αuv(αv+βw−αβu)²/2，兩個獨立抽取算法一致。F33=49S/160+49Z/40。物理勢能標記值下加權 Q=−49/20；不是完整 r3 殘數。KNOWN：Gaussian heat expansion、quaternion tensor basis。

## Z-154 — 三路 Gaussian 橋接導數矩與 RF η² 殘數（v1.32）

【既定規約下證明／應用候選，首創性未確認】T308：r3 無外部微分端點，η² 的三 Weyl 二導數純手徵唯一；單一 Ω 與 Ricci 污染消去。三標記對距離平均 J=Σ n_l(5−n_l)L_l/12+T/2，獨立 graph Laplacian 逆矩陣確認。E 普通導數係數 0、scalar −3D/40；RF IBP ∫D=∫S/2，F32=−3S/80。兩級加權小計 −13/5，剩餘 2F31+F30 未求，不納入完整夕陽圖數值。3003 精確檢查，歷史未重跑；物理匹配與學術首創性 OPEN。


## Z-155 — r3 一次勢能雙標記四階導數抽取（v1.33）

【既定規約下證明／應用候選，首創性未確認】T309：兩標記 Gaussian V²/2 的逐級 [z²] 權重 (0,0,1/360)，完整九維偏振係數 (3+3/4)/360=1/96。指定 Δ² 協變補全後 RF IBP F31,der=S/16，eta=2 weighted Q=+1/8。保留 ordering commutators 和其他混合幾何項。KNOWN：Gaussian bridges、Weitzenböck。

## Z-156 — 三路純量熱核的度規平方分離與商核（v1.33）

【既定規約下證明／應用候選，首創性未確認】T310：RF a0 Jacobi/Wick、a1 transport/兩路 semigroup 共同給純量幾何因子 J_C[3T²+2TΣL+ΣL²]/180；三路順序 residue 只 outer mark 保留，F31,metric=(S+2Z)/24 在商核。獨立 flat fiber/constant probe，非完整纖維連接。累計 weighted Q=−99/40，仍需 2F31,rest+F30；不計入完整夕陽圖 subtotal。1396 精確檢查，歷史未重跑；物理匹配與首創性 OPEN。


## Z-157 — r3 纖維連接平方三路橋接係數（v1.34）

【既定規約下證明／應用候選，首創性未確認】T311：flat constant curvature heat kernel 二次式加 radial gauge marked phase，分段權重和為 L²/12+LT/6；三路 sequential weights (7/240,1/80,−1/240)。Ω²=−4[(XI−A²)⊗I+I⊗(YI−B²)] 與 ℛ 交換；完整偏振給 F31,Ω²=−27S/80−7Z/10，weighted Q=+1/40。只限無 mark jets 的二次纖維曲率 sector；需 T312 ordering 修正。KNOWN：constant-field heat kernel、radial transport。

## Z-158 — 對稱協變導數排序修正及混合相位抵消（v1.34）

【既定規約下證明／應用候選，首創性未確認】T312：RF YM IBP sym Hess norm=I0+3I_F/4、sym fourth=I0+I_F/2、sym third-first=−I0−I_F/2；四個 Gaussian weights (1/120,1/120,−1/1080,1/270) 使 Δ² 與 I_F 權重均 1/360。Σ||F_ab A||²=4X²，ordering 修正 S/24；mixed phase 兩個權重 ±1/120 因 e/o tensor 對稱抵消。r3 無導數端點的 eta¹ 局部分類下 F31≡−23S/120−37Z/60，eta=2 weighted Q=+7/30。r3 小計 −71/30−Q(F30)/2，eta⁰ OPEN；3644 exact checks，非獨立全曲率核計算、不納入完整夕陽圖 subtotal。歷史未重跑，物理匹配與首創性 OPEN。


## Z-159 — 零勢能內線先局部化及四階接觸項精確扣除（v1.35）

【既定規約下證明／應用候選，首創性未確認】T313：固定外線 heat time，r3 平行無導數端點的單標記 Gaussian Y,W，完整 fiber map 5ℛ/4；四、三、二階係數 (1/96,1/48,5/288,1/72)。額外一次度規／連接曲率在二階主係數只可能給 Ricci 或反對稱 Ω；扣除 {L(0)²,ℛ}/192 得 B30^{ab}=(g^{ab}Δℛ−∇^(ab)ℛ)/144。保留全部 O(∇¹) 差。非交換曲率項沒有逐項假定為零。KNOWN：Gaussian jets、接觸殘數循環性。

## Z-160 — 純連接熱跡正交消去與 r3 完整局部殘數（v1.35）

【既定規約下證明／應用候選，首創性未確認】T314：eta=0 時 co-graph 二階熱張量 D=T/6，T 無跡且只含雙手徵生成元乘積；B30 的 Hessian 為單手徵 endomorphism sum，配對恆零。skew 一階以 RF YM 電流消去，零階由 A1=0 消去；積分 F30=0，而非原始算子點wise 零。連同 T307–312，F3(2)≡23S/12+257Z/30，weighted Q=−71/30，r3 關閉。7820 exact checks；r2/r1/r0、正 z b,c、其餘圖及物理匹配仍 OPEN；歷史未重跑，不能視為全重整化或首創性已確認。


## Z-161 — 外線勢能變更時的接觸補全修正與 r2 MM 零勢能殘數（v1.36）

【既定規約下證明／應用候選，首創性未確認】T315：r2 MM/M 內線均為向量，原始內核不依賴外線 eta。D2=−K^{ab}∇_(ab)，C_eta={L_eta,D2}/480；B0=B2+{ℛ,K}/240，混合投影差 +1/960（一般獨立手徵 Cartesian 核對）。tau0=1/2880，eta=0 的整個子區塊 weighted Q=−1/540；零階由純連接 A1=0 消去，不能套用到 eta=2。KNOWN：接觸循環性、Weyl 纖維正交。

## Z-162 — r2 MM 外線勢能二次多項式及兩個 RF 積分配對（v1.36）

【既定規約下證明／應用候選，首創性未確認】T316：div K=0；eta 接觸差的 canonical residual multiplication 恰零，Hessian 配對以 skew×skew / sym×sym 正交消去，僅 T 配對保留。tau_eta=1/2880−eta/1920，完整指定子區塊 Qd'(eta)=−1/540+eta/360−eta L/2+eta² P/8，eta=2 為 1/270−L+P/2，P=−b0+2c0。L,P 未求，不重複加計 T303 的 +1/270，不改完整夕陽圖小計；r3 −71/30 不變。3624 新精確檢查；既有熱核與自然延拓沿用，歷史未全部重跑，物理匹配及首創性 OPEN。


## Z-163 — 乘法頂點的向量 Jordan 映射及 RF 二階跡消去（v1.37）

【既定規約下證明／應用候選，首創性未確認】T317：r2 MM/M 兩內線 V，普通內線在局部 weight2,3 無修正；raw symmetric second-order coefficient 為 J(D)h=Pi_E((Dh+hD)/2)，C0 的二階 canonical symmetric corrections 亦在 J(Sym V)，與 chiral R、Hessian R 正交。自然 RF weight4 rank2 C² 僅 scalar，∇²C 收縮為 Weyl traces/double divergences；P0=a0 W I，P=0（非 P0=0），L 的 Hessian 與 even/odd completion projected differences 消去。KNOWN：Spin(4)、radial heat transport、formal adjoints。保留未投影的 a0。

## Z-164 — 徑向乘法熱跡與 MM/M 完整資訊商（v1.37）

【既定規約下證明／應用候選，首創性未確認】T318：普通 V 的第一個 relevant non-scalar symmetric heat correction βs Y^aY^b T^V_ab/12；M leading D(Y)=−C(Y,Y)/(αs)²，Gaussian weight 1/480，fiber pairing 2Z，raw Z/240。C0 radial multiplication 的兩種微分排序各 Ω² Hessian/2，Lie jets orthogonal，完整 contact pairing 8Z/480=Z/60。L=−1/80，P=0；指定 r2 MM/M 完整 weighted Qd'(eta)=−1/540+13eta/1440，eta=2 +7/432，含原 T303 +1/270。兩個完成的 E subblocks r3+MM/M 為 −5077/2160，非完整 sunset。4787 exact checks；T218、T315–316 等沿用、歷史未全部重跑，物理 matching 和 academic priority OPEN。


## Z-165 — EI/E 完整跡反轉與雙譜差縮約（v1.38）

【既定規約下證明／應用候選，首創性未確認】T319：q_ext=0 r2 E↔I，V(h,f,Wg_I)=ell²(h:f)/(N+2)，ordinary scalar-type 消去，ordinary M parity forbidden；ordinary E exhausts r2。per orientation g(N)=N/2。主符號 J2/60，兩個獨立譜差的 simplex 權重，relative/cross diagonal=0，spin2 diagonal=(λ²−μ²)/180−8λ/135+2μ/135+4/27。KNOWN：跡反轉、Gaussian、CG、熱核。

## Z-166 — EI/E 非對角譜及外線零勢能投影（v1.38）

【既定規約下證明／應用候選，首創性未確認】T320：四個非對角 orbit representatives 完成，16 forbidden pairs；C_eta={L_eta,D2}/120。B:T=16/405，tau2=1/720，mixed-only weighted −1/135；tau_eta=1/180−eta/480。內線 E 勢能固定2，outer eta0 完整 weighted −4/135；eta=2 待求 −1/135−L_EI+P_EI/2。ordinary E 非純量線性 Weyl 勢能使 T317 MM 論證不能直接套用。1996 checks；歷史未全部重跑，完整 physical-marker EI/E、其他圖、HV/MS/BRST、首創性 OPEN。完成子區塊合計 −5077/2160 不變。

## Z-167 — 無跡張量線性勢能的乘法像封閉性（v1.39）

【既定規約下證明／應用候選，首創性未確認】T321：K(Sym0 V)=skew⊗skew；對任意單手徵對稱和 U，{U,K(D)} 仍在該子空間。普通 E 的線性 Weyl 修正不得省略，但其自伴配對仍與 ℛ²、ℛ Hessian 正交。EI/E 二階係數、接觸及 canonical completion 依此證明 P_EI=0，Hessian pairing=0。KNOWN：手徵分解、乘法等變性、熱核。

## Z-168 — EI/E 徑向乘法熱跡的精確抵消（v1.39）

【既定規約下證明／應用候選，首創性未確認】T322：普通 E 熱核的 relevant 非純量項 βsY^aY^b T^E_ab/12，D_op leading +C(Y,Y)/(4α²s²)，雙方向 Gaussian weight 1/120，fiber pairing 8Z。raw Z/15 與完整 C0 contact Z/15 抵消，L_EI=0；weighted Qd'(eta)=−4/135+eta/90，eta=2 −1/135。三個完成 E subblocks 合計 −5093/2160，非完整 sunset。10109 exact assertions；T218/T293–294/T315–320 等沿用，歷史未全部重跑；物理匹配、完整雙迴圈、全階、首創性 OPEN。


## Z-169 — EM 偶反射中介的完整跡反轉縮約（v1.40）

【既定平坦頂點規約下推導／應用候選，首創性未確認】T323：E outer r2 EM ordinary M 被 Pℓ=0 排除；ordinary E/scalar 保留。M endpoint F=(v·(p+2k))(h:f)/2−vᵀhf(p+k)−vᵀfhk。scalar A=(−u/2,−P/2), B=(u(3a/2+b),P(a+b))，完整 W 配對 u²[a/4+b/(2(N+2))]。每方向 unmarked Gaussian 導數 E 為1，scalar 的 a,b 均為1/4。KNOWN：內部反射、跡反轉、Gaussian。

## Z-170 — EM 四階主符號的完備極化證書（v1.40）

【既定規約下證明／應用候選，首創性未確認】T324：10 個 Weyl 基底方向、45 個 h 極化方向、10 個 p 極化方向，完整確定線性 C、二次 h,p 的多項式。普通 E 主符號 J1/120+J2/120，scalar J1/240−J2/240，合計 J1/80+J2/240。可選零殘數接觸補全；低階曲率項不因此消失。21192 exact assertions，歷史未全部重跑。完整 RF EM、EE、r1/r0、正 z b,c、物理雙迴圈及 HV/MS/BRST、全階、首創性 OPEN。完成 E 子區塊小計 −5093/2160 不變。


## Z-171 — 分離內外勢能標記與 E/M 分割熱路徑（v1.41）

【既定局部規約下推導／應用候選，首創性未確認】T325：總勢能 degree3，η_i 標記內線 E，η_o 標記外線 E，E/M split fraction r。a=η_i(αrv+βw)，x_o=η_o u。內層 Gaussian 條件均值與 covariance，外層四維 log moment factorial 消去；以 (1+γs)^−3、(1+γs)^−2/s 獨立展開得到相同 W_L,W_Q。此級只需平坦頂點和點上勢能，非平行 RF 幾何假設。

## Z-172 — EM 最高總勢能手徵多項式（v1.41）

【既定規約下推導／應用候選，首創性未確認】T326：任意 traceless A,B diagonal symbolic eigenvalues，完整 E/scalar fiber contraction 得 F^[3]=(3η_o³/160+17η_iη_o²/640+5η_i²η_o/64)(S+4Z)。η_i=η_o=2 weighted Q = −79/80。410 exact checks；未重跑歷史測試。其他總勢能分級、曲率導數及 transport OPEN；不加入完整子區塊合計 −5093/2160，避免接觸補全重計。完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-173 — EM 內線勢能標記的二階符號與零外線勢能投影（v1.42）

【既定規約下推導／應用候選，首創性未確認】T327：內線勢能 η_i 與外線 η_o 分離；η_i 一次係數的二階符號由完整平坦頂點及 Gaussian 積分確定，無需全部曲率譜。E/scalar 的 B_i:T 分別 −11Z/20、−Z/20；η_o=0 完整 η_i 依賴的 weighted Q=η_i/20，η_i² 不貢獻（A1=0）。η_i=2 新部分貢獻 +1/10。KNOWN：Gaussian、熱核、Weyl 協變及極化。

## Z-174 — EM 混合二次勢能的 Hessian 表示論消去（v1.42）

【既定規約下推導／應用候選，首創性未確認】T328：P_i=−WI/48−7U0/80−3M/20；tr(P_i R²)=−17(S+4Z)/160，獨立重現 T326 的 η_iη_o² 項。C² 表示與 tracefree base Hessian R 目標無交集，混合 η_iη_o 只剩 H_i multiplication 配對 L_i。完整標記式 c0+c1η_o+c2η_o²−3η_o³/160+η_i(1/20−η_o L_i/2−17η_o²/640)−5η_i²η_o/64；四個係數 OPEN。1723 exact checks；已完成子區塊合計 −5093/2160 不變，明列部分小計 −701/216。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。

## Z-175 — EM 混合勢能的自伴零階補全（v1.43）

【PROVED（既定局部規約與 T328 已算矩陣前提）；CANDIDATE（首創性未確認）】T329：以徑向平行標架抽取原始 η_i 一次算子之實自伴零階 H_rad,i。canonical even B2 有 zeroth jet ∇_b∇_a B_i^{ab}/2；skew first completion trace 正交。T328 Hessian 排除及 RF ΔR=−6U0 給 tr(P_i ΔR)=21S/80，L_i=L_rad+21/320；physical markers 補全貢獻 −21/160。原始 L_rad OPEN，不得設為零。KNOWN：formal adjoints、IBP、Weitzenböck、手徵跡。

## Z-176 — 固定四階接觸項的完整外線勢能殘數（v1.43）

【PROVED（既定 RF 局部縫合規約）；CANDIDATE（首創性未確認）】T330：C0={L0²,R}/160+{L0,D2}/480。L_eta=L0−ηR，雙交換子 [R,[L_eta,R]] 去 skew completion 後為 2∇R·∇R；IBP 得 tr(R∇R·∇R)≡3S/2。固定 contact weighted Q=η/360+3η²/160−3η³/160，獨立重現 T326 純外線三次項；c0=−16τ0/3，c1=1/360−L0pair/2，c2=3/160+P0/8。EM(2,2)=−1351/1440−16τ0/3−L0pair+P0/2−2L_rad。978 exact checks；四個原始內核配對 OPEN，未聲稱新完整通道。既有完整子區塊 −5093/2160 不變；部分常數只是重分組，不重複計數。完整物理雙迴圈、HV/MS/BRST、全階與首創性 OPEN。歷史測試未全部重跑。


## Z-177 — EE 混合向量普通線的完整內部縮約與四階符號（v1.44）

【PROVED（既定局部規約）；CANDIDATE（首創性未確認）】T331：E/E 插入、普通 M 時 V1=−ell_j v·F，F=−(p+2k)(h:e)/2+he k+eh(p+k)。完整 W/GB 收縮 −u² ΣR_ef F_e·F_f；第一維度 jet −1/2。重複 E 插入 measure αdy 不乘二。4500 完備基底極化證明 σ4=(J1−J2)/240。低階未由主符號推出。

## Z-178 — EE;M 三次總勢能與一次內線勢能精確投影（v1.44）

【PROVED（既定局部 RF 縫合規約及既有熱核前提）；CANDIDATE（首創性未確認）】T332：三次總勢能 density 係數 (S+4Z)/160、−3S/320+3Z/20、3(S+4Z)/64，兩標記=2 weighted Q=−11/10。B_i:T=Z/5，τ_i=1/320，零外線勢能差值 −η_i/60；P_i=3U0/40−3M/10，獨立重現混合三次項，L_i−L_rad=−9/160。EE;M 已算部分 −17/15，尚缺 c0+2c1+4c2−2L_i。5426 exact checks；EM 的四個 raw pairing 未解；不計入完整子區塊 −5093/2160。完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-179 — EE;M 雙曲率標記的對稱導數 lift（v1.45）

【PROVED（指定 flat jet 與對稱協變補全、既有局部 RF/IBP 規約）；CANDIDATE（首創性未確認）】T333：E path 三段時間比例 w0,w1,w2，普通 y；Gaussian mean (w1+w2)t1+w2t2。完整雙標記 derivative weights 及 Bianchi chiral contraction 得 tr(R H_rad,∇²)≡−5S/64、L_rad,∇²=5/32，兩標記=2 的 weighted Q=−5/16。同 mark 必須對稱化後 IBP，初步未對稱 7/20 不是此分解的正確值；交換子及連接/度規傳輸留在 L_rad,geom。EM 未實作此方法。

## Z-180 — EE;M 固定接觸項與幾何餘項分離（v1.45）

【既定規約下推導／應用候選，首創性未確認】T334：固定 contact weighted Q=−η_o/360+η_o²/160−η_o³/160。L_i=1/10+L_rad,geom；兩標記=2 完整待求式 −473/360−16τ0/3−L0pair+P0/2−2L_rad,geom。471 新精確檢查；四個餘項仍 OPEN，EM T330 不變。完整三子區塊 −5093/2160 不變；不重複加計。歷史未全部重跑；完整曲率雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-181 — EM 雙標記對稱曲率導數 lift（v1.46）

【PROVED（指定 flat jet、對稱協變 lift 及既有 RF/IBP 規約）；CANDIDATE（首創性未確認）】T335：兩個轉換方向 p=0,−T；插入線 Gaussian shifts (0,−t1,−T,p)，普通線標記 shifts (0,−t1,p,p+t2)。三配置對稱 derivative 密度 −5D/32、5D/16、−D/16，總 3D/32≡3S/64。L_rad,∇²=−3/32，兩標記=2 weighted Q=+3/16。獨立 Fourier 核比較及 Bianchi irrep 分類；完整曲率幾何 transport 及交換子仍 OPEN。

## Z-182 — EM 與 EE;M 的導數部分合併及剩餘幾何配對（v1.46）

【既定規約下推導／應用候選，首創性未確認】T336：L_i,EM=−9/320+L_rad,geom；EM(2,2) 待求 −1081/1440−16τ0/3−L0pair+P0/2−2L_rad,geom。EE;M 的 T334 不變；兩通道對稱導數合計 −1/8，不得重複加到新常數。117 新精確檢查。兩通道各三個 unmarked 配對及幾何餘項 OPEN。完整 E 子區塊 −5093/2160 不變；完整物理曲率雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-183 — 多標記徑向熱路徑的非交換曲率傳輸（v1.47）

【KNOWN（RNC、徑向 gauge、Gaussian bridge、熱核方法）；PROVED（指定第一額外曲率階與乘法標記）；CANDIDATE（具體引力應用首創性未確認）】T337：標記位置條件均值的面積比例等於路徑段時間比例，Ricci-flat Wick 縮併消去線性度規噪音。n 個固定徑向標記平均每段 phase 時間 1/(n+1)，兩相同標記 phase=(ΩR²+RΩR+R²Ω)/6。左 IBP 改為 B−A 作用 E、−A 作用 M；右外線徑向常數仍有 connection derivative。不能將非交換矩陣交換，也不能將整個方法冒稱首創；參考 JHEP12(2024)140、JHEP10(2025)078。

## Z-184 — EE;M 混合勢能幾何配對求值（v1.47）

【指定局部 RF/IBP、T331–334 規約下的推導／應用候選；首創性未確認】T338：五幾何配對總 −S/8−3Z/4，L_rad,geom=−1/2、L_rad=−11/32、L_i=−2/5，原規約幾何增量 +1；EE;M 待求式 −113/360−16τ0/3−L0pair+P0/2。3376 精確檢查（含獨立 endpoint quadrature），不是全物理圖驗證。EE;M 三個未標記配對及 EM 幾何餘項 OPEN；完整子區塊合計 −5093/2160 不變。物理 HV/MS/BRST、完整雙迴圈、全階與首創性 OPEN。


## Z-185 — 微分插入三角形的協變端點傳輸（v1.48）

【KNOWN（協變 IBP、Gaussian bridge、徑向熱核）；PROVED（指定第一額外幾何階及 T335 導數位置）；CANDIDATE（具體應用首創性未確認）】T339：外線導數移至 M/F 熱核，頂點係數 L−Q、L（含 Fourier 符號）。純量 Q=L；兩個轉換方向的三角 covariance 精確反演。非交換 phase=(ΩP+PΩ)/4，左右端點 connection 符號不同。一次度規曲率的各向同性收縮為 Ricci/scalar/antisym traces，零；不得推廣至二次度規曲率。

## Z-186 — EM 混合勢能幾何配對（v1.48）

【指定局部 RF/IBP 規約下推導；CANDIDATE（首創性未確認）】T340：E inserted、E ordinary、scalar inserted geometry density 分別 S/32−3Z/8、−3S/16、S/128−Z/16，總 −19S/128−7Z/16。L_geom=−9/64、L_rad=−15/64、L_i=−27/160；原規約幾何增量 +9/32；待求 −169/360−16τ0/3−L0pair+P0/2。9519 精確檢查，並非全圖驗證。兩通道各三未標記配對、物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。完整三子區塊合計 −5093/2160 不變。


## Z-187 — 徑向二次 probe 抽取未標記二階係數跡（v1.49）

【KNOWN（徑向 gauge、Gaussian moments、協變 IBP）；CANDIDATE（指定局部規約下的應用，首創性未確認）】T341：h(Y)=|Y|²h0/2，原點 Hessian=δ_ab h0，其餘 0、1、3、4 階全對稱 jets 為零；可抽取 g_ab B_raw^{ab}。單 GB mark H=(ΩR+RΩ)/4，新增 E/df、M/df 兩相位項。與 R² 配對的 geometry 密度 −17S/320+9Z/20，Q=89/160；線性度規項只在此 isotropic probe 下消去，不推廣至 anisotropic 或 quadratic geometry。

## Z-188 — EE;M 未標記二次勢能 P0 投影（v1.49）

【指定 RF/IBP、既有徑向曲率 lift 及頂點規約下推導；CANDIDATE（首創性未確認）】T342：單 mark m=wt−yp，trace-trace weights [[−5/48,0],[3/80,1/30]]；Bianchi 選擇律使 R² 跡配對只需 ΔR=−6U0，derivative density −5S/64。raw Q=57/80，固定 contact Q=3/20，P0=9/16，原規約增量 +9/32。EE;M 待求 −47/1440−16τ0/3−L0pair；EM 三未標記配對不變。6106 新精確檢查，完整子區塊 −5093/2160 不變。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-189 — 各向異性徑向二次 probe 與完整第一額外幾何階（v1.50）

【KNOWN（徑向 gauge、Gaussian Wick/求積、Bianchi）；CANDIDATE（指定局部規約下的應用，首創性未確認）】T343：f_cd=Y_cY_d/2，對稱測試 Q，F_ak=δ_ak tr_base Q+2Q_ak。八相位與連接項 −Z/5，三標架修正 +Z/15；對稱曲率導數由 Bianchi second jets 與 (4,4) 正交消去。raw B:T=−2Z/15，τ_raw=−1/480。81 點獨立乘積 Gaussian 求積重現 11 個配對。不得將各向同性的標架消去推廣至任意 probe。

## Z-190 — 未標記固定接觸項的各向異性補全與 τ0（v1.50）

【指定局部 RF/IBP、徑向曲率 lift、頂點及圖權重規約下推導；CANDIDATE（首創性未確認）】T344：Δ Hess(fh0)+Hess Δ(fh0) 的第一幾何階在 RF 為 −(C2_ca db+C2_cb da)H_cd/6，fiber connection 相消，導數係數與混合手徵正交。EE;M 固定 contact B:T=−Z/45，τ_contact=−1/2880，canonical τ0=−1/576，weighted +1/108；EE;M 待求 −101/4320−L0pair。8004 精確檢查。EM T340 三配對 OPEN，完整三子區塊 −5093/2160 不變。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-191 — 單 compulsory mark 的完整四階導數雙線性極化（v1.51）

【PROVED（指定平坦 Gaussian 頂點與規約）；KNOWN（Gaussian、極化、RF IBP）；CANDIDATE（此特定應用，首創性未確認）】T345：weights −1/30,1/60,1/240，F4=|t|⁴ tr_E(R0R1)/480，10維 Weyl 基底全雙線性係數驗證。指定 Δ² covariant lift 之 density 3S/80 與固定 J1 contact 抵消；對稱第四協變導數排序差及實際幾何餘項仍 OPEN。

## Z-192 — 未標記零階配對的跡補全精確求值（v1.51）

【指定局部 RF/IBP、徑向傳輸及頂點規約下推導；CANDIDATE（首創性未確認）】T346：以 ΔR 替換 isotropic second jet 的測試矩陣 R²，geometry 43S/160、derivative 15S/32，扣 contact 9S/20，tr(P0mat ΔR)=23S/80，L0pair 跡修正 +23/320。L0pair=G−J/6+23/320，EE;M 待求 −823/8640−G+J/6。G 為實際零階幾何餘項，J 為無跡 Hessian 配對，兩者仍 OPEN。3658 精確檢查；完整三子區塊 −5093/2160 不變。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-193 — 無跡 Bianchi Hessian 完整雙線性投影（v1.52）

【指定 RF/IBP、頂點及局部規約下推導；KNOWN（手徵表示、Bianchi、Gaussian 極化）；CANDIDATE（此特定應用，首創性未確認）】T347：Hess_tf 屬 (6,2)⊕(2,6)（twice-spin），與代數曲率平方正交。42 維 nullspace 1764 雙線性基底配對；raw 11/1440、contact 1/120、canonical −1/1440。以 EH/Sch 實際協變 Hessian 積分抽取 Q norm=−45（依既有 RF 八導數分類），J=1/32，J/6=1/192。

## Z-194 — 完全對稱四階協變導數排序修正（v1.52）

【指定局部 RF/IBP、既有 T312 identity 及 T345 lift 下推導；CANDIDATE（首創性未確認）】T348：IF=Σ||[Ω,ℛ]||²=12S；sym fourth−Δ² pairing=IF/2。T345 的 1/480 係數給 density S/80，G_order=−1/40。EE;M 待求 −281/4320−G_other；真正第二額外幾何傳輸及其餘接觸 jets 仍 OPEN。3349 精確檢查；完整三子區塊 −5093/2160 不變。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-195 — 普通向量線正階熱核的端點縮約（v1.53）

【KNOWN（Laplace 熱係數、Gaussian Wick、IBP）；CANDIDATE（指定局部規約的應用，首創性未確認）】T349：RF H_ab=T_ab/6+g_ab D/2，普通線的 b1 二次非對角 jet 與 b2 對角項完整 endpoint derivatives，EE 和 ME 權重相反，LE−LM=B。整合 tensor gD/20−T/120；density −11S/2400−31Z/1200，Q=−1/60。不得忽略普通 b1 端點導數。

## Z-196 — 被標記分割的 E 線正階熱核及共同公式（v1.53）

【指定 T218/T294、T337、T348 規約下推導；CANDIDATE（首創性未確認）】T350：leading Brownian bridge、兩段 b1/b2 正階 sector 積分 F_E=α d^cd^d{H_cd,R}/8+α²{D,R}/2。完整 endpoint tensor g{D,R}/20−{T,R}/120；density −13S/600+11Z/150，Q=7/60。兩線 G_positive=1/10，EE;M 待求 −713/4320−G_remaining。3209 精確檢查。其餘 b0 二階幾何、混合 mark derivatives 和 contact OPEN；完整通道未完成，EM T340 不變。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-197 — 純代數度規幾何的資訊商選擇律（v1.54）

【KNOWN（Spin(4)表示論、Jacobi 展開）；PROVED（指定 EE;M 兩導數、常數曲率標記、純 scalar metric C² sector）；CANDIDATE（此特定應用首創性未確認）】T351：Sym² Weyl 無非純量 rank-two base irrep；parity-even 幾何張量只能 g_ab W，兩曲率標記的純量收縮正比 W，故所有此類密度 ∝W²=S+2Z，Q=0。可整批消去純 metric world-function、Van Vleck、體積及兩導數槽標架項；不是每項密度為零。不適用 mixed connection、mark derivative、EM differentiated insertion 或一般 anisotropic probe。

## Z-198 — 單標記非交換線性平行傳輸二次乘積（v1.54）

【指定局部 RF/IBP、T337 radial lift 與 T331 normalization 下推導；CANDIDATE（首創性未確認）】T352：P=Ω(X,Y)/2，U2=(P²R+PRP+RP²)/6+αΣ(Ω_Xk² R+R Ω_Yk²−2Ω_Xk R Ω_Yk)/24。包含 bridge noise、正負端點 connection 及跨纖維乘積；九項 density −11S/640+37Z/480，Q=107/960。EE;M 待求 −2389/8640−G_residual。18794 exact assertions。真正二階單次傳輸、度規連接交叉、mark derivative/geometry、剩餘 contact OPEN；EM T340 不變，完整三子區塊合計 −5093/2160 不變。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階及首創性 OPEN。


## Z-199 — 徑向三次端點連接與逆標架修正的合併（v1.55）

【KNOWN（radial gauge curvature integral、RNC、Gaussian Wick）；CANDIDATE（指定局部規約的具體應用，首創性未確認）】T353：A_i=∫tY^j F_ji(tY)dt，constant ordinary radial curvature Taylor 的 coordinate cubic −1/24；逆標架乘積 +1/12，合併 A_hat,b^(3)=−C_bkcl YkYl Ω_cj Yj/24。E/E、M/E、E/h、M/h 四種配對合計 11S/640−Z/48，Q=−53/960。3202 精確檢查，含 81 點乘積 Gaussian cubature。不重複加標架交叉，不含 scalar bridge metric 修正與 ordinary derivatives。

## Z-200 — 真正二階單次平行傳輸的測地線變分與分割路徑（v1.55）

【KNOWN（geodesic/Jacobi variation、radial connection、Gaussian IBP、Spin(4)）；CANDIDATE（本圖特定縮約，首創性未確認）】T354：P2 的 algebraic single insertion 同時納入 cubic coordinate A_i 與 geodesic deflection；∂X_a P2(0,Y)=C_akcl Ω_cj YjYkYl/24。split bridge 的 derivative Wick 由 10 Weyl × 6 2-form 完備雙線性基底驗證；E first、E second、M weights 1/360、1/480、−1/360，density Z/30，Q=1/30。3488 精確檢查；本輪合計 −7/320，EE;M 待求 −55/216−G_rest。G_rest 的 scalar metric/bridge×connection、ordinary derivative jets、contact OPEN，EM T340 不變。完整 E 三子區塊 −5093/2160 不變；歷史未全部重跑，物理 HV/MS/BRST、全階、首創性 OPEN。


## Z-201 — scalar metric bridge 與第一連接相位交叉（v1.56）

【指定局部規約及代數曲率階；CANDIDATE（首創性未確認）】T355：單 compulsory mark Z_b=(1−p)X+pY+ξ，metric phase × fiber phase 的 zeroth jet 零，左導數只有 ∂m_R P_R；Wick 得 σv² R D_ab/(12α)，endpoint IBP + time integral w=1/360，density Z/40，Q=1/40。81×81 Gaussian cubature 與完整 Weyl/2-form basis 核對。非恆定 mark 的 metric 交叉仍 OPEN。

## Z-202 — 徑向三次端點連接的普通曲率導數（v1.56）

【指定 RF/IBP、徑向傳輸及頂點規約下推導；CANDIDATE（首創性未確認）】T356：A_b^(3),der=Y^jY^kY^l∇_(kl)Ω_jb/8，RF Bianchi + Gaussian Wick 得 ⟨Y_a A_b⟩=3v²ΔΩ_ab/16；在 vector/E 表示中獨立核對 chiral Weitzenböck 與 commutator。density=21S/640，Q=−21/320。兩新項總 −13/320；EE;M 待求 −1849/8640−G_next。5865 精確檢查。∇²Ω single line integral、mark derivative/geometry 混合、剩餘 contact OPEN。完整三子區塊 −5093/2160 不變；歷史未全部重跑，完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-203 — ∇²Ω 單次線傳輸與分割橋接（v1.57）

【指定 RF/IBP、徑向傳輸與局部頂點規約下推導；CANDIDATE（首創性未確認）】T357：H_klji=∇_(kl)Ω_ji，K_ab=ΣH_ajjb=ΔΩ_ab/4；P_der2=X^jY^i∫z^kz^l du H_klji/8。split E first/right 的 Y_b∂Xa moment 分別 pv(p²v+σ)ΔΩ_ab/16、(1−p)[(1+p+p²)v²+vσ]ΔΩ_ab/16。time weights 1/240、7/960、−1/240，density −7S/640、Q=7/320；與 T356 endpoint derivative 合計 −7/160。1994 exact checks，含 81×81 Gaussian cubature；不含混合 mark derivative。

## Z-204 — ∇Ω 與 ∇ℛ 的非交換混合一階 Taylor 傳輸（v1.57）

【指定 RF/IBP、徑向傳輸與局部頂點規約下推導；CANDIDATE（首創性未確認）】T358：P_der1=X^jY^i(X+Y)^k∇kΩ_ji/6 與 Z^l∇lℛ 同階；保留 F0 的 Gaussian 配對、Fa 三個右段 derivative 項、ordinary M phase、四 endpoint connection 配置。精確 Wick integration 與 Bianchi irrep contraction 得 −D/32≡−S/64，Q=1/32。533 exact checks。本輪兩項合計 17/320，EE;M 待求 −577/2160−G_left；Ω∇²ℛ、metric-mark derivative、scalar/contact 及獨立 curved audit OPEN。2527 新精確檢查，完整三子區塊 −5093/2160 不變，EM T340 不變。歷史未全部重跑；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。


## Z-205 — 對稱標記 Hessian 的非交換 IBP 降階（v1.58）

【KNOWN（協變 IBP、Bianchi、Gaussian）；CANDIDATE（指定局部規約下的應用，首創性未確認）】T359：Ω∇_(k∇_l)ℛ 按兩個導數順序分部積分，保留外線標記及 Ω 各自導數與矩陣次序；使用一階 RF Bianchi 見證而非任意二階 jet。九類配對總 D/10，Q=−1/10。263 精確檢查；不是完整曲率圖驗證。

## Z-206 — 純度規標記 Hessian 配對與導數選擇律（v1.58）

【指定徑向 RF/IBP 規約下推導；CANDIDATE（首創性未確認）】T360：EE 的 scalar metric phase/frame 各自抵消，ME 權重 1/90、−1/180，未縮併係數 1/180 非零但完整 IBP 配對零。RF first/second Weyl jets 與 V^3/V^2 無對應 irreps 排除線性普通 metric derivative 子區塊。共 312 精確＋24 浮點求積交叉檢查（區分）。EE;M 待求 −361/2160−G_contact,residual；剩餘 fixed contact、完整幾何與獨立 curved graph 審核 OPEN；完整三子區塊 −5093/2160 不變。歷史未全部重跑；物理 HV/MS/BRST、全階、首創性 OPEN。


## Z-207 — 徑向常數測試張量的固定接觸零階投影（v1.59）

【KNOWN（徑向 gauge、協變乘積與 commutator、RF Bianchi/YM）；CANDIDATE（指定規約下的接觸係數，首創性未確認）】T361：∇h、Δh、∇Δh 在原點為零，但 Hess Δh=Σ_c{Ω_ac,Ω_bc}/4、Δ²h=ΣΩ²/2。J1 extra=(tr(R²Ω²)+I_F)/480=S/80−Z/30；J2 的 ΔHess−HessΔ 對稱項消去，代數密度 −Z/60，一階導數交叉配對由 Bianchi D 唯一性及非零 D 見證證明為零。contact extra Q=−3/40，raw-minus-contact 增量 +3/40。不得將已扣的 Δ²R 或低階 contact 重複計入。

## Z-208 — EE;M 局部規約的條件性總和與曲率階 ledger（v1.59）

【CANDIDATE（既有局部縫合及 raw curved kernel 假設下的總和；獨立完整 curved operator 匹配仍 OPEN；首創性未確認）】T362：按 compulsory mark 的 Taylor 階數與額外幾何權重核對所有已列 sector。G=73/480、J=1/32、L0pair=7/32、EE;M conditional total −523/2160；與原三子區塊 −5093/2160 合計候選 −13/5。簡單分數不代表新物理對稱或全階結論。4954 新精確檢查，另有源文件重讀和 ledger；歷史未全部重跑。EM T340 三未標記配對不變。獨立完整曲率核及兩 RF witness 比較、物理 HV/MS/BRST、完整雙迴圈、全階及首創性 OPEN。


## Z-209 — 固定分割時間熱核半群的跨幾何階必要驗收（v1.60）

【KNOWN（heat semigroup、Bianchi、Gaussian）；CANDIDATE（具體曲率階交叉審核，首創性未確認）】T363：I mark 替代 ℛ，positive b1 與 phase² 的零階纖維差異取消；任意 p,y 的左端點 Y_b 矩差異 σv(−M/8+D/24+ΔΩ/16)=0。RF identity ΔΩ=2M−2D/3，vector/E 矩陣驗證，12 independent pointwise cubature witnesses。只涵蓋指定非純量纖維子區塊，不能測出 [Ω,R]、∇R 或完整接觸與物理圖缺項。

## Z-210 — 標記熱卷積的精確二重交換子降階接口（v1.60）

【KNOWN（熱半群、Duhamel、兩次 IBP）；PROVED（指定 operator domain 或 formal jet）；CANDIDATE（具體審核應用，非一般恆等式首創）】T364：I_R(t)=∫K((1−p)t)R K(pt)dp={R,K(t)}/2−t²/2∫p(1−p)K((1−p)t)[L,[L,R]]K(pt)dp；[Δ,R]=ΔR+2∇R·∇。可避免直接重建部分雙端點 marked geometry；實際 Weyl mark 重新求值未執行。2394 精確檢查。EE;M conditional −523/2160、四子區塊候選 −13/5 不變；原三子區塊 −5093/2160 分開。歷史未全部重跑；完整曲率核獨立審核、EM、物理 HV/MS/BRST、全階、首創性 OPEN。


## Z-211 — EM 三角熱核的各向同性二階曲率投影（v1.61）

【KNOWN（Wick、Bianchi、徑向 Taylor、IBP）；CANDIDATE（特定通道的條件性係數，首創性未確認）】T365：兩 anchor 下 f(Y)=|Y|²/2 的六階 Gaussian phase 及四階 connection moment；geometry weights [[1/6,1/30,0],[-3/40,3/40,-1/5]]，trace-trace Fourier weights 29/240,−1/12,1/15。以完整對角四次多項式網格及獨立 Wick 展開核對。只適用指定 isotropic projection，不能將 metric trace 消去套用到 anisotropic。

## Z-212 — EM 未標記 P0 與 L0pair 的跡補全（v1.61）

【條件性推導：既有 curved vertex／RF sequential local sewing／covariant lift；CANDIDATE，首創性未確認】T366：raw R² pairing=3S/20+3Z/5，扣 EM contact 3ΔR/40 後 P0=−3/20；canonical Pmat 與 ΔR 的 Q pairing=33/10，L0pair=G_EM−J_EM/6−33/80；EM −49/90−16τ0/3−L0pair=−19/144−16τ0/3−G_EM+J_EM/6。5156 exact assertions，τ0、G_EM、J_EM OPEN。EE;M −523/2160、四子區塊候選 −13/5 不變；T364 actual Weyl marker audit 仍 OPEN，本輪改為 EM projection。物理 HV/MS/BRST、全階、學術優先權 OPEN。


## Z-213 — EM 無跡 Hessian 完整雙線性投影（v1.62）

【指定 RF/IBP 與局部曲率縫合規約下推導；CANDIDATE，首創性未確認】T367：42維 RF Bianchi Hessian 基底，兩通道完整 42² 有序配對；EM raw=7/360、固定 J1 contact=1/40，canonical=−1/180。重積 T347 已知 metric-derived Hessian norms 得 Q norm=−45；J_EM=1/4。非重新獨立推導 RF metric witnesses，非完整物理圖。

## Z-214 — EM 混合各向異性二階曲率投影（v1.62）

【指定局部曲率縫合規約下推導；CANDIDATE，首創性未確認】T368：tracefree T 探針、兩 anchor、三角 Wick phase 與 metric/frame 修正，606 種合併模式。raw phase Z/3，metric −Z/45，固定接觸 +Z/45；canonical 13Z/45，tau0=13/2880。兩新配對代入 L0pair=G_EM−109/240，EM 待求 −247/2160−G_EM，G_EM OPEN。3815 新精確檢查，470 基線雜湊已核對；歷史未全部重跑。EE;M actual Weyl marker T364 獨立審核未完成；四子區塊候選 −13/5 不變。完整曲率頂點、物理 HV/MS/BRST、雙迴圈、全階、首創性 OPEN。


## Z-215 — EM 四階純導數雙線性極化與排序修正（v1.63）

【PROVED（指定 T365 頂點、Gaussian 規約及 T348 RF 積分恆等式）；CANDIDATE（具體應用，首創性未確認）】T369：兩 triangle anchors weights (1/20,−1/20,1/120)，完整十維 Weyl 基底雙線性係數驗證，E 和 scalar 各 F4=|t|⁴ tr_E(R0R1)/480，合計 1/240。原始 3S/40、排序 S/40、扣固定接觸 9S/80，淨 −S/80，Q=1/40。3203 精確檢查。

## Z-216 — EM 徑向固定接觸的其餘零階配對（v1.63）

【指定局部 RF/IBP 與 T361 徑向幾何規約下推導；CANDIDATE】T370：J1 係數為 EE 的三倍，J2 符號相反；extra J1=3S/80−Z/10、J2=Z/60、gradient=0，Q=−19/120，G_EM 扣除後 +19/120。與 T369 合計 11/60，不重複計入四階純導數接觸及二階 jet 接觸。4118 精確檢查。

## Z-217 — EM 三角熱核正階係數通用積分投影（v1.63）

【指定 T349 熱核係數與 T365 兩 anchor/頂點規約下推導；CANDIDATE】T371：三條 undivided lines 各 I_M=−gD/10+T/60、I_F=gD/10−T/60（保留 b1 自身導數）；F_positive=−27S/160−7Z/48，Q=23/120。12057 精確檢查含 576 獨立 Wick。G_EM=3/8+G_rest，待求 −1057/2160−G_rest。G_rest 的 b0 二次幾何與標記導數混合 OPEN。總 19378 新檢查，EE;M actual-Weyl 審核 OPEN；物理 HV/MS/BRST、雙迴圈、全階、首創性 OPEN。歷史未全部重跑。


## Z-218 — EM 常數曲率標記純度規二次幾何的商消去（v1.64）

【PROVED（指定子區塊與規約）；KNOWN（Spin(4) 表示論、Gaussian）；CANDIDATE（具體應用首創性未確認）】T372：Sym² Weyl 與 V⊗V 共通表示只有純量，orientation-even metric tensor ∝g_ab(X+Y)，剩餘 vertex trace ∝W，故 Q(W²)=0。EM 類比 EE 但重新核對 vertex，非直接移用係數。曲率導數、metric×connection、非平凡 fiber action 仍 OPEN。

## Z-219 — EM undivided triangle 非交換一次相位的二次乘積（v1.64）

【指定局部 RF/IBP、徑向規約、頂點與 sewn weights 下推導；CANDIDATE（首創性未確認）】T373：兩 anchor 只有一個非零相位，但 radial line endpoint derivatives 不消失。六槽 Wick formula 使用 determinant covariance 和 U_i；保留 O_iP、PO_i、cross-fiber 次序。F=−13S/256−161Z/384，Q=−61/192；EM 待求 −1483/8640−G_next。27943 精確檢查；高階單次傳輸、混合幾何與標記導數、完整性審核 OPEN。EE;M 候選不變；歷史未全部重跑；物理雙迴圈及全階 OPEN。


## Z-220 — 一個 Weyl 與一個二形式的完整雙線性 Wick 投影（v1.65）

【PROVED（指定收縮模式）；KNOWN（Wick、雙線性極化、RNC/Jacobi、徑向 gauge）；CANDIDATE（特定局部應用，首創性未確認）】T374：351 種實際出現的 Cartesian contractions，以十維 Weyl 基底 × 六維二形式基底完整驗證為 D2_ab=C2_abij O_ij 的倍數。注意非任意 free slots。依 T354 真正單次高階線積分及 T353 座標三次端點連接，得 EM 密度 S/80+3Z/128、−S/80−Z/16，Q=−1/640、−3/80；逆標架尚未併入本兩項。

## Z-221 — EM 度規與連接相位的交叉投影（v1.65）

【指定局部 RF/IBP 規約下推導；CANDIDATE（首創性未確認）】T375：對三角各邊完整微分 scalar world-function×phase，另以逆標架作用於整個一階 coordinate differentiated kernel，分別得到 7Z/480、S/40+Z/8，Q=7/480、3/40。與 T374 合計 97/1920，EM 待求 −3839/17280−G_remaining。31821 exact checks 新鮮執行通過；∇²Ω、mark Taylor derivatives、metric derivative mixture、獨立曲率核審核 OPEN。完整物理 HV/MS/BRST、雙迴圈、全階重整化 OPEN。


## Z-222 — 二階曲率導數的完整 Hessian 基底投影（v1.66）

【PROVED（指定收縮模式）；KNOWN（Bianchi、Wick、徑向規範）；CANDIDATE（特定局部應用，首創性未確認）】T376：60維任意對稱–反對稱 Hessian 基底中，39個模式化為 D、K、K^T 或零；RF K=D/4。三角內線的單次傳輸和端點 Q=101/640、9/40。8407 精確檢查。

## Z-223 — EM compulsory differential mark 的一階混合導數（v1.66）

【指定局部 RF/IBP 規約下推導；CANDIDATE】T377：75個合併 Wick 權重，保留不同邊的端點微分和原矩陣次序，D 的係數 3/16+11/40=37/80，Q=−37/80。320 新精確檢查。非獨立物理曲率核推導。

## Z-224 — 對稱 Hessian 的 IBP 與 scalar Weyl canonicalization（v1.66）

【PROVED（指定 Wick 與對稱 IBP）；KNOWN（Weyl symmetries）；CANDIDATE（特定局部應用）】T378：先按 Weyl 反對稱、pair exchange、RF trace、mark Hessian 對稱性合併純度規 Wick 權重，不能逐個積分尚有虛假極點的收縮；再對 Hessian 對稱 IBP，使用完整 Bianchi first jet 的不變量。phase/endpoint 密度 −109D/320、−69D/160，純度規 Hessian 配對零，Q=247/320。363精確檢查含 T379 選擇與 ledger。

## Z-225 — EM 局部曲率導數選擇律與條件性通道求值（v1.66）

【PROVED（純度規且指定 free-slot 數）；CANDIDATE（局部通道係數）】T379：RF first Weyl jet 與 V^⊗3 無重疊；RF second Weyl jet 與 V^⊗2 無重疊，故純度規導數子區塊消去。T376–379 合計 Q=443/640；EM conditional −395/432，五子區塊 conditional −7591/2160。9090 新精確檢查。實際曲率核、局部頂點/規約完整性、T364 實際 Weyl 審核、完整物理雙迴圈、HV/MS/BRST、全階重整化、學術首創性 OPEN。歷史未全重跑。


## Z-226 — 實際非交換 Weyl 標記的雙路徑 diagonal trace 審核（v1.67）

【PROVED（RF、metric connection、無邊界 IBP、熱漸近係數）；KNOWN（spectral divided difference、heat expansion、Bochner）；CANDIDATE（特定審核應用）】T380：以 tanh(t(λ_i−λ_j)/2)/(t(λ_i−λ_j)/2) 偶交換子展開，與 coincident endpoint normal-coordinate Gaussian bridge 獨立比較，二階係數 tr(R²[b2])+||ΔR||²/60+||[Ω,R]||²/120；Weyl 專門化 F_diag,2=−S/30−6Z/5，Q=−17/15。不是 graph correction；只能檢查 diagonal trace，不能代替 off-diagonal 端點微分與普通線縮併。首創性未確認。

## Z-227 — EM differential intertwiner 零階交換子的 Bianchi 非零見證（v1.67）

【PROVED（明列 connection/RF 與矩陣規約）；KNOWN（Duhamel、Leibniz）；CANDIDATE（審核應用）】T381：δD=L_M D−D L_E，精確 normalized heat insertion identity 使用 δ²D。對 D=V^a∇^E_a，δD 的 zeroth symmetric radial jet 為 (∇_bV^a)Ω^E_ba。24 Bianchi basis jets 均 divergence free、120 cross-hand pairs 均零，但明確 same-hand 見證的整數分子 norm²=192，故不可因 divergence free 略去。這不是反駁 V1.66 的局部候選圖；直接三角核並未斷言該交換子為零。4049 新精確檢查；EE;M −523/2160、EM −395/432 均維持 CONDITIONAL，五區塊候選 −7591/2160。完整 noncoincident differentiated kernel、δ²D 熱縮併、物理 HV/MS/BRST、全階及首創性 OPEN。


## Z-228 — 實際 Weyl 標記混合端點導數的精確時間微分審核（v1.68）

【PROVED（RF、封閉背景或模 IBP）；KNOWN（divided difference、協變鏈式微分）；CANDIDATE（特定局部縫合審核應用，首創性未確認）】T382：∂t(tI_R)=t(LI_R+I_RL)/2+{K,R}/2，J=G/2−F′+(E−F)/t。四維 normalized t¹ 單側 Laplacian、混合端點、diagonal Laplacian 分別 2S/5、11S/10、3S，Q=−4/5、−11/5、−6。獨立平坦 Fourier Gaussian 與 spectral identity 驗證；實際 Weyl 不變量沿用 T380。僅收縮後積分跡，不是完整非對角圖驗證或原圖修正。

## Z-229 — 不同纖維的一階曲率插入二重交換子與徑向零階 jet（v1.68）

【PROVED（指定 RF 誘導連接）；KNOWN（協變 Leibniz/Ricci commutator）；CANDIDATE（本圖特定應用）】T383：完整 δ²D 有序協變算子至三階，含 cotangent curvature；徑向常數 h 的零階 jet 精確降為 ΔW+(∇^b U^a)Ω_ba+(2/3)(∇^c P^{ba})(∇_b Ω_ca)，純曲率平方與 base curvature 在該零階收縮抵消。一般非 YM 平坦測試需另加 U^aJ_a+P^{ba}∇_bJ_a，J=divΩ；RF 下 J=0。871 精確檢查，完整物理高階 jet 與熱縮併 OPEN，EE;M、EM 候選值及五子區塊合計不變。歷史未全部重跑，HV/MS/BRST、完整雙迴圈、全階、首創性 OPEN。


## Z-230 — 實際 Weyl 微分標記的熱跡常數階精確抵消與譜餘項控制（v1.69）

【PROVED（所列 RF、閉流形、熱核與整數 V 規約）；KNOWN（divided difference、Gaussian、Bianchi、IBP）；CANDIDATE（具體研究庫審核應用，首創性未確認）】T384：D=V^a∇_a，V 為 T377 整數 Weyl map。f=(4πt)^2Tr(D†I_D)，用 tanh(x)/x 的全實軸餘項界及 δ³D 階數 ≤4，證明 f=M0−t²M1/12+t⁴M2/120+O(t²)。||V||²=48W，兩側曲率跡 192T3、96T3（O=2Ω），||P||²=144(∥∇A∥²+∥∇B∥²)，RF IBP ⇒ f=∫24W/t+0+O(t)。真實微分標記非單位矩陣半群；未完成實際圖所有端點配對。

## Z-231 — 實際微分標記完整積分熱跡 t¹ 與第四譜矩（v1.69）

【PROVED（所列 RF、T349 熱係數與頂點正規化）；CANDIDATE（本研究局部縫合審核的具體應用，首創性未確認）】T385：M0 t¹=32Z/3；M1 t⁻¹=492S+192Z（保留不同纖維、正式 adjoint 與混合端點四階導數）；M2 t⁻³=4608S（完整 42 維 Weyl Hessian 極化與六槽 Wick），因此 f=∫[24W/t−t(13S/5+16Z/3)]+O(t²)，Q(t¹)=−2/15。29,939 新精確檢查。此係數不是圖殘數；完整 T383 radial zero jet 與普通線/頂點之非對角縮併尚 OPEN。EE;M −523/2160、EM −395/432 仍候選，五子區塊 −7591/2160 不變。未重跑歷史測試，物理 HV/MS/BRST、雙迴圈、全階、首創性 OPEN。


## Z-232 — 實際 Weyl 微分標記的直接雙線熱跡（v1.70）

【PROVED（所列 RF、T377 頂點規約、T349 正階熱係數）；KNOWN（核組合、協變 IBP、Wick、徑向傳輸）；CANDIDATE（指定研究庫局部縫合審核應用，首創性未確認）】T386：D†=−V†∇ 時直接熱跡為兩條未分割熱核端點梯度與 V(x),V(y) 的雙線積分。四階 mark Taylor 經完整 Hessian 極化得到 32S/5；一次相位乘積 −8Z、代數高階端點 Z、二階纖維導數 −7S/2、標記混合導數 −4S、正階熱係數 −37S/30+11Z/5，合計 −7S/3−24Z/5，Q=−2/15。直接 t⁰ 亦為零。此路徑不使用譜矩係數，但共用 Weyl 基底及曲率恆等式。

## Z-233 — Van Vleck 端點導數及兩路徑逐係數一致性（v1.70）

【PROVED（指定 RF/IBP 熱核條件）；KNOWN（Jacobi determinant、Van Vleck、表示論）；CANDIDATE（具體應用）】T387：兩個 VVM square roots 與體積測度抵消，但其端點微分不消失。log Δ^{1/2}=tr(J_Y²)/360+高階，Wick 配對 <Y_b ∂_a log Δ^{1/2}>=g_ab Wv²/60，純量幾何貢獻 −4(S+2Z)/15。加上 T386 得 f=∫[24W/t−t(13S/5+16Z/3)]+O(t²)，兩種方法逐係數一致，不僅 Q 一致。19,416 新精確檢查。這是積分雙線熱跡，無法排除開放索引/第三內線的 tracefree 誤差，不把它當完整圖獨立驗證。EE;M −523/2160、EM −395/432 候選及五子區塊 −7591/2160 不變。歷史未全部重跑，物理 HV/MS/BRST、完整雙迴圈、全階及首創性 OPEN。


## Z-234｜任意熱時間比例的微分 Weyl 熱跡與反對稱漏檢（v1.71）

【PROVED（既有 RF、局部熱係數、T377 整數頂點規約）；KNOWN（譜與 Wick、parity）；CANDIDATE（此特定圖審核，優先權未確認）】T388：u=p(1−p),r=2p−1；[t¹]F=(192u²−54u−18ru)S+(32/3−96u)Z，獨立端點譜矩差 N1(t⁻¹)=108S 重現 odd=−18ruS。均勻積分 Q=−2/15，歸一化診斷權重2p Q=16/15；差6/5，證明均勻積分有漏檢方向。診斷權重不是物理普通線權重。無完整圖加項。

## Z-235｜第三純量普通線的 Gaussian 主項及四階標記 Taylor 探針（v1.71）

【PROVED（僅指定 scalar leading Gaussian 及標記 Taylor 子區塊）；KNOWN（Gaussian 合成）；CANDIDATE（應用，首創性未確認）】T389：a,b,c>0，B=ab+ac+bc，質量因子(4πt)^−4/B²，covariance tv3=2tabc/B，Flead=24cW/(Bt)，F4V=192a²b²c³St/B³；c→∞ 恢復雙線相關部分。第三線曲率、全部無跡外部頂點、三角積分仍 OPEN。16137 新精確檢查，歷史未全重跑；EE;M −523/2160、EM −395/432 CONDITIONAL，五子區塊 −7591/2160 不變。物理 HV/MS/BRST、完整雙迴圈、全階重整化仍 OPEN。


## Z-236｜第三純量內線的固定時間四次曲率配對（v1.72）

【PROVED（既有 RF 徑向熱係數、IBP、T377 整數頂點規約，a,b,c>0 固定）；KNOWN（Gaussian、Jacobi、熱傳輸遞推）；CANDIDATE（此審核應用，首創性未確認）】T390：B=ab+ac+bc,v=2abc/B，F3=αS+βZ+γ(S+2Z)，α=24v³/(ab)−v²(43/a+88/b)/5，β=−24v−88v²(1/a+1/b)/15+16v(a/b+b/a)/3。γ_extra=2v³/(5ab)+2cv²/(5ab)+4c²v/(15ab)，γ=γ_extra−2v²(1/a+1/b)/5。第三未微分純量線正階熱係數及 VVM 的額外跡商均為零；完整純量 probe a=b=c=1 時 Q=−136/27，時間反對稱項 (9/2)v²(1/a−1/b)S。僅在平坦 spectator 比較才可 c→∞ 恢復雙線；真實熱核不得以此作全域極限。未證明 simplex 邊界均勻性或完整圖係數。

## Z-237｜純跡資訊商的開放 E 索引反例（v1.72）

【PROVED（同一頂點規約）；CANDIDATE（此具體審核應用，首創性未確認）】T391：完整十維 Weyl 雙線性基底證明 Σ(V†V′+V′†V)=16(RR′+R′R)，ΣV†V=16R²。第三純量線額外 open coefficient=γ_extra W R²/3，其跡為 γ_extra W²，Q 消去，但無跡 H=diag(1,0,0,0,0,0,0,0,−1)、A=diag(1,−1,0)、B_Weyl=0、a=b=c=1 給 tr(H M_extra)=128/405≠0。因此不可由純跡商為零推論開放張量為零。完整實際 EH 第三線、非純量 open 項、完整圖獨立審核仍 OPEN。20634 精確檢查；共用歷史曲率 Hessian/熱係數，未重跑全部歷史測試；完整物理雙迴圈及全階重整化未完成。


## Z-238｜實際 EH ordinary line 的開放三次曲率矩陣（v1.73）

【PROVED（既有局部 RF 熱係數與 T365 EH 頂點規約）；KNOWN（Wick、單形積分、協變極化及多項式唯一插值）；CANDIDATE（具體應用，首創性未確認）】T392：K1=T3 I、K2=XA⊗I+YI⊗B、K3=YA⊗I+XI⊗B、K4=(3A²−XI)⊗B+A⊗(3B²−YI)。35 個總次數≤3 unisolvent diagonal 節點全 81 矩陣元相符，SO(3)×SO(3) 協變性延伸至一般矩陣。open F tensor=K1/90−7K2/225−K3/50+K4/90，scalar F=(K2+K3)/1800。原 R 跡重現 T371：tensor −7S/75−3Z/25（Q=1/15），scalar (S+2Z)/600（Q=0）；非新增圖貢獻。與 T391 的未微分 spectator 矩陣不同。

## Z-239｜完整正階熱核 open matrix 與實際 EH 跡盲探針（v1.73）

【PROVED（同一局部頂點與熱係數規約）；CANDIDATE（首創性未確認）】T393：E/M/F 三線兩中介共六個開放矩陣，M+=−K1/120−9K2/160−7K3/288+K4/90，逐列 R 跡重現 T371 且 Q=23/120（已計入 EM）。A=B=diag(1,−1,0)，H=K4，tr H=tr(RH)=0、tr H²=24，tr(HM_F,tensor)=tr(HM+)=4/15≠0。原曲率跡資訊商不足以識別實際 EH 開放算子。41,123 精確檢查，包含完整 unisolvent 節點、一般矩陣、獨立矩陣乘積及 Cartesian Wick。兩個程式名稱碰撞已修正重跑。b0 open 幾何與導數、完整物理圖驗證、HV/MS/BRST、全階仍 OPEN；歷史未全重跑。


## Z-240｜五類 b0 代數連接的開放 EH 三次曲率矩陣（v1.74）

【PROVED（繼承局部頂點及幾何權重）；CANDIDATE（首創性未確認）】T394：35 完整三次多項式 unisolvent 節點與協變性證明 M_alg=−17K1/320−11K2/1280−17K3/320+37K4/1920，逐類重現 T373/T375，Q=−171/640（既有貢獻）；H=K4 探針 37/80，加既有 M+ 為 35/48。17,646 新精確檢查，另 21,060 歷史基底縮併重跑。未獨立重建幾何權重與曲率核。

## Z-241｜純度規商零不等於開放矩陣零（v1.74）

【PROVED（繼承 T372 純度規基底縮減與 EH 頂點）；CANDIDATE（首創性未確認）】T395：完整十維線性 Weyl 基底 2,430 個矩陣元素驗證 tensor/M、tensor/F、scalar/F 整數 numerator 分別 −128R、128R、32R。故純度規 open=k WR=k(K2+K3)，Q=0；k 未求出，H=K4 不能辨識 k。導數 open、完整物理核、HV/MS/BRST、全階仍 OPEN。五子區塊 −7591/2160 不變，歷史未全部重跑。


## Z-242 — 二階纖維曲率導數開放矩陣（v1.75）

【PROVED（既有局部 RF 幾何權重與頂點規約）；CANDIDATE（具體應用首創性未確認）】T396：保留 ij、重生 T376 時間權重及 RF Hessian 縮併，三次多項式完備驗證得到 M=−23K1/480−49K2/768−47K4/1920；Q=49/128，K4 probe −47/80，累積已求部分 probe 17/120。9,409 檢查（含既有基底重驗），不是新增圖貢獻或全圖獨立證明。

## Z-243 — Bianchi 第一導數的七維協變識別法（v1.75）

【KNOWN：Clebsch–Gordan、協變性、秩；PROVED（既有局部頂點及權重）；CANDIDATE（應用首創性未確認）】T397：Sym²[(5,1)⊕(1,5)] 到 End(E) 的協變映射空間七維。構造七個 G 基底及滿秩評估，精確求單次傳輸與端點矩陣，總係數 (13/720,13/720,37/720,37/720,1/360,1/360,1/30)；tr(RM)=37D/80。原全雙線性批次超時，改用維數及滿秩識別；757＋108 檢查。零代數曲率的形式 Bianchi jet 開放矩陣仍非零，不能由 K1..4 代替。T378 的 Hessian 開放矩陣必須在 IBP 前求或保留一般探針導數，不能直接刪掉已積分外部 R。純度規 k、全三角核、物理雙迴圈、HV/MS/BRST、全階及首創性 OPEN，五子區塊 −7591/2160 仍 CONDITIONAL。


## Z-244｜分部積分前的完整開放 Hessian 係數（v1.76）

【PROVED（既有 T378 EH 頂點、RF 幾何權重）；KNOWN（雙線性極化、協變 IBP）；CANDIDATE（具體局部應用）】T398：生成 10×100×9×9 整數係數陣列，分母368640，四子區塊，完整輸入基底，非抽樣擬合。RF 跡 Hessian =−31K1/960−247K2/1920−31K4/960；無跡 Hessian 保留。任意形式 H 下 frame 有非零對稱無跡探針 1/120，但未證明其為 RF 可實現 jet。重做 IBP 得 −247D/320，Q=247/320，與 T378 相容，不新增圖殘數。12,771 精確檢查；獨立完整幾何核仍 OPEN。

## Z-245｜純度規體積測度的開放係數（v1.76）

【PROVED（既有局部規約）；KNOWN（Jacobi、Gaussian Wick）；CANDIDATE（此投影應用）】T399：RF RNC 體積密度 −tr(J_r²)/180；E[g_a g_b tr(J_r²)] =6Wδ_ab[v²cov(g_a,g_b)+v cov(g_a,r)cov(g_b,r)]。用 T395 頂點，兩個非錨點測度之 k_volume=−13/1800，59 精確檢查。世界函數及標架尚未計入。

## Z-246｜Van Vleck 開放係數的精確抵消（v1.76）

【PROVED（既有局部規約、代數二次曲率階）；KNOWN（Jacobi determinant、Gaussian IBP）；CANDIDATE（此具體縮併）】T400：log Δ^{1/2}=tr(J_r²)/360；未微分項 +1/180，端點微分 −1/180，合計 k_VV=0，28 精確檢查。完整 k=−13/1800+k_worldfunction+k_frame（含剩餘交叉項）OPEN。12,858 本輪執行精確檢查；五區塊 −7591/2160 條件性不變。歷史未全重跑；完整物理雙迴圈、HV/MS/BRST、全階及首創性 OPEN。


## Z-247｜含測地線偏移的二階世界函數（v1.77）

【PROVED（指定 RNC 代數 C² sector、既有曲率規約）；KNOWN（Jacobi 與變分能量）；CANDIDATE（本局部熱核應用）】T401：沿直線 v=y−x，J_z v=U+sV，U=J_xv、T=J_yv、V=T−U。變分偏移 ξ=(s²−s)V/3，能量修正 −|V|²/27，因此 E2=(|U|²+|T|²−2|V|²)/45；不可只積分 g^(2)。三線相位及兩個端點微分合計 k_world=1/600。

## Z-248｜純代數度規開放矩陣完整係數（v1.77）

【PROVED（既有 T395、T399–400 規約下）；KNOWN（Wick、時間積分、協變性）；CANDIDATE（此局部係數）】T402：逆標架 I+J/6+7J²/360，逐一生成總 grade2 的 world、frame、cross，得到 k_frame=7/2880、k_cross=0，合併 k_vol=−13/1800、k_VV=0 得 k=−1/320，M_metric=−(K2+K3)/320，不為零矩陣但 Qtr(RM)=0。代數 subtotal −7K1/64−253K2/1920−29K3/360+17K4/2880，仍須保留 T397、T398 等微分項與接觸。166 完成精確檢查；一般稠密非對角輸入超時不計，協變選擇律給一般延伸。五區塊 −7591/2160 條件性不變。完整曲率核、RF jet 相容性、HV/MS/BRST、物理雙迴圈、全階及首創性 OPEN。


## Z-249 — 微分 Bianchi 非齊次 Hessian 相容性及完整開放限制（v1.78）

【PROVED（指定曲率規約、T398 陣列）；KNOWN（Ricci commutator、微分 Bianchi、極化、核像維數）；CANDIDATE（應用，首創性未確認）】T403：Q=−ΔC2，跡 Hessian gΔC2/4 抵消曲率平方非齊次來源；100 維輸入的齊次 nullspace 42 維。限制完整 T398 雙線性映射後 single/metric 為零，endpoint/frame/total 的 symmetric / skew 像維數 9 / 30；sym total=11J(T)/960，skew frame=−skew endpoint/30。相容探針 frame −1/240，R 跡配對點態為零。只是點態代數相容，未證明任意 jet 具 RF 度規實現。

## Z-250 — 相容 Hessian 點態跡及開放矩陣總帳（v1.78）

【PROVED（指定 T398/T402 及局部 RF 規約）；CANDIDATE（首創性未確認）】T404：tr(R M_ΩH)=−247S/640，Q=247/320；M*=−17K1/120−25K2/96−29K3/360−19K4/720，Q=259/240；加一階導數 −37/80 得 37/60，再納 T369、T370 得 G_EM=4/5，EM −395/432 不變（CONDITIONAL）。1207 執行精確檢查；仍需獨立重建接觸項、純度規導數開放項、完整三角核。歷史未全重跑；物理 HV/MS/BRST、全階及首創性 OPEN。


## Z-251 — 四階協變 Leibniz 交叉項因子勘誤及獨立反例（v1.79）

【PROVED（協變乘積法則及明列徑向零 jet 前提）；KNOWN（Leibniz、跡循環）；CANDIDATE（局部圖應用）】T405：4(∇a∇bR)(∇a∇bh)=Σ[Ωab,R]Ωab h，不是兩倍。扣除 Δ²R 後 extra open={ΣΩ²,R}/2+Σ[Ω,R]Ω，R 跡為 tr(R²ΣΩ²)+I_F/2；2D 線性徑向連接直接多項式微分反例得4而舊式12。RF 原徑向散度推導仍待獨立重建。

## Z-252 — 修正 EE 與 EM 固定接觸矩陣及條件殘數（v1.79）

【PROVED（指定局部接觸規約及其餘沿用項）；CANDIDATE（首創性未確認）】T406：extra algebraic open EE=K1/360−K3/120+K4/240，EM=K1/120−K3/72+K4/144；不含 Δ²R 和 J2 開放梯度。R 跡 extra EE −Z/20、EM −Z/12，Q分別−1/20、−1/12，故條件殘數改為−469/2160、−1813/2160，五區塊−1475/432。7731 新執行精確檢查，歷史未全重跑；兩個通道的原候選及後續依賴舊接觸式的確認必須更新。完整 RF radial divergence、J2 開放梯度、純度規導數、完整原核、HV/MS/BRST、物理雙迴圈、全階及首創性 OPEN。


## Z-253 — J2 徑向 Hessian 的直接座標多項式審核（v1.80）

【PROVED（指定 RF、RNC 三次 Taylor 及 Bianchi 相容條件）；KNOWN（乘積法則、RNC、Bianchi、極化）；CANDIDATE（此應用）】T407：直接微分 H=∂_(a A_b)+A_(a A_b)−Γ A 與 scalar divergence，保留 ΓA；證明二次散度為零、ΔH=Hess Δh=Σ{Ω_ac,Ω_bc}/4、Δ²h=ΣΩ²/2。55 個完整二次曲率極化點及 42 個相容齊次 Hessian 基底驗證；不用原 T361 的 Hessian 交換子。未獨立重建徑向三次 Taylor 來源或物理 contact prescription。

## Z-254 — J2 非零開放梯度矩陣與完整極化審核（v1.80）

【PROVED（指定局部算子、Bianchi first jet 及 T397 規約）；CANDIDATE（首創性待查）】T408：EM J2 梯度=(G5+G6)/5760、EE 反號；完整 24 維一階導數、300 極化點、七維滿秩矩陣係數；明確見證 1/720，任意外 Weyl 跡皆點態為零。故 V1.79 修正候選 EE −469/2160、EM −1813/2160、五區塊 −1475/432 不變。兩個完整 extra zero jet contact 已記錄，非完整微分算子。4593 新執行精確檢查。純度規導數開放核、完整獨立三角核、物理雙迴圈及全階仍 OPEN。歷史未全重跑。


## Z-255 — 純度規導數的纖維縮併前選擇律（v1.81）

【KNOWN: Clebsch–Gordan；PROVED: 限定子區塊】T409：RF ∇C 的 (5,1)+(1,5) 與 V^⊗3 無交集；V⊗∇C 與 V^⊗2 無交集。故 T360/T379 的純 scalar b0 ordinary metric ∇C×∇mark、∇²C×constant mark 在所有外纖維索引保留時亦為零。不包括 T398/T403 的非零 metric×mark Hessian 或 T401–402 的 WR。屬先前選擇律的開放核應用，不是新熱核積分。

## Z-256 — E outer r2 EE even ordinary 完整平坦交叉主符號（v1.81）

【PROVED（T259、T289、T295、T330 局部規約下）；CANDIDATE（首創性未確認）】T410：V2×V0+V0×V2。完整 W trace reversal 得 ordinary E first N factor −1、scalar internal trace-one −1/2 per assignment，外部 scalar O(N) 消失；T295 中間 bracket 勘誤為 (2u+tr P)^2，不影響 r3 結果。Gaussian weights −1/12,1/30,−1/60,1/240；十 Weyl×45 h 極化 rank4，ordinary E −J1/80−J2/30、scalar −J1/120−J2/40，總 σ4=−J1/48−7J2/120。固定 C0=−{L0²,R}/96−7{L0,D2}/240，Q contact=η³/32−η²/32−7η/180，η=2 為17/360。純 outer cubic +η_o³/32。其他 marker、B/H jets 未求，不能加到既有五區塊 −1475/432。1051 精確檢查，原有 EH 頂點未從頭重驗；完整曲面/物理雙迴圈、HV/MS/BRST、全階、學術優先權 OPEN。


## Z-257 — 偶反射交叉頂點三個獨立勢能標記的最高階抵消（v1.82）

【指定局部 RF/IBP 與 T410 頂點規約下 PROVED；CANDIDATE（應用首創性未確認）】T411：分開 η_i,η_f,η_o，以完整四次 Weyl 特徵值多項式證明 Q3=η_o³/32+η_iη_o²/64−3η_i²η_o/16，普通 E 線 η_f 相關最高階係數皆零；η_i=η_f=η_o=2 為 −9/8。以獨立 fixed-outer-time Gaussian 展開校驗三個時間權重，並重現 T410 純 outer cubic。只求出最高階，非完成圖。

## Z-258 — 插入及普通內線二階符號投影與自伴補全（v1.82）

【指定局部規約下 PROVED；KNOWN（極化、協變性及正式自伴）；CANDIDATE（首創性未確認）】T412：兩類 B:T 分別 −2Z/5、4Z/15，τ_i=−1/160、τ_f=1/240；普通 E 高階消去不代表低階消去。P_i=3WI/40−13U0/40−M/10、P_f=−WI/45+2U0/15+M/15，L_i−L_rad,i=39/160、L_f−L_rad,f=−1/10。完整條件式 −47/36−16τ0/3−L0pair+P0/2−2L_i−2L_f；5 個 raw pairing OPEN。11436 精確檢查；歷史未全重跑、完整物理雙迴圈與全階 OPEN。


## Z-259｜偶反射同線／異線雙標記的純導數投影（v1.83）

【指定局部頂點與符號規約下證明；CANDIDATE（圖應用及首創性未獨立確認）】T413。不同標記位置使用不同測度、Gaussian mean 和 covariance；V0 左右端點保持區別。精確二階 momentum 權重矩陣、T412 退化檢查及一階 Bianchi 表示唯一性證明見正文。i ordinary E −D/16、i ordinary scalar −D/32、f ordinary E 0。∫D=∫S/2，故 L_rad,i^der=3/32，L_rad,f^der=0。Li=27/80+g_i、Lf=−1/10+g_f；Qd' even=−641/360−16τ0/3−L0pair+P0/2−2g_i−2g_f。g_i,g_f 仍待計算；異線純導數零不代表其幾何零或開放矩陣零。147 精確檢查；首次浮點除法修正為有理數後重跑。五區塊候選 −1475/432 不變。歷史未全重跑，物理 HV/MS/BRST、完整雙迴圈、全階及首創性 OPEN。


## Z-260｜偶反射雙標記的二階端點混合幾何投影（v1.84）

【PROVED（指定協變對稱端點及局部 RF/IBP 規約）；KNOWN（徑向規範、Gaussian、分部積分、曲率極化）；CANDIDATE（此特定縫合應用，首創性未確認）】T414：左 p=−kE−kF，混合二階符號 2Qpp−Qpk^Tbase；同線 Hessian、純度規幾何於指定 isotropic zero jet 歸 Ricci 或反對稱收縮消去；同線 phase=(ΩR²+RΩR+R²Ω)/6，異線 phase=(ΩR+RΩ)/4，時間權重 α²dy 與 αy dy；保留右外部截面導數。i density −3S/16−5Z/8，gi=−1/4；f density 0，gf=0。Li=7/80、Lf=−1/10，Qd' even=−461/360−16τ0/3−L0pair+P0/2。未標記三配對仍 OPEN；5204 精確檢查，含完整 quartic 網格及直接 symbolic Gaussian 微分。既有五區塊候選 −1475/432 不變；未獨立重建物理曲面 EH 頂點、完整雙迴圈、HV/MS/BRST、全階與首創性 OPEN。歷史未全重跑。


## Z-261｜偶反射未標記二階跡配對與自伴補全（v1.85）

【指定局部 RF/IBP、協變符號規約下證明；CANDIDATE（圖應用、首創性未確認）】T415：保留 V0 兩種放置及一次標記的右端 df–E connection。四階普通導數的 L/R isotropic weights 分別 (−5/24,5/48,−1/15,1/30)、(−1/12,1/60,−1/60,1/30)。raw geometry 117S/320+9Z/5，derivative 151S/320，扣 contact 3S/8；canonical P0=7/8。以 ΔR 作外部測試矩陣得 tr(Pmat ΔR)=−31S/40，L0pair 的 trace shift=−31/160。完整網格與方向和式驗證見正文。

## Z-262｜偶反射未標記混合無跡二階投影（v1.85）

【指定局部符號及曲率傳輸規約下證明；CANDIDATE（圖應用、首創性未確認）】T416：一般 probe F_ab=δ_ab tr_base QH+2QH_ab，保留同線相位 Hessian、世界函數、右端連接、標架、Christoffel 梯度。isotropic 極限獨立比對 T415。T16/16 探針 raw −2Z/15、固定 J2 contact −14Z/45，canonical τ0=1/360。Qd' even=−1853/2160−L0pair=−2869/4320−G+J/6；G 全部徑向零階配對，J 無跡 Hessian，仍 OPEN。G 必須採用 V1.79–80 修正接觸項。16986 新精確檢查，五區塊候選 −1475/432 不變。歷史未全重跑；未獨立重建完整曲面 EH 頂點，物理 HV/MS/BRST、完整雙迴圈、全階與首創性 OPEN。


## Z-263｜偶反射無跡 Hessian 全相容基底配對（v1.86）

【指定局部 RF/IBP、協變符號規約下證明；CANDIDATE（圖應用、首創性未確認）】T417：完整42維 Bianchi 相容 Hessian，五槽 left weights (−1/6,1/20,1/30,−2/45,1/180)，right (0,−1/30,0,1/45,1/180)；獨立 rank-one polarization 重現。raw ratio −17/720、fixed J1 −1/24，canonical 13/720；由 RF Yang–Mills Bochner 與 IF=12S、ΔR norm=18S 得 integrated Hess_tf norm 45S/2、Qnorm −45，J=−13/16。Qd' even=−1727/2160−G。最高 spin 正交性與固定協變 lift 是前提。

## Z-264｜偶反射四階純導數的完整 Weyl 極化及排序差（v1.86）

【指定局部 RF/IBP、協變符號規約下證明；CANDIDATE（圖應用、首創性未確認）】T418：10維 Weyl 雙線性全係數，F4=−3|t|⁴ tr(R0R1)/320；sym fourth ordering norm Δ²+IF/2=24S，raw −9S/40，pure Δ² contact −3S/16，G_der=3/40。Qd' even=−1889/2160−G_geom，G_geom 為餘下完整幾何、混合導數、修正接觸，仍 OPEN。16943 新精確檢查；五區塊候選 −1475/432 不變。沿用既有 EH 頂點與 T415 正規化，歷史未全重跑；完整曲面 EH、物理 HV/MS/BRST、雙迴圈、全階與首創性 OPEN。


## Z-265｜偶反射固定接觸算子的修正後徑向零階配對（v1.87）

【PROVED（T405–408 局部接觸規約）；CANDIDATE（圖應用與首創性未確認）】T419：C0=−{L0²,R}/96−7{L0,D2}/240；扣除已另計 Δ²R，J1 Z/6、J2 −7Z/30、梯度 Weyl trace 0，故 extra contact density −Z/15，raw-minus-contact Q +1/15。開放矩陣 −K1/72−K3/90+K4/180−7(G5+G6)/2880。沿用已修正乘積法則，不重複 T418。

## Z-266｜二階偶反射端點正階熱核共同張量（v1.87）

【PROVED（指定 EH 符號補全與 b1,b2）；KNOWN（Gaussian 矩、熱核係數）；CANDIDATE（圖應用、首創性未確認）】T420：同線 Hessian 與異線混合微分平均互為相反數；左端 Q_EE+Q_FF−Q_EF 化為 Qkk，保留兩放置。I_F=−gD/20+T/120，I_E=−g{D,R}/20+{T,R}/120。E/scalar 四類共八個端點密度總和 −13S/100−41Z/100，Q −3/20。與 T419 合計 −1/12，偶反射剩餘式 −1709/2160−G_remaining。6418 精確檢查；b0 二次幾何及混合導數 OPEN；完整物理雙迴圈、HV/MS/BRST、全階、首創性 OPEN。歷史未全重跑。


## Z-267｜偶反射二階端點純度規代數選擇律（v1.88）

【PROVED（指定局部協變符號、常數標記、無纖維連接）；KNOWN（Spin(4) 表示論）；CANDIDATE（特定圖應用、首創性未確認）】T421：保留偶反射左 EE/FF/EF 與右 Qkk 的兩個 base 導數槽；Sym²Weyl 與 base rank2 僅共同 scalar，parity 選 W，與兩 R 標記縮併正比 W²=S+2Z。故純代數度規 Q=0，不是開放矩陣=0，亦不包含混合 metric/connection 或非恆定標記 jet。

## Z-268｜偶反射二次連接相位與端點乘積的全六槽投影（v1.88）

【PROVED（指定局部協變 EH symbol、T352 bridge、RF/IBP）；KNOWN（Gaussian Wick、連接乘積法則）；CANDIDATE（圖應用與首創性未確認）】T422：U2=(P²R+PRP+RP²)/6+α Σ(O_Xk² R+R O_Yk²−2O_Xk R O_Yk)/96，O=2Ω。偶反射二階同側 Hessian 保留 P² 項；左 EE/FF/EF、右 EE/ext-E/ext-ext 共14行縮併。density 191S/640+41Z/160，Q −109/320。偶反射殘數 −3893/8640−G_rest；真正二階單次傳輸、metric/connection cross、較高 connection jet、∇²Ω、mark/geometry derivatives OPEN。9370 新精確檢查；完整九 index-pair oracle 超時，成功比較兩 index pairs 的432項獨立矩陣微分，歷史未全重跑。五區塊 −1475/432 不變；完整曲面 EH、物理 HV/MS/BRST、雙迴圈、全階及首創性 OPEN。


## Z-269｜偶反射常數標記單次高階代數連接選擇律（v1.89）

【PROVED（指定局部協變符號、常數標記、T354–355 moments）；KNOWN（Spin(4)、徑向 gauge、Gaussian Wick）；CANDIDATE（圖應用、首創性未確認）】T423：單 Lie generator 的二次 Weyl 與 symmetric base slots 無共同表示，故同線對稱 Hessian 平均消失，左 EF 與右 ext/E 保留。D_ab=3 C_abcj Ω_cj/2；高階單次三種權重 1/360,1/480,−1/360；metric×phase 1/360，endpoint incl. frame 1/360。三類 Q −19/480、−1/30、7/480；合計 −7/120。與 T422 二線性相位乘積分開，非完整曲面 EH 證明。

## Z-270｜偶反射常數標記二階纖維曲率導數混合槽（v1.89）

【PROVED（指定局部符號及 T356–357 Bianchi/bridge moments）；KNOWN（Bianchi、Gaussian）；CANDIDATE（具體圖應用、首創性未確認）】T424：K_ab=ΔΩ_ab/4，對稱同線 Hessian 於本 sector 消失。左 EF 權重 1/240,7/960,−1/240，右 ext/E 1/80；single Q 7/320，endpoint Q −21/160。與 Z-269 合併 density 49S/640−7Z/480，Q −161/960，Qd' even=−611/2160−G_mark；非恆定標記導數、metric Hessian/derivatives、完整曲面 EH 獨立審核 OPEN。7514 新精確檢查，未全重跑歷史或獨立重建所有 T355/T357 moments。五區塊 −1475/432 不變；物理 HV/MS/BRST、雙迴圈、全階、首創性 OPEN。


## Z-271｜二階標記 Hessian 的純量跡降維及度規導數排除（v1.90）

【PROVED（指定 RF 兼容 jet 與局部協變符號）；KNOWN（Spin(4)、Bianchi）；CANDIDATE（圖應用、首創性未確認）】T425：H=δΔR/4+H0，H0=(6,2)+(2,6)，W⊗W 無同型，故本階一外 Weyl、一普通曲率、一 H0 的純量縮併點態為零。純 scalar metric×Hessian 的 trace mark 徑向各向同性，W 不在 V^⊗2，∇W 不在 V^⊗3，故指定純度規標記導數資訊商為零。不代表開放矩陣消失。

## Z-272｜偶反射乘法標記 Hessian 與一次纖維曲率混合配對（v1.90）

【PROVED（指定局部 EH lift、RF Bianchi 與 Gaussian bridge）；KNOWN（Gaussian、協變微分）；CANDIDATE（圖應用、首創性未確認）】T426：U=ΔR，mark=U|Z_b|²/8。保留兩段 E phase 的矩陣次序，端點導數亦作用在 mark。四個權重 1/40,3/160,−3/160,1/120；密度 −19S/320，Q=19/160，純度規標記導數 Q=0。最新 even=−347/864−G_grad；∇Ω∇R 尚未求值，不增加完成區塊。2588 新精確檢查，四種索引對直接多項式 oracle。既有五區塊 −1475/432；完整開放 Hessian、曲面 EH、HV/MS/BRST、物理雙迴圈、全階、首創性 OPEN。歷史未全重跑。


## Z-273｜乘法曲率標記與二次徑向連接的一階導數混合全六槽（v1.91）

【PROVED（指定局部協變 EH lift、RF/IBP）；KNOWN（徑向 gauge、Gaussian Wick、Spin(4)）；CANDIDATE（圖應用、首創性未確認）】T427：P(U,V)=U^j V^i (U+V)^k∇kΩ_ji/6，M=Z_b^l∇lR。兩段乘法標記相位次序、Gaussian Hessian、右 E 連接 −A 及外部 +A 全保留；左 EE/FF/EF、右 EE/ext-E/ext-ext 六槽。W1=(5,1)+(1,5)，外 W 與同手徵 W1² 各唯一 scalar，跨手徵無 scalar，parity ties。左 EF 兩段 +7D/80、−D/40，右 ext/E −7D/80，餘指定 scalar 配對 0。總 −D/40；ΔA=−6A²+2XI、tr A⁴=X²/2 推 ∫D=∫S/2，G_grad=1/40。394 新檢查中含 96 個獨立座標微分與5個總帳檢查；oracle 為 scalar coordinate factors 非獨立完整矩陣或曲面頂點。初次 symmetrization 的浮點零已修成 Rational；最終精確執行。

## Z-274｜偶反射 E/E 指定局部 scalar 總帳條件結算（v1.91）

【PROVED（依 T410–427 指定的局部符號、RF/IBP 和既有係數）；CANDIDATE（物理應用、首創性未確認）】T428：G=3/40+1/15−3/20−109/320−161/960+19/160+1/40=−179/480，L0pair=G−J/6−31/160=−69/160。從 T412 原式 −47/36−16τ0/3−L0pair+P0/2−2Li−2Lf 直接重構，得 even −1843/4320；原五區塊 −1475/432 與 even 合計 −5531/1440（六區塊）。此為指定局部 scalar ledger，非完整雙迴圈殘數，未全重跑歷史。完整開放矩陣、獨立曲面 EH、其他 EE/BE、r1/r0、正外動量、HV/MS/BRST、物理雙迴圈、全階及首創性 OPEN。


## Z-275｜r0 無內動量跡反轉精確降維（v1.92）

【PROVED（指定 derivative GB principal 與 T259/T289 regular lift）；KNOWN（O(N) 不變量、Wick、Beta）；CANDIDATE（圖應用、首創性未確認）】T429：r0 只保留 MM 與 EI。raw Wt_I=−N t_E/(N+2)+2t_I/(N+2)，一階外部因子 −1/2。以外部和一/二內軸即可取全部跡縮併；EI 一階公式由有限 N 解析式求導，MM 明示 N 因子。r0 numerator 點態 O(N)，因此不必對角矩分母再求導。四個 T289 不變量係數 MM=(−7/240,1/40,7/120,−1/12)，EI=(−17/240,−7/120,7/120,−1/12)。四 witness、第二 Weyl holdout、兩種積分及80個完整有限 N 縮併檢查。初次外部跡係數 −1 錯誤已由獨立 finite-N 縮併抓出並修正。僅 flat principal，非完整曲面圖。

## Z-276｜四個內部動量階主符號總帳與 Ward 接觸降階（v1.92）

【PROVED（指定局部 principal 總帳及已證 T289/T291、T429）；CANDIDATE（圖應用、首創性未確認）】T430：r2 五項 principal 和=(−1/240,−3/80,0,0)，r3=(1/96,0,0,0)，r0=(−1/10,−1/30,7/60,−1/6)，從 full=(−29/240,−17/60,−31/120,−1/24) 反推 r1=(−13/480,−17/80,−3/8,1/8)。r1 仍缺獨立縮併。依 T291 零殘數 completion 移除兩階四次符號，但保留完整下階差。100 新精確檢查，歷史未全重跑。六區塊條件性合計 −5531/1440 不變；曲面低階、其他 EE/BE、正外動量、物理 HV/MS/BRST、雙迴圈、全階、首創性 OPEN。


## Z-277｜r1 獨立固定內軸主符號縮併（v1.93）

【PROVED（指定 T55/T259/T289 principal、index-loop bound）；KNOWN（Wick、Beta、O(N) 不變量、有限次多項式插值）；CANDIDATE（圖應用、首創性未確認）】T431：r1 只取內部動量二次，角矩顯式 N，剝除 N 後 D=4；保留原始有限 N 頂點與三 W，清分母後 degree≤6，N=1…7 重構、8 holdout。直接算四類插入與 M/even 八列：MM/M=(−1/320,−7/240,−1/30,1/30)，MM/even=(1/192,1/80,−1/120,−1/120)，EI/M=(1/480,1/60,1/120,1/60)，EI/even=(−1/120,−7/120,−1/10,1/15)，EM/M=(−1/48,0,1/30,−1/15)，EM/even=(1/480,−11/120,−1/10,7/120)，EE/M=0，EE/even=(−1/240,−1/16,−7/40,1/40)。總和與 T430 相同；四 witness 與獨立第二 Weyl，兩種積分的 frozen-D stripped 多項式一致。非獨立 EH action 推導、非曲面殘數。

## Z-278｜內部反射頂點階數選擇律（v1.93）

【PROVED（平坦內因子、外部背景與指定協變乘積 lift 的反射對稱性）；KNOWN（張量反射、Ward 接觸）；CANDIDATE（具體圖應用、首創性未確認）】T432：端點內部階 d≡a+b mod2；MM/M (2,0)+(0,2)，MM/even (1,1)，EI/M (1,1)，EI/even (2,0)+(0,2)，EM 依插入方向選 (1,0)/(0,1)，EE/even (0,0)。EE/M r1 雙端點均 d=0 而奇反射，故指定 product lift 端點點態消失，不僅主符號為零。剩七類曲面低階，不可刪除低階差。T291 可逐通道 contact subtraction。290 新精確檢查（208+82）；六區塊條件性 −5531/1440 不變；完整曲面 EH、歷史全測試、HV/MS/BRST、物理雙迴圈、全階、首創性 OPEN。

## Z-279｜r1 EE/even 純量降維與平方頂點 Wick 三階（v1.94）

【PROVED（指定 regular local prescription）；KNOWN（跡反轉、Wick、Beta）；CANDIDATE（圖應用、首創性未確認）】T433：普通純量 a²+Nb²−(2a+Nb)²/(N+2)→−a²；普通 E 權重 +1。EE 內矩 N/(2s) 與 −2|ell|² R 給 −N R/s。兩端 V8/64；移位 k=l−yp，P=A−y sym B+y²C、D=B−2yC；平方三個 Wick 階 F0=(p^tPp)²、F1=(p^tPp)tr C+p^tDD^tp/2、F2=((tr C)²+2tr C²)/4。內 log 權重 alpha(a−gamma p²)^j/j!。獨立四 witness 得 E principal (−9/1280,−5/96,−7/40,7/160)、scalar (11/3840,−1/96,0,−3/160)，合計重現 T431。非完整曲面 vertex。

## Z-280｜r1 EE/even 完整最高勢能標記與徑向升階矩（v1.94）

【PROVED（同 T433 前提）；KNOWN（高斯徑向矩與多項式唯一性）；CANDIDATE（圖應用、首創性未確認）】T434：F_j 的 p 齊次 4−2j，乘 (p²)^b Gaussian 矩為 (4−j)_b 倍，三個 markers 的時間權重為 T434 Beta 式。圖權重 Q 係數依序 eta_o³ 19/640、eta_i eta_o² −79/640、eta_f eta_o² −29/320、eta_i² eta_o 3/64、eta_i eta_f eta_o 7/128、eta_f² eta_o 7/256；全 eta=2 為 −71/160。普通 E 不抵消，與 r2 不同。7,636 新精確檢查；初次單項 ilcm API 錯誤已修正。六區塊條件性 −5531/1440 不變；低階勢能、完整曲面 EH、物理 HV/MS/BRST、雙迴圈、全階與首創性 OPEN，歷史未全重跑。


## Z-281｜r1 EE/even 兩內標記二階互消與自伴補全（v1.95）

【PROVED（指定 T433–434 local prescription）；KNOWN（Wick、極化、T328–329 adjoint）；CANDIDATE（圖應用、首創性未確認）】T435：平方頂點一次內標記權重 alpha m(1,y,y²,−gamma)；B_i:T=−7Z/15、B_f:T=+7Z/15，Q_inner=7(eta_i−eta_f)/180。P_i=89WI/720−19U0/240−8M/15；P_f=−WI/40+13U0/40−M/5。補全差 19/320、−39/160。全部 eta=2 時 Qd'=−3/40+c0+2c1+4c2−2Lrad,i−2Lrad,f；並非完整殘數。必須保留五未知配對。

## Z-282｜r1 EE/even 雙內勢能標記完整開放乘法矩陣（v1.95）

【PROVED（指定 T433–434 local prescription）；KNOWN（Wick、三次多項式唯一性、chiral covariance）；CANDIDATE（圖應用、首創性未確認）】T436：F2 a²/2 的三時間權重 (1/8,1/12,1/24)。K1…K4 矩陣係數：ii=(−31/384,−1/64,−1/32,−1/32)，if=(−1/128,−1/96,−11/384,−1/96)，ff=if/2；完整20個三次極化點，每點81矩陣元素。Weyl 跡重現 T434；已包含於 Q3 不可重加。14,057 新精確檢查。六區塊條件性 −5531/1440 不變；Lrad,i/f、c0–2、完整曲面 EH、物理 HV/MS/BRST、雙迴圈、全階與首創性 OPEN，歷史未全重跑。


## Z-283｜r1 EE/even 非等端點 Wick 與兩內標記純導數（v1.96）

【PROVED（指定 T433–435 local/IBP prescription）；KNOWN（Wick、單純形矩、Bianchi、CG）；CANDIDATE（圖應用、首創性未確認）】T437：V_L=P_L+d_L·xi+xi^t C_L xi 與 V_R 同形，E V_LV_R=F0+F1/s+F2/s²，F1=(P_L tr C_R+P_R tr C_L+d_L·d_R)/2、F2=(tr C_L tr C_R+2tr C_LC_R)/4。一次額外內標記 log 純二階動量為 F1−V F2；同線有序 simplex、異線獨立 placement。保持矩陣順序及同標記 Hessian 對稱 IBP，密度 i/E=3D/32、i/scalar=−D/16、f/E=−D/16。Q(D)=−1（積分）給 Lrad,i^der=−1/32、Lrad,f^der=1/16；L_i=9/320+g_i、L_f=−29/160+g_f。全部 eta=2 為 −11/80+c0+2c1+4c2−2g_i−2g_f。347 新精確檢查；初次變數 z 覆蓋問題修正後重跑成功。五未知量仍在，六區塊 −5531/1440 不變。完整曲面 EH、物理 HV/MS/BRST、雙迴圈、全階與首創性 OPEN；歷史未全重跑。


## Z-284｜r1 EE/even 四端點微分純度規不消去（v1.97）

【PROVED（指定 T433–437 local lift）；KNOWN（RNC、Wick、Weyl invariant tensor）；CANDIDATE（圖應用、首創性未確認）】T438：左 EE/FF/EF 與右 E Hessian 的純度規張量均為 T_ijkl=(C_ikjl+C_iljk)/2，係數分別 (a−2b)/(3s²),1/(3s),(b−2a)/(6s²)。保留 world function、inverse frame、Christoffel 三部分；時間測度 a²dy / abdy。i density −5S/96−55Z/192、f −3(S+Z)/64，Q 分別 −35/192、3/64。不能沿用 r2 純度規消去律。

## Z-285｜r1 EE/even 六結構纖維相位與兩內標記幾何配對（v1.97）

【PROVED（指定 local lift）；KNOWN（radial gauge、Gaussian recurrence、metric contractions）；CANDIDATE（具體圖應用、首創性未確認）】T439：四自由基底索引的 O(4) 線性二形式映射由六個 δΩ 結構表示；分離 E/F 相位、右核及右外部連接，使用 T439 全權重表並保持矩陣順序。i 纖維密度 −5S/128+15Z/64、f S/8+3Z/64，Q 5/16、−13/64；加純度規得 g_i=25/192、g_f=−5/32。Lrad,i=19/192、Lrad,f=−3/32；L_i=19/120、L_f=−27/80；全 eta=2 待求式 −41/480+c0+2c1+4c2。3,828 新精確檢查（796+3032），含16項獨立座標微分。未獨立核對全部非交換矩陣索引配置；既有曲面 lift 沿用。六區塊 −5531/1440 不變，c0–2、其他 r1/r0、完整曲面 EH、HV/MS/BRST、雙迴圈、全階與首創性 OPEN，歷史未全重跑。

## Z-286｜r1 EE/even 未標記純 Hessian 導數的二階基底跡（v1.98）

【PROVED（指定 local lift）；KNOWN（Wick、精確多項式矩、Bianchi Hessian 選擇律）；CANDIDATE（圖應用、首創性未確認）】T440：m=−yp+wt，V=alpha*y*p²+w(1−w)t²+2wy p·t；F0−VF1+V²F2/2 的 p²t² 方向和 /4。兩套精確積分網格逐係數一致（810），第二網格任意精度整數防溢位。原始 P_der,E=63U0/320，scalar=−61U0/480，合計67U0/960；tr(P_der R²)=67S/1920，tr(P_der Delta R)=−67S/320。c2_der=−67/7680，L0pair 自伴跡修正部分 −67/1280（不重加）。全 eta=2 待求式 −77/640+c0+2c1+4c2_rest，尚未完成 c2；2,654 新精確檢查，六區塊 −5531/1440 不變。未標記幾何、四接觸、其他 r1/r0、完整曲面 EH、HV/MS/BRST、雙迴圈、全階與首創性 OPEN；歷史未全重跑。


## Z-287｜四固定接觸的二階徑向基底跡矩陣（v1.99）

【PROVED（指定 RF 接觸）；KNOWN（RNC、徑向標架、二次極化）；CANDIDATE（圖應用、首創性未確認）】T441：以 f=|x|²/2 的徑向截面及原始順序微分，四單位接觸 P1=−36U0、P2=0、P3=4WI/9−5U0/3+8M/3、P4=4WI/9+U0/3−4M/3。權重後 P_contact=−WI/15+9U0/20−M/2；P_known=WI/15−73U0/192+M/2。低階 c2 已知 265/1536、L0pair 跡已知 73/256。十完整二次極化點及一般非對角曲率驗證，175 項精確檢查。長網格超時未計入。

## Z-288｜物理外勢能標記的接觸回補與防重算（v1.99）

【PROVED（既有 Ward/熱核規約）；KNOWN（循環跡與符號齊次性）；CANDIDATE（圖應用、首創性未確認）】T442：J3/J4 在 eta_o=2 的 Ward 消去不延伸至任意 eta。物理完整回補 −7/120，扣已計入的純外三次 19/80 後低階回補 −71/240；待求式 91/3840−16τ0/3−G+J/6+Qtr(P_geom R²)/2+Qtr(P_geom Delta R)/8。2,571 項精確檢查（含2,560項 RNC torsion），本輪總計2,746。未求原始核 P_geom、τ0、G、J；六區塊 −5531/1440 不變。其他 r1/r0、完整曲面 EH、HV/MS/BRST、雙迴圈、全階與首創性 OPEN；歷史未全重跑。


## Z-289｜r1 EE/even 九配置二階幾何基底跡與接觸減法（v2.00）

【PROVED（指定 local lift）；KNOWN（RNC、Gaussian、orthogonal invariant maps）；CANDIDATE（圖應用、首創性未確認）】T443：二次截面 f=|Y|²/2，右 A/B/C 分別 δklP、Yk Dl P、f DkDl P；度規基底保留 T 和 C（EF/B 的 C 係數 −1/48）；四相位/連接依六 δΩ 結構積分，維持非交換矩陣順序。P_geom=83WI/864−643U0/2880−89M/180，P_mat=703WI/4320−869U0/1440+M/180，c2_remainder=59/768，自伴跡修正=869/1920；物理 eta=2 待求式 −337/640−16τ0/3−G+J/6。416 新精確檢查（318+98），含110完整矩陣比較、90獨立座標分量比較；座標驗證未涵蓋全非交換矩陣。六區塊 −5531/1440 不變，τ0/J/G、其他 r1/r0、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN。歷史未全重跑。


## Z-290｜r1 EE/even 四接觸無跡混合投影（v2.01）

【PROVED（指定 RF 接觸）；KNOWN（Spin(4)、RNC、徑向標架）；CANDIDATE（圖應用、首創性未確認）】T444：T16=16T，T=tracefree sym Omega_ak Omega_bk，純混合 (4,4)，範數64Z；純標記 Hessian 無 (4,4) 因而對探針零。初始多項式改為 x^a x^b T_ab/2，原始順序微分四接觸 unit/Z=(0,16/3,−16/3,16/3)，加權 11/15、tau_contact=11/960。30 項檢查。

## Z-291｜r1 EE/even 全九配置無跡幾何與精確 Wick 指標縮併（v2.01）

【PROVED（指定 local lift）；KNOWN（Wick、RNC、群不變量）；CANDIDATE（圖應用、首創性未確認）】T445：一般 f=Y_mY_n/2，右 A/B/C 保留 Hess f、df、f；度規及四連接按 T445 公式，Hermite singles/pairs 與 Wick pairing 先合併 delta 指標，再縮併矩陣並積分 Laurent 和。純度規263Z/360、連接−209Z/120，原始−91Z/90；接觸減法後−157Z/90，tau0=−157/5760，物理 eta=2 待求式−6587/17280−G+J/6。新增707檢查（230+332+145），含135獨立多項式分量比較；整張量超時、浮點零比較問題已修正，失敗未計數。六區塊−5531/1440 不變，J/G、其他 r1/r0、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN，歷史未全重跑。


## Z-292｜混合選擇律與 Hessian 配對（V2.01-recovery–V2.02；V2.06 統合）

【PROVED（指定 local lift）；KNOWN（Spin(4)、Wick、Bochner/IBP）；CANDIDATE（圖應用、首創性未確認）】T446：原始 T444 的純 Hessian 對 T=(4,4) 為零；J_alg 由 W⊗W 選擇律消去。重建平坦 EH 校準，原始與接觸 Hessian 係數 −89/2160、−3/80，remainder −1/270；無跡 Hessian 平方積分 3/4(||ΔR||²+||[Ω,R]||²)=45S/2，故 J=1/6。V2.03 mixed reconstruction 重現 T445，不另加入。原始增補、程式、日誌保存在 recovery_sources/。歷史檢查本輪未重跑。

## Z-293｜純四階標記對稱微分及 C1 徑向補全（V2.04；V2.06 統合）

【PROVED（指定 local lift）；KNOWN（Wick、對稱極化、徑向規約）；CANDIDATE（圖應用、首創性未確認）】T447：G_sym4=−1/40；C1 extra=−3S−8Z，乘主符號權重資訊商 +1/120。與曲面 ordered terms 區分，不重加。原始全推導及程式附在 T447 和 recovery_sources/。

## Z-294｜交換圖重建有序高階 jet 與四固定接觸補全（V2.05；V2.06 統合）

【PROVED（指定 RF contacts）；KNOWN（協變交換子、Leibniz、有限圖平均）；CANDIDATE（具體圖應用、首創性未確認）】T448：相鄰交換圖連通，已知相鄰差與 sym jet 可唯一重建 ordered jet；循環相容是必要充分。C1…C4 extra integrated densities −3S−8Z、4Z、−S/2、9S/8+5Z/2；加權 Q 總 −197/480；G_known=37/96，Qd'=−12767/17280−G_raw,geom。原始 V2.05 證據完整保留，歷史檢查未重跑。

## Z-295｜雙二階頂點的混合標記／纖維梯度 Wick–Beta（V2.06）

【PROVED（指定 local lift）；KNOWN（Gaussian 生成矩、Beta、Bianchi、CG）；CANDIDATE（圖應用、首創性未確認）】T449：Z_b=(1−p)X+pY+ξ，mark=Z_b^m R_m，phase=U^uV^v(U+V)^n (2∇_nΩ_uv)/12；四端點微分保留18個配置與右核/外部連接符號，Wick 先合併 delta，再用 Beta 時間積分。E=11D/128、scalar=−37D/1920，合 D/15，G_grad,fiber=−1/15。G_known=51/160，Qd'=−2323/3456−G_rest。211 本輪新精確檢查，含54獨立座標比較、3非零 Bianchi 見證；前兩次超時未計入。原始 V2.01 與恢復增補已統合；未完成 metric gradient、Hessian geometry、higher geometry、完整曲面 EH、HV/MS/BRST、雙迴圈、全階及首創性。六區塊 −5531/1440 不變，歷史測試未全重跑。

## Z-296｜三階正規座標度規與標記梯度的 Wick–Beta 配對（v2.07）

【PROVED（指定 local lift）；KNOWN（RNC、geodesic variation、Wick、Beta、Bianchi）；CANDIDATE（具體圖應用、首創性未確認）】T450：三階度規 g_ij=δ_ij−C_ikjl YkYl/3−∇n C_ikjl YkYlYn/6，直弦能量一階變分給 Φ=∇n C_uvwx UuVvUwVx(U+V)n/(48t)。利用反對稱刪除橋內平行因子、RF+Bianchi 刪除任意雙指標跡，剩餘時間指數非負；三相位與右標架/Christoffel 共15配置。先縮併纖維再做五指標 Wick 排列，6直接縮併交叉檢查。E 密度−13D/320、scalar D/96，總−29D/960，G_metric=29/960；兩梯度切片合計−7/192，G_known=67/192，待求式−12137/17280−G_rest。259 新精確檢查（含45獨立座標與29獨立時間積分），初次長縮併超時不計。完整 V2.06 634 root+7 category4 SHA256及CRC已核對。六區塊−5531/1440不變；剩餘 Hessian × geometry、higher metric/connection、second algebraic heat geometry、其他 r1/r0、完整曲面 EH、HV/MS/BRST、雙迴圈、全階與首創性 OPEN。歷史未全重跑。

## Z-297｜曲率 Hessian × 一階幾何的純量 trace-selection 與 Wick–Beta（v2.08）

【PROVED（指定 local lift）；KNOWN（Spin(4) 表示、Wick、Beta）；CANDIDATE（具體圖應用、首創性未確認）】T451：無跡 base Hessian 表示 (2,2)⊗W 與 W⊗W 不相交，兩 Weyl 與 Hessian 的純量縮併只取 ΔR；不代表 open operator 無跡 Hessian 為零。橋接 mark=|Z_b|² ΔR/8；三左端×十來源，原始順序 OΔR、ΔRO、普通 O 及右核/外部符號均保留。metric E=11S/1280、scalar=−17S/640；fiber E=−73S/2560、scalar=177S/2560；合計29S/1280，G=−29/640。403 精確檢查，含90獨立座標、50獨立時間積分。

## Z-298｜常數 mark × 純二階曲率導數幾何（v2.08）

【PROVED（指定 local lift）；KNOWN（線性 Jacobi、radial gauge、Wick、表示論）；CANDIDATE（圖應用、首創性未確認）】T452：trace-selection 同樣適用 Hessian 放在幾何場。純導數 gplus=|Y|² ΔC2_{ivjx}YvYx/160；K(U,V)=U²+U·V+V²；scalar phase=(ΔC2) UVUV K/(1920t)，fiber phase=U(2ΔΩ)V K/192，右 cubic A=|Y|² Y^u(2ΔΩ)_ud/64。保留對稱 ∂A 的右 kernel 與 exterior Hessian。metric E=−9S/320、scalar=−7S/480；fiber E=37S/1280、scalar=7S/256；合計13S/960，G=−13/480。466 精確檢查（99座標、80時間積分）。兩新切片共−139/1920，G_known=177/640；條件殘數−5443/8640−G_rest。869 新精確檢查；原始 V2.07 636 root+7 category4 SHA256及CRC已核對。六區塊−5531/1440不變。未完成二階代數幾何、phase products、nonlinear transport、heat amplitude、其他 r1/r0、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性。非完整歷史測試回歸。


## Z-299｜r1 EE/even 六種有序純纖維相位乘積（v2.09）

【PROVED（指定 local lift 的兩個一階相位乘積）；KNOWN（Wick、Beta、路徑傳輸展開、手徵不變量）；CANDIDATE（圖應用、首創性未確認）】T453：標記兩側 e^{P_L} R e^{P_R} 保留 P_L²R/2、P_L R P_R、R P_R²/2，另加普通 F 的三種相位乘積，矩陣不交換。共用 Wick–Beta 精確積分，四階密度 −217S/640−217Z/960，G=217/480。284 新精確檢查，72座標、39時間；不代表完整二階平行傳輸。

## Z-300｜r1 EE/even 混合及純度規相位乘積與精確 jet 截斷（v2.09）

【PROVED（指定 local lift）；KNOWN（曲率反對稱、Gaussian、Beta、jet 截斷）；CANDIDATE（具體圖應用、首創性未確認）】T454：九種 Φ_i P_j 各權重1，純 Φ_i²/2 與異段 Φ_iΦ_j 各留存。曲率 wedge 化簡；左 X 次數大於剩餘左導數數目的項不能影響 X=0 jet，可精確刪除；左導數後 X=0 與右 Y 導數可交換。混合密度 −S/120+29Z/240，G=11/80；純度規 −37S/1728−377Z/2160，G=−569/4320；三相位乘積 G=989/2160，G_known=12691/17280，物理 eta=2 待求式 −3133/2880−G_rest。本輪929精確檢查；兩次純度規超時未計入，精確截斷後兩模式重跑成功。座標驗算並非完整非交換熱核的獨立推導。真正二階 world function、路徑、nonlinear transport、端點修正及 heat amplitude 尚未計算。六區塊 −5531/1440 不變；完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN；歷史未全重跑。

## Z-301｜纖維相位與端點連接乘積、端點平方（v2.10）

【PROVED（指定 local lift）；KNOWN（radial gauge、ordered Hessian、Wick/Beta）；CANDIDATE（圖應用、首創性未確認）】T455：右 kernel ∂K−KA、外部 ∂h+Ah；右 C 線性 −d_k E A_l−d_l E A_k，右 B 外部 d_l E·A_k；平方 C=E A_(k A_l)、B=−E A_l·A_k、A=E·A_(k A_l)。保留 O R O 非交換位置。phase×bundle endpoint density 41S/64+103Z/192、Q=−143/192；pure bundle endpoint squares −89S/128+Z/6、Q=299/192；合計13/16。364 精確檢查（81座標，15時間）。非真正二階 connection。

## Z-302｜其餘三類相位×端點幾何（v2.10）

【PROVED（指定 local lift）；KNOWN（RNC frame、Christoffel、Gaussian moments）；CANDIDATE（圖應用、首創性未確認）】T456：e1=C2_krmt Y^rY^t/12、G=−Γ1=∂k e1_ml+∂l e1_mk−∂m e1_kl；右 C frame/Christoffel 作用於該 E phase 對應的 Gaussian derivative，F phase 保持在 F。bundle phase×metric endpoint Q=−49/64，metric phase×bundle endpoint Q=0（B/C 各自加總消去，非逐項消去），metric phase×metric endpoint Q=7/144。全部四類 phase×endpoint density 901S/1152+59Z/576、Q=−421/288。822 精確檢查（263+274+285，162座標，40時間）。

## Z-303｜端點一階幾何乘積完成與總帳更新（v2.10）

【PROVED（指定 local lift）；KNOWN（coordinate Hessian、polynomial jets、exact ledger）；CANDIDATE（圖應用、首創性未確認）】T457：展開 e1 frame 與 kernel/exterior connection、G，保留 C 的 −G E A、B 不同 fiber 作用；純 metric e1 e1 Hessian 及 e1 G gradient。mixed endpoint density 17S/640−67Z/960、Q=−59/480；metric endpoint 167S/1920+Z/20、Q=−119/960；全部 endpoint squares Q=629/480。七指定乘積合計密度 577S/2880+359Z/1440、Q=−109/720，G_known=2015/3456，物理 eta=2 待求式 −899/960−G_rest。283 精確縮併檢查、35總帳檢查；本輪共1,504，288座標、68時間。尚未求真正 e2/Γ2/A2、二階 path/phase/transport、熱核振幅或證明幾何項完備；六區塊 −5531/1440 不變。其他 r1/r0、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN。歷史未全重跑。


## Z-304｜Jacobi 方程生成真正二階端點度規係數（v2.11）

【PROVED（指定 local lift）；KNOWN（Jacobi、metric inverse）；CANDIDATE（圖應用、首創性未確認）】T458：K=C_ikjl YkYl，f=K/6；代數 grade E=I−f+3f²/10，e2=7f²/10、g2=8f²/5，G2^m_kl=2f_mn G1^n_kl−(4/5)(∂k(f²)_ml+∂l(f²)_mk−∂m(f²)_kl)。右 C genuine frame2/Hessian 及 G2/gradient；不重加 T457 的 f f、f G1。metric density −293S/2880−1049Z/7200，Q=13/225；125 精確檢查，含18座標、7時間。

## Z-305｜徑向規約真正二階纖維連接及端點總帳（v2.11）

【PROVED（指定 local lift）；KNOWN（radial gauge、Jacobi pullback）；CANDIDATE（圖應用、首創性未確認）】T459：A_i=∫_0^1 tY^j Fcoord_ji(tY)dt，Y^j f_ja=0，A1=Y^j O_ji/4，A3=−fA1/2（純代數曲率平方 grade）；∂_(k A3_l) 非零，保留右 A/B 外部與 C 核連接。connection density 49S/3840+7Z/120，Q=21/640，E/scalar 47/1920、1/120。兩模式及 Jacobi/radial/ledger 總 332 檢查。新 G=2609/28800，G_known=29101/43200，物理 eta=2 待求式 −29579/28800−G_rest。六區塊 −5531/1440 不變；二階 world function/path/transport、熱核振幅及完整性審計、其他 r1/r0、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN；歷史未全重跑。


## Z-306｜測地線作用量二階變分與真正 world function（v2.12）

【PROVED（指定局部代數 grade）；KNOWN（Jacobi、測地線作用量）；CANDIDATE（圖應用、首創性未確認）】T460：a=K(U)V,c=K(V)U,b=−a−c，z1=b(t²−t)/3。σ2=−(|a|²+|c|²+4a·c)/90，G_sigma2=56/675。使用端點差消去表觀負時間冪，293項精確檢查。

## Z-307｜修正路徑的真正二階纖維相位（v2.12）

【PROVED（指定局部代數 grade）；KNOWN（radial gauge、有序平行傳輸）；CANDIDATE（圖應用、首創性未確認）】T461：同一段直路徑的 A1·d 恆矩陣故同段 Magnus commutator 為零；先前相位平方勿重算。P2=Ω(a+c,d)/18−[Ω(U,a)/3+Ω(V,a)/6−Ω(U,c)/6−Ω(V,c)/3]/24。G_P2=77/960，新增合計7049/43200，G_known=241/288；待求 −20567/17280−G_rest。274+104 精確檢查，本輪總671。Van Vleck、體積、off-diagonal heat amplitudes、完整性審計、其他 r1/r0、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN。歷史未全重跑。

## Z-308｜四導數 Van Vleck 與內外體積振幅（v2.13）

【PROVED（指定局部 lift）；KNOWN（Jacobi determinant、Wick–Beta）；CANDIDATE（圖應用、首創性未確認）】T462：RF Δ_VM^1/2=1+tr K(d)^2/360、volume=1−tr K(Y)^2/180，代數 C² grade。保留 bridge volume Z_b 於 E convolution 內，外部 volume Y 在微分後乘。G_VVM=−1/75、G_volume=37/900、合計1/36。341 精確檢查。

## Z-309｜四導數正階 rough heat 的標記橋接（v2.13）

【PROVED（指定 local lift 及 T218 熱係數）；KNOWN（heat transport、Gaussian bridge）；CANDIDATE（圖應用、首創性未確認）】T463：H=b1 Hessian、D=[b2]、tr H=2D。E 正階 amplitude a d^ad^b{H_ab,R}/8+a²{D,R}/2；F 為 b d^ad^b H_ab/2+b²D；保持矩陣次序及 F 的右 E 微分隔離。G=−17/192，166 精確檢查。

## Z-310｜獨立徑向熱半群及階數總帳檢查（v2.13）

【PROVED（顯示的 scalar radial semigroup、fiber square 與算術）；KNOWN（heat semigroup、Weyl invariants）；CANDIDATE（完整第七通道的具體應用與首創性）】T464：RF scalar C² 徑向未標記 convolution 恰重現 tr K(Y)^2/360+D(|Y|²/4+1)，fiber square 與 b1/b2 同樣滿足矩陣抵消；核對歷史實際日誌。G_known=149/192，待求 −19517/17280−G_rest，若完整性審計令 G_rest=0 則候選第七 −19517/17280、七區塊 −85889/17280。grade4 mark/geometry 分組 M4G0/M2G2/M1G3/M0G4，G1=0；既有類別已求值，不等同獨立完整 implementation 證明。487 精確檢查；總新增994。仍需 consolidated marked-kernel/contact completeness audit；六區塊 −5531/1440 不變。其他 r1/r0、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN；歷史未全重跑。


## Z-311｜徑向常數截面的 Christoffel–纖維連接漏項（v2.14）

【PROVED（指定 lift）；KNOWN（協變 Hessian 乘積法則）；CANDIDATE（圖應用、首創性未確認）】T465：A_v 應有 e e(∂sym A+A_sym²−ΓA)h，T457 因 ∂sym A1=0 省略 G1 A1，理由不成立。原始 E 及 scalar 密度 (5S/192+5Z/12),(S/96)，Q=35/96,−1/48；合計 G_missing=11/32，77 新精確檢查。端點一階乘積總帳修正277/1440。舊 V2.13 候選作廢，不重加 C_v 的 −G1 K A1。

## Z-312｜非徑向半群與非交換標記橋接驗證（v2.14）

【PROVED（Gaussian 有序期望公式）；CONDITIONAL（繼承熱核係數之精確樣本）；KNOWN（heat semigroup、Gaussian covariance）】T466：非徑向代數 C²-only 半群失敗，加入 T452 的 ΔC/ΔΩ trace-Hessian 後通過。P=Ω(U,V)/2，v=2ap(1−p)，U_k=Ω(U,e_k),V_k=Ω(e_k,V)，E[PL M PR]=p(1−p)PMP+v Σ U_k M V_k/4；LL/RR 依次保留 M，不能交換。86 精確檢查；12 probe，8 非徑向的交換錯誤均非零。失敗 negative control 保留，不計入成功，非完整 differentiated marked graph。

## Z-313｜四接觸徑向補全獨立正規座標微分（v2.14）

【PROVED（指定 RF contact 及選擇律）；KNOWN（RNC、tensor product rule）；CONDITIONAL（前版 Ward restoration）】T467：使用 192 倍整數微分，多項式逐項施作 e∂+frame Ω 於所有 tensor slots；直接 RNC 重現 T448 四個 algebraic 與 gradient extra 值，不使用 ordered swap jets。50 精確檢查；三代數及三 Bianchi gradient 見證。接觸總帳不變。

## Z-314｜完整右端 A/B/C 階數展開與第七通道條件閉合（v2.14）

【PROVED（指定 covariant endpoint operator 的係數展開）；CONDITIONAL（繼承 raw vertex/heat/adjoint coefficient identities 的通道結算）；CANDIDATE（首創性未確認）】T468：Q_j=∂_j K−KA_j、V_i=A_i h；C_ij=∂_(i Q_j)−Q_(j A_i)+G^m_ij Q_m，H_ij=∂_(i V_j)+A_(i V_j)+G^m_ij V_m。A/B/C 的完整二階 e frame 展開在 T465 修正後對應歷史分項；用 4 一般非交換 jets ×16 index pairs 比較，265 精確檢查。G=215/192；第七條件結算 −25457/17280；七區塊 −91829/17280。總計478新增檢查，歷史未全重跑。先前六區塊沿用，未同等重驗。指定局部 lift 名義階數類別已閉合，並非獨立完整曲面 EH/HV/MS/BRST/物理雙迴圈/全階證明；其他 r1/r0 及首創性 OPEN。下一步其他 r1 通道，使用完整 endpoint checklist，若發現具體差異再回頭修正。

## Z-315｜r1 MM/even 的精確內維 trace reversal 降維及線性頂點（v2.15）

【PROVED（指定 flat derivative local lift）；KNOWN（O(N)、trace reversal、線性基底）；CANDIDATE（圖應用、首創性未確認）】T469：固定內軸的 ordinary even 係數為 exterior、共同對角 d、軸增量 e、i>0 off-diagonal e；N→0 精確配對 = E·E′−uu′+(d−u)e′+e(d′−u′)，e=−d 故 rest=−(u−d)(u′−d′)−dd′。倍數規約見 T469：A_f=−8hf+4tr(hf)I，B_f=−8(hf+fh)+8tr(hf)I，2u=8h(3p+2k)，2d=16h(p+k)，2e=−2d。N=2,3,4 原始 W 驗算；完整線性外基底驗證；不可將 N=0 內部方向直接刪除。

## Z-316｜r1 MM/even 四因子 Wick functional 與普通勢能最高階抵消（v2.15）

【PROVED（指定 local lift）；KNOWN（Wick、Beta、同質 Gaussian）；CANDIDATE（圖應用、首創性未確認）】T470：K(k)×兩線性頂點，k=l−yp，四因子配對；W_jdf=binom(j,f)(4−j)_(j−f)/(j!(3−f)!)∫alpha*y^(d+f)*(−gamma)^(j−f)。四個主符號獨立重現 T431；最高階原始普通 E / rest 密度 (11S/7680+11Z/1920),(3S/512+3Z/128)，f≥1 兩項恆零。加權 Q3=−7η_o³/960；η=2 為−7/120。

## Z-317｜普通線標記的非零矩陣及兩個零跡（v2.15）

【PROVED（指定 local lift）；KNOWN（polarization、invariant maps、adjoint）；CANDIDATE（圖應用、首創性未確認）】T471：P_f=WI/120−U0/20−M/40，H_ff=K1/288+K4/192，tr(P_f R²)=tr(H_ff R)=0；B_f:T=−Z/60，τ_f=−1/3840，L_f=L_rad,f+3/80。全 eta=2 條件待求式 −47/360+c0+2c1+4c2−2L_rad,f。三成功日誌4,424 assertion executions，1,450為重複prefix，排除後2,974，不等於邏輯獨立定理數。初始代數形式比較/輔助符號誤讀已修正，不計失敗。七區塊條件性 −91829/17280 不變，尚未完成第八通道。歷史未全重跑；完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN。

## Z-318｜r1 MM/even 的四因子標記純導數（v2.16）

【PROVED（指定 symmetric symbol lift）；KNOWN（Wick、Beta、Bianchi、IBP）；CANDIDATE（圖應用與首創性未確認）】T472：m=w t1−z t2、n=m−t1；C2_arbt (ξ+n)^r(ξ+m)^t ×兩個線性頂點，4F1=2Σ兩個 mean slots×剩餘 Wick pair，4F2=三配對，log=F1−VF2。四 transfer pair 密度係數 19/160,−1/80,−1/160,9/160（共同 D），合計5D/32。積分 D=S/2 下 L_rad,f^der,split=−5/32；六組 Bianchi 見證，兩個12維核。幾何尚未閉合。

## Z-319｜平坦散度簡化與協變對稱提升的交換子差額（v2.16）

【PROVED（指定曲率規約的投影）；KNOWN（協變導數交換子、Bianchi）；CONDITIONAL（總帳）；CANDIDATE（首創性未確認）】T473：先以散度將 n 改 m，四密度變為9/160,−1/80,−1/160,9/160，投影−3/32。差額由 sym Hessian contracted divergence=[∇r,∇l]C/2 給 S/32、Q=−1/16；不可重複加到 geometry。九組代數曲率見證及 Bianchi Laplacian 檢查。選 split 規約：L_rad,f=−5/32+g_split，Qd′=131/720+c0+2c1+4c2−2g_split。三成功日誌827+827+94=1748 assertion executions（含重複前置，不等於獨立證明）。初始要求兩切片相等及錯誤轉置的試算失敗已排除。第八通道尚未完成，七區塊−91829/17280不變；g_split、c0–2、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN。歷史未全重跑。


## Z-320｜MM 分裂微分插入的雙左端配置及度規幾何（v2.17）

【PROVED（指定 split weak lift）；KNOWN（IBP、Gaussian bridge、RNC）；CANDIDATE（圖應用及首創性未確認）】T474：p_L=−k_I−k_F，左端係數 (B−A,−A)，不應只取 B。兩插入段時間 d,e、ordinary y=1−d−e，L,M 的共變異數 2d(1−d),2e(1−e),−2de；flat base J_I=H_d(L)_ur、J_F=−L_rY_u/(4dy)，乘 H_e(M)_tv 的平坦矩互為負號。世界函數與 r,t,v frame 的 I/F 投影為1/24、−1/96，總度規 1/32。初始 B-only 1/12 只是部分配置，已撤回，不列總帳。749+915次正式精確斷言。

## Z-321｜有序 MM 纖維連接與普通標記端點反交換子（v2.17）

【PROVED（指定 radial weak lift）；KNOWN（radial gauge、heat phase、matrix product rule）；CANDIDATE（首創性未確認）】T475：兩 inserted vector 腿分開微分，保留與 C2 的左右乘次序；F 左端普通標記導數給 Y^j(Ω_uj R+RΩ_uj)/4，不能用單側乘積。右外部 gradient 的 I/F 投影 −1/64,+1/64 抵消。I/F 纖維投影5/192,3/64，總7/96；兩次768斷言。獨立普通橋接矩陣 oracle 24 次單側乘積負對照。

## Z-322｜標記徑向係數條件結算與待求低階係數（v2.17）

【PROVED（上述 split 弱形式代數一階幾何）；CONDITIONAL（繼承 T471–473 及圖規約）；CANDIDATE（首創性未確認）】T476：g_split=1/32+7/96=5/48，L_rad,f=−5/96，L_f=−7/480，Qd′=−19/720+c0+2c1+4c2。unsplit 預期 g=1/24，僅為 T473 規約一致性目標、尚未直接重算，不重加交換子。四正式計算3200斷言+獨立audit72=3272次（含重複前置及 bound，非獨立定理數）；B-only 診斷排除。第八通道未完成，前七條件性−91829/17280不變。c0–2、unsplit ordered oracle、物理圖匹配與接觸復核、其餘局部、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階及首創性 OPEN；歷史未全重跑。下一步優先 outer-only c2，所有左端配置須保留。


## Z-323｜MM 未標記二次探針的曲率 Hessian 跡（v2.18）

【PROVED（指定 split weak lift）；KNOWN（Bianchi、Wick、Beta）；CANDIDATE（首創性未確認）】T477：普通未標記方向有九正與兩負配對，後者倍數頂點 (8h,0),(16h,16h)。F=|Y|²/2，m=|L|²/8，時間 dd de（無 y），兩左配置及兩右配置均保留。ΔC2 的基底跡 P_der=−7U0/32。2708 成功斷言含時間、座標與縮併核對。

## Z-324｜MM 四固定接觸的低階恢復（v2.18）

【PROVED（繼承 T441/T442 的接觸規約）；CONDITIONAL（圖匹配）】T478：P_contact=−WI/135−127U0/720−M/90，物理完整接觸−7/480，已算最高三次標記−7/120，故只恢復低階7/160。P_der−P_contact=WI/135−61U0/1440+M/90，其 Qtr(·R²)/8=31/3840。

## Z-325｜未標記度規跡候選與中斷驗證的隔離（v2.18）

【CONDITIONAL（已記錄但未完成完整座標驗證的時間權重）；PROVED（給定權重的矩陣縮併）；OPEN（完整幾何）】T479：P_metric 候選=191WI/17280+17U0/1440+7M/360；兩次完整座標執行超時，保留日誌，禁止計入通過數。328 縮併斷言通過，但不等於上游權重獨立驗證。條件 P_mat=319WI/17280−11U0/360+11M/360+P_fiber，c2_remainder=11/960+Qtr(P_fiber R²)/8。12 總帳斷言；合計3048成功-run斷言（含 bounds、重複見證、條件縮併，非獨立定理）。第八通道仍未完成，前七−91829/17280沿用。OPEN：度規完整座標 oracle、纖維、c2/c1/c0、unsplit、曲面 EH、物理雙迴圈/HV/MS/BRST/全階及首創性。歷史未全重跑。

## Z-326｜MM 二次徑向探針度規時間權重及獨立座標驗算（v2.19）

【PROVED（指定 split 弱形式）；CONDITIONAL（完整曲面圖匹配）】T480：T479 的度規係數 P_metric=191WI/17280+17U0/1440+7M/360 重現。288項有理數點座標微分、四組各28項時間權重、328項既有縮併重跑通過；合併版再超時，排除。點測試並非單獨的普遍恆等式證明，使用解析乘積律及 O(4) 張量分解。

## Z-327｜MM 未標記二次探針的有序纖維跡（v2.19）

【PROVED（指定 split 弱形式）；KNOWN（radial gauge、Wick–Beta）；CANDIDATE（首創性未確認）】T481：兩段 vector、外部 A 梯度及普通線左端分別縮併，保留 I/F、B/A 及兩負配對；普通線無額外標記 R，不能用 T475 的反交換子。P_fiber=−WI/640+3U0/16+11M/60。904次精確斷言（含 bounds、時間及座標見證）。

## Z-328｜MM 二階跡接觸減法結算（v2.19）

【PROVED（局部探針矩陣與算術）；CONDITIONAL（繼承圖規約）】T482：P_raw=41WI/4320−7U0/360+73M/360，P_mat=73WI/4320+113U0/720+77M/360。c2_remainder=13/384，raw probe 投影17/320；物理低階接觸恢復7/160，故 Qd′=11/72+c0_remainder+2c1_remainder。15總帳斷言；本輪1647成功執行斷言（含重跑與日誌檢查），非獨立定理數。第八未完成；前七條件−91829/17280不變。c0/c1、unsplit、完整曲面 EH 與圖匹配、物理雙迴圈/HV/MS/BRST/全階及首創性 OPEN。歷史未全重跑。


## Z-329｜MM 無跡 Hessian 配對（v2.20）

【PROVED（指定 split 弱形式）；KNOWN（CG、Bianchi、Wick、RF IBP）；CANDIDATE（首創性未確認）】T483：一般二次探針及標記 Hessian 的八索引 Wick 配對，四塊105、30、105、30種；兩21維 Bianchi 核。純代數幾何與 H_tf 正交。原始配對=||H||²/120，固定接觸=13||H||²/1440，餘−||H||²/1440；J=1/32。117精確斷言（含完整舊跡校準和單位接觸重算）。

## Z-330｜MM 一次係數自伴修正、混合探針分帳（v2.20）

【PROVED（給定 P_mat 的算術及 J）；CONDITIONAL（既有縫合規約）；CANDIDATE（混合幾何、首創性未確認）】T484：−Qtr(P_mat Δℛ)/8=−113/960，L0pair=G−59/480；Qd′=397/1440−16τ0/3−G。繼承 T444 單位接觸、重加權 τ_contact=1/960，故 Qd′=9/32−16τ_geom/3−G。兩次混合探針執行皆超時，先驗跡校準與首個混合見證相同；候選 τ_geom=7/11520、τ0=−1/2304，未完成一般曲率驗證，不列正式總帳。17總帳斷言；本輪134成功-run斷言，非獨立定理數。第八仍未完成；前七條件−91829/17280沿用。G、混合審計、unsplit、曲面 EH、圖匹配、物理雙迴圈/HV/MS/BRST/全階及首創性 OPEN。歷史未全重跑。


## Z-331｜MM 混合投影及共同分母稀疏精確積分（v2.21）

【PROVED（指定 split local lift）；KNOWN（Wick、CG、Beta）；CANDIDATE（首創性未確認）】T485：T484一般探針，以D=d²e³(1−d−e)統一時間分母，稀疏QQ多項式保留所有delta，縮併後要求整除D，精確積分。120一般座標Wick oracle、10純跡校準、40對角、36非對角比較通過。raw metric−29Z/180、fiber Z/5，總7Z/180。τ_geom=7/11520，contact=1/960，τ0=−1/2304，c0_remainder=1/432；Qd′=1201/4320−G。初始環符號不一致、合併超時與重複PASS50日誌不計入正式206次。

## Z-332｜MM radial zero jet 的對稱四階標記（v2.21）

【PROVED（指定 split lift、繼承 RF IBP）；KNOWN（Wick、Taylor、Fourier、Bianchi）；CANDIDATE（首創性未確認）】T486：兩左配置及兩負配對保留，右A於純導數級消失，mark L_mL_nL_kL_l/24。105×2配對，40獨立Fourier方向係數與12Wick、86Bianchi、6矩陣比較通過。raw norm coefficients 7/2160、7/2880，積分raw=7S/60；未包含raw幾何修正。144次精確斷言。

## Z-333｜四固定接觸重新加權與 G 的第一部分（v2.21）

【PROVED（繼承 T447/T448/T467 的固定接觸算子及有理數總帳）；CONDITIONAL（指定圖規約）；OPEN（G_rest）】T487：MM權重固定接觸sym4=13S/240，extra=−S/48−Z/80，其Q=7/240，G_known=−1/8−7/240=−37/240；Qd′=1867/4320−G_rest。30總帳斷言，全輪380正式成功斷言，非獨立定理數。第八未結算，前七條件−91829/17280沿用。剩餘raw曲率梯度/Hessian與幾何、真正二階幾何及熱振幅、unsplit、完整曲面EH、物理圖匹配、物理雙迴圈/HV/MS/BRST/全階與首創性OPEN；歷史未全重跑。


## Z-334｜MM 強制曲率 Hessian × 一階幾何（v2.22）

【PROVED（指定 split lift）；KNOWN（T451 表示選擇、radial gauge、Wick/Beta）；CANDIDATE（首創性未確認）】T488：無跡 Hessian 與兩 Weyl 的純量耦合為零；保留 |L|²ΔC2/8。兩左配置、兩負配對、右 A 外部 connection 及有序向量/普通傳輸。度規密度−31S/960，纖維−23S/160，G=169/480。156精確斷言含四見證與獨立 primitive simplex 積分。

## Z-335｜MM 固定曲率 × 幾何 Hessian（v2.22）

【PROVED（指定 split lift）；KNOWN（線性 Jacobi、T452 trace projection）】T489：K=|U|²+U·V+|V|²，φ=ΔC2 wedge K/(1920t)，inverse frame=|V|²ΔC2_{ikjl}V^kV^l/320；P=UΔΩV K/96，A_i=−|V|²(ΔΩ)_{ij}V^j/32。保留一、二段及普通線微分與外部 A；度規−S/120、纖維−77S/1280，G=263/1920。156精確斷言。非真正二次代數幾何。

## Z-336｜MM 曲率梯度 × 幾何梯度（v2.22）

【PROVED（指定 split lift）；KNOWN（Bianchi first-jet、RNC/radial gauge）；CANDIDATE（首創性未確認）】T490：獨立 mark、geometry gradient slots。φ=∇C2 wedge (U+V)/(96t)，inverse frame=∇C2 V³/24，P=U∇ΩV(U+V)/6，A_i=−(∇_nΩ_ij)V^jV^n/3。保留 chord/connection 微分。度規D/30、纖維59D/480，G=−5/32。182精確斷言含兩個12維 Bianchi 核。

## Z-337｜MM 三導數幾何切片結算（v2.22）

【PROVED（指定局部切片與算術）；CONDITIONAL（繼承縫合）；OPEN（完整物理圖）】T491：1056獨立座標點比較、22總帳檢查，正式總1572斷言（含重複見證）。新合計213/640（metric23/480、fiber547/1920；中途表格小計誤植已修正），G_known=343/1920；Qd′=1717/17280−G_rest。第八未完成，前七−91829/17280沿用，歷史未全重跑。一階幾何乘積、真正二次代數幾何、熱振幅/體積、unsplit、完整曲面 EH、物理雙迴圈/HV/MS/BRST/全階及首創性 OPEN。


## Z-338｜MM 分裂微分插入的二次熱核振幅（v2.23）

【PROVED（指定 split lift）；KNOWN（Jacobi、rough heat、Wick–Beta）】T492：三段 VVM、兩體積、三正階 heat，分別保留 vector/E/scalar 纖維及兩負普通配對。H1440=16WδI+30(U+Uᵀ)，tr H=2D。G_VVM=1/50，G_volume=1/450，G_heat=1/10，合計11/90；234精確斷言，含64座標/Wick。熱振幅不等同全物理圖。

## Z-339｜MM 真正二階世界函數的兩配置抵消（v2.23）

【PROVED（指定 split lift）；KNOWN（T460 stationary energy）】T493：φ2=(a2²+c2²+4a2·c2)/(720e)，a2=K2(L)M,c2=−K2(Y)M；兩左配置 Q=8/675,−8/675，總0，密度仍−3S/400−3Z/200。28精確斷言。

## Z-340｜MM 真正二階逆標架及交叉乘積（v2.23）

【PROVED（指定 split lift）；KNOWN（Jacobi inverse frame）】T494：r,t,v 每槽真正二階7K2²/1440，三個不同槽 f_r f_t 等各一次；真正項 Q 合0，交叉項1/96；168精確斷言。不可套用 EE 的同端 Hessian 項。

## Z-341｜MM 純標量相位平方與標架相位（v2.23）

【PROVED（指定 split lift）；KNOWN（Gaussian product rule）】T495：φ²/2 與 f_rφ 的 Q=0，f_tφ=f_vφ 的投影−1/144，合−1/72。112精確斷言；初始生成腳本字串錯誤已修正，不計失敗。尚不含 bundle 混合項。

## Z-342｜MM 二次代數幾何部分總帳（v2.23）

【PROVED（局部切片與算術）；CONDITIONAL（繼承縫合）；OPEN（完整物理圖）】T496：新增19/160，G_known=571/1920，Qd′=−67/3456−G_rest。561正式斷言（234+28+168+112+19，含重複見證與日誌）。剩餘纖維相位/連接乘積、純度規×纖維、真正二階 transport/connection、外部 A、完整性與 unsplit、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階及首創性 OPEN。第八未完成，前七−91829/17280沿用；歷史未全重跑。


## Z-343｜MM 度規相位及逆標架 × 纖維一階乘積（v2.24）

【PROVED（指定 split weak lift）；CANDIDATE（首創性未確認）】T497：D_tD_v(pP)+A1(L)D_vp−(D_tp)A1(Y)，p=scalar phase 或 frame 替換；保留外部 A 和兩左配置。G_phase=17/480，G_frame r,t,v=1/384,29/1152,−1/32；總23/720。392 精確斷言；初始浮點 oracle 修正。

## Z-344｜MM 真正二階傳輸與三次連接（v2.24）

【PROVED（指定 split lift）；KNOWN（stationary path、radial gauge）】T498：以 C2 與 physical O 表示 P2=O(a2+c2,δ)/36−[O(U,a2)/3+O(V,a2)/6−O(U,c2)/6−O(V,c2)/3]/48；A3=K2 z/48。先在獨立端點微分，後 X=0。G_transport=−33/640、G_conn=23/576，合−67/5760。154 精確斷言；初始變數遮蔽修正。

## Z-345｜MM 二個一階纖維因子的有序網路（v2.24）

【PROVED（指定 split lift）；KNOWN（matrix product rule）】T499：D_UD_V(P1²/2)+A_U D_VP1−D_UP1 A_V−A_U A_V；L,L radial 剩 z_u z_r/4，F,F 同線平方為零；保留不同線 L/M/F/A 順序。八配置總 G=−7/320，180 精確斷言。

## Z-346｜非交換局部 jet 及 MM 有序弱形式審計與候選結算（v2.24）

【PROVED（局部乘積與算子恆等式）；CONDITIONAL（繼承 graph lift 的候選結算）；OPEN（獨立 ordered/weak sewing 及完整物理匹配）】T500：103局部非交換 jet 檢查，12個非交換負對照；RF C_arct Ω_rt,cb=−|C|²δ_ab/8，−8C∇∇ 有序減對稱算子=2WI；此非 T473 mark Hessian 交換子，不重加於既有 weak ledger。18代數、14總帳檢查；audit135，本輪861成功斷言（非獨立定理數）。G_new=−1/640，G_known=71/240；所有已命名階數切片完成求值，候選第八 −77/4320、八區塊 −92137/17280；仍有 G_audit 待最終完整性/unsplit sewing 核對，不宣布獨立完成。歷史未全重跑；其餘局部、完整曲面 EH、HV/MS/BRST、物理雙迴圈、全階與首創性 OPEN。


## Z-347｜RF 弱插入與有序 Hessian 的同規約係數等價（v2.25）

【PROVED（指定 covariant lift、同 regulator 及無邊界項）；KNOWN（Bianchi、covariant IBP、Gaussian bridge）；CONDITIONAL（物理圖匹配）】T501：∇_i T^{ij}=μ^−1∂_i(μT^{ij})+[A_i,T^{ij}]+Γ^j_ik T^{ik}=0；∫μ(D_i^R L)T^{ij}D_j^L K=−∫μ L T^{ij}(D_i^LD_j^L K−Γ^k_ij D_k^L K)。固定正熱時間等式保留外端微分、普通線、矩陣順序、相同正則化的 log 係數。以實際 C2 frame+trace Hessian、A1、Γ1 的二次曲率多項式驗55 unisolvent 方向，直接 first geometry 熱核 bridge 的 weak/ordered 在6組 nonradial/radial 及 chiral 見證精確一致，故意刪 Hessian 或 Christoffel 皆失敗；ordered−sym 以原8C規約為2WI，不可再加到既有 weak ledger。135精確斷言。解析全階身份不是整張四階 sewn graph 的獨立數值重算。

## Z-348｜MM/even ordinary 標記純導數的座標橋接獨立 oracle（v2.25）

【PROVED（指定 split lift 與 inherited invariant selection）；KNOWN（conditional Gaussian、IBP）；CANDIDATE（圖應用、首創性未確認）】T502：W_b=pY+ξ，cov ξ=2yp(1−p)，直接先積 p，F left 要保留 W_{b,u}/(2yp)，不是 Y_u/(2y) 直接代替。CC,CR,RR 密度係數 19/160,−3/160,9/160（共同 D），Lrad,f^der=−5/32。49斷言，一組混合 D=56 完整通過，較大批次超時保留且排除；不是六組獨立縮併。精確 rational moments、受控整數 BLAS。

## Z-349｜MM/even 第八局部區塊條件結算及未完成界限（v2.25）

【PROVED（係數分級清單、已顯示的 IBP 身份與算術）；CONDITIONAL（繼承頂點/heat/adjoint/contact 數值的局部縫合）；CANDIDATE（首創性未確認）】T503：重跑 T467 直接4接觸50斷言與六歷史 ledger 238斷言。M4G0/M2G2/M1G3/M0G4 exhaust named radial grades；外部 A0=0，F,F 同段平方為零，L,L 只 I，T499 八非零位置；T492–498 其餘真正係數/交叉乘積各入一次。Qd′=1201/4320−71/240=−77/4320，八局部區塊條件−92137/17280，前七值沿用。只解除同一 lift 的 ordered/weak 規約差；整個四階圖數值獨立重算、完整曲面 EH/GB 匹配、其他物理圖仍未完成。勿宣稱物理雙迴圈/全階重整化。

## Z-350｜r1 MM/M 下一通道的最高勢能與固定接觸繼承（v2.25）

【PROVED（繼承 T431/T441/T442 的有限代數）；CONDITIONAL（下一局部圖規約）；OPEN（raw lower coefficients）】T504：w=(−1/320,−7/240,−1/30,1/30)，普通及插入 mixed vector 在指定 RF lift 無額外勢能；Q3=7η_o³/640（η=2為7/80）；完整物理接觸−29/1440，低階恢復−31/288；P_contact=43U0/240−2M/15，Qtr(P_contact R²)/8=−107/1920，Hessian contact norm −17/1440，tau contact=1/320。僅既有主符號/接觸的代數結果，非第九完成。下一步 degree-(2,0),(0,2) vertex 及 raw probes，保留 same-endpoint Hessian。總帳45斷言；本輪新229及重跑288，合517成功斷言（含重複、負對照、日誌，非獨立定理數）。初始 import/影子變數/代數形式比對與 timeout 排除。5個其餘可能 r1、r0、物理圖、HV/MS/BRST、全階及首創性 OPEN，歷史未全重跑。


## Z-351｜MM/M 的二次與零次內部頂點（v2.26）

【PROVED（指定 flat vertex）；KNOWN（O(N)、O(4)、polarization）；CANDIDATE（首創性未確認）】T505：V2=8h(|ell|²δ−ell ell^T)，V0=δF；F/8=(p²+k²+p·k)h+(pThp+kThk+pThk)I−p⊗h(p+k)−h(p+k)⊗p−k⊗hk−hk⊗k。14 tensor coefficients rank 完整，36 momentum probes，18有限 N 整矩陣核對；8(N−1)|ell|² 與剝離 N/2s 結合，非零。兩端(2,0),(0,2)，不是 MM/even 的線性頂點。

## Z-352｜MM/M 主符號及最高標記獨立重現（v2.26）

【PROVED（指定 flat lift）；CONDITIONAL（graph sewing）】T506：四係數 −1/320,−7/240,−1/30,1/30；獨立 second Weyl holdout −81/40。Q3=7η_o³/640。共享原 EH/shifted integrator，不宣稱完整曲面 action 獨立導出。

## Z-353｜四次轉移多項式共用純 jet 引擎（v2.26）

【PROVED（指定 split 純 jet）；KNOWN（Gaussian completing square、polarization、cubature）】T507：kR=ξ−dt+yq,kL=kR+t,pL=−q−t；V=d(1−d)t²+y(1−y)q²+2dy t·q，F×K 兩 placement，取4次轉移、乘1−V+V²/2。15個 unisolvent 時間多項式節點；a4 主符號校準、a²b² 二次外部/強制 Hessian。P_der=83U0/320，metric/fiber 尚未算。6變數21二次單項式；不把兩 inserted momenta 合併。

## Z-354｜MM/M tracefree Hessian 配對（v2.26）

【PROVED（指定 pure-jet）；CONDITIONAL（繼承 contacts、IBP）】T508：兩個21維 Bianchi 核，十方向分解，raw −23/1440 ||H_tf||²，接觸 −17/1440；remainder −1/240，J=3/16。純 A/B、混合與 isotropic trace 重現。

## Z-355｜MM/M 對稱四次 mark 純導數（v2.26）

【PROVED（指定 pure-jet）；CONDITIONAL（contacts）】T509：單方向 b4 四次多項式 polarization (F4(p+t)+F4(p−t)−2F4(p)−2F4(t))/12。TF/trace ratios −1/1440,−1/1920，raw −S/40，sym contact −17S/240；ordered extra Q=−13/96，G_known=7/160。trace/TF 交叉零；不等於全部 G。

## Z-356｜第九通道待求式（v2.26）

【CONDITIONAL（繼承 sewing 及指定 lift）】T510：P_geom=A_g WI+B_g U0+C_g M，P_mat=A_g WI+(77/960+B_g)U0+(2/15+C_g)M；c2_rem=179/7680+(−B_g+2C_g)/8。Qd′=1583/11520+B_g/4+C_g−16τ_geom/3−G_rest。6正式程式 21+4+5+90+93+26=239 assertion executions（含重複 Bianchi、矩陣/日誌以外之算術等，非獨立定理數）；未重跑歷史全套。第九未完成，前八−92137/17280不變。B_g,C_g、τ_geom、G_rest、其餘通道、完整 curved EH/GB、HV/MS/BRST、物理雙迴圈、全階及首創性 OPEN。下一步合併 trace/mixed first geometry，同端 Hessian 須保留 Christoffel/connection。

## Z-357｜MM/M 外部二次探針的條件 Gaussian 共用橋（v2.27）

【PROVED（指定 split local lift）；KNOWN（conditional Gaussian, Wick）；CANDIDATE（首創性未核查）】T511：E[K|Y]=−YY/(4u²)+δ/(2u)，E[J|Y]=YYY/(8u³)−(δY+δY+δY)/(4u²)。共同積分 Hessian −W4/12、gradient W6/20−δW4/12。完整框架、Christoffel、bundle 梯度/Hessian 的外部修正 P_ext=WI/96−61U0/480−23M/240，τ_ext=−7/4608。非全部一階幾何。155 精確斷言；獨立符號座標 differentiation 和另一套縮併交叉校準。

## Z-358｜二次頂點的六種位置與共用座標 jet 引擎（v2.27）

【PROVED（T505 flat polynomial identity、指定協變 IBP/symmetric Hessian lift）；CONDITIONAL（完整曲面 EH 頂點）】T512：F(h,−k−f,k)=F(h,k,f)。左 I,I／F,F／I,F，右 A,A／I,I／A,I；保留兩個 compulsory weak derivatives。D_U=∂+score，先微分再 X=0；同端 Hessian 加負 Christoffel、對稱 ∂A（只在 A 線性反對稱係數時為零）。真實座標 trace 校準重現 T507 83U0/320，29 blocks / 2418 patterns。不沿用第八通道兩個線性頂點。首創性未確認。

## Z-359｜MM/M 一階幾何 trace 與混合投影合併求值（v2.27）

【PROVED（指定 local lift 的不變量縮併）；CONDITIONAL（T510 graph sewing）】T513：P_geom=3WI/32−169U0/960−23M/120，τ_geom=−7/5760；外部獨立子程序相符。P_mat=3WI/32−23U0/240−7M/120，c2_rem=−1/384，Qd′=−793/8640−G_rest。109成功斷言及252第一幾何座標比較。三個係數由同一算子，不分別重建。

## Z-360｜兩個導數 Hessian 幾何切片（v2.27）

【PROVED（指定 pure trace-Hessian/local lift）；CONDITIONAL（繼承 ΔW 及 IBP）】T514：G_markH=11/128，G_geometryH=−5/256。後者在二次端點 Hessian 保留 sym ∂A（三次連接導數）。每 mode 74 精確斷言及252座標 oracle；兩個 curvature jet 角色不可交換計數。首創性未確認。

## Z-361｜雙梯度幾何切片（v2.27）

【PROVED（指定 local lift 與 Bianchi 空間）；CONDITIONAL（繼承 ∫D=∫S/2）】T515：兩個梯度槽獨立保留，對稱 ∂A 不能省略，density=7D/160，G_grad=−7/160。85斷言及252獨立座標 oracle。三導數幾何切片合29/1280。

## Z-362｜MM/M 二次代數熱振幅與真實世界函數（v2.27）

【PROVED（指定 inherited scalar expansion 之精確縮併）；CONDITIONAL（完整幾何與 graph matching）】T516：VVM −1/50，volume 1/300，heat H −1/80，heat D 0，world2 67/900，合163/3600。三普通/插入線皆 mixed vector，無 E ordinary 負 scalar-like 配對；兩端導數不得丟。219斷言（時間 primitive/不變量/heat trace）。未做完整二階獨立座標 oracle，首創性未核查。

## Z-363｜二階純度規框架與 Christoffel 的完整命名切片（v2.27）

【PROVED（指定 radial Jacobi/coordinate Hessian expansion 及有限縮併）；CONDITIONAL（完整圖）】T517：e2=7f²/10，G2=2fG1−4/5 derivative(f²)，真 frame、不同槽 frame 乘積、真 Christoffel、frame×Christoffel 全列出；未含 Christoffel×bundle。G_endpoint2=−169/4800。44精確斷言；未做獨立二階座標 oracle。

## Z-364｜純量相位平方與跨線/端點乘積（v2.27）

【PROVED（指定 scalar product census 及有限縮併）；CONDITIONAL（完整圖）】T518：φ²/2、不同線 φ_iφ_j、φ×frame、φ×Christoffel，先對完整相位微分再 X=0。G_scalar_phase_products=−119/2880，44精確斷言；本輪純代數 scalar 總 −1/32。未做獨立二階座標 oracle；不含 bundle。

## Z-365｜第九通道剩餘纖維幾何總帳（v2.27）

【CONDITIONAL（繼承 graph sewing 與 scalar expansions）；OPEN（完整物理圖）】T519：G_known=9/256，Qd′=−575/6912−G_bundle−G_audit。G_bundle 尚含真正二階 transport、三次 connection 及其 sym derivative、兩個非交換一階 bundle factors、metric×bundle（含同端 Hessian Christoffel×connection）。G_audit 保留全級審計修正。1851成功斷言含重複/矩陣/時間/日誌，非獨立定理數；三 derivative oracle 初始來源切割錯誤留痕後修正，subset log 排除，歷史未全重跑。第九尚未封閉，前八條件−92137/17280不變。其他 r1/r0、完整曲面 EH/GB、HV/MS/BRST、物理雙迴圈、全階及首創性 OPEN。

## Z-366｜第九通道真二階纖維輸運與三次座標連接（v2.28）

【PROVED（指定 local lift 的有限有理縮併）；CONDITIONAL（T498 幾何公式及圖匹配）；CANDIDATE（首創性未核查）】T520：O2=2O、K2=2K，P2=O2(a+c,δ)/72−[O2(U,a)/3+O2(V,a)/6−O2(U,c)/6−O2(V,c)/3]/96，A3=−K2 A1/24。六配置先微分後 X=0，保留同端對稱 ∂A3。G_true=−409/3840；44精確斷言，另 T523 獨立矩陣座標核對。不是完整熱核重建。

## Z-367｜非交換纖維乘積的有序 jet 遞迴與外部 Hessian（v2.28）

【PROVED（形式遞迴與指定有限縮併）；KNOWN（協變導數 Leibniz 法則）；CONDITIONAL（圖匹配）；CANDIDATE】T521：T'_k=D_iT_k+A_i T_{k−1} 或 D_iT_k−T_{k−1}A_i，矩陣鏈 prepend/append，二次頂點同端 pair sym。保留外部 Hessian 的 {A_i,A_j}/2（A,A Q=−1/16）。同段平方與真二階 transport 分離。G_pure=−97/480；99精確斷言。F,A 零由六配置所限，非通用消失。

## Z-368｜二次頂點 metric×bundle 混合乘積（v2.28）

【PROVED（指定幾何展開的有理縮併）；CONDITIONAL（完整物理圖）；CANDIDATE】T522：scalar phase×P1 先乘再全微分，每個 frame 替換槽；同端負 Christoffel 將 Hessian 化成 covariant gradient，包含外部 G1 A1（投影 1/24）。G_mixed=83/384；121精確斷言。無第二次接觸恢復。

## Z-369｜獨立非交換局部 jet 及矩陣鏈審計（v2.28）

【PROVED（squarefree jet 導數係數法與有限測試）；CONDITIONAL（繼承曲率幾何）；OPEN（完整獨立圖）】T523：每微分槽獨立 nilpotent perturbation，矩陣係數有序乘積；228獨立座標矩陣比較（198非零），84 mixed endpoint（18非零 Christoffel），384矩陣鏈加43清單。初始 oracle 混用 K2 與 K 的 /12 倍數，改 /24 後通過，留失敗日誌；積分值不變。形式階數清單 M4G0,M2G2,M1G3,M0G4；不能外推成物理圖完整性。

## Z-370｜第九通道條件候選殘數（v2.28）

【CONDITIONAL（繼承 split weak 局部 lift、縫合）；OPEN（完整圖及物理重整化）】T524：G_bundle=−71/768，G_known=−11/192，Qd′=1/108−G_audit。若 G_audit=0，九區塊候選 −30659/5760；八區塊正式沿用 −92137/17280，不先結算第九。1047次新成功斷言含重複與日誌，非獨立定理數。完整 scalar 二階 oracle、全圖 ordered/weak、curved EH/GB、HV/MS/BRST、其他 r1/r0、物理雙迴圈、全階及首創性 OPEN。


## Z-371｜測地線能量二次變分與 Jacobi determinant（v2.29）
【PROVED（指定 RF algebraic C² jet）；KNOWN（測地線變分與 Jacobi 法）；CANDIDATE（未查首創性）】T525：由直線度規積分及變分位移 η''=−(a+c)/3，E2=−(|a|²+|c|²+4a·c)/180，熱核 phase2=−E2/(4t)；VVM +tr K2²/1440、volume −tr K2²/720。與 T516 一致，不含任意曲率導數 jets。

## Z-372｜四維 Weyl Laplacian 及粗熱核輸運遞迴（v2.29）
【PROVED（有限二次 Weyl 恆等式）；KNOWN（熱核遞迴）；CONDITIONAL（自伴粗 Laplacian、RF jet）】T526：Δ tr K2²=24W|v|²；10基底與45基底和為二次型完整驗證。b1^(2)=(ΔVVM+ΣA1²)/3（對稱纖維部分，低階 RF jets 為零），H、D 重現 T516。非完整物理算子。

## Z-373｜二階 Christoffel 與 delta trace pruning 的安全判準（v2.29）
【PROVED（指定稀疏生成器與 RF Weyl）；CANDIDATE（首創性未核查）】T527：獨立 g inverse 與 Christoffel 定義核對 G2；delta+Wick graph 的所有 tensor slots degree=1、aux degree=2，因此重複 Weyl label 是獨立內跡，不能連接外部張量。9288非零 monomial incidence 通過，42組。可防止錯誤刪除非零 Weyl 分量。對任意未驗生成器不可直接沿用。

## Z-374｜二次外部頂點的 ordered/weak bridge（v2.29）
【PROVED（共同規約、完整協變 bitensor、∇T=0）；KNOWN（分部積分）；CONDITIONAL（實際局部 lift 匹配）】T528：T501 bitensor 等式可施外部 Hessian 及共同 cutoff；ordering-only correction 在上述前提為零。不能令全部 G_audit=0；未獨立重算第四階整張圖。

## Z-375｜第九通道獨立審計仍未閉合（v2.29）
【CONDITIONAL；OPEN】T529：1550完成斷言、42生成器組/9288 incidence monomials 分列；獨立完整 scalar product oracle 逾時，12個零比較排除成功數。Qd′=1/108−G_audit 不變，八區塊 −92137/17280 不變。保留失敗/逾時紀錄。尚需獨立圖縮併與積分、物理 lift、接觸/縫合、HV/MS/BRST、其他通道與全階證明。


## Z-376｜高斯共軛 Leibniz 標記遞迴（v2.30）
【PROVED；KNOWN（高斯導數及 Leibniz 法）；CANDIDATE（應用首創性未確認）】T530：用 score 與常數二階 log derivative 遞迴，對標記子集分配 P 的導數。六配置 72 精確比較（45 非零），完成舊逾時座標 oracle。

## Z-377｜直接座標高斯矩遞迴與時間多項式接口（v2.30）
【PROVED；KNOWN（高斯分部積分）；CANDIDATE（應用）】T531：四獨立坐標對的二元矩 M_ab=(a−1)v_Z M_{a−2,b}+bc M_{a−1,b−1}，可在多項式環直接取期望，無需 delta/Wick pairing 枚舉。固定時間模質數 8/8 比較。模運算不能代替有理數證明。

## Z-378｜T517–518 整個時間單純形的獨立座標積分（v2.30）
【CONDITIONAL（指定 local lift）；PROVED（給定多項式的有限精確積分）】T532：每線 t^5 補分母，X=0 前微分，直接高斯矩再除共同分母。純與混合探針兩類總積分 4/4 一致；未逐個重算所有來源。初始 ring shadow failure 已修正，非對角 holdout 逾時排除。

## Z-379｜T516 振幅與真正二階世界函數整個單純形積分（v2.30）
【CONDITIONAL；PROVED（指定多項式積分）】T533：五類 VVM/volume/heat H/heat D/world2，兩探針十項精確整體積分重現舊值。共同頂點與熱核假設沿用，不等於物理算子驗證。

## Z-380｜純量投影獨立重現與第九通道未結案（v2.30）
【PROVED（O(4) parity-even quartic invariant space）；CONDITIONAL；OPEN】T534：S,Z 兩不變量、獨立兩探針反演得 G_scalar=−1/32。94 項成功比較分列。Qd′=1/108−G_audit 保持；bundle、mark、contact/sewing、物理 lift 仍待獨立審計，前八小計不變。學術首創性未核查。


## Z-381｜非交換有序字串座標 jet 遞迴（v2.31）
【PROVED（形式多項式及矩陣代數）；KNOWN（乘積法則）；CANDIDATE（應用首創性未核查）】T535：左右端點分別 prepend/append 六個反對稱基底 O_p；保留 ordered word，不假設交換；微分後再 restrict X=0。直接座標高斯矩接口。

## Z-382｜真正二階輸運及有序第一纖維的直接積分（v2.31）
【CONDITIONAL（既定 local lift）；PROVED（指定多項式積分）】T536：兩組探針、28來源比較（含零）重現 T520–521，Q_true=−409/3840、Q_pure=−97/480；沿用幾何與頂點假設。

## Z-383｜度規與纖維混合乘積的直接積分（v2.31）
【CONDITIONAL；PROVED（指定多項式積分）】T537：分離 scalar 與 bundle 一階，完整相同/不同鏈積分；兩 probe aggregate 比較 Q_mixed=83/384；G_bundle=−71/768。未分離 T522 個別子項。

## Z-384｜曲率標記與純幾何 Hessian 的直接積分（v2.31）
【CONDITIONAL（T514 trace/representation restriction）；PROVED（指定多項式積分）】T538：標記因子在外，完整微分幾何 f,A；28來源比值比較重現 G_markH=11/128、G_geometryH=−5/256。初始 geometryH 兩次 timeout 保留，分離一階後四次最終成功。

## Z-385｜第九通道候選未變及剩餘審計（v2.31）
【CONDITIONAL；OPEN】T539：58 distinct comparisons（14初始重複不計）。Qd′=1/108−G_audit；八區塊小計不變。T515 gradient×gradient、純導數、contact/sewing、完整 weak lift、物理匹配及全階仍 OPEN；首創性未核查。


## Z-386｜Bianchi 曲率梯度的座標積分（v2.32）
【PROVED（給定多項式積分）；CONDITIONAL（原規約及不變量）】T540：三組 Bianchi 一階 jet，D=−2,−2,−10；21 來源比較重現 G_grad=−7/160；mark 在微分外、geometry 在內。

## Z-387｜純導數 Taylor–Gaussian 直接積分（v2.32）
【PROVED（給定多項式積分）；CONDITIONAL（表示限制及 IBP）】T541：T507–509 12 比較，P_der=83U0/320、Hessian −23/1440、sym4 TF/trace −1/1440,−1/1920。

## Z-388｜一階幾何三矩陣方向及混合投影（v2.32）
【PROVED（給定多項式積分）；CONDITIONAL（O(4) equivariance）】T542：十組精確積分80比較重現 P_geom=3WI/32−169U0/960−23M/120、τ_geom=−7/5760。兩次初始 timeout 排除。

## Z-389｜MM/M 固定接觸實際重算及縫合總帳（v2.32）
【CONDITIONAL；KNOWN（RNC、IBP、Ward）】T543：實際舊 RNC operator code 重算後加權，23顯式比較；P_contact=43U0/240−2M/15、τ_contact=1/320；G=−11/192，殘數1/108，未重證 physical sewing。

## Z-390｜第九區塊指定局部模型結算（v2.32）
【CONDITIONAL；OPEN（物理匹配）】T544：Q_local=1/108，九局部區塊 −30659/5760；完整物理 Q=1/108−G_audit，不能令未證的匹配差為零。136顯式比較不是獨立定理數；歷史未全重跑，首創性未核查。


## Z-391｜通道普查與依賴導向審計（v2.33）
【PROVED（指定通道計數）；CONDITIONAL（局部物理規約）】T545：9/15局部結算，4 r1+2 r0 尚未結算；EE/M 結構零。不以測試次數代替證明，依賴未改變不重跑。

## Z-392｜六個剩餘通道的固定接觸線性映射（v2.33）
【CONDITIONAL（既有單位接觸、Ward、縫合）；KNOWN（線性重組）】T546：同一線性映射批次給出 Q3_outer、物理 marker 接觸、lower restore、矩陣 P、tau、Hessian ratio。未完成新 raw curved 殘數；首創性未核查。
## Z-393｜共用混合頂點轉錄反例與依賴失效（v2.34）
【PROVED（在 T505 原始係數與 flat vertex 規約下）；KNOWN（極化）】T547：ΔF=8(hk⊗p−hp⊗k)；非對角 h,p,k 反例；修正 vm distinct mixed slots。第九原結算失效，依賴項重開。不是全曲物理推導。

## Z-394｜r0 雙二次頂點純轉移批次（v2.34）
【CONDITIONAL（既有頂點、RF 規約、表示論、縫合）】T548：三個二次多項式共用四階 transfer Gaussian functional；P_der=9U0/8、pair=-1/24、fourth TF=-1/72、trace=-1/96、J=-5/16、G_known=53/240；未完成 curved geometry。

## Z-395｜第九純導數依賴修復（v2.34）
【CONDITIONAL（指定純 jet）；OPEN（幾何重算）】T549：P_der=53U0/320、pair=-23/1440、fourth TF=1/960、trace=1/1280、G_known=-13/160；舊 1/108 不再列可靠局部結算。首創性未核查。

## Z-396｜反對稱頂點差量與雙端多線性修復（v2.35）
【PROVED（指定對稱槽及線性積分）；KNOWN（多線性）】T550：D_mn=−D_nm，對稱 Hessian 縮併為零；雙端差量含 I(D,D)。不推論完整曲背景頂點。

## Z-397｜第九幾何差量批次（v2.35）
【CONDITIONAL（指定 lift、表示論）】T551：十組差量精確積分，P_geom=3WI/40−67U0/960−29M/120，tau_geom=1/2880，九項和 −1/30；兩組獨立座標 spot 11 比較。非全部修正項的端到端獨立證明。

## Z-398｜第九局部修正結算（v2.35）
【CONDITIONAL；OPEN（物理匹配）】T552：G=−11/96，Q_local=49/4320，九區塊條件和 −30647/5760；舊 1/108 僅歷史。高階差量全量獨立座標重算未完成。

## Z-399｜雙端點九配置座標積分（v2.35）
【CONDITIONAL（既有 RF、頂點和規約）】T553：兩組探針四比較支持 r0 P_der=9U0/8；新增雙端點槽位生成器，曲幾何尚 OPEN。首創性未核查。


## Z-400｜雙二次頂點九配置共用第一幾何權重（v2.36）
【PROVED（固定張量下的線性合併）；CONDITIONAL（指定 lift）】T554：先合併 W_ij，再縮併兩個修正後的頂點；時間分母及精確積分規約沿用 T513。非完整曲背景頂點證明。

## Z-401｜第十四通道二階幾何與混合投影（v2.36）
【CONDITIONAL（局部模型及 O(4) 不變量空間）】T555：P_geom=−13WI/48−17U0/48−7M/24，τ_geom=−17/2304；三組 Weyl 探針一致，外部場 identity 兩項獨立座標積分。其他三線未獨立座標重算。

## Z-402｜第十四通道剩餘四階幾何式（v2.36）
【CONDITIONAL（接觸與縫合）；OPEN（G_rest）】T556：Q_local^(14)=−647/960−G_rest；不列為已結算。第九修正候選不變，首創性未核查。


## Z-403｜雙二次頂點 Hessian 標記與共用權重（v2.37）
【PROVED（有限和聚合）；CONDITIONAL（指定 lift）】T557：相同 delta key、時間冪、協方差類型先加權後積分等價；保留同端對稱連接導數。

## Z-404｜第十四 Hessian 幾何部分結算（v2.37）
【CONDITIONAL；OPEN】T558：markH=−9/16，geometryH 已完成三位置 −211/960；14 來源三探針一致。第二插入線 geometryH 未完成，非獨立完整物理證明。

## Z-405｜第十四剩餘式更新（v2.37）
【CONDITIONAL；OPEN】T559：Q_local=13/120−G_R,H−G_other；不可把未知修正當零。


## Z-406｜Wick 枚舉前同型標量單項式聚合（v2.38）
【PROVED（有限和線性性）；CONDITIONAL（繼承局部規約）】T560：同 delta 多重集合、座標槽多重集合、時間冪的單項式先合併係數，不重排矩陣因子。

## Z-407｜第十四通道完整 Hessian 幾何（v2.38）
【CONDITIONAL】T561：R geometryH=−373/1920；geometryH=−53/128；兩類 Hessian 共−125/128。三探針一致，非獨立物理證明。

## Z-408｜第十四通道曲率梯度交叉（v2.38）
【CONDITIONAL】T562：在繼承梯度提升下 G_grad=11/24。三組 Bianchi jet、八來源精確積分一致；未獨立推導完整物理圖。

## Z-409｜第十四通道剩餘代數幾何式（v2.38）
【CONDITIONAL；OPEN】T563：Q_local=−299/1920−G_alg。未知量不能置零。九候選49/4320不變。


## Z-410｜第十四通道熱核振幅及部分世界函數（v2.39）
【CONDITIONAL】T564：振幅及體積 121/360；世界函數 L、F 各 7/450，R 尚 OPEN；13 來源三探針一致，非獨立物理證明。

## Z-411｜第十四通道剩餘代數幾何更新（v2.39）
【CONDITIONAL；OPEN】T565：Q_local=−15061/28800−G_R,world2−G_other，未知不可置零。

## Z-412｜有限縮併與時間矩聚合交換律（v2.40）
【PROVED；既有有限和原理的實作】T566：按 delta 分割及時間矩分組，先整數縮併後聚合有理數時間多項式；僅同張量槽位可合併，帶輔助閉環須另計因子。五組獨立合成分組參考通過。未宣稱首創。

## Z-413｜第十四通道二階世界函數完整結算（v2.40）
【CONDITIONAL；OPEN】T567：R=1/75，world2=2/45；振幅加世界函數137/360；Q_local=−3089/5760−G_other。三探針完整積分；五類剩餘幾何和物理匹配仍 OPEN。


## Z-414｜含輔助閉環的縮併聚合（v2.41）
【PROVED；既有有限和與 delta 約束的實作】T568：無正式槽的每一實際出現的連通分量乘 D=4，正式槽位置與矩陣順序不變。六組獨立合成圖比較通過。

## Z-415｜第十四通道二階框架與 Christoffel（v2.41）
【CONDITIONAL】T569：四來源三探針精確積分，G_endpoint2=−13/180；不是完整物理圖證明。

## Z-416｜第十四通道純量相位乘積（v2.41）
【CONDITIONAL；OPEN】T570：四來源 G_phase=−7/240，Q_local=−167/384−G_bundle−G_audit。尚缺三類纖維幾何與完整物理匹配。


## Z-417｜第十四通道真正二階纖維輸運（v2.42）
【CONDITIONAL】T571：四位置精確投影總量 −297/640，三探針一致，繼承 T520 局部連接規約。

## Z-418｜第十四通道非交換一階纖維乘積（v2.42）
【CONDITIONAL】T572：四個同位置及六個跨位置，總量 169/192，保持矩陣鏈順序。

## Z-419｜第十四通道度規–纖維混合（v2.42）
【CONDITIONAL】T573：相位、框架、Christoffel 各四位置，總量 −9/32。未獨立重建物理頂點。

## Z-420｜第十四通道全命名切片總帳（v2.42）
【CONDITIONAL；OPEN】T574：G_bundle=259/1920，Q_local=−547/960−G_audit。未知修正不得假定零，完整物理匹配及全階未證。


## Z-421｜EI/even 四維跡端點映射（v2.43）
【CONDITIONAL／平坦多項式辨識】T575：324 組 unisolvent raw vertex 比較，β=4(p^Thp+p^Thk+k^Thk)，c/u/v 十項表。完整曲背景未證。

## Z-422｜EI/even 雙端點純轉移（v2.43）
【CONDITIONAL】T576：L/R 端點雙線性，4 個 principal 與3組 trace matrices，P_der=9U0/4。採用兩種 GB orientation 平均的指定局部 lift。

## Z-423｜EI/even Hessian 及四階純導數（v2.43）
【CONDITIONAL】T577：pair −7/72、fourth TF −7/432、trace −7/576；既有縫合下 J=−25/16、G_known=−29/80。尚非完整殘數。

## Z-424｜命名源覆蓋與共享前提（v2.43）
【KNOWN；OPEN】T578：26 個命名位置標籤齊備不代表物理完備；G_audit 保留。第十五尚須 E/scalar 勢能及幾何，其他候選未重跑。


## Z-425｜EI/even 勢能路由及三次勢能（v2.44）
【CONDITIONAL】T579：EI 張量半線、普通 ST 與跡塊分離；六項 Q3，物理標記 2 時 −13/8；三探針、純外部校準。完整曲背景未證。

## Z-426｜EI/even 線性勢能標記跡矩陣（v2.44）
【CONDITIONAL】T580：P_i=WI/72−U0/3+M/12；P_f=WI/24−3U0/8−M/4；四探針、16 縫合恆等式。未求徑向零階及其餘幾何。

## Z-427｜勢能分流共用接口（v2.44）
【KNOWN；OPEN】T581：第十一可共用代數分流而非數值。保留端點與內動量差異，不重跑歷史通道；物理匹配及全階未證。


## Z-428｜EI/even 線性標記混合投影（v2.45）
【CONDITIONAL】T582：tau_i=1/480、tau_f=−23/960，兩標記為2時混合貢獻7/30。保留兩自由動量槽，沿用原始 EH 頂點及既有不變量規約。

## Z-429｜EI/even 二次標記乘法與零投影非零算子（v2.45）
【CONDITIONAL】T583：四基底 K1–K4 的三組乘法矩陣；H_if=5K1/144+K4/48，tr(RH_if)=0 並非 H_if=0；Q3 已包含縫合，不重複加入。

## Z-430｜六因子徑向提取及條件總帳（v2.45）
【KNOWN；CONDITIONAL；OPEN】T584：Wick 有限和得 F2−VF3；局部部分式 −589/240+c0+2c1+4c2−2L_rad,i−2L_rad,f。徑向張量與未標記幾何未完成。


## Z-431｜EI/even 徑向兩標記的方向分流與時間積分（v2.46）
【KNOWN；CONDITIONAL】T585：四段 Gaussian routing，iL/iR 分開；三維單純形四頂點與重心的二次精確求積。指定局部延拓，不是曲背景物理證明。

## Z-432｜EI/even 線性內部標記純導數配對（v2.46）
【CONDITIONAL】T586：Li_der=21/32、Lf_der=−19/64，五曲率梯度見證、零轉移校準；保留 split weak 與協變 IBP。尚缺幾何 g_i/g_f。

## Z-433｜第十五通道標記徑向總帳（v2.46）
【CONDITIONAL；OPEN】T587：Q_local^(15)=−1523/480+c0+2c1+4c2−2g_i−2g_f；五未知量未設零，不重複加入固定接觸或三次勢能。未結算完整物理圖。

## Z-434｜有序常數標記的一階熱核縮合（v2.47）
【KNOWN；CONDITIONAL】T588：Duhamel 橋均值給出 t(ΦM+MΦ)/2，左右連接仍為 A M 與 −M A。Ricci-flat、固定 radial-frame 標記、線性幾何規約下普通無導數線的首階幾何為零；非完整物理圖。

## Z-435｜EI/even 徑向外部場及度規投影（v2.47）
【CONDITIONAL】T589：形式 derivative-score pair=−δ/2，外場 15 種配對；g_i,ext=−1/4、g_f,ext=−3/16。兩個度規探針辨識反號投影，非對角度規逾時，不算獨立驗證。

## Z-436｜EI/even 插入線有序纖維配對（v2.47）
【CONDITIONAL】T590：四探針、保留矩陣次序，g_i,fiber=−75/32、g_f,fiber=1/4。仍依既有局部 EH lift。

## Z-437｜第十五通道條件徑向總帳（v2.47）
【CONDITIONAL；OPEN】T591：Q_local^(15)=487/480+c0+2c1+4c2，額外審計修正 −2(Δg_i+Δg_f) 未設零。未標記幾何及完整物理圖 OPEN。


## Z-438｜EI/even 九配置原始頂點代換（v2.48）
【PROVED flat algebra；CONDITIONAL lift】T592：直接極化表代換，保留同端對稱及混合槽；單一純跡校準27/2。完整曲背景等價性 OPEN。

## Z-439｜EI/even 未標記一階幾何部分（v2.48）
【CONDITIONAL】T593：7/8來源，P_partial=53WI/288−59U0/96−M，tau_partial=−413/23040。56個跨探針係數比較，R metric OPEN。

## Z-440｜第十五通道待完成接口（v2.48）
【OPEN】T594：P_geom=P_partial+P_Rmetric、tau_geom=tau_partial+m_R/64。未標記高階與物理匹配不得省略。

## Z-441｜EI/even 未標記二階幾何與先縮併時間矩（v2.49）
【KNOWN finite sum；CONDITIONAL geometry】T595：各 placement 分開做整數張量縮併再合併時間矩；R metric=(7/288,−17/96,−1/6)，mixed/Z=161/360。8項 P_geom=5WI/24−19U0/24−7M/6，tau=−7/640。三組探針；物理匹配仍 OPEN。

## Z-442｜EI/even 外部低階條件總帳（v2.49）
【CONDITIONAL；OPEN】T596：P_mat=79WI/360−29U0/30−43M/30，tau=11/1920，c2=−19/80；Q_local=−119/120−G_rest−G_audit。在既有 T556 外部縫合假設下成立，內部 cubic 不重複加入。

## Z-443｜EI/even 純量四階振幅與世界函數（v2.49）
【CONDITIONAL】T597：Van Vleck 8/25，volume −103/900，world2 −23/900，合計9/50；8來源三探針，Q_local=−703/600−G_other−G_audit。剩餘四階及完整曲背景、全階、首創性 OPEN。

## Z-444｜EI/even ST／跡熱核曲率平方（v2.50）
【CONDITIONAL】T598：H/D 六來源，G_heat=7/15。ST 九維 O_ab 保持有序矩陣平方；跡分支只有純量部分。三探針，正常退出。

## Z-445｜EI/even 二階框架與 Christoffel（v2.50）
【CONDITIONAL】T599：四來源，G_frame=−749/4800；三探針，正常退出。沿用既有幾何提升。

## Z-446｜EI/even 部分相位與剩餘總帳（v2.50）
【CONDITIONAL；OPEN】T600：cross=1/24，phase_christ=1/72；兩項完整結果，外層後續逾時；phase_frame、phase_square OPEN。Q_local=−4429/2880−G_remaining−G_audit；完整物理匹配及全階 OPEN。


## Z-447｜EI/even 四階 Hessian 批次（v2.51）
【CONDITIONAL】T601：16 來源三探針；G_markH=−79/192、G_geometryH=−139/320。原始 EI 頂點與幾何曲率分開，保留同端 Hessian sym∂A。物理 lift OPEN。

## Z-448｜EI/even 曲率梯度交叉（v2.51）
【CONDITIONAL】T602：8來源，24探針值；G_grad=7/16，最後兩來源改顯式梯度張量縮併，保留失敗日誌。既有 Bianchi 與投影規約。

## Z-449｜EI 有序纖維鏈統一映射（v2.51）
【PROVED finite representation algebra；CONDITIONAL lift】T603：EI 每方向僅一 ST 側，LR 雙纖維結構零；每非外部 ST 鏈除4一次，矩陣次序保留，左插入整鏈轉置。12個單因子接口核對；G_true=−381/320，G_pure=1/48，G_mixed=9/8。兩組完整結果後 EXIT=124。

## Z-450｜相位消去與分子合併（v2.51）
【PROVED within specified local generator；CONDITIONAL geometry】T604：常數外場 r≠1 的普通導數項零，含 X 的相位平方 X^4 無法由兩個 X 導數消去；先作共同索引內跡並保存三個 placement 分子，合併除公分母。G_phase_frame=−5/36、G_phase_square=7/120。6 正常保存分子。

## Z-451｜第十五通道候選結算及通道級批次策略（v2.51）
【CONDITIONAL；OPEN】T605：G_remaining=−1537/2880，Q_local^(15)=−241/240−G_audit。8繼承、3候選、4未求；十一通道候選小計−39713/5760。52來源（51數值、1結構零），153最終探針值。保留未證明物理匹配、全階、首創性。每輪盡可能完成整通道、可行時多通道；有明確風險才重新核對已完成證據。


## Z-452｜r1 EI 有限 N 共用跡約化（v2.52）
【CONDITIONAL】T606：剝除內部 pair N 後，錨定−spectator 原始頂點縮併；有限 N polynomial heldout 與兩非對角端點比較。保留 parity、degree bound、raw Gram；不是完整曲背景 EH 推導。

## Z-453｜雙 EI 四因子轉移與 Hessian（v2.52）
【CONDITIONAL】T607：共用四次 simplex cubature，兩通道 P_der=−13U0/80、17U0/30；TF Hessian 1/180、−23/540；J=0、5/12；G_known=−29/120、−2/15。保留初始失敗日誌。

## Z-454｜r1 EI 共用常數勢能（v2.52）
【CONDITIONAL】T608：i/f/o 六組，Q3(2)=−11/20、91/120；11 i o² 的 E/rest 互消，不是零算子。四探針、共同 Beta moments。

## Z-455｜雙 EI 標記矩陣與殘數常數（v2.52）
【CONDITIONAL；OPEN】T609：Pi/Pf、tau、H_ii/if/ff 及 sewing；Q3+mix−2ΣL_cov=−3/8、317/720。仍缺徑向與未標記曲幾何，不結算。物理 matching、全階與首創性 OPEN。


## Z-456｜r1 EI 四因子標記徑向純轉移（v2.53）
【CONDITIONAL】T610：F1−VF2、左右路由，10 Li_der=3/16、11 Li_der=−19/64、Lf_der=−9/64；三 jet 相符，40 holdout calibration，保留初始正規化差異。徑向幾何 OPEN。

## Z-457｜雙 EI 未標記二階幾何（v2.53）
【CONDITIONAL】T611：共用 odd 4/even 6 placements；16來源三探針，10 P_geom=(−17/1080,119/720,1/18)、tau=1/80；11=(83/2160,−11/360,−7/90)、tau=−1/80。既有 split lift、表示分類未獨立證明。

## Z-458｜雙 EI 純量四階振幅（v2.53）
【CONDITIONAL】T612：16來源完整時間積分；10 G=13/225、11 G=104/675。不用一階 Weyl trace pruning 處理曲率平方。局部零投影不等於普遍算子零。

## Z-459｜雙 EI 殘數總帳（v2.53）
【CONDITIONAL；OPEN】T613：10 Q=−3671/7200−2g_i−G_rest−G_audit，11 Q=32557/21600−2g_i−2g_f−G_rest−G_audit。仍8繼承、3候選、4未求；不得以常數代替殘數。


## Z-460｜EI 共用框架、相位及表示熱核（v2.54）
【CONDITIONAL】T614：四槽16 scalar及12 H/D 來源，保留 vector/ST/scalar 表示與輔助閉環；三探針精確時間積分。

## Z-461｜EI 四階 Hessian 與 Bianchi 梯度（v2.54）
【CONDITIONAL】T615：32 Hessian、16 gradient 來源，以既有局部提升與三見證求值。

## Z-462｜四位置非交換纖維鏈（v2.54）
【CONDITIONAL】T616：兩通道52來源，40個一階張量鏈校準；bundle 10=1/24、11=−7/320。

## Z-463｜帶勢能標記的有序徑向鏈（v2.54）
【CONDITIONAL】T617：Duhamel 反交換子僅用於 phase，端點保留 OM、MO；40+27 calibration，g10_i=−7/16，g11_i=101/192，g11_f=−17/192。

## Z-464｜雙 EI 局部候選總帳（v2.54）
【CONDITIONAL；OPEN】T618：10 Q=−1/15−G_audit,10，11 Q=479/2160−G_audit,11；13/15已有局部數值（8繼承、5候選），僅12/13未求，完整物理匹配仍 OPEN。


## Z-465｜EM 有限維約化與四槽轉移（v2.55）
【CONDITIONAL】T619：有限 N 留出及主符號核對；兩個純導數矩陣 491U0/960、911U0/960。

## Z-466｜EM 內部標記矩陣（v2.55）
【CONDITIONAL】T620：Q3=-61/96、-463/480，45 sewing 比較；保留有序標記及零投影算子。

## Z-467｜EM 徑向及一階幾何（v2.55）
【CONDITIONAL】T621：四因子時間路由，16個一階來源、三探針；二階外場矩陣及接觸扣除。

## Z-468｜EM 四階純量與熱核（v2.55）
【CONDITIONAL】T622：44來源，三探針，保留不同纖維表示。

## Z-469｜EM Hessian、梯度與局部綁定勘誤（v2.55）
【CONDITIONAL】T623：48來源；常數外場與局部 Christoffel 綁定修復，舊受影響值作廢。

## Z-470｜EM 有序纖維與標記徑向鏈（v2.55）
【CONDITIONAL】T624：100來源；120直接有序鏈比較（118非零），非全圖獨立證明。

## Z-471｜十五通道局部候選齊備（v2.55）
【CONDITIONAL；OPEN】T625：Q12=215/432−G_audit,12，Q13=1681/2880−G_audit,13；名義小計−32591/5760，15/15有局部數值，完整物理匹配、其他圖部門、全階及首創性 OPEN。


## Z-472｜EH endpoint momentum elimination 的協變差（v2.56）
【PROVED under RF T259】T626：raw six-permutation EH、parallel metric coefficient、IBP ordered Hessian，與 sym lift 相差 curvature commutator。

## Z-473｜通用 EH endpoint 曲率接觸閉式（v2.56）
【PROVED under RF T259；首創性未核】T627：Δ_a=(tr b)R(a,c)/4+(tr c)R(a,b)/4−R(a,{b,c})/2−R(b,{a,c})/4−R(c,{a,b})/4；576抽象指標單項式 exact equality；保留 actual C convention。

## Z-474｜混合與跡端點非零反例（v2.56）
【PROVED local vertex；有限分量驗證】T628：18 raw Fourier、96 heldout，mixed Δ_h=−uᵀℛh v，Δ_c=−uᵀℛh v/2，internal trace 不可提前刪除。

## Z-475｜八個敏感區塊及 r0 雙接觸結構零（v2.56）
【PROVED within specified sequential local residue】T629：7免於此 endpoint commutator，8須對照；r0兩個 double-contact 的內圈 log 由 Ricci trace 零，單 contact 未求；r1 EE/even 雙項 OPEN。

## Z-476｜接觸與縫合依賴分離（v2.56）
【CONDITIONAL；OPEN】T630：T291 principal completion、T500 GB insertion ordering 與 EH endpoint difference 分開；保留15名義數值，不宣稱新物理總帳。下一步只做需要的差量。

## Z-477｜八區塊接觸二階符號（v2.57）
【PROVED under specified frozen sequential symbol】T631：共用 L/U=8Δ builder、有限 N 和角平均/shifted Gaussian 差量提取，8區塊均有非零見證；576比較、72維數留出、48 raw 元素核對。非完整 curved symbol，既有主線不重驗。

## Z-478｜r1 EE/even 雙接觸 sewing（v2.57）
【PROVED within prescribed local RF sewing；CANDIDATE graph application】T632：ST triple quaternion selection 使 E sewn trace 零，scalar 為 tr R⁴/16；δQ_double=−3/16。兩單接觸尚 OPEN，不是完整通道修正。

## Z-479｜r2 EE/even 無外導數接觸的第一 heat jet（v2.57）
【PROVED under inherited T294/T410 local lift】T633：u² inner log first relative grade、RF isotropic scalar/fiber phase 零，兩個 multiplication curvature marks 的 Taylor covariance；cubic invariant symmetry + IBP，得 δQ=Q[tr(R²N)/6−2tr(RN_i)/3−tr(RN_f)/3−tr(RN(ΔR,C))/16]。非原兩外導數幾何的零定理。

## Z-480｜r2 完整指定接觸差量及部分總帳（v2.57）
【PROVED local prescription；CONDITIONAL physical application；OPEN】T634：四投影 (−9/8,3/8,0,3/4)，δQ_r2=−31/64；與 double 合 −43/64。完整物理 subtotal 未確立，7個單接觸區塊 OPEN，名義−32591/5760不直接覆蓋。學術首創性未查證。

## Z-481｜共用二槽差量 heat sewing（v2.58）
【PROVED under specified local lift；既有規約】T635：I/C/O Taylor placement、六種導數 pairing、精確 Wick-simplex；二槽 first scalar metric 由 RF trace 消去；14 placements，12 time checks。非完整物理升階。

## Z-482｜GB-only 兩槽接觸縮減（v2.58）
【CONDITIONAL local residue】T636：r1 MM/M δ=1/48，EI/even δ=1/36；曲率梯度與纖維 Q 為零，原始符號/非對角及 Bianchi 探針比較。

## Z-483｜EM anchor spectator 約化（v2.58）
【PROVED on specified source sector；finite-N verification】T637：W_eff=diag(w_a μ_a)−2(μt)(μt)^T，spectator multiplicity N−1；24完整矩陣及2 N0 comparisons。不得用於任意 graviton sector。

## Z-484｜五個 r1 單接觸差量結算（v2.58）
【CONDITIONAL local values】T638：EE/even −1537/2304、MM/M 1/48、EI/even 1/36、EM/M −107/256、EM/even −349/1152；共 −1543/1152。不含 double。

## Z-485｜四槽幾何與 r0 trace average（v2.58）
【PROVED under inherited local Taylor/trace prescription】T639：6 placements，完整 δ partitions 和 4^ℓ auxiliary loops，first-N trace average；16完整矩陣比較。metric 不適用二槽消失。

## Z-486｜兩個 r0 單接觸差量（v2.58）
【CONDITIONAL local values】T640：MM/M 23/192，EI/even 175/192，共33/32，雙接觸 zero 依 T629。正式日誌 normal exit。

## Z-487｜八區塊端點修正總帳（v2.58）
【PROVED arithmetic under specified local prescription；physical OPEN】T641：新 −355/1152，全部 endpoint −1129/1152，條件 subtotal −9559/1440。八區塊已命名差量齊備；尚未證明未被其他部門吸收；完整物理、HV/MS/BRST、全階與首創性 OPEN。


## Z-488｜GB 完整弱形式（v2.59）
【PROVED under T55】T642：EE、ME、IE、MM 原始 Hessian 的協變分部積分；不重複加入 T500 ordered/sym difference；II 僅 T245 指定商投影零。

## Z-489｜正 proper-time 圖形端點修復等價（v2.59）
【PROVED under T259/T627, common regulator】T643：V=S+Δ 逐頂點代入光滑熱核，same-kernel asymptotic extraction 線性；完整歷史數值匹配仍 OPEN。

## Z-490｜共同 principal completion 差中抵消（v2.59）
【PROVED within specified local order and shared completion】T644：端點替換不改 quartic/third-order coefficients，C_J/C3 於新舊差相消。八代表 source 路由檢查不是完整語義 audit。

## Z-491｜逐通道 corrected ledger / compatible-lift mapping（v2.59）
【CONDITIONAL numerical】T645：十五通道逐項 CSV，−9559/1440；在 T236/237 同一 lift 假設下 bare/forest/prepared mapping。未證明 HV/MS。

## Z-492｜positive-z raw zero-order 提取（v2.59）
【PROVED algebra under T286–288；raw coefficients OPEN】T646：H−H_hat=19WI/72−19U0/48+19M/12；Q=b_hat/12−c_hat−931/576；只需額外 weight-two curvature，保留原始 q 路由及所有 first geometry。48 矩陣核對，未求兩個 raw coefficients；首創性未查。


## Z-493｜positive-z 標記方向 exact residue 與維數多項式（v2.60）
【PROVED within frozen degree scope】T647：n=D−5、formal D=4 角矩及獨立 Schwinger Beta 公式；三條 propagator 至多6自由 spectator labels、角矩額外2/3，degree bound8/9。

## Z-494｜positive-z EH endpoint frozen contact（v2.60）
【CONDITIONAL numerical】T648：兩端消去 ordinary field 的同一 sym lift，Delta Hhat=−13WI/144−7U0/48−5M/12，Delta Q+=233/576。

## Z-495｜positive-z inner potential marks（v2.60）
【CONDITIONAL numerical】T649：inserted pair Hhat=−307WI/720−61U0/60−8M/15；ordinary Hhat=−3WI/160−63U0/80−33M/20；非對角 holdout 三類一致。

## Z-496｜positive-z frozen ledger（v2.60）
【PROVED arithmetic; full integral OPEN】T650：Q_+=473/576+b_rest/12−c_rest，保留一階幾何與 compulsory Weyl jet，q=0 小計不變。首創性未查。

## Z-497｜genuine RF Hessian 的 trace-only projection（v2.61）
【PROVED under T288 and natural weak extension】T651：Sym²V⊗W_+ 的 (2,0) multiplicity one 來自 derivative trace，RF differentiated Bianchi 排除 (1,1)，故 symmetric endomorphism jet=αΔℛ、a_jet=c_jet=0。auxiliary trace-only jet 不是 genuine RF jet。

## Z-498｜positive-z two-transfer weak kernel 的精確矩（v2.61）
【PROVED under specified flat weak-lift routing】T652：V_L(l−k,p+k)、V_R(l,p)、B2(l−k,l)，三 denominator；角法和獨立 Schwinger simplex moment提取 q²t²；−ΣF_a/4 為 trace-only Taylor coefficient。

## Z-499｜compulsory Weyl Hessian exact continuation（v2.61）
【CONDITIONAL numerical】T653：十個 n=0..9 資料、n=10留出，保守 degree≤9，α(n) exact polynomial；α(−1)=−19/96。pure quaternion subgroup 允許 axis0 trace recovery，mixed holdout 另算四軸。63,659 monomial comparisons 不是獨立物理積分。

## Z-500｜positive-z Laplacian cancellation（v2.61）
【PROVED arithmetic under T646/T653；complete geometry OPEN】T654：Hhat_jet=−19Δℛ/96 恰與 principal completion Laplacian 相消；Q_+=265/288+b_geo/12−c_geo。q=0 subtotal unchanged。首創性未查證。


## Z-501｜anchored world-function phase 的單時間標記約化（v2.62）
【PROVED within frozen scalar slice】T655：X=0 兩個 X derivatives 必要，平坦 IBP 消去左外場，RF trace 消失，replacement=(t/3)Q_mn C2_m b n d l^b l^d；不可對其他 geometry 不補 contact 切換路由。

## Z-502｜Weyl transverse Hessian 消除 Gaussian derivatives（v2.62）
【PROVED within RF frozen scalar slice】T656：K=C2·r·r，Kr=0、trK=0，故固定 K 的 contracted second momentum derivative 只作用於 polynomial。非基點線的 world phase → (e/6)K:∂²(W B W V)。兩組 exact quartic matrix oracle 支持實作。

## Z-503｜positive-z 三線 world-function exact residue（v2.62）
【CONDITIONAL numerical】T657：spectator labels ≤4、moment extra degree≤2，degree bound6，三線 Hhat_world=−23WI/432−71U0/144−31M/144，ΔQ=301/1728，Q_+=1891/1728+b_remaining/12−c_remaining。獨立完整曲背景積分仍 OPEN。

## Z-504｜左端消元路由 frozen contact 差額（v2.62）
【CONDITIONAL numerical and exact route ledger】T658：Δ_L−Δ_R one-end replacement，ΔHhat_route=WI/144−U0/24−M/48，ΔQ=5/288；獨立保留，僅在新路由完整 first geometry 下使用。未加現有總帳；其餘完整匹配、全階、首創性 OPEN。

## Z-505｜positive-z radial-section rational derivative（v2.63）
【PROVED local derivative identity；CONDITIONAL numerical】T659：Y fiber connection 轉為 ∂f，∂f(L/f²)=−∂p V/f²+2r_b V/f⁴，192 local oracle assertions；Q=−575/1152。

## Z-506｜Weyl frame-marked denominator cancellation（v2.63）
【PROVED in specified RF lift；CONDITIONAL numerical】T660：以固定 F^(bc) 的 rational Hessian 求 GB frame，trace 與雙徑向分母項在總和中消去，Q=−11/128。

## Z-507｜right-frame/Christoffel momentum reduction（v2.63）
【CONDITIONAL local derivation/numerical】T661：右端 frame/Christoffel 轉為普通線 ∂ff/∂f，Q 分別 −13/960、73/8640。三 metric Q=−1573/17280。

## Z-508｜三線 noncommutative fiber routing（v2.63）
【PROVED covariance generator identity；CONDITIONAL geometry】T662：O_ab W+W O_ab^T=0，左/右/ordinary marks 保留不同 transpose 與符號，兩種 anchored phase 的 numerator Hessian 消去；nonanchored phase 轉成混合 rational derivative。

## Z-509｜positive-z remaining named geometry ledger（v2.63）
【CONDITIONAL numerical】T663：六 line fiber Q=13/30，十個新切片 Q=−271/1728；400 unique values、degree≤6 reconstruction 與留出。非完整物理積分或首創性證明。

## Z-510｜positive-z/new-route conditional local subtotal（v2.63）
【PROVED arithmetic under inherited local assumptions；physical matching OPEN】T664：Q_+=275/288，q=0+positive z 名義小計 −341/60；route shift 一次，完整物理規約及全階仍 OPEN。

## Z-511｜BE transverse determinant contraction（v2.64）
【PROVED algebra under T140/T259；CONDITIONAL local angular coefficients】T665：完整 D trace reversal、four outer reps、degree≤10 orbit counting、52 sets/24 holdouts。未重跑歷史 JG。

## Z-512｜BE 五個 flat principal invariants（v2.64）
【CONDITIONAL numerical；exact polynomial proof】T666：first N jet (−7/120,−1/120,7/60,1/60,−1/15)，全帶 N，c=−2a；shifted Gaussian first jet 及 T140 full trace 一致。非 curved residue。

## Z-513｜BE E/M 共用微分 contact first-jet closure（v2.64）
【PROVED under regular heat/local lift assumptions】T667：C_flat={L,K}/2，Tr(C_flat e^-tL)=−∂t Tr(K e^-tL)；K=O(N)，log candidate O(N²)。只關閉完整 flat contact；BE curvature residual OPEN。

## Z-514｜完整 ordered covariant GB cubic generator（v2.64）
【PROVED variation algebra；CANDIDATE application；priority unchecked】T668：Lovelock mixed ts coefficient 五項閉式，保留 C·2-derivative、C²·0-derivative，10 curved+10 flat tests、80 radial probes。nonzero EMM/MME/MMI radial witnesses，不是 integrated BE residues。

## Z-515｜positive-z old-route aggregate acceptance target（v2.64）
【PROVED necessary identity under inherited conditions；OPEN numerical independent match】T669：H_geo,old target=(1073/4320,79/720,107/720)，Q=−241/1728；old route 未新積分。JG E −341/60 保留 conditional。physical/HV/MS/BRST/全階/首創性 OPEN。


## Z-516｜rank-five sparse delta 與 frozen orbit degree certificate（v2.65）
【PROVED algebra under T668；CANDIDATE application】T670：canonical antisym pairs ×16、4-element index-set matching；support-local fixed pair、spectator orbit k、EH covariance/angular numerator degree≤4+k；D4 shifted/angle 同值及 explicit-N first jet 同值。

## Z-517｜BE C² multiplication four exact frozen probes（v2.65）
【CONDITIONAL numerical】T671：32 probe/dimension values (8 holdout)，E01/E13 q0 first jets −1/48,3/16，raw M14 q0 D4 −17/6，raw Ez D4 −5/24。非 sewn residue。

## Z-518｜E outer radial GB C² only same-label M/M support（v2.65）
【PROVED under specified zero symmetric jet】T672：rank-five exterior support、E/I trace factor、internal reflection 排除其餘；q0 first N jet one label，positive z marked/unmarked difference. 限本 slice。

## Z-519｜BE C² slice positive-z E 與 M 結算（v2.65）
【CONDITIONAL numerical and classification】T673：H+=−5WI/288+5U0/48+5M/24，Q_E+=−115/576；3 direct full 9D matrices no interpolation；M κ=0 on two probes, positive-z scalar Q-null, Q_M^(C²)=0。

## Z-520｜BE E q0 C² slice 的完整 second-order projection 與徑向 H0（v2.65）
【CONDITIONAL numerical】T674：P0=−WI/36+U0/6+M/3，τ=5/384，原 EH weak V8 cross connection time −1/8，tr(2R H0)=3Z/8，18 coordinate vs angular calibration。

## Z-521｜BE E C² slice integrated derivative null and subtotal（v2.65）
【CONDITIONAL under T59/T294】T675：derivative pairing unique D_g coefficient 0；q0 terms −3/16+1/4−5/72=−1/144，total E −119/576。只關閉 C² radial multiplication slice，其他兩類 derivative GB vertices OPEN。

## Z-522｜BE E positive-z general quartic sewing interface（v2.65）
【PROVED conditional on inherited heat/ward identities；OPEN coefficients】T676：Q_E+=−73(a−b)/60+7c/720+b_H/12−c_H，q0 use T291/T294，M use T255。不可套 JG a=b,c=0；剩餘 BE principal/lower coefficients，物理匹配/HV/MS/BRST、全階、首創性 OPEN。

## Z-523｜線性曲率 GB 二導數矩陣（v2.66）
【PROVED algebra；CONDITIONAL application】T677：T668 正負曲率差分提取五項 linear C，sparse rank-five contraction。84 個原始頂點比較，46非零。

## Z-524｜直接 spectator orbit 雙數維數延拓（v2.66）
【PROVED under fixed 2-inner-field support】T678：reflection parity 限兩 spectator labels；fall(D−a,k)/fall(2,k)，EH identity slots polynomial degree≤2，18個 full finite matrix 核對；angular／time integration 在 D4 及 strict-D4-zero first jet 同值。非通用多線圖證書。

## Z-525｜BE E 顯式 C∇² q0 principal（v2.66）
【CONDITIONAL numerical】T679：−11J1/64−103J2/480+J3/40−13J4/40，4+1 non-diagonal holdout。非 full residual principal。

## Z-526｜BE E positive z 與 M 顯式 C∇² principal（v2.66）
【CONDITIONAL numerical】T680：E a=b=3/2,c=0，quartic sewn zero；M A′(0)=−3/2,B(0)=0。保留 lower differences 和 ∇⁴ slice。

## Z-527｜BE E positive z 顯式 C∇² 單勢能（v2.66）
【CONDITIONAL numerical】T681：H=−2WI/9−67U0/24−23M/6，Q=1037/288，兩線有序 marks 合併；3+2 probe，WPW12及 angular crosscheck。非完整 E+。

## Z-528｜BE M 顯式 C∇² 單勢能（v2.66）
【CONDITIONAL numerical】T682：q0 κ=1/16，Q=−1/48，兩組獨立 chiral/polarization；positive-z potential scalar Q-null。E q0 potential 及其它 C∇²/∇⁴ 幾何、物理 matching/全階/首創性 OPEN。


## Z-529｜E q0 單勢能二階跡矩陣（v2.67）
【CONDITIONAL numerical】T683：P0=−13WI/36−53U0/24−11M/3。O(N) radial fourth moment N(N+2) 由 invariant polynomial 證明，3+2 holdout，獨立 angular/shift first N jet。

## Z-530｜雙極化軌道約化及混合投影（v2.67）
【PROVED under stated symmetry; CONDITIONAL numerical】T684：128 signed permutations preserve ±C，64 terms→8 exact integrals，τ=−43/192，Q_mix=43/36。

## Z-531｜自然二次曲率係數的 tracefree double divergence 消去（v2.67）
【PROVED under RF natural quadratic Weyl, no boundary】T685：pure chiral B_tf opposite fiber spin1 與 ∇R trace 零，mixed scalar Bianchi 禁止，IBP 得整體零。非任意 ∇²C coefficient；E q0 single-mark second symbol −197/144，H0 OPEN。

## Z-532｜BE 顯式 C∇² 雙凍結勢能（v2.67）
【CONDITIONAL numerical】T686：same-line tr(RH)=11S/8+11Z/2 each；opposite-line trace zero，weighted Q=−11/2。兩辨識一留出，18 direct finite matrix checks。

## Z-533｜BE 顯式 C∇² 的獨立 EH 接觸矩陣（v2.67）
【CONDITIONAL numerical】T687：Δ=ordered−symmetric outer-eliminated. E P0=−3WI/4−9U0/4−9M/2，E+H=−2WI/3−2U0−4M，τ=0，M κ=−1/8。單標記 ΔE q0 Q=45/8。不得加入已有原始 weak EH 的值。

## Z-534｜兩槽 EH route contact 的纖維與係數 Hessian（v2.67）
【PROVED reduction under radial RF prescription; CONDITIONAL numerical】T688：兩端 x-gradient P=ΩY/2，cross matrix Σ(QᵀC−CQ) 時間係數1/8 in C2；Q_geo=−3/4。係數 Hessian +27/8 抵消 trace −27/8，ΔE q0=39/8、E+=23/6，ΔE=209/24、ΔM=1/24。

## Z-535｜BE 勢能與路由分離總帳（v2.67）
【CONDITIONAL ledger; OPEN physical matching】T689：T675 C² E−119/576/M0，T681 E+ mark1037/288、T682 M mark−1/48、E0 mark SECOND −197/144、double−11/2；EH route Δ 單獨，不與 weak values 重複。單標記 H0、unmarked C∇² 幾何、∇⁴ GB、補全 lower differences、物理匹配及全階/首創性 OPEN。


## Z-536｜獨立勢能轉移的角矩與 Schwinger 對照（v2.68）
【CONDITIONAL numerical】T690：GB(l+r,−l)、EH(l,−l)、den=(l+r)²l⁴；40方向 first-N angular/shifted、16 raw WPW comparisons pass。不同於 exterior p transfer。

## Z-537｜單勢能 Taylor Laplacian 的商投影（v2.68）
【PROVED invariant reduction under inherited RF identities; CONDITIONAL numerical】T691：tr(RT)=−23/32[tr(A² A_m)+tr(B² B_m)]，RF ΔA 得 tr(RH)=23S/32、Q=23/16；單 mark second+Taylor=5/72，其他 H0 未求。

## Z-538｜帶標記非交換 Brownian bridge 熱核（v2.68）
【PROVED truncated kernel identity】T692：Kmark/(tg)=P+(x+y)P_i/2+[(xx+yy)/6+(xy+yx)/12+tδ/6]P_ij+{xΩy,P}/4+C(x,y,x,y)P/(12t)。精確 ordered phase 與 heat equation tests；frame/Γ/exterior radial field 需另計。

## Z-539｜BE 共用兩線生成接口及未完成清單（v2.68）
【CONDITIONAL ledger; OPEN】T693：不重跑 frozen marks、principal、JG；先用 T692 求剩餘單勢能 geometry，再 unmarked C∇²、completion、∇⁴ GB。完整物理匹配/all-orders/priority OPEN。


## Z-540｜兩線世界函數的同端 Hessian 消去（v2.69）
【PROVED reduction under radial RF prescription; CONDITIONAL numerical】T694：C2 phase 二階基點導數，flat IBP 至另線，時間係數−1/18、−1/36 each placement。四組曲率探針兩標記位置 tr(RH)=0；開放矩陣非零。Q_world=0。

## Z-541｜兩線逆框架的四外指標 Wick 約化（v2.69）
【PROVED reduction; CONDITIONAL numerical】T695：Ricci-free C2 四指標須一一接至四導數槽；不枚舉內維導數。原 EH independent real-gradient vertex；四組探針 tr(RH)=3Z/4，Q_frame=−3/4。

## Z-542｜標記熱核有序纖維與徑向外場（v2.69）
【PROVED matrix identities and Wick index reduction; CONDITIONAL numerical】T696：marked phase (ΩP+PΩ)W、conn PΩW；ΩW=−WΩᵀ，P W=W Pᵀ，y-field operator −(ΩP+PΩ), −ΩP；六來源 Q=57/8,0,1/2,1/2,−31/4,25/4。一自由導數 pair q=4 representative weighted N。72 direct matrix,24 EH checks；三探針合計53/8。

## Z-543｜BE E q0 顯式線性曲率單勢能候選結算（v2.69）
【CONDITIONAL ledger】T697：geometry47/8；second-order−197/144、Taylor+23/16，合計107/18。原 weak EH，不加入獨立 T688 route delta。不宣稱完整 BE 值。

## Z-544｜共用兩線獨立梯度生成接口（v2.69）
【CANDIDATE method; OPEN】T698：下一輪 unmarked explicit C∇²，重用 Wick/ordered real-gradient generator，調整權重與曲率階數，不移植已求值係數。principal low completion、∇⁴ GB、physical/HV/MS/BRST/all-orders/priority OPEN。


## Z-545｜正內維動量 scalar 幾何結構零（v2.70）
【PROVED under fixed slice】T699：C 全外部，q純內部，世界函數/逆框架非零 Wick 須 C 四指標映到四槽，q 因子只來自 common exponential；其未標記 D4 raw GB rank-five 為零，故 Q=0。不能移植 q0 first jet。

## Z-546｜固定方向有序兩線纖維時間矩（v2.70）
【PROVED reduction / CANDIDATE application】T700：兩個 q 因子含 i²；保留 inner/planeL/planeR/radial EH；ΩW=−WΩᵀ。504 independent coordinate recurrence，168 full W checks。一般方法可供下一階段用。

## Z-547｜BE E positive-z 無勢能纖維矩陣（v2.70）
【CONDITIONAL numerical】T701：6 probes, 3 holdout; H=−139 WI/144−163U0/48−17M/3，Q3101/576。108 source/line exchange checks。

## Z-548｜非自伴原始弱式主符號的有序接觸（v2.70）
【PROVED conditional operator identity】T702：b zR(−Δ+z)=b zR U_E+2b zR²；cyclic contact first term zero. 自伴化的一階係數抵消 ΔR/2。b=3/2 gives Q−23/4；只適用 GB 固定測試 slot 及此 explicit C∇² principal，不能套 JG pointwise shift。

## Z-549｜BE E positive-z explicit C∇² 局部候選（v2.70）
【CONDITIONAL ledger; OPEN】T703：pot1037/288+fiber3101/576−23/4=207/64，另 C²−115/576 partial437/144。E q0/M unmarked, ∇⁴ GB, T667 lower differences, full physical/HV/MS/BRST/all-order/priority OPEN。保留 JGE −341/60，不加 T688 route difference。


## Z-550｜零內維外動量求跡的世界函數／逆框架降維（v2.71）
【PROVED reduction / CONDITIONAL】T704：保留 common Fourier exponential 與兩個 mean/plane 因子；外部求跡後 C 四指標 bijective map 到四槽。P0_metric=−WI/12+U0/4。6 probes (3 holdout)。不可沿用正 z 結構零。

## Z-551｜固定外動量二階幾何生成器（v2.71）
【PROVED reduction / CONDITIONAL】T705：保留 p equality pattern、至多一 free derivative pair，E first N / M fixed-label D4。metric τ=(1/96,−53/1152)，Q7/108；432 independent coordinate checks + direct trace identity。原始 weak EH。

## Z-552｜未標記纖維首維數導數的 rank-five 約化（v2.71）
【PROVED under fixed support】T706：active4,k0 strictly 4D GB zero；k1/2 orbit derivative ±1/2，active5 free internal factor N。只需 EH D4 值；保留 O W E Wᵀ ordered contraction。216 line-exchange patterns, 2940 independent coordinate checks, 36 full W tests。

## Z-553｜BE E q0 unmarked 二階幾何（v2.71）
【CONDITIONAL numerical】T707：P0=−67WI/48−21U0/16−21M/4, τ97/1152, Q−4357/864。6 trace probes (3 holdout) and 8 fixed-p tasks per group. 尚缺 H0 及 principal lower difference。

## Z-554｜BE M 顯式 C∇² 原始二階混合投影（v2.71）
【CONDITIONAL numerical】T708：world1/48, frame29/96, phase−11/48, conn−1/4, ext−13/32, single1/16，κ_raw=−1/2。two independent mixed/non-diagonal chiral subtractions per source。

## Z-555｜BE M 有序主符號接觸與完整顯式切片抵消（v2.71）
【PROVED conditional operator reduction / CONDITIONAL numerical】T709：K_A=A′ M L_V/4，quadratic radial test，κ_contact=−1/2 (3 chiral probes, 9 direct polynomial comparisons)。κ_res=0；Q_M explicit C∇²=0，M C² separately0。∇⁴、T667 lower differences OPEN；非完整 BE 或物理證明。

## Z-556｜E/M 統合局部總帳（v2.71）
【CONDITIONAL ledger / OPEN】T710：E q0 partial −3979/864 incl C² (unknown H0/contact), E+ partial437/144, JGE conditional −341/60。下一步 E q0 unmarked H0 & quartic lower differences → ∇⁴ GB & T667. 不重算已完成 M C∇²、E second symbol。完整物理/HV/MS/BRST/全階/首創性 OPEN。


## Z-557｜原始四階 jet 的直接熱核縫合（v2.72）
【PROVED conditional heat symmetry / operator reduction】T711：D1=∇R，D3=3/2∇D2−1/2∇³R（對稱纖維相關 log jets）；原始非自伴算子可直接縫合，不漏原始對稱一階係數。用於指定局部規約。

## Z-558｜四個單位主符號的直接投影（v2.72）
【CONDITIONAL numerical / algebraic】T712：單位 J1–J4 投影−8,52/9,−22/9,35/18，Q4=−241/432。J1 有序 R L_E² 獨立代數核對；不得再扣同一接觸。

## Z-559｜無勢能粗糙 a2 切片（v2.72）
【CONDITIONAL numerical】T713：純量 Q-null，纖維 tr(RH)=−5S/3−115Z/36，Q=−5/36，四探針及16直接矩陣比較。

## Z-560｜單勢能原始對稱一階漏項（v2.72）
【CONDITIONAL numerical / correction】T714：C∇P 對 exterior first jet，Bianchi witness ratio63/32，積分63S/64，Q=63/64。2916獨立座標微分比較及2非零雙動量 Fourier 核對。舊偶階結算不能稱完整。

## Z-561｜單勢能勘誤及 E q0 已知總帳（v2.72）
【CONDITIONAL ledger】T715：單勢能3991/576，E q0 partial−829/192 incl C²，未標記 B1/H0 未完成；E+ partial437/144，M explicit slices0，JGE−341/60 不變。

## Z-562｜未標記奇階及剩餘幾何的必要性（v2.72）
【OPEN / methodological correction】T716：不得用 skew B1 nullity 省略 symmetric B1；下一步未標記 C∇C、剩餘 H0，後續 ∇⁴ GB/T667；完整物理/HV/MS/BRST/全階/首創性未證。


## Z-563｜未標記曲率梯度的五源時間矩（v2.73）
【PROVED reduction / CONDITIONAL】T717：world gradient C2/(96t)、frame C2/24、phase Ω2/12、conn Ω2/6、ext opposite sign。保留 x/y gradient hits；RF rough a1 gradient divergence zero。662 grouped weights，220 independent coordinate comparisons (100 nonzero)。

## Z-564｜BE E q0 未標記 raw B1（v2.73）
【CONDITIONAL numerical】T718：兩個 Bianchi 配置，tr(B1∇R)=−125S/64 integrated，Q=−125/64；5 sources 1/8,−5/24,97/192,−51/32,−25/32。單勢能 odd 分帳。

## Z-565｜Van Vleck/volume harmonic reduction（v2.73）
【PROVED reduction / CONDITIONAL numerical】T719：j=1−tr J²/180，Δ_VV^1/2=1+tr J²/360，未被微分部分抵消；pure isotropic Q-null，mixed tracefree。time coefficients −1/120 (20/02),1/180 (11)。Q−13/45，2 probes，90 direct coordinate checks。

## Z-566｜粗糙非對角 a1（v2.73）
【PROVED truncated heat recursion / CONDITIONAL numerical】T720：a1 quadratic fiber Ω_aiΩ_bi v^av^b/12 plus scalar Ttrace/90；coincidence a2 recurrence。Fourier trace piece a2/2, nontrace−5/96，Q−35/288。4 probes，159 time checks，16 full K W checks。勿再計 diagonal a2。

## Z-567｜測地線純度規 H0（v2.73）
【PROVED radial Jacobi reduction / CONDITIONAL numerical】T721：S=I−J/3−J1/12−J2/60−J²/45；e=I+J/6+J1/12+J2/40+7J²/360。全 scalar pairing trace Hessian only，非 pointwise；Q square−1/36，hess3/20，合11/90。4 probes，60 coordinate checks。

## Z-568｜二階曲率纖維端點共用 jet（v2.73）
【PROVED truncated radial gauge interface; numerical contraction OPEN】T722：U4 path/coframe skew + trace Hessian + ordered W²/8；F_a,H_ab,G_i；D_y M=−Y_i M/(2t)+e_i^j∂_jM+M G_i。原始 weak EH exterior radial−G_i h。驗證 4F/16H/4G 等，尚未完成纖維縫合。不可重算 scalar VV/a1/a2/geodesic。

## Z-569｜E q0 統合未完成總帳（v2.73）
【CONDITIONAL ledger; OPEN】T723：−829/192−125/64−13/45−35/288+11/90=−1889/288（incl C²），+剩餘 weight4 fiber H0。E+ partial437/144，M C∇²/C²0，single corrected3991/576，JGE−341/60。下一步 T722 remaining fiber，然後 ∇⁴ GB/T667。完整物理/HV/MS/BRST/全階/首創性 OPEN。


## Z-570｜剩餘兩線纖維零階的精確端點多項式（v2.74）
【PROVED reduction / CONDITIONAL】T724：M_ab、D_y M_ab 保留有序 F/G/H、metric×fiber、外場 radial derivative，weight4 h/s/o/c 分帳。Wick/Beta、first-N support orbit，明確 exterior trace-Hessian P_ext Y，排除已求 scalar/mark/heat terms。

## Z-571｜獨立端點 field-action 核對（v2.74）
【PROVED algebraic checks】T725：7-point exact polynomial derivative，167 jet checks (138 nonzero)、68 beta。初始 audit 將 Hessian 跡誤延至內維，修正 P_ext；保留失敗，原生成器未改。

## Z-572｜BE E 顯式 C∇² 的最後纖維 H0（v2.74）
【CONDITIONAL numerical】T726：h51/64,s95/192,o15/4,c25/48，共89/16；4曲率探針、2留出各 source。E q0 explicit−95/96, E+ explicit207/64，E explicit431/192；與 C² 合計587/288，非完整 BE。

## Z-573｜兩個獨立非零梯度的 EH 19 項等式（v2.74）
【PROVED algebra】T727：原六排列的連接導數展開為 p→q path 與 trace cycles，兩排列合併19項。60 full matrix checks；無動量守恆假設，三非零梯度需原公式。

## Z-574｜純四導數 GB 的獨立對稱 Hessian 生成器（v2.74）
【PROVED vertex algebra; OPEN integration】T728：8V4=2D(h,T2(u),T2(v))，兩線各二階 Hessian；96 rank-five comparisons,8 dyad checks。非 flat Fourier covariant lift。曲背景積分及 weight6 jet 尚未計算。

## Z-575｜BE 兩個已完成局部切片總帳（v2.74）
【CONDITIONAL ledger; OPEN physical】T729：M C²/C∇²=0；E C²−119/576、explicit C∇²431/192，小計587/288（q0−287/288，positive437/144）。剩餘 ∇⁴ GB/T667 lower differences、完整物理/HV/MS/BRST/all-orders/priority OPEN。JGE conditional−341/60；不重算已完成 named slices。


## Z-576｜rank-five GB 的平面補空間恆等式（v2.75）
【PROVED algebra】T730：G4=128g δ3 projected, shear invariant, G4(w−yp,−w−(1−y)p)=G4(w,p)。24 full rank-five,48 shear checks。Triple frozen zero-order exact zero，不延伸至曲背景導數。

## Z-577｜四導數 GB 凍結單勢能四階主符號（v2.75）
【CONDITIONAL numerical】T731：E0 J=(7/48,11/24,5/6,−1/6)，E+ a=b=−3/4,c=0；M A′=3/4,B=0。17 probes, 18 full covariance including double, 3 angular vs shifted required jet checks。

## Z-578｜雙凍結勢能二階投影（v2.75）
【CONDITIONAL numerical】T732：E0 P0=−19WI/18+4U0/3−11M/6，τ−11/192，Q−79/36；E+ H=19WI/24+9U0/4+M/2，Q−5/16；M κ0。其餘 double-mark 低階仍 OPEN。

## Z-579｜六導數槽線性曲率幾何時間矩（v2.75）
【PROVED reduction / CONDITIONAL application】T733：2724 exact weights, up to 2 free derivative roots, falling-factorial first N orbit；90 independent coordinate checks；原始 weak EH 19-term and plane dyads。

## Z-580｜四導數 GB 原始線性曲率四階係數（v2.75）
【CONDITIONAL numerical】T734：geometry E0 J=(547/2880,59/480,47/360,5/72)，17 probes, each source holdout。combined with frozen mark J=(967/2880,93/160,347/360,−7/72)，E+ a=b=−1,c0，M A′1,B0。T712 direct q4 E0=−12137/6480。不可再扣同一 T291 contact。

## Z-581｜四導數 GB 研究接口（v2.75）
【CONDITIONAL ledger / OPEN】T735：raw sixth-order sewing/T667 lower differences、third/second/first/zero jets remain; no full BE. E prior C²/C∇² subtotal587/288,M0；JGE conditional−341/60。完整物理/HV/MS/BRST/all-orders/priority OPEN。


## Z-582｜四導數 GB 雙勢能總轉移與 Taylor 抵消（v2.76）
【PROVED under stated local grade】T736：quadratic transfer G4(l,p−r−s) independent of matrix order; B1=2div B2,H0=div² B2，外線 D1/D0 使奇/零 Taylor 合計 total derivative。18 nonzero finite original numerator checks; other geometry separately.

## Z-583｜雙勢能剩餘曲背景幾何及局部結算（v2.76）
【CONDITIONAL numerical】T737：same-line k marks phase average ΣP^jΩP^(k−j)/(k+1), ordered right conn P^kΩ. Geometry Q1 (same-line each1/2, opposite0); E0 double−43/36, E+−5/16,M0. 112 coordinate,96 full ordered matrix,4 probes (2 holdouts).

## Z-584｜三階原始符號的三維表示與散度基底（v2.76）
【PROVED representation/reduction under RF; CONDITIONAL inherited heat norms】T738：Sym³V×Bianchi ∇C gives 3 symmetric fiber maps; div J1..4 rank3/null(1/8,−1/2,−1,1), direct q3 weights(−12,0,−1,1/2). Hessian ratios(2/3,0,1/18,−1/36); three homogeneous compatible probes.

## Z-585｜E q0 四導數 GB 三階全部原始係數（v2.76）
【CONDITIONAL numerical】T739：one mark ∇P−71/12, unmarked ∇C−7/4, total−23/3。7954 weights，5 probes (3 fit,2 holdout),105 coordinate checks。初始重複 curvature gradient labels overwrite 修正，舊值排除。原始弱式直接縫合。

## Z-586｜E+ 三階 Fourier 符號與 M 奇階消去（v2.76）
【PROVED projection / CONDITIONAL numerical】T740：real cubic tensor β−2 -> internal derivatives −z, actual β_eff=+2; Q_E+3=1/2 (2 probes). M third q0 integrated Hessian pairing zero, M+ representation absent. 不刪 raw symmetric E+ first derivative by skew-current rule.

## Z-587｜六階主符號 first-N 篩選及偶階接口（v2.76）
【PROVED conditional reduction; OPEN numeric】T741：flat O(N) × outer N/internal moment -> M/E+ raw six zero; E0 direct q6 expressed through C6 even lower B4,B2,H only, S3,S1 analytic reduction；D5 diagonal identity. E0 numerical remains OPEN.

## Z-588｜原始四階 E+/M 與當前局部總帳（v2.76）
【CONDITIONAL ledger; OPEN full】T742：E+ q4=23/6、M q4=1/9 by prior contact identities; four-deriv known E0−69557/6480,E+193/48,M1/9；all types known E0−152029/12960,E+127/18,M1/9. E0 six & single/unmarked lower jets remain, full physical/HV/MS/BRST/all-orders/priority OPEN. No duplicate subtraction or T688 difference.


## Z-589｜四導數 GB 單標記常曲率二階生成（v2.77）
【PROVED reduction / CONDITIONAL】T743：T737 one mark t、ordered ΩP phase、PΩ endpoint，p² two means or common exp sign−；1770 grouped weights、126 coordinate audit、48 finite full matrices。

## Z-590｜E/M 單勢能常曲率二階投影（v2.77）
【CONDITIONAL numerical】T744：E+ H=(1/8,5/8,13/4), Q−307/96；E0 P0=(47/108,295/72,307/36),τ209/1152,Q2381/432；M κ3/16,Q−1/16。E+6/E0 five trace probes+8 mixed tasks/M2 chiral probes。

## Z-591｜三分母單勢能總轉移精確四次係數（v2.77）
【PROVED analytic formula】T745：q=p−r，G4(w+(1−d−y)r,q)；∫triangle(Q2/2−VQ4/4)=Σ midpoint Q2/12−(p²+r²−p·r)Q4/48。3 frozen calibration, 6 angular (incl p=0),8 finite direct。一般 degree4 不只 q，不能照搬 double Taylor cancellation。

## Z-592｜單勢能 Hessian 二階投影（v2.77）
【CONDITIONAL numerical/reduction】T746：E+ H=(19/16)ΔR,Q−19/32；E0 trace P0=(67/48)ΔR，TF pairing ratio7/24,J−105/8,Q137/16；M Hessian-linear Q-null T219。全部 single second 已求，其他 B1/H0 未求。

## Z-593｜純四階勢能 Taylor H0 兩次 IBP（v2.77）
【PROVED under inherited RF norm / CONDITIONAL numerical】T747：p=0 r⁴ form=(7/48,7/24,1/6,0) J；parallel fully symmetric map，two IBP Hessian pair; trace norm9S/2,TF45S/2，unit Q=(48,0,4,−2)，QH0=23/3。其餘一零階未算。

## Z-594｜V2.77 局部總帳與未完成（v2.77）
【CONDITIONAL ledger / OPEN】T748：all-types known E0 129731/12960,E+235/72,M7/144。E0 six contact even jets still OPEN，single pr³ B1 & additional-curvature B1/H0，unmarked lower geometry。勿重算 completed slices，physical/HV/MS/BRST/all-order/priority OPEN。


## Z-595｜先 Weyl 縫合的 pr³ 雙表示降維（v2.78）
【PROVED representation reduction / CONDITIONAL numerical】T749：同手徵投影 α r²(p·r)tr(UR)+β r²tr(U[J(p,r),R])，α−17/36,β−1/96。兩辨識、兩反手徵留出、四角矩比較；mixed 未聲稱完整 tensor zero，只在 integrated Hessian pair 排除。

## Z-596｜有序三階勢能 Taylor 一階縫合（v2.78）
【PROVED conditional IBP reduction / CONDITIONAL numerical】T750：(-i)i³=−1，∇_b∇_aR=H_ab−[Ω_ab,R]/2。Htf skew generator ratio−2，KPAIR−36S；density(24α−48β)S，Q−65/6。與 T747 H4 合計−19/6。不略過非交換項。

## Z-597｜混合梯度帶勢能 Brownian bridge 熱核（v2.78）
【PROVED truncated kernel identity】T751：C∇P、Ω∇P、∇C P、∇Ω P 四閉式，保留 bridge covariance cross 和 ordered 左右相位；8 exact bridge endpoints、4 symbolic heat equations。實際 BE 收縮未完成。

## Z-598｜單勢能一階純 Taylor 更新（v2.78）
【CONDITIONAL ledger / OPEN】T752：all-types E0−10669/12960,E+235/72,M7/144；T751 尚需混合 B1/H0 contraction，unmarked low jets及 T741 six direct 未完成。物理/HV/MS/BRST/全階/首創性 OPEN。


## Z-599｜混合一階端點生成（v2.79）
【PROVED algorithm / CONDITIONAL normalization】T753：T751 bridge CPg/PgC、全部有序端點及 radial connection，8625 grouped weights。

## Z-600｜混合一階度規（v2.79）
【CONDITIONAL exact local value】T754：Q−67/96；雙 Bianchi 探針、72 coordinate comparisons。

## Z-601｜混合一階有序纖維（v2.79）
【CONDITIONAL exact local value】T755：845/192；全 mixed B1=237/64；單勢能 B1含純 Taylor=−1369/192。81 coordinate、72 full matrix checks。

## Z-602｜六階接觸四階係數與散度抵消（v2.79）
【PROVED conditional algebra / exact probes】T756：RF intertwining 有序 C6；B4=(71/360,4/15,4/45,−4/45)，q4−173/405。E4 兩項消去，聯合 B2/H 可用一組 radial quadratic sections。

## Z-603｜實 RF 正常座標高階 jet（v2.79）
【PROVED recurrence / exact checks】T757：Jacobi coframe + radial curvature integral，EH/Sch Laurent jets；24 Cartan full polynomial checks、6 normal B4 comparisons。算法非首創性宣稱。

## Z-604｜六階直接縫合（v2.79）
【CONDITIONAL exact local value】T758：weight8、bolt smoothness 推出 degree≤4；兩背景各4 fit+1 holdout，聯合 lower contraction −10199/8100，q6−6739/8100。依賴 T306/T294/T667/T741，不是完整物理圖。

## Z-605｜總帳與未完成（v2.79）
【CONDITIONAL ledger / OPEN】T759：all-types E0=265411/129600,E+=235/72,M=7/144。勿重複加六階補全。single mixed H0、unmarked B2/B1/H0、完整物理/HV/MS/BRST/全階/priority OPEN。


## Z-606｜四導數 GB 的平移振幅與總轉移降維（v2.80）
【PROVED under fixed flat-partial vertex】T760：G4(l+r,m)=G4(l+r,p−r−s)，最低 degree2 僅 q=p−r−s。任意固定 separation-only amplitude p0 raw GB zero，含常數矩陣非交換排列；rough a3 diagonal p0 zero。18 full ordered polynomial checks。非端點連接/體積或完整 curved geometry。

## Z-607｜rough a1/a2 Gaussian 共用降維（v2.80）
【PROVED reduction】T761：G4(w,p)E(w,w) degree4，a2 raw Ω2²/288，a1=a2/2−Kraw Hessian moment/384；獨立角矩與 proper-time 權重、144 monomial checks (includes VV)、20 full W、4 independent a2 directional checks。

## Z-608｜∇⁴ GB rough 二階投影（v2.80）
【CONDITIONAL exact local value】T762：E0 a2−7/36,a1−29/96,total−143/288；E+ a2 1/24,a1−1/192,total7/192；M0。5+5 probes incl holds、τ8 tasks、2 M probes。勿重加 earlier C∇² a1/a2。

## Z-609｜Van Vleck harmonic Fourier 及獨立外場梯度動量（v2.80）
【PROVED reduction / CONDITIONAL numerical】T763：f4 harmonic，2/5 ×4! contraction；volume −2 f4(∂q)[F_inner(q)+F_plane(q,k)] 固定 k，勿微分 EH 外梯度。F_plane coefficients (−5/48,5/24,0,−1/12,0)，5fit/5hold；修正初始體積錯誤。E0 amp−2/45,volume−13/225,total−23/225；E+/M0。

## Z-610｜單勢能四次體積 H0（v2.80）
【CONDITIONAL exact local value】T764：plane-only J=(0,1/6,1,−1/6)，inner=(7/48,7/24,−1/6,0)；4 fit/4 hold、3 density contractions。Q−4/45。僅此單勢能 volume，不包括其他 bridge/endpoint geometry。

## Z-611｜純振幅係數 Taylor 的共同積分消去（v2.80）
【PROVED conditional operator identity】T765：degree2 transfer implies B1=2 divB2,H_T=div²B2；∫tr(B1∇R+2R H_T)=0。適用 rough a1/a2 的 coefficient-only Taylor family；額外端點框架、曲背景交叉、新獨立高階熱核 jets OPEN。不可把所有 rough H0 設零。

## Z-612｜更新局部總帳與後續（v2.80）
【CONDITIONAL ledger / OPEN】T766：E0=176293/129600,E+=1901/576,M=7/144。尚缺 single mixed H0 (except volume)，unmarked B2 beyond rough/VV-volume，nontrivial unmarked B1/H0。勿重算 T759 six/已完成切片；物理/HV/MS/BRST/其他圖/全階/priority OPEN。


## Z-613｜固定勢能純度規 Duhamel 半群降維（v2.81）
【PROVED under scalar sector】T767：constant P commutes with scalar kernel, K_P=tPK；中間 measure 不另加；外部 y measure T764 已算。非交換 bundle 不適用。

## Z-614｜四導數 GB 常勢能純度規 H0（v2.81）
【PROVED reduction / CONDITIONAL numerical】T768：T721 Jacobi jets two Hessians and two EH gradients，exact polynomial moment matrices，all k label placements/(k!)，first-N。Q square361/720,Hess−1/60,total349/720。四探針、兩留出。只最終 scalar pairing 允許 trace Hessian。

## Z-615｜Hess P×C scalar bridge H0（v2.81）
【PROVED reduction / CONDITIONAL numerical】T769：A_H=C2(x,y,x,y)(x²+x·y+y²+8t)ΔP/576；世界與框架三來源 Q=−41/60−7/30+1/3=−7/12。端點 Laurent 先精確消去再積分，非任意刪負冪。四探針。

## Z-616｜grad P×grad C scalar bridge H0（v2.81）
【PROVED reduction / CONDITIONAL numerical】T770：retain δ_sr and cross covariance, right segment linear x jet; exact bridge formula. Q=11/60−1/10−3/8=−7/24。兩組 Bianchi 加 opposite chirality。

## Z-617｜單勢能純度規時間矩及維數縮併獨立核對（v2.81）
【VERIFIED conditional implementation】T771：15 bridge Gaussian moments (14 nonzero),264 coordinate time moments (132 nonzero),24 full original matrices,11 k3 support zeros。初版個別端點非負假設錯誤修正。非獨立完整物理圖。

## Z-618｜局部總帳與剩餘纖維（v2.81）
【CONDITIONAL ledger / OPEN】T772：new single scalar H0−281/720，all-types E0=125713/129600,E+=1901/576,M=7/144。single mixed H0 bundle/metric×bundle 和 unmarked B2/B1/H0 待求。勿重算已完成純度規/outer measure/六階。物理/HV/MS/BRST/其他圖/全階/priority OPEN。


## Z-619｜Hess P × Ω 有序橋接與纖維 H0（v2.82）
【PROVED bridge / CONDITIONAL numeric】T773：E[|w|²L(w)]=(|μ|²+6v)L(μ)，ΩΔP/ΔPΩ ordered weights unequal。4 probes,2 holdouts, Q−77/32。36 bridge+68 coordinate checks.

## Z-620｜constant P × Hess Ω 有序端點輸運（v2.82）
【PROVED bridge / CONDITIONAL numeric】T774：marked Hess Ω phase 3x²/4+xy/2+y²/4+t and reversed. T446 trace reduction only final scalar. Q83/64, 4 probes,36 bridge+76 coordinate checks.

## Z-621｜grad P × grad Ω covariance 與 Bianchi H0（v2.82）
【PROVED bridge / CONDITIONAL numeric】T775：retain δ_sr and cross Ω_s(x,e_r), Ω_s(e_r,y); divergence drops only correct contracted terms. Three Bianchi probes (parity holdout), Q15/8. 24 bridge+112 coordinate checks.

## Z-622｜常勢能的二次有序輸運 bridge（v2.82）
【PROVED polynomial identity / OPEN sewing】T776：A=t(W²P+PW²+WPW)/96+t²Σ(X_i²P+PY_i²+2X_iPY_i)/96 in raw Ω2 convention. Not commuting or tP times unmarked. No numerical graph result.

## Z-623｜二次曲率 skew 路徑與 metric-phase bridge（v2.82）
【PROVED polynomial identity / OPEN sewing】T777：full S from chord integral, B(x,y) antisym, exact ordered bridge skew and metric×phase formulas;21 full noncommuting bridge matrices incl T776, 336 entries. Need remaining endpoint/line contraction; not numeric closure.

## Z-624｜常勢能 frozen rough separation-only 消去（v2.82）
【PROVED under specified subgrade】T778：constant P convolution of translation-invariant amplitudes remains separation-only even if noncommute; T760 G4(l,−l)=0. No extra frame/conn in same weight; no extrapolation to all higher unmarked heat jets. 42 full finite W ordered checks H/D/G.

## Z-625｜單勢能纖維導數零階總帳（v2.82）
【CONDITIONAL ledger / OPEN】T779：ΔE0=49/64, known E0=112469/64800,E+=1901/576,M=7/144. Remaining constant P×two algebraic curvatures (T776/777 interface), unmarked B2/B1/H0. Full physical/HV/MS/BRST/full two-loop/all-order/priority OPEN. No repeat of settled channels.


## Z-626｜共同基點 Hessian 剪切與 Gaussian Stein 約化（v2.83）
【PROVED under fixed local polynomial prescription】T780：G4(l,m)=G4(l+m,m)，共同 x Hessian 轉為 ∂X² after integrated total Y derivative；EH y-only coefficient must shift y=X+Y, extra right Hessian ∂X_R−∂Y_R. Stein third derivative −t³ E F_cdj+t/2 δ E F_j. Not pointwise identity; nonzero exterior p retains phase terms.

## Z-627｜帶勢能線二次輸運零階縮併（v2.83）
【CONDITIONAL numerical】T781：ordered −337/48、covariance −7/6、skew23/64、mixed−7/48，Q−1531/192；4 probes, 2 holdout. 324 independent moments,16 direct GB contractions,12 full noncommuting matrices.

## Z-628｜普通線及兩線一次輸運（v2.83）
【CONDITIONAL numerical】T782：ordinary square9/16, skew−3/32, cross15/32；same-line ordinary CxyW common cubic, right mark flat ⇒ zero.

## Z-629｜兩線世界函數乘纖維一次相位（v2.83）
【PROVED reduction / CONDITIONAL numerical】T783：common degree3, extra right derivative hits X exactly once, left world Hessian. mark world−1/4, mark phase19/48; total 9 phase sources−441/64. 378+54 independent coordinate checks and 30 W matrices.

## Z-630｜常勢能純端點連接及逆框架（v2.83）
【CONDITIONAL numerical】T784：G4 inner/ext17/24,1; G2×G2 inner/ext0,9/2; G2×e2 inner/ext−1/8,−11/24. Q45/8. Physical G4 includes same-slot frame conversion; no duplicate.

## Z-631｜常勢能一次振幅乘端點幾何（v2.83）
【CONDITIONAL numerical】T785：10 source groups, mark both placements; Q−1/12. Shift y-only coefficient after original EH derivatives; preserve actual frame derivative direction. 510 independent Gaussian,18 GB coordinate,28 finite matrix comparisons. Interrupted pure2 mode0 retained, resumed 3/6 only.

## Z-632｜單勢能指定局部切片收束（v2.83）
【CONDITIONAL closure of named slices】T786：constant P fiber 25 groups Q−259/192; all named single-mark H0, B1/B2 slices now settled under inherited expansion; E0 known50113/129600, E+1901/576,M7/144. No claim full BE/physical.

## Z-633｜總帳及無勢能低階交接（v2.83）
【CONDITIONAL ledger / OPEN】T787：50 source holdouts,1212 independent Gaussian,88 unreduced GB contractions,70 matrix checks. Next unmarked B2 E/M/E+ then B1/H0; not rerun single mark absent concrete error. Physical HV/MS/BRST, other diagrams, full two-loop/all-orders, academic priority OPEN.


## Z-634｜無勢能 B2 的共同座標 Gaussian 時間矩（v2.84）
【PROVED reduction / CONDITIONAL application】T788：D_ab 及 e_i^k(∂k−Y_k/(2t))，內線保留 mean²+exp，外場獨立 ip 及 frame 保留 one mean；full W / first-N orbit。不得用常 exterior h 抹除其導數。

## Z-635｜四導數 GB 無勢能代數 C² metric B2 的 E+/M（v2.84）
【CONDITIONAL numerical】T789：E+ inner−WI/80−3U0/40, outer3U0/10，Q3/160。M κ_inner0,κ_outer5/24，Q−5/72。兩類各有非對角留出。

## Z-636｜代數 C² metric B2 的 E0（v2.84）
【CONDITIONAL numerical】T790：P0_inner(77/540,13/30,−37/450), outer(−167/1080,263/360,−1/10); τ=(317/43200,77/1728)，Q−33727/32400。T685 applies algebraic only.

## Z-637｜曲率 Hessian 的投影界線（v2.84）
【PROVED under inherited selection / CONDITIONAL numerical】T791：E+ trace Hessian H_outer−3U0/10,Q−1/40；M mixed Hess Q-null by T219/T446; E0 trace P0_inner−17U0/15, outer−27U0/40, Q217/240。不能將 trace substitution 擴展至 E0 TF co-graph pairing。

## Z-638｜無跡 Bianchi Hessian 的 E0 metric B2（v2.84）
【CONDITIONAL numerical】T792：full homogeneous H (21 each chirality), opposite-spin trace ratio inner1/18,outer0 both, inherited ∫||Htf||²=45S/2, J−5/2, Q_H139/80。120 independent coordinate checks,12 original GB/EH/W comparisons. Metric B2 E0 2821/4050,E+−1/160,M−5/72。

## Z-639｜V2.84 局部總帳及未完成項（v2.84）
【CONDITIONAL ledger / OPEN】T793：E0 known9359/8640,E+9487/2880,M−1/48；unmarked geodesic/frame B2 settled within specified slice, no readdition of T760–766. Unmarked B2 fiber/metric×fiber, B1/H0, complete BE/physical/HV/MS/BRST/other diagrams/all-order/priority OPEN。


## Z-640｜完整曲率 Hessian 線性輸運端點公式（v2.85）
【PROVED under inherited radial gauge】T794：U_H=Ω2;kl(x,y)(xx+yy+xy)/48, G_H=Ω2;kl(e_i,Y)YkYl/16；H_tf not trace replacement. 3000 exact six-slot B2 weights, 60 independent coordinate comparisons.

## Z-641｜BE 四導數 GB 無勢能 fiber Hessian E trace/positive（v2.85）
【CONDITIONAL numerical】T795：P0=−47U0/64, H+=−3U0/64, Qtrace47/128,Q+−1/256；five probes per sector. M mixed null by T446/T791.

## Z-642｜完整無跡 Hessian 纖維配對（v2.85）
【CONDITIONAL numerical / inherited norm】T796：both chirality ratios λ=1/72; Q_TF=5/24; Q_E0_Hfiber=221/384. T738 norm, no T685 for H_tf.

## Z-643｜二次反對稱路徑／coframe 輸運 B2 約化（v2.85）
【PROVED reduction / CONDITIONAL】T797：raw C2 Ω2 phase x^a y^i y^j y^l/96−x^a x^l y^i y^j/64−x^i x^a y^j y^l/64；5250 exact time weights; 60 independent coordinate checks,24 new Hess/skew full W matrix tests.

## Z-644｜二次反對稱輸運的 E/M 縫合（v2.85）
【CONDITIONAL numerical】T798：P0=−283WI/864+97U0/576+25M/18, τ23/480, Q_E0=6043/5760; H+=−WI/32−3U0/64,Q+−1/256; M κ0 in two chiral probes. Dense E0 hold incomplete, independent diagonal eigenvalue hold passed.

## Z-645｜B2 纖維 Hessian/skew 總帳（v2.85）
【CONDITIONAL ledger / OPEN】T799：new E0 4679/2880,E+−1/128,M0; known all-types E0 5849/2160,E+18929/5760,M−1/48. Remaining ordered Ω² + metric×fiber B2, B1/H0; full physical/HV/MS/BRST/all-orders/priority OPEN. Do not rerun settled slices absent flaw.


## Z-646｜四導數 GB 有序二次 phase 的六槽時間矩（v2.86）
【PROVED reduction / CONDITIONAL】T800：U2²/2 或兩線 U2 product；720 weights，兩 x 槽各命中一次，非交換 O P E / E Pᵀ Oᵀ / O E Pᵀ。保留 Fourier mean/exp，formal first-N。

## Z-647｜有序端點連接二次乘積的完備分類（v2.86）
【PROVED under T722 interface】T801：pc00/11/01/10/02/12,cc01/02/12 九類，1260 weights；每場原弱式至多一 y gradient，radial outer sign opposite，physical G4 skew separate。不能將有序乘積改作交換子。

## Z-648｜有序 Ω² B2 全部指定局部 E/M 投影（v2.86）
【CONDITIONAL numerical】T802：phase Q(E0,E+,M)=(−1355/576,983/1920,−1/16)，endpoint=(811/288,1/64,5/32)，合計(89/192,1013/1920,3/32)。5+5 trace/positive probes per family,8 τ each,2 M probes each, 120 coordinate/60 full W checks。

## Z-649｜度規—纖維交叉六槽及 E+ B2（v2.86）
【PROVED reduction / CONDITIONAL partial】T803：world two x hits，frame ordinary y direction replace，physical radial G coframe 已入 skew；8250 weights，108 coordinate checks，E+ H=−23WI/480−11U0/10, Q−11/120。E0 trace 僅 pure1 完成，M 未算；不提前結算。

## Z-650｜BE 有序二次纖維與部分交叉總帳（v2.86）
【CONDITIONAL ledger / OPEN】T804：known E0 27401/8640,E+67/18,M7/96。剩 E0/M metric×fiber B2，再 B1/H0；已完成 ordered Ω²/E+ 不重算。Full physical/HV/MS/BRST/all-orders/priority OPEN。


## Z-651｜BE 無勢能度規—纖維交叉 B2 E0 收束（v2.87）
【CONDITIONAL numerical】T805：P0=(2699/2160,683/720,38/9)，τ65/1152，Q14891/4320；保留 f2 零跡非零混合。四個缺失 trace + 八 tau 任務完成，不重算 pure1/E+。32 來源級留出。

## Z-652｜BE M 全指定局部部門精確抵消（v2.87）
【CONDITIONAL numerical / inherited heat selection】T806：世界×纖維κ13/48，框架×纖維κ−5/96，合計7/32，Q−7/96，抵消舊7/96。20 source holdouts、60 line-exchange comparisons。T218/T255 下 B1/H0 不貢獻 M，故指定局部 Q_BE,M=0，不是物理完整圖。

## Z-653｜純量體積高階 Taylor 的 Weyl 跡零（v2.87）
【PROVED under flat-kernel scalar multiplier】T807：flat F_inner(q), F_plane(q,k) 的 Weyl 線性 trace 為零（兩反對稱 Weyl pairs，僅 q 與至多一 k）。任意純 scalar multiplier f5/f6，q 微分固定 k，配對 ∇R/R 仍零。50 general symbolic polynomial checks on full Weyl basis，非 Weyl tracefree countercheck。排除 volume×curvature/connection/非平移振幅；T763 B2 不變。

## Z-654｜BE B2 收束後的剩餘局部總帳（v2.87）
【CONDITIONAL ledger / OPEN】T808：E0 known19061/2880，E+67/18，M0，sum3309/320。只剩非平凡 E0 unmarked B1/H0；pure j5/j6 zero，T765 pure coefficient Taylor IBP conditional。完整 BE/HV/MS/BRST、其他圖、全階、首創性 OPEN。不要重算 B2、M、E+，除具體漏洞。


## Z-655｜分離振幅乘一次纖維的共同基點消去（v2.88）
【PROVED under fixed local polynomial product】T809：共同X二階導數 kills degree≤1 of frozen F(Y)×one linear phase/connection/exterior radial. No commutation. j4(X+Y) external volume NOT covered. Scalar frozen rough W pieces Q-null by W². 不消去高階真實係數jet。

## Z-656｜對角粗糙 a2 × 一階幾何 H0（v2.88）
【CONDITIONAL numerical】T810：ΣΩ2²/48, t²/2 weight×1/24；world7/108, frame−1/108, fiber0, total1/18. Four probes, two holdouts each source；T737時間矩重用。

## Z-657｜非對角粗糙 a1 × 一階幾何 H0（v2.88）
【CONDITIONAL numerical】T811：tK_abY^aY^b with Kraw/96, retain all Leibniz placements, 2100 patterns, 48 independent coordinate checks. world5/12, frame−47/108, total−1/54; rough cross total1/27.

## Z-658｜Van Vleck 四次分離振幅乘一次度規 H0（v2.88）
【CONDITIONAL numerical】T812：f(Y)=tr J_C2²/1440, sym T24, exact beta time. world8/45, frame−16/225, total8/75; frozen phase0 by T809. Higher VV jets OPEN.

## Z-659｜外乘體積四次項乘一次幾何 H0（v2.88）
【CONDITIONAL numerical】T813：j4(y)=−2f(y), not differentiated by original inner/weak EH. World/frame cancel; conn/ext cancel; phase yields49/225. VV and volume independent 100 coordinate comparisons, 48 full W,42 original GB. Not T807 flat volume zero.

## Z-660｜剩餘零階四切片局部總帳（v2.88）
【CONDITIONAL ledger / OPEN】T814：new244/675, E0 known301531/43200, E+67/18, M0, sum462331/43200; 56 modes,40 source holdouts. Remaining nontrivial E0 B1 and H0 high endpoint/heat jets/products OPEN; full BE/HV/MS/BRST/all-orders/priority OPEN. Next weight5 disjoint source ledger, then weight6 genuine geometry; no rerun of completed frozen crosses or B2/M/E+ absent concrete flaw.


## Z-661｜非交換 Jacobi 五、六階端點展開（v2.89）
【PROVED】T815：Dirichlet Hessian、initial Jacobi field、inverse coframe transpose；非交換 JJ1 次序係數不同，完整 S5/e5/S6/e6，60 independent matrix checks。不是全熱核。

## Z-662｜純度規低階共用原始弱式生成器（v2.89）
【PROVED reduction / CONDITIONAL application】T816：D_ab=YY/(4t²)−S/(2t)，e∂D−Y_iD/(2t)，B1 real h(pY) 或 plane e p，H0 constant h。Exact monomial beta and first-N W sewing，原 GB/EH ordering。

## Z-663｜無勢能 weight5 C∇C 純度規 B1（v2.89）
【CONDITIONAL numerical】T817：inner41/90、plane13/72，Q229/360。6 actual direction probes including holdout/parity.

## Z-664｜線性三階曲率跡投影與 B1（v2.89）
【PROVED reduction / CONDITIONAL numerical】T818：Sym³V trace selection，∫∇R·T=−(2||H||²+||ΔR||²)/3=−24S。λ11/216，Q−11/9；pure geodesic B1 total−211/360。96 coordinate checks across both families. 非完整 B1。

## Z-665｜六階代數 C³、C∇²C 純度規 H0（v2.89）
【CONDITIONAL numerical】T819：raw density −3S/140−41Z/225 and −737S/2520，Q439/3150 and −737/1260。H 初始混入 E2∂S2 被手徵選擇律發現，修正重驗，原錯誤排除。

## Z-666｜六階雙梯度及線性四階曲率 H0（v2.89）
【PROVED conditional reduction / CONDITIONAL numerical】T820：(∇C)² Q263/1260；linear sym4 after IBP mixed chiral Hessian orthogonal, double-trace λ2/189，Q32/63。四類 pure geodesic H0 total61/225，128 independent coordinate checks。不可擴展至所有熱核/纖維項。

## Z-667｜BE 純度規一、零階總帳（v2.89）
【CONDITIONAL ledger / OPEN】T821：new−63/200；E0=287923/43200，E+67/18，M0，all-types known448723/43200。Remaining higher fiber/metric-fiber, rough/VV/measure independent jets/crosses. 不重算已結算純 geodesic/勢能/B2。完整 BE、物理/HV/MS/BRST/全階/首創性 OPEN。


## Z-668｜雙端 Dirichlet Jacobi 輸運遞推（v2.90）
【PROVED geometric jet identity】T822：F/G curvature variation formula；weight2–6 word table，30 direct matrix ODE,246 physical radial G checks。

## Z-669｜通用二階端點輸運（v2.90）
【PROVED geometric identity】T823：H_ab=∇base_(a F_b)−S_(a^c ∂_vc F_b)+{F_a,F_b}/2；y derivative M G_i and exterior −G_i。60 original nonabelian flat line ODE checks。Full nonlinear diagram contraction OPEN。

## Z-670｜線性 sym3 fiber B1（v2.90）
【CONDITIONAL numerical】T824：Q_phase16/45,conn32/15,ext−56/15 ⇒ −56/45；四方向，48 coordinate checks。

## Z-671｜線性 sym4 fiber H0（v2.90）
【CONDITIONAL numerical】T825：Q_phase0,conn−8/9,ext14/9 ⇒ 2/3；三曲率探針，18 coordinate checks。

## Z-672｜BE 線性高階纖維總帳（v2.90）
【CONDITIONAL ledger / OPEN】T826：new−26/45；E0=262963/43200,E+=67/18,M0,known423763/43200。Nonlinear weight5/6 fiber+metric-fiber, independent rough/VV/measure still OPEN。完整 BE/物理/HV/MS/BRST/全階/首創性 OPEN。


## Z-673｜五階直線弦非交換有序輸運（v2.91）
【PROVED under frozen straight chord】T827：mixed Dyson AB/72+BA/144+AC/144+CA/72，後兩項 x³ 經兩 x derivatives 消去。3 matrix integration checks；curved path skew OPEN。

## Z-674｜五階有序纖維一階時間矩與矩陣順序（v2.91）
【PROVED reduction / CONDITIONAL】T828：2160 phase +4230 endpoint weights，144 independent coordinate checks，60 noncommuting full W matrix comparisons。12 direction probes；原 weak GB/EH、T817 pairing。

## Z-675｜五階有序 Ω∇Ω B1 商投影（v2.91）
【CONDITIONAL numerical】T829：same2159/2880,cross−19/160,pc81/64,cc−7/24；phase1817/2880,endpoint187/192,total2311/1440。96 source holdouts and line exchange。非完整 nonlinear B1。

## Z-676｜BE 有序五階纖維總帳（v2.91）
【CONDITIONAL ledger / OPEN】T830：E0=332293/43200,E+67/18,M0,known493093/43200；剩 path/coframe skew、metric-fiber B1，nonlinear H0、higher heat/VV/measure；完整 BE/HV/MS/BRST/全階/首創性 OPEN。


## Z-677｜五階度規—纖維交叉 B1（v2.92）
【CONDITIONAL numerical】T831：CFg world249/160 frame−283/960 total1211/960；CgF world239/480 frame−221/480 total3/80；Q1247/960。12 directions,216 independent coordinate moments；physical radial G 不重乘 inverse frame。

## Z-678｜五階曲線路徑及座標連接 skew（v2.92）
【PROVED geometric reduction / CONDITIONAL numerical】T832：Dirichlet δz2/δz3 from g2/g3, A5=Ω(J1 w,z)/60+Ω1(Jw,z)/30；vary A2/A3 and add A5. Q CFg4/45,CgF7/45,total11/45. Two complete x≤2 phase polynomial checks,8 F5 components,96 coordinate comparisons,12 directions. Not ordered T827.

## Z-679｜五階裸幾何收束與熱核振幅成對消去（v2.92）
【PROVED conditional reduction】T833：bare B1 total253/192. RF rough parametrix B starts weight4; weight5/6 homogeneous frozen and coefficient Taylor partition. T760 removes pure relative B5 at B1 and B6/first Taylor B5 at H0; T765 B4 first/second Taylor cancel together, not individually. Frozen B4×first geometry/measure previously settled. Remaining actual initial velocity correction T834.

## Z-680｜初速度三次修正的共同基點約化（v2.92）
【PROVED geometric identity under inherited shear】T834：δv3=J(Y)x/3+C(·,x,x,Y)/6, full 4 component check. H0 linear base part killed by T780; quadratic δB6=C2(c,x,x,Y) ∂_c B4/12. Distinct from frozen metric products. a2 independent v.

## Z-681｜熱核分離座標修正 H0（v2.92）
【CONDITIONAL numerical】T834：a1 raw density−11S/48−59Z/216 per line, Q both−10/27; VV paired Q0. 28 modes,8 projected probes,40 coordinate checks. Initial premature-return and slot sym errors corrected, all final probes rerun.

## Z-682｜BE 五階與分離振幅總帳（v2.92）
【CONDITIONAL ledger / OPEN】T835–836：new B1 889/576,H0−10/27,combined2027/1728; E0=1773/200,E+67/18,M0,known22657/1800. Under stated T833 integrated cancellation remains nonlinear bare H0 weight6. Do not repeat marked/B2/E+/M/linear/pure metric/settled amplitude. Full physical/HV/MS/BRST/all-orders/priority OPEN.


## Z-683｜H0 有序多纖維因子六槽生成器（v2.93）
【PROVED reduction / CONDITIONAL application】T837：constant radial h, ordinary exterior plane zero, outer −G retained；ordered L E Rᵀ，actual four-dimensional traces, exact moments and first-N W. 34 noncommuting transformed-field matrix checks. Dinv/paired scalar conventions inherited.

## Z-684｜有序雙梯度纖維 H0（v2.93）
【CONDITIONAL numerical】T838：same phase 1/288, cross 1/144, phase×G3/72, G3²/36；Q phase−27/160, endpoint143/144, total1187/1440. 56 coordinate checks.

## Z-685｜有序線性 Hessian×一次纖維 H0（v2.93）
【CONDITIONAL numerical / inherited paired trace selection】T839：trace chord phase D(|x|²+|y|²+x·y)/192, Dyson1/1024,1/3072；Q309/640−53/64=−221/640. 76 coordinate checks, all source b=0.

## Z-686｜三個一次纖維因子 H0（v2.93）
【CONDITIONAL numerical】T840：nL,nR≤2, nL+nR+#connections=3, coefficient1/(64 nL!nR!) with radial sign. Q43/48−247/64=−569/192. 80 coordinate checks.

## Z-687｜一次纖維×曲線四階 skew 的有序 H0（v2.93）
【PROVED reduction / CONDITIONAL numerical】T841：K4(s)|x¹=s²Ω2(J_C2(y)x,y)/32，actual Dyson1/512,1/1536. Q−1819/1920+107/288=−3317/5760. 84 coordinate checks, complete phase+2 Dyson words. Ordered total−1469/480.

## Z-688｜含曲率導數 metric×fiber H0 的三族（v2.93）
【CONDITIONAL numerical】T842：grad²269/360，metric Hessian×fiber11/48，metric×fiber Hessian−1589/640，total−8677/5760；162 coordinate checks. Ordinary frame not on physical radial G.

## Z-689｜六階座標連接與五次座標測地線遞推（v2.93）
【PROVED geometric jet interface】T843：A6=−Ω(J²w,Y)/720+Ω(J2w,Y)/240+Ω1(J1w,Y)/72+Ω2(Jw,Y)/72−Ω4(w,Y)/144；d4 equation and single insertion expansion. 12 radial words,246 RF coordinate arrays,22 path6 residual checks. Numerical single skew6 OPEN.

## Z-690｜有序與導數交叉 H0 總帳（v2.93）
【CONDITIONAL ledger / OPEN】T844：new−5261/1152,E0=123787/28800,E+=67/18,M0,known230987/28800. 41 probes,193 modes,250 source holds,458 coordinate checks. Remaining single nonlinear skew6 + algebraic C³ metric×fiber under T833 conditions. Full BE/physical/HV/MS/BRST/all-orders/priority OPEN.


## Z-691｜六階代數 metric×fiber 的互斥四族（v2.94）
【PROVED source reduction under inherited interface】T845：W2=xᵀJx/(24t),W4=xᵀJ²x/(720t),e2=J/12,e4=7J²/1440 raw；metric4×fiber2、metric2×skew4、metric2×fiber2²、metric2²×fiber2，保留普通梯度/徑向區分與 ordered factor；不能同線 world²。

## Z-692｜六階代數 metric×fiber 完整指定局部投影（v2.94）
【CONDITIONAL numerical】T846：689/3600+35/384−283/144−37/32=−81763/28800；16 probes,56 modes,154 source holds,252 coordinate checks。

## Z-693｜單次六階非線性輸運實際相位生成（v2.94）
【PROVED implementation reduction / CONDITIONAL geometric application】T847：T843 d4/A6 按 C³,C∇²C,grad² 分族，exact sparse ring x-degree≤2；G6 physical ordered Jacobi。132 full endpoint parameter residual/coefficient comparisons (64 nonzero phase coefficients)。線性 Ω4 和 Dyson products 分開。

## Z-694｜單次六階非線性輸運指定局部商（v2.94）
【CONDITIONAL numerical】T848：C³119/1200,C∇²C−11/60,grad²1/12，sum−1/1200；11 probes,55 modes,42 source holds,72 coordinate checks。H/G phase paired zero only; C³ mixed phase nonzero。

## Z-695｜BE 局部數值總帳收束（v2.94）
【CONDITIONAL ledger】T849：new−81787/28800，E0=35/24,E+=67/18,M0，Q_BE^local=373/72。Under inherited T833/T834 and T844 source partition no remaining specified local numerical source. 27 probes,111 modes,196 source holds,324 coordinate+132 path checks；不等於物理完整圖或引力重整化證明。

## Z-696｜BE 物理匹配與完整性閘門（v2.94）
【OPEN】T850：先重建 disjoint source inventory、核查 T833/T834 和 regular first-N/contact normalization，再 actual HV/MS/BRST/evanescent/subdivergence matching，其他圖、全階、學術首創性 OPEN。未發現具體錯誤不重算已結算局部縮併。


## Z-697｜BE 來源級總帳及權重分類審核（v2.95）
【CONDITIONAL ledger】T851：20 checkpoints、29粗分類格，局部373/72不變；非獨立全圖或每項 slot proof。

## Z-698｜熱核 Taylor 與 scalar flat contact 複核（v2.95）
【PROVED algebra / CONDITIONAL geometry】T852：T765 periodic noncommuting example ±16π²；T254 代入 actual T666 all c_i(0)=0, contact O(N²)；T833/834 保留假設。

## Z-699｜閉合 first-N 與固定基底 MS 之區別（v2.95）
【PROVED under T188 hypotheses】T853：r=u+v，lift r，coefficient-MS v−u，difference−2u。Product-block 163/72 only diagnostic, not actual HV/MS.

## Z-700｜BE 實際平坦主符號的有限反項轉換（v2.95）
【PROVED flat algebra】T854：T666 B0=0，B1 五係數，finite lift-minus-MS −2B1≠0；D4 五 invariants det−18。Curved lower terms and Q co-graph conversion OPEN。

## Z-701｜物理匹配界線（v2.95）
【OPEN】T855：需要 unprojected covariant Δ_BE、實際 HV/MS/BRST，其他圖；有限 GB weight8 ≠ 純 EH R³ weight6。保留局部373/72；163/72不得充作物理結果。


## Z-702｜BE 有限平坦主符號 Ricci 完成與 Ward 障礙（v2.96）
【PROVED algebra / CONDITIONAL completion】T856：−2B1=U(7/15|δRic|²−1/10|δR|²)。完整 N 2b+d=n(n−2)²(n−1)(n+2)/[8(n+4)(n+6)(n+8)]=N²/480+…；first jet Ward holds, full N not standalone single-metric Hessian.

## Z-703｜完整 Ricci 夾心微分接觸（v2.96）
【PROVED under RF/cyclic/mass-free】T857：A=δRic、G=L⁻¹P⁻¹、A G A†=LP⁻¹/4−KK†/8=AP⁻¹/2。Any local T gives residue zero of G A† T A; full trace/gauge, no T commutation. T856 completion Q-null; not actual full Δ.

## Z-704｜Ricci-linear 協變插入 Q 消去（v2.96）
【PROVED under strict D4 RF invariant-functional hypotheses】T858：F_RJ'' fixed multiplier J times weight4 scalar→J² Q-null; cross reduces to scalar div M_∇J and scalar a2=0. F_T−F_RJ/4 Ricci-square via Weyl Lanczos. Not arbitrary D or full gauge matching.

## Z-705｜單一度規六導數有限差額的最多一維 Q 接口（v2.96）
【CONDITIONAL reduction】T859：T76 basis, regular finite covariant single-metric Hessian implies Q C0(Δ)=λ_I3 Q C0(I3''). Actual BE may include split-dependent/BRST terms; λ and insertion OPEN. No early E6 deletion.

## Z-706｜平坦資料不辨識曲背景與基底依賴（v2.96）
【PROVED witness】T860：background-covariant ℛ³ zero flat, raw sewn3S+12Z,Q6, weighted−3, not actual BE or allowed physical arbitrary shift. Basis E'=E(I+NT): u'=u−w,v'=v+w, closed r invariant, reapplied coefficient-MS change2w. Transform all terms for same scheme.

## Z-707｜物理匹配續接（v2.96）
【CONDITIONAL ledger / OPEN】T861：258 exact checks; local373/72, product diagnostic163/72 unchanged. Next actual covariant/BRST Δ, curved Ward, I3 coefficient and insertion. Full HV/MS/BRST/other graphs/all-orders/priority OPEN.


## Z-708｜曲背景單一度規 Hessian Ward 秩驗收（v2.97）
【PROVED necessary condition】T862：BKξ=Lie_ξ E+E divξ，order≤1；rank10 reconstruct E；trace image rank10，ℛ³ background witness fails. Actual Δ_BE curved Ward OPEN; not sufficient for invariant integrability.

## Z-709｜RF 完整 de Donder 的 gauge/scalar/TT 分解（v2.97）
【PROVED under RF parametrices】T863：S=J−K d Ls⁻¹, S†P S=−6；G=Π_TT L⁻¹+K Lv⁻²K†/2−S Ls⁻¹S†/6。Exact symbol model ranks5/4/1. Nonlocal projectors not local heat fibers.

## Z-710｜曲率立方 ordinary insertion 的 gauge/scalar 留數消去（v2.97）
【PROVED conditional integrated reduction】T864：Ward linear E, weight2 scalar only Ric contraction or total divergence; Weyl³ conformal J†BJ=2W³, scalar RF log zero. Q(I3'')=Q_TT(W³''); local rank9 E also sufficient. Actual numerical TT/E trace OPEN.

## Z-711｜I3 可辨識三點校準及 frozen-null 零（v2.97）
【PROVED algebraic extraction】T865：complex null three-wave I3 cubic6, all Ricci directions zero, λ=cubic/6 (half-Hessian background-linear bilinear /3). Frozen same-p null δR products zero. Actual λ_BE not computed.

## Z-712｜完整曲率立方局部弱二次變分生成器（v2.97）
【PROVED coefficient expansion / tested】T866：normal ∂²h conversion, inverse metric wedge/density and full Riem/Weyl Taylor, 8tr(3A²M2+3AM1²+3d1 A²M1+d2 A³). Four grades00,11,02+20,22. 49 exact checks including 16 independent full perturbed metric curvature contractions. Heat sewing OPEN.

## Z-713｜BE 實際匹配驗收接口與總帳（v2.97）
【CONDITIONAL ledger / OPEN】T867：708 exact checks; 373/72 local and163/72 diagnostic unchanged. Actual curved Ward and λ, T866 rank9 mixed-endpoint heat residue, other BRST/forest matching remain. Full physical/all-orders/priority OPEN.


## Z-714｜混合端點熱 log jet 與完整弱 Hessian 張量（v2.98）
【PROVED under T293/T294 / tested】T868：Dxy=H−D2+{Ω,R}/2；完整 true Hessian blocks 00,11,02+20,22，sym derivative slot multiplicities，6 full weak coefficient checks。

## Z-715｜Weyl³ 低階 ordinary residue 抵消（v2.98）
【CONDITIONAL numerical】T869：00 density0,11=12S,02+20=−12S；Q=(0,−24,24)，sum0。四曲率探針、八 TF exclusion checks。true Hessian unweighted.

## Z-716｜雙 Hessian 轉有序同端點算子（v2.98）
【PROVED reduction / CONDITIONAL numerical】T870：U sym pair，V=div U，W=ordered div²U；principal 6J2+4J3−6J4 rank4，21 matrices，Q_sym4−238/9。sym3 IBP Ws:(−3D2+H) 保留 derivative order。

## Z-717｜曲率立方普通熱核商投影（v2.98）
【CONDITIONAL numerical】T871：ordered correction algebraic−1081/18，gradient−31，TF−5/2；combined Q unweighted true Hessian =−120。J1 analytic weak ΔRΔ Q24 and J2 fixed Q−8/3 matched. T864 Weyl³ representative. Not actual BE finite difference.

## Z-718｜協變有限反項的單方向數值匹配接口（v2.98）
【CONDITIONAL ledger / OPEN】T872：if actual Δ_cov=λ I3''+null, Q unweighted=−120λ; with BE cut−1/2 +60λ in true Hessian normalization; λ=Δ_3pt/6, conditional 10Δ_3pt. Actual λ and curved Ward/BRST/split OPEN, BE local373/72 and product diagnostic163/72 unchanged. Full physical/all-orders/priority OPEN。


## Z-719｜T667 六階接觸的真正 Ricci 協變完成（v2.99）
【PROVED under RF/IBP】T873：<Ah,LAh>=<h,L³h>/4−<Dh,Lv²Dh>/2+<P2h,LsP2h>/2 on E，T667/T756 contact 恰為 T856 Ricci-square completion，非只平坦一致。

## Z-720｜實際 BE first-N 曲背景 Ward 非零反例（v2.99）
【CONDITIONAL actual operator audit】T874：raw B4=(59/360,11/30,89/90,−19/45)，contact=(71/360,4/15,4/45,−4/45)，remaining=(-1/30,1/10,9/10,−1/3)。Actual E01 sources−23/60、contact−13/60 ⇒ pure gauge−1/6，finite equal-argument+1/3。原 E01 三來源選擇性重跑因具體漏洞。非閉合 Q 修正。

## Z-721｜無跡規範主符號 rank2 約束（v2.99）
【PROVED necessary test】T875：J3(h,g)=0、J2(h,g)=J4(h,g) for transverse gauge；electric row(-2,1,0,1)、magnetic(-4,0,0,0) rank2。Finite missing terms d1=−1/15,d2+d4=−7/15。80 structural comparisons，非充分 Ward 或物理修正。

## Z-722｜最高曲背景主符號的 I3 不可辨識性（v2.99）
【PROVED restricted principal statement】T876：Ricci-square C Ric Ric q=(J2−J4)/2，R C² q=−4J3，兩 Q-null actions span gauge kernel。Weyl³ true Hessian principal=12q_A−q_R，故單靠凍結曲率四階主符號即使滿足 Ward 仍不能求 λ。24 probes ×2；不是完整作用量恆等。

## Z-723｜物理匹配新驗收（v2.99）
【OPEN】T877：BE local373/72、product diagnostic163/72、I3 ordinary−120 不變。Actual product first jet 不能直接作 single-metric invariant Hessian；先找 BRST/split、其他圖/forest 或真正 covariant basis，再提取 matched I3 three-point。完整物理/HV/MS/all-orders/priority OPEN。


## Z-724｜四階 gauge-fixing 候選補空間（v3.00）
【PROVED strict D4 symbol】T878：Y=x hp·(ℛh)p=J1/4−J2/2，L=(Y,J4)，WL det1/4，TT null。不是完整 BRST 分類。

## Z-725｜實際有限差額候選分解與鬼場測試（v3.00）
【CONDITIONAL / OPEN】T879：α4/15、β3/5，residual(0,−1/15,−9/5,1/15)；ghost δF K_g=xK/3。384 exact tensor checks。真實 ghost/B/antifield 匹配未完成，不加入總帳。

## Z-726｜Z-005 暗物質候選支線（v3.00）
【PROVED conditional EFT / OPEN physical application】T880：m_eff²=m²−2P(□)C²；exact Z2 protects lightest odd particle. FLRW C=0；massive adiabatic homogeneous oscillation yields <ρ>∝a⁻³、<p>≈0，無豐度預測。背景零不等於擾動作用零。

## Z-727｜Z-006 隱藏物質混合逆問題（v3.00）
【CANDIDATE application / OPEN】T881：固定 elastic spectra 不定 mixed coupling；重媒介未必穩定。不是暗物質發現，需生成率與觀測驗證。獨立支線，主線 local373/72, diagnostic163/72, I3−120 不變。


## Z-728｜固定線性 gauge 的 b 方程（v3.01）
【PROVED under fixed variables/regulator】T882：Γ_b=Fh+ξ b，禁止單獨加入 T879 δΨ；ghost/antifield linked. Standard BRST identity.

## Z-729｜固定 gauge 場重定義的 Ward 降秩（v3.01）
【PROVED conditional principal algebra】T883：Z columns (1/4,1/2,0,0),(0,1,0,−1)；WZ rank1，ℓ=(-2,1,0,1) annihilates homogeneous field redefinition, actual ℓc=1/3；768 checks，64 nonzero gauge witnesses。未證明完整 GB order ST homogeneous。

## Z-730｜實際 ST 聯合驗收（v3.01）
【OPEN matching interface】T884：需實際 ghost/antifield、tadpole、D-dimensional GB cross/other forest；若 homogeneous fixed gauge 則 ℓd=−1/3。不可任意填補。主線總帳不變。

## Z-731｜Z-006 自交互作用與穩定性審核（v3.01）
【PROVED tree EFT formulas / CANDIDATE DM application】T885：b²≤4ac tree mediator Gram；contact σ/m=9(h/M)^4/(8πm³)，stabilizer λ alters amplitude to 12h²/M²−λ；SIDM density/mass matching and velocity dependence required. No abundance/observational proof; no new P10 value.


## Z-732｜統一 EH 作用量與歷史 stripped 傳播子／頂點正規化（v3.02）
【PROVED action convention】T886：positive E''=−PL/2+F†F；G=(PL)^{-1} 对應 S=−2E+αGB+S_gf，V_act,W_act=−2 raw。144 direct action comparisons。

## Z-733｜同一一圈行列式的 BE−2JG 與 transverse double Ward（v3.02）
【PROVED factor / CONDITIONAL local matching】T887：normalized αt² bubble BE−2JG; BE residual ℓ−1/6、JG ℓ−1/12 → exact0. 16 determinant comparisons; archived T289 rows rebuilt. Lovelock quartic tadpole external derivative≤2. Not full ST.

## Z-734｜實際鬼場四階開放係數與有效作用量符號（v3.02）
【CONDITIONAL local numeric / PROVED Gaussian sign】T888：actual raw Σ jets (−1/6,1/20,−11/60,−8/15), total−5/6; actual chosen-action 1PI ghost =−Σ/2; finite−5/6 xK. 24 Grassmann exact checks. Not full HV.

## Z-735｜投影聯合 ST 候選與場／鬼場配對接觸（v3.02）
【PROVED algebra / CONDITIONAL compatible principal】T889：c=(-5/12,-4/3,-17/6,1/2); X=−5/6 X1−1/4 X2, Y=−K/4, U=−XKg+KgY. q remaining −17J3/6; 48×6 projected checks; paired determinants trace X−trace Y contact. Actual antifield vertex/lower jets/traceful matching OPEN.

## Z-736｜同一作用量的五圖權重及歷史 raw 界線（v3.02）
【PROVED convention / OPEN physical】T890：T139 ratios (1,−2,−2,4,1) for S=−2E+αGB+S_gf. Keep raw BE373/72, product diagnostic163/72, JG E−341/60, I3−120; do not silently use normalized examples as full ledger. Full ST/forest/HV/MS/all-orders/priority OPEN.


## Z-737｜實際反場–鬼場開放主符號生成器（v3.03）
【PROVED reduction / CONDITIONAL calculation】T891：固定 linear split source h* Lie_c h, GB插入 J，原 Lie row 與 FP U0/U1/U2；T853 finite convention raw B=2J。非兩迴圈 cut factor。

## Z-738｜反場–鬼場有限差額與觀測核（v3.03）
【CONDITIONAL numerical】T892：MM/EE/EM/ES radial+explicit，rank3，U=5/6 xℛ(Kg ξ)−1/3(p·ξ)K。F U=−5/6 xKξ，V302 transverse candidate blind to longitudinal term. 12 probes 45 source holdouts；新資訊核示例，非全 ST。

## Z-739｜完整維度 Feynman shift 獨立核對（v3.03）
【CONDITIONAL numerical check】T893：full tensor P inverse, no block split, t³l² and −3Δt¹l⁴. 2×8 final dimensions, 2 holdouts, jets −100/3,640/3。一般與非零縱向見證。

## Z-740｜完整有跡主符號的 ST 必要預測（v3.03）
【PROVED conditional algebra / OPEN actual metric】T894：actual U matched by adding X3=K tr(h)/6, J5=x tr(h) tr(Kh), predicted finite c5=3 under homogeneous ST; 672 exact checks of algebra. Actual metric J5 NOT computed, cannot infer closure.

## Z-741｜反場主符號匹配總帳（v3.03）
【CONDITIONAL / OPEN】T895：historical Q unchanged; next direct actual J5 trace/E cross, then lower antifield/metric jets, I3 coefficient, complete forest/HV/MS/BRST. No recomputation of closed raw integrals. Dark matter separate unchanged.

## Z-742｜實際 BE 有跡四階交叉及全 Ricci 接觸（v3.04）
【CONDITIONAL numerical / PROVED contact】T896：4新 h± probes，BE cross 61/18,−122/9；contact 2/9,−8/9，b5=−16/15。三來源平均各回到既有無跡係數。

## Z-743｜實際 JG 有跡 first-N 係數（v3.04）
【CONDITIONAL numerical】T897：兩組 d4..16 原始張量/角向/shift，jets 7/40,−163/120；g5=13/60。26 actual evaluations，8 dimension holdouts。

## Z-744｜完整實際四階 ST 主符號匹配（v3.04）
【CONDITIONAL verified principal】T898：BE−2JG fifth−3/2，finite c5=3，獨立於 ST 預測的實算。全 c=(−5/12,−4/3,−17/6,1/2,3)。82 ledger checks；full low jets/ST/HV OPEN。

## Z-745｜完整五維 Ward 商仍不能識別 I3（v3.04）
【PROVED principal algebra】T899：J rank5，gauge rank3，kernel span q_A,q_R；Weyl³ true p⁴=(0,6,4,−6,−4)=12q_A−q_R。123 checks incl full weak curvature Hessian and scale. 不再重算 p⁴ 以辨識 λ。

## Z-746｜常數純跡零動量 I3 辨識（v3.04）
【PROVED conditional scaling / OPEN actual application】T900：F[sg]=s^−1F[g]；F''(g,g)=2λ∫I3，q(g)=λ∫I3；RF EH paired field map vanishes on g. 需 actual lower H0 and full covariant/split/BRST matching；未算 λ。原創候選為應用策略，基本縮放已知。

## Z-747｜GB 插入常數 product scale 固定規範轉移（v3.05）
【PROVED conditional local residue】T901：G L†=K(LK)^−1，δ Res Tr GB/2=−Res Tr[(LK)^−1 δL G B K]；B K 由 GB EOM J 控制，不是假設為零。RF product、parallel gauge weights、weight6、mass-free integrated quotient 下只可能 J Ricci 或 total divergence，故差額為零。非任意規範/點態/非局部結論。

## Z-748｜實際外部零動量純跡積分圖總和（v3.05）
【CONDITIONAL verified coefficient】T902：T71 舊 V4 residue ×(−1/2) 恢復共同作用量，F(s,u;N)=N s^−1 u^(N/2)∫I3/16；raw first-N q=1/16，finite−1/8，Hessian−1/4。λ_I3=−1/8 僅當完整 single-metric matching 成立；不得寫入物理總帳。

## Z-749｜全 D 常數純跡四圖與單線項必要性（v3.05）
【PROVED conditional decomposition】T903：fixed gauge G(s)=s^−a P+W；Res BW=0。四項 GB tad/EH tad/BE/JG first-N weights 3,−1,−2,1，finite 各−3/8,1/8,1/4,−1/8。只適用 full D scale，非 exterior individual coefficients。

## Z-750｜常數內部尺度的 first-N 資訊核（v3.05）
【PROVED conditional algebra】T904：所有外部常數 scale jets [N t^k]=(-1)^k I3/16；任意至少一內部常數 scale derivative 的 first-N 積分係數零，高階 N²v=I3/32。非一般場零核。

## Z-751｜低階 trace 測試與未閉合 ST（v3.05）
【VERIFIED scoped / OPEN】T905：257 exact comparisons，858 inherited tensor checks on 12 new non-diagonal inputs。一般 lower antifield/metric, split and inhomogeneous ST, physical matching open；歷史物理數值不改。

## Z-752｜一階 Weyl 導數反場資訊商（v3.06）
【PROVED scoped】T906：RF strict exterior parity-even ∇C p² source span A,B；Bianchi D'=A−2B，F A=−(∇_p K)ξ，F B=0；rank2→1。鬼場主投影盲方向需實際反場驗證。

## Z-753｜實際 ∇C p² 源係數（v3.06）
【VERIFIED scoped coefficient】T907–908：保留背景 q 一階，兩條 graviton k,k+q、ghost k+p；原始圖給 U2=−5A/6+B/3。6 探針及全維 simplex 位移 16 evaluations、2 first-N matches（46,−232）。regular finite convention；非物理 HV/MS coefficient。

## Z-754｜RF 高階曲率導數收縮約化（v3.06）
【PROVED scoped】T909：∇²C p 與 ∇³C p⁰ 在指定 source index contractions 可依 divergence/Bianchi/commutator 約化至 C²p 與 C∇C；不等於高階曲率 jets 自身為零。

## Z-755｜兩類剩餘源的完整資訊秩（v3.06）
【PROVED scoped】T909：C²p 四維（全 factor through K_g），鬼場投影 rank4；C∇C 三維投影 rank3。Spin(4) upper bounds + exact witness lower bounds。高階符號扣除後才可逆；實際低鬼場係數尚 OPEN。

## Z-756｜一階曲率 field map 實際源匹配（v3.06）
【PROVED conditional representation】T910：left-ordered Y_pr gives (A−2B)/4；X_d=3X1d/2−5X2d/12 reproduces actual U2。未實算 lower metric matching，不能宣告 full ST。

## Z-757｜低階來源重建與審核邊界（v3.06）
【VERIFIED scoped / OPEN】T911：288 algebra checks，6 source/projection ranks，first-jet space 24；actual ∇C source complete in convention, C²p/C∇C actual coefficients open. λ_I3 conditional；physical ledger unchanged。

## Z-758｜低階鬼場顯式反演（v3.07）
【PROVED scoped】T912：G2 coefficient polarization yields B_aj,mn=(T_an,jm+T_am,jn−T_aj,mn)/2, S=P B；G1 residual matrix symmetric iff source Q=P M exists. D4 trace reversal involutive.

## Z-759｜低階鬼場六維空間與反對稱驗收（v3.07）
【PROVED scoped】T913：C∇C p ghost rank6=3 symmetric+3 antisymmetric; parity-even ε times chiral-difference gradient not omitted. Three antisymmetric constraints after known higher/derivative source subtraction.

## Z-760｜高階源的低階交換子扣除（v3.07）
【VERIFIED scoped】T914：symmetrized insertion identity, explicit H2,H1 and four derivative S rows, actual lower ghost coefficients can be inverted without fit. 245 direct checks,596 scalar holdouts. p⁰ not computed; no actual full ghost coefficient inferred.

## Z-761｜實際純內部低階反場通道（v3.07）
【VERIFIED scoped coefficient】T915：I/I V_I original source yields U1=Jh/8−Jg tr(h)/48, U0=−g(∇J·ξ)/24, three probes ×5 dimensions ×2 comparisons exact. No other curved insertion coefficients inferred.

## Z-762｜V3.07 交接（v3.07）
【OPEN】T916：MM/EE/EM/ES curved corrections, ghost p⁰, general low metric, BRST/forest/HV/MS remain; physical ledger unchanged.


## Z-763｜普通傳播子勢項雙側隔離（v3.08）
【PROVED scoped】T917：weight5 低源的 E=2ℛ multiplication potential 可在 EE/EM/ES 左右插入；MM 普通 potential 零，非整個 MM 零。

## Z-764｜實際 C²p 勢項（v3.08）
【VERIFIED scoped coefficient】T918：四維係數 −23/96,−1/24,−5/6,−7/6；8 orbit probes +3 independent finite-D p witnesses. 未包含其餘幾何項。

## Z-765｜實際 C∇C 雙標記勢項（v3.08）
【VERIFIED scoped coefficient】T919：四分母 simplex centroid, qV/qE separately; total 1/144,37/576,−1/36；six RF jet witnesses. No ST fit.

## Z-766｜維數延拓角矩差額（v3.08）
【PROVED scoped】T920：homogeneous f0 degree5, raw angular U−S=(D−4)<k·a f0>/4=O(N²) here; first N invariant, second not necessarily. 81 finite-D comparisons with analytic correction.

## Z-767｜部分總帳及剩餘缺口（v3.08）
【OPEN】T921：II+potential partial U1=(−11/96,−1/16,−5/6,−7/6), U0=(−5/144,37/576,−1/36). Remaining represented connection, endpoint geometry, V4 commutators, higher curvature jets, actual lower ghost and metric, full BRST/forest/HV/MS. Physical ledger unchanged.

## Z-768｜四類 GB 插入排序差額（v3.09）
【PROVED scoped】T922：MM ordered−sym=JI/4 (T55 normalization)；EE/EM/ES difference zero. 不可再加於原 ordered/weak。

## Z-769｜實際 MM 排序差額低階源（v3.09）
【VERIFIED scoped coefficient】T923：δU1=7Jh/96−Jg tr h/96；δU0=−g(∇J·ξ)/48−(∇J⊗ξ+ξ⊗∇J)/48。120 exact finite-D comparisons in two integration routes; no ST fit.

## Z-770｜任意兩端點一階額外幾何（v3.09）
【KNOWN / PROVED scoped】T924：radial Ω phase and ∇Ω gradient, Weyl world and ∇C gradient; RF rough amplitude zero at these grades, not endpoint derivatives. T208 conventions.

## Z-771｜EE 一階額外幾何 Gaussian bridge（v3.09）
【PROVED scoped; CANDIDATE method】T925：collapse insertion point with m=(bX+aY)/s, v=2ab/s. Two nonzero covariance corrections involving Ω and Weyl world with mark first derivative; 368 exact comparisons,16 nonzero witnesses. Endpoint graph integrals OPEN.

## Z-772｜雙規約部分總帳及交接（v3.09）
【OPEN】T926：sym MM partial U1=(−1/24,−7/96,−5/6,−7/6), U0=(−1/18,25/576,−1/36)；ordered/weak use T921 not add T923. Next EE endpoints/time, differentiated bridge EM/ES/MM, higher mark jets, lower ghost and metric, physical HV/MS/BRST/forest/all-order. Physical ledger unchanged.

## Z-773｜EE 時間比例消去（v3.10）
【PROVED scoped】T927：平均 m=(X+Y)/2,v=s/3，保留兩個非零 covariance 及 M2/M3；12 matrix averages,25 beta moments。尚未完成剩餘端點/時間積分。

## Z-774｜微分插入共用生成橋（v3.10）
【KNOWN / PROVED scoped; candidate application】T928：獨立 u,w 移位先微分再合併，60 exact coordinate comparisons；covariant endpoint corrections still open。

## Z-775｜RF 高階曲率 jet 仿射資訊商（v3.10）
【PROVED scoped】T929：sym second/third ranks58/136, free42/64；all relevant homogeneous traces vanish，1338 basis trace checks,40 actual null source checks。非所有高階 jet 為零。

## Z-776｜四類高階標記實際反場係數（v3.10）
【VERIFIED scoped coefficient】T930：U1_mark=−4ℛ_W h/3，U0_mark=0 via cancellation；224 directional evaluations, independent EE Wick/monomial. Extra curved geometry excluded.

## Z-777｜部分總帳及防重複（v3.10）
【PROVED scoped arithmetic / OPEN full】T931：sym U1=(−1/24,−7/96,−13/6,−7/6), U0 unchanged；ordered omit T923。不可再次加進 T927 全 mark。

## Z-778｜交接與驗收邊界（v3.10）
【OPEN】T932：actual extra connection/world/endpoint and residual time, lower ghost/metric, full BRST/split/forest/HV/MS/all-orders, priority. Physical ledger unchanged.

## Z-779｜鬼場兩端點世界函數零項（v3.11）
【PROVED scoped】T933：協變 FP 分部積分後，各端最多一階；w2/w3 皆含至少兩個 X 因子，原點及所需混合導數全零，適用 MM/EE/EM/ES。平行輸運非零；86 exact checks。

## Z-780｜EE scalar world covariance 實際座標係數（v3.11）
【VERIFIED scoped / algebra PROVED on complete basis】T934：C²p 常標記零；C∇C p⁰ coordinate coefficients (1/1728,−1/864,−1/108)，完整 10×24×4=960 tensor basis comparisons；不含 phase/frame，不是 full coefficient。

## Z-781｜曲率標記方向規約辨識（v3.11）
【VERIFIED scoped / OPEN general】T935：重建 T919 EE potential gradient 的 8 組 coordinate probes 恰為 archival opposite，源於單標記 q 方向；暫列 archive-converted new world=(−1/1728,1/864,1/108)，不入 official ledger 直到共同規約檢查。分開積分端點發散項錯誤已修，保留日誌。

## Z-782｜共用內部維數及時間矩（v3.11）
【KNOWN / PROVED scoped; candidate application】T936：獨立 shift convolution 直接生成全部內部微分矩；radial j≥1 first N 不能刪。EE sole radial time β(b+2,a+1)。6 radial +16 beta checks。

## Z-783｜交接（v3.11）
【OPEN】T937：EE phase/endpoint/frame，MM/EM/ES differentiated bridge，coordinate/archival global sign audit，lower ghost/metric，BRST/HV/MS/forest/all orders/priority。Physical ledger and T931 partial unchanged.


## Z-784｜FP Lie 跡及內部 ghost 高次矩（v3.12）
【PROVED scoped / VERIFIED】T938：tr Lieξ h=2h:∇ξ，即使 tr h=0；internal −4 k_N⁴ first N=−2/ρ²，修正新座標積分器兩漏項，恢復舊 EE potential S4=−7/6。

## Z-785｜EE 共用 endpoint jet generator（v3.12）
【PROVED scoped / CANDIDATE application】T939：Gaussian product jets、right A、FP trace、radial frame、external Taylor；原 phase/mark 保序，避免重複。

## Z-786｜EE 幾何低階實際係數（v3.12）
【VERIFIED scoped】T940：geom U1=(−1/96,5/192,−7/12,47/72), U0=(29/864,23/864,1/54)；112 evaluation rows incl calibration, 42 alternate holdouts; 260 cubature monomials。含 T934 once。

## Z-787｜三階 flat mark 方向規約（v3.12）
【PROVED scoped / VERIFIED】T941：i^(1−m)(−1)^n phase，EE m3 各 mark n=0..3 的 −,+,−,+ 12/12 direct comparisons；m1 p matches old，q opposite。Full ST convention OPEN。

## Z-788｜EE coordinate subtotal（v3.12）
【VERIFIED scoped / OPEN global】T942：U1=(−9/32,1/64,8/15,−37/72), U0=(−55/864,−13/216,37/540)。只在 T924/T927/T891 parametrix；不可混入 archival T931。

## Z-789｜交接（v3.12）
【OPEN】T943：MM/EM/ES differentiated bridge，actual low ghost/metric，full ST/split/HV/MS/forest/all-orders/priority。歷史物理總帳不改。

## Z-790｜MM 弱形式的內部鬼場選擇（v3.13）
【PROVED scoped】T944：外部 T,ξ 下 mixed source 左只留 ghost internal derivative；右 FP 跡為零；weak form 已含原 ordered operator，勿再加 T923。

## Z-791｜插入點聯絡的高斯 IBP 約化（v3.13）
【VERIFIED scoped / candidate application】T945：J_A=(d/s)·E(F+H)−2(1−r)E∂F+2rE∂H；實際 U1=(7/96,−1/96,0,0), U0=(5/216,5/864,2/27)。常標記 kernel 等於有效 JI/8，完整 55 Weyl polarizations ×2 checks；不等於一般排序差額。

## Z-792｜微分插入點標架雙高斯 IBP（v3.13）
【VERIFIED scoped / candidate application】T946：兩內端導數乘積的 covariance 與二階導數項不可刪；MM U1=(0,−1/384,1/12,−5/72), U0=(−1/108,−1/432,−1/54)。

## Z-793｜MM 兩插入點分量小計（v3.13）
【VERIFIED scoped】T947：U1=(7/96,−5/384,1/12,−5/72), U0=(1/72,1/288,1/18)；48 evals,1280 direct matrix comparisons,24 holdouts,130 alternate moments。不可重加 T923。非完整 MM。

## Z-794｜交接（v3.13）
【OPEN】T948：MM ordinary phase/world/outer endpoints，EM/ES actual geometry，low ghost/metric，BRST/HV/MS/forest/all-orders/priority。Physical ledger unchanged.

## Z-795｜MM 平坦弱核的跡與散度約化（v3.14）
【PROVED scoped / VERIFIED】T949：J0=−C(y,y)/(2s²), J1=−∇_y C(y,y)/(4s²)，Ricci-flat Bianchi 消除跡、散度；640 direct matrix/jet comparisons.

## Z-796｜MM 外端點幾何（v3.14）
【VERIFIED scoped】T950：outer frame U1=(0,0,1/6,−1/12), U0=(1/432,−1/216,1/54)；externalA U1=(−1/96,1/96,0,1/12), U0=(5/432,−1/432,1/27)。48 exact evals, 24 holdouts, 130 alternate moment checks. Internal ghost exterior scalar.

## Z-797｜MM 部分總帳（v3.14）
【VERIFIED scoped / OPEN global】T951：T947+outer U1=(1/16,−1/384,1/4,−5/72), U0=(1/36,−1/288,1/9)。勿重加 T923。仍缺 world/phase；不與 Fourier subtotal 混加。

## Z-798｜交接（v3.14）
【OPEN】T952：MM world/phase、EM/ES actual geometry、low ghost/metric、BRST/split/HV/MS/forest/all-orders/priority；歷史物理總帳不改。


## Z-799｜原點弱形式右線幾何 IBP（v3.15）
【PROVED scoped】T953: J_P=−E[Z_r Z_t M_rt P]/(2a²), left geometry zero at X=0, trace/divergence RF zero; right fibre A once. World k=0 pole vanishes by antisymmetry.

## Z-800｜MM phase/world 直接係數（v3.15）
【VERIFIED scoped / candidate application】T954: phase+world U1=(1/48,−1/128,−1/4,−5/72), U0=(−1/96,1/96,−1/18); 48 evals,960 direct entries,130 moments,12 holdouts; inherited basis.

## Z-801｜MM 指定低階分解完成（v3.15）
【VERIFIED scoped / OPEN global】T955: U1_MM=(1/12,−1/96,0,−5/36), U0_MM=(5/288,1/144,1/18); third p component cancels. EE unchanged.

## Z-802｜交接（v3.15）
【OPEN】T956: EM/ES geometry, low ghost/metric, full ST/BRST/HV/MS/forest/all-orders/priority. Historical physical ledger unchanged.


## Z-803｜ES radial 純內部源約化（v3.16）
【PROVED scoped】T957: only E-left S0-right; internal scalar ghost, +2/ρ after first N; no exterior ξ derivative. Not valid for ES explicit.

## Z-804｜ES radial weak geometry（v3.16）
【VERIFIED scoped / candidate method】T958: corrected conn, frame, world, outer total U1=(0,0,−1/12,1/18), U0=(−1/864,1/432,−1/108). E fibre symmetrization before Ω action essential; initial coefficients superseded. Rectangular one-derivative EM bridge formula, EM source not evaluated.

## Z-805｜ES radial potential gradient（v3.16）
【VERIFIED scoped】T959: U1=(0,0,0,−1/12), U0=(−1/288,1/144,1/18). 6 independent original Fourier gradient comparisons.

## Z-806｜ES radial 指定低階分解（v3.16）
【VERIFIED scoped / OPEN global】T960: U1=(0,0,−1/20,−1/36), U0=(−1/216,1/108,7/540). 120 graph slices,2240 direct entries,130 moments,45 holdouts,6 Fourier gradient comparisons. EE/MM unchanged.

## Z-807｜交接（v3.16）
【OPEN】T961: ES explicit、EM、low ghost/metric、full ST/BRST/split/HV/MS/forest/all-orders/priority. Conditional λ_I3=−1/8, physical ledger unchanged.

## Z-808｜ES explicit 形式跡及矩形核（v3.17）
【PROVED scoped】T962–963: first N trace-reversed scalar has formal trace −1 and exterior −I4/2; H_S exterior zero on advective right value, not on ∇ξ Lie source. Both orientations retained. Mixed endpoint derivatives of cubic flat rectangular kernel verified on 2400 entries.

## Z-809｜ES explicit 外端點實算（v3.17）
【VERIFIED scoped / candidate application】T964: ghost/frame/external A subtotal U1=(−5/144,13/288,5/18,1/9), U0=(1/12,1/32,2/9). 60 slice evaluations,30 held-out comparisons,130 moments,3 independent raw Fourier potential p calibrations. Inherited geometry and basis; not complete ES explicit.

## Z-810｜ES explicit 分帳（v3.17）
【VERIFIED arithmetic / OPEN full graph】T965: archived explicit potential grad=(1/24,−1/48,0), by subtracting radial from coordinate total; not new independent integral. Partial U1=(−1/72,5/576,−5/9,19/36), U0=(1/8,1/96,2/9). Historical physical ledger unchanged.

## Z-811｜交接（v3.17）
【OPEN】T965: explicit mark A/frame, E line phase/world with mixed endpoint derivatives, EM, low ghost/metric, full ST/BRST/HV/MS/forest/all-orders/priority. Do not repeat EE/MM/ES radial or explicit outer slices except concrete discrepancy.


## Z-812｜矩形雙端點插入點聯絡（v3.18）
【PROVED scoped】T966–967: E-left/right bridge connection identity and base derivative ∂X|Y=∂X|d−∂d; retain all Z polynomial slots. Both orientations and formal trace.

## Z-813｜ES explicit 插入點實算（v3.18）
【VERIFIED scoped / candidate application】T968: conn+frame U1=(7/144,13/1152,7/9,−7/12), U0=(35/864,−7/864,2/27). 36 evals,768 direct directional jet entries,130 moments,12 holdouts. Initial frame selector double-count corrected.

## Z-814｜任意端點傳播線弱式 IBP（v3.18）
【PROVED scoped】T969: original weak kernel with left phase/world reduces to −E[R_r R_t Q_rt], right to −E[L_r L_t Q_rt]; second Gaussian IBP eliminates double endpoint poles before moment integration, trace/divergence assumptions explicit. 384 exact general endpoint matrix entries. Full line coefficient still OPEN; prototype timed out twice, no rank fit.

## Z-815｜ES explicit 部分總帳（v3.18）
【VERIFIED arithmetic / OPEN full graph】T970: U1=(5/144,23/1152,2/9,−1/18), U0=(143/864,1/432,8/27). Only verified insertion point terms added. Historical physical ledger unchanged.

## Z-816｜交接（v3.18）
【OPEN】ES explicit phase/world, EM, low ghost/metric, full ST/BRST/HV/MS/forest/all-orders/priority. Do not repeat EE/MM/ES radial or explicit outer/mark slices except concrete discrepancy. Experimental line script/logs preserved; need slice-specific time/basis fits and independent mixed covariant derivative checks.


## Z-817｜對稱多項式壓縮與端點微分（v3.19）
【PROVED scoped】T971: multiplicity α coefficient sum, exact polynomial first/second derivative, base slots separate. Standard polynomial identity; candidate application to T969.

## Z-818｜ES explicit 傳播線實算（v3.19）
【VERIFIED scoped】T972: U1_line=(−5/144,−1/144,−25/18,1/4), U0_line=(−13/864,1/108,−1/27). 36 evals,4128 dense jets,130 alternate moments,12 holdouts. Prior 11 values reproduced. No full BRST claim.

## Z-819｜ES 指定低階分解（v3.19）
【VERIFIED arithmetic/scoped】T973: explicit U1=(0,5/384,−7/6,7/36), U0=(65/432,5/432,7/27); ES all U1=(0,5/384,−73/60,1/6), U0=(7/48,1/48,49/180). EE/MM unchanged.

## Z-820｜EM 單微分高斯橋（v3.19）
【PROVED scoped】T974: divergence-free marker, differentiated-line phase/world IBP and first Gaussian moment reduction; 1536 direct component checks. Other-line derivative must not be added blindly. Full EM coefficients OPEN.

## Z-821｜條件式統一座標基線及交接（v3.19）
【VERIFIED arithmetic / OPEN actual EM】T975: under T941 conversion, partial U1=(−1/16,1/384,−1/2,−59/72), U0=(167/864,7/1728,19/54), before EM extra geometry. Physical ledger unchanged. Full EM, low ghost/metric ST/BRST/HV/MS/forest/all-orders/priority OPEN.


## Z-822｜EM 固定內部 label 與徑向維數分離（v3.20）
【VERIFIED scoped】T976：固定內部 label 的五分量縮併與 N=0 四維時間權重分離，9 raw Fourier potential calibrations exact scalar normalization 1；保留初始 ℛ 指標錯誤日誌。不是 D=5 物理積分。

## Z-823｜EM 三類外端幾何實算（v3.20）
【VERIFIED scoped】T977: U1_outer=(1/48,−1/192,−1/4,29/72), U0_outer=(13/3456,109/3456,5/216)。54 evals,270000 endpoint polynomial entries,296 alternate moments,27 holdouts。無 ST 反填。

## Z-824｜EM 單導數插入點 Gaussian bridge（v3.20）
【PROVED scoped】T978：以 Q=M_c A_c 或 Q_μ=M_c f_cμ 表示矩形插入；內部 Gaussian derivative factor 與外部 IBP 分離，保留 divergence term；固定 d 基點導數及 d_N 乘積微分。標準 Wick/beta identities 的指定應用，首創性未查核。

## Z-825｜EM 插入點 A/frame 實算（v3.20）
【VERIFIED scoped】T979: U1_insert=(−1/192,−1/384,1/2,−31/72), U0_insert=(−17/864,−13/1728,7/108)。36 evals,3072 uncollapsed bridge value/base directional entries,12 holdouts；無 ST 反填。

## Z-826｜條件式部分總帳及交接（v3.20）
【VERIFIED arithmetic / OPEN line coefficients】T980: U1_EM_partial=(5/192,−1/384,13/30,−13/36), U0_EM_partial=(125/3456,209/3456,47/1080)。all known U1=(−3/64,−1/192,−1/4,−61/72), U0=(613/3456,97/3456,95/216)。EM E/V line phase/world 尚未求係數。low ghost/metric ST、BRST、HV/MS、forest/all-orders、priority OPEN。物理總帳不變。

## Z-827｜EM E/V 單導數傳播線共同橋核（v3.21）
【PROVED scoped】T981：幾何左線 −d_N E[R_cQ_c]/s、右線 +d_N E[L_cQ_c]/s；被微分 E 線利用 T974 IBP，其他 V 線維持原導數，纖維次序與端點聯絡保留。標準 Wick/IBP 的指定應用，首創性未確認。

## Z-828｜EM phase/world 實際積分（v3.21）
【VERIFIED scoped】T982：U1_line=(−1/64,1/128,−2/3,29/72)，U0_line=(11/384,−1/384,5/72)。36 actual evals, six full-rank fits, 1536 direct bridge components, six graph holdouts；初次 mark 參數錯誤已修正。

## Z-829｜指定反場總帳（v3.21）
【VERIFIED arithmetic / CONDITIONAL scope】T983：EM U1=(1/96,1/192,−7/30,1/24)，U0=(7/108,25/432,61/540)；all U1=(−1/16,1/384,−11/12,−4/9)，U0=(89/432,11/432,55/108)。不更動物理總帳。

## Z-830｜低階鬼場投影條件式驗收目標（v3.21）
【DERIVED conditional / OPEN actual ghost】T984：T914 線性投影加 T941 U3/U2 規約轉換，G2=(1/18,37/2304,1/72,7/72)，G1=(263/2304,101/2304,115/144,−19/1152,−175/72,−7/144)。須獨立實算鬼場，不得反填；完整 ST 未證明。

## Z-831｜反場通道分解完成與下一階段（v3.21）
【OPEN full ST/BRST】T985：四類已命名反場局部通道完成；低階鬼場 p²/p¹/p⁰、一般低階度規、split/BRST、HV/MS/forest/all-orders、priority 尚未完成。λ_I3=−1/8 仍為條件候選。


## Z-832｜完整維數 antighost 投影與一階資訊缺失（v3.22）
【PROVED scoped / standard identity application】T986：F_D U=F_4 U_4−∇tr_N U_N/2，固定線性規範 h*−F†bar c 來源替換。僅外部反場輸出不能決定 full-D ghost；第一維數 jet 不可忽略 N 項。T984 不再視為完整驗收目標。

## Z-833｜純內部 I/I 實際完整鬼場反例（v3.22）
【VERIFIED scoped】T987：A' =1/8，B'=−1/24。56 exact full-D angular comparisons；縱向 full1/12 vs exterior1/6，差 −1/12。無 ST 反填，未推斷其他通道總差額。

## Z-834｜I/I 內跡與低階標記鬼場係數（v3.22）
【VERIFIED scoped】T988：tau_II=(J div c−∇J·c)/6；δG2=(0,1/48,0,0), δG1=(−1/48,−1/48,0,−1/24,0,0)，p^0 scalar marked Hessian difference +Hess(J)c/12。完整 curved p^0 尚待驗收。

## Z-835｜兩純量係數的內跡資訊商（v3.22）
【PROVED scoped】T989：parity-even RF local polynomial tau=a J div c+b∇J·c。Spin(4) contraction and divergence reduction；δG2=(0,a/8,0,0), δG1=(a/8+b/4,−a/8,0,−a/4,0,0)，δG0=−b Hess(J)c/2。未求其他通道 a,b；學術首創性未確認。

## Z-836｜更正鬼場驗收目標與交接（v3.22）
【CONDITIONAL / OPEN full ghost】T990：T984 only exterior；加入 II trace only partial G2=(1/18,85/2304,1/72,7/72), G1=(215/2304,53/2304,115/144,−67/1152,−175/72,−7/144)。其他內跡可能抵消，不可當完整數值。T983 exterior coefficients unchanged；full low ghost/metric ST/BRST/HV/MS/forest/all-orders/priority OPEN。


## Z-837｜內跡零方向與高階線性曲率標記（v3.23）
【PROVED scoped】T991：EE 左 E 的內部 Lie 輸出為零；parity-even 純量線性 Weyl 高階 jet 的所有收縮含 Weyl 跡或 innermost divergence，故零。限指定 RF product sector。

## Z-838｜MM/EM 內跡固定標號積分（v3.23）
【VERIFIED scoped / candidate】T992：固定 mixed label，保留內部高斯矩。MM=(0,5/48)，EM=(1/4,3/16)。完整維數 ordinary potential 校準；沿用曲背景局部核。

## Z-839｜ES 內跡一次維數分帳（v3.23）
【VERIFIED scoped / candidate】T993：scalar-left advective internal sum O(N²)，固定標號 derivative 保留。ES=(1/32,−1/6)，ordinary potential a=1/8 獨立校準。

## Z-840｜內跡候選總帳（v3.23）
【CONDITIONAL】T994：(a,b)=(43/96,−1/24)。126 local evaluations + 63 alt holdouts；無完整曲背景 ghost 實算。

## Z-841｜完整維數條件驗收（v3.23）
【CONDITIONAL / OPEN full ghost】T995：G2=(1/18,83/1152,1/72,7/72)，G1=(23/144,−7/576,115/144,−37/288,−175/72,−7/144)。p0 trace correction Hess(J)xi/48。完整獨立鬼場與度規 ST、BRST、HV/MS、forest/all-orders OPEN；物理總帳不改。


## Z-842｜完整 D 維 FP 直接頂點（v3.24）
【VERIFIED scoped】T996：直接展開 FP2 矩陣，72/72 有理整數 contraction；保留完整 D 跡，非四維 H_b 代入。

## Z-843｜C²p² ordinary potential 鬼場（v3.24）
【VERIFIED scoped / candidate】T997：三 block 實算合計 G2=(−23/192,7/384,−5/12,−7/12)。rank4、7 probes、42 shifted/unshifted comparisons。依既有原始勢項及維數延拓規約。

## Z-844｜C∇C p ordinary potential 鬼場（v3.24）
【VERIFIED scoped / candidate】T998：三 block 合計 G1=(15/64,−1/16,5/12,53/192,−29/12,0)。rank6、9 probes、24 shifted/unshifted comparisons；第六方向只在本子通道為零。

## Z-845｜完整維數勢項投影比較（v3.24）
【VERIFIED scoped】T999：30/30 coefficient comparisons，獨立原始 FP 頂點勢項與加入 tau 的投影相容。不是完整 ST。

## Z-846｜剩餘鬼場資訊商驗收（v3.24）
【CONDITIONAL / OPEN】T1000：G2 remaining=(65/576,25/576,31/72,49/72)，G1 remaining=(−1/576,35/576,55/144,−149/576,−1/72,−7/144)。扣除實算部分所得驗收差額，非實算。剩餘曲背景幾何、ghost p^0、metric ST、BRST、HV/MS、forest/all-orders OPEN；物理總帳不改。


## Z-847｜有序協變 jet 獨立重建（v3.25）
【PROVED / VERIFIED scoped】T1001：相鄰交換及 Leibniz prefix split，J_w=SymJet+δ(w)−avg δ。n≤4，23448 swap/sym checks（含留出）。既有 covariant jet algebra 的實作與應用，首創性未確認。

## Z-848｜低階投影的獨立算法核對（v3.25）
【VERIFIED conditional】T1002：直接縮併有序 J4,J3 等，重現 T995 全10係數，G1_6=−7/144。非獨立 loop。

## Z-849｜零階鬼場 rank-four 完備性（v3.25）
【PROVED scoped】T1003：Spin(4) multiplicities 1+2+1，基底 J3 ξ,trK ξ,K ξ,Hess J ξ；局部 parity-even RF weight6 假設。rank4 probes 與 exact character checks。原創候選，未確認首創性。

## Z-850｜零階完整維數條件式投影（v3.25）
【CONDITIONAL】T1002：G0=(−79/12,49/576,19/96,−125/576)；144/144 留出分量。依 T983/T994，非獨立圖係數。

## Z-851｜固定線性規範 antighost equation 約化（v3.25）
【KNOWN method / PROVED application / OPEN numerical audit】T1004–1005：K−F_D†bar c shift，Γ_barcc=−F_D Γ_Kc，在保留 shift 規約下成立；完整 D 跡必須保留。不構成對同一 kernel 遺漏的獨立檢查。T1000 residual 及歷史物理總帳不改；full curved ghost、metric ST、BRST/HV/MS/forest/all-orders OPEN。

## Z-852｜固定局部場映射的座標補全（v3.26）
【VERIFIED conditional】T1006：X_d=(1/2,1/12)，固定補全低階殘差 Q=(199/864,17/432,13/108)。依 T983，非獨立 loop。

## Z-853｜完整 metric contraction 枚舉（v3.26）
【PROVED scoped】T1007：C∇²h 360 expressions rank5，∇C∇h 120 expressions rank2；全部 relation 在1000+960 basis pairs 精確驗證。限 parity-even curvature-dependent natural linear maps。

## Z-854｜局部線性場映射不相容證書（v3.26）
【VERIFIED conditional / NO-GO scoped】T1008：累積 rank/augmented rank (3,3),(5,5),(9,9),(11,12)，exact left null certificate。非完整 BV no-go。

## Z-855｜Cotton 型零階資訊商殘差（v3.26）
【CONDITIONAL】T1009：r=(389/1728−2tau0,tau2/4−tau3−5/216,13/108)，唯一不可消除方向 Q3。若指定場映射成立且高階總帳固定，U0 Q3 須 7/18，而非 55/108；不反填。

## Z-856｜最小獨立 ST 反例檢查（v3.26）
【OPEN】T1010：優先 ∇J=0、Q3≠0 的 formal RF jet，並檢查非齊次 ST 和完整 BV sources。歷史物理總帳不改，full BRST/HV/MS/all-orders OPEN。

## Z-857｜純四階場映射 exact-zero lift（v3.27）
【PROVED scoped】T1011：O(4) flat principal 6+2，rank3/kernel5。K_gD/DK_g 三個 lifts、Δ Ric' 與 gΔ Scal' 兩個 lifts，RF 恆等零並張成全部核；剩餘 curvature maps 已由 T1007 覆蓋。不是 full BV no-go。

## Z-858｜反場十二維相容性資訊商（v3.27）
【PROVED/VERIFIED scoped, coefficients conditional】T1012：ℓ=(0,8/9,0,1/3,−1/3,0,0,0,0,0,0,1)，rank11 image in rank12 source space，ℓ·u=13/108；U1,Q1,Q2,U3 A,C 不影響相容殘差。原創候選，首創性未確認。

## Z-859｜稀疏 Cotton probe 與逐圖診斷（v3.27）
【VERIFIED formal/CONDITIONAL】T1013：chiral diag(1,2,−3), B=0, D=−5Dbase[4]+4Dbase[5], ξ=e0，∇J=0，Q3_02=−12,Q3_13=12，殘差 ∓13/9。MM/EE/EM/ESrad/ESexp/II quotient=(0,11/270,23/270,7/540,−1/54,0)。不以分圖必須閉合為假設。

## Z-860｜仿射與高反場生成元的嚴格四維投影限制（v3.27）
【PROVED scoped】T1014：Z=zJg，Lieξ Z 僅 S1,Q1；tree EH RF EOM 消去 quadratic antifield generator 的 Kc projection。非最小、非齊次、split、evanescent 不在此限定結論。

## Z-861｜非齊次一圈插入與兩圈差額 master equation（v3.27）
【KNOWN method / PROVED application】T1015：(S,L)_D=−(G,H)_D+breaking；兩圈 (S,Δ2)=−(Γ1^A,Δ1)−(Δ1,Δ1)/2+Δbreaking。N jet 保留 bracket contraction 與 lower-jet sources；單圖 local projection 相容性 OPEN。

## Z-862｜GB product tadpole 與 metric ST 來源縮減（v3.27）
【PROVED scoped / OPEN numerical】T1016：covariant variation E^G_ij=δ_ij E4/2，RF trace=NJ/2；32 full-D matrix/trace cases。metric h c 非齊次 GB term 約化為 −δ_h[∫√g E4 tr_N R_H/2]，ordinary EH internal trace/response 尚未實算。Cotton residual 未消除；歷史物理總帳不變；BRST/HV/MS/forest/all-orders OPEN。


## Z-863｜普通 EH 內部跡原始頂點縮併（v3.28）
【PROVED/VERIFIED scoped】T1017：移除 GB insertion，完整 D 維 trace reversal，60 original vertex comparisons。raw polynomial D(k·c)Q+D/(D−2)(p·c)Q+N/(D−2)[(2k·p+p²)(k·c)−k²(p·c)]。

## Z-864｜兩種普通 EH log extraction 的二階維數零（v3.28）
【PROVED/VERIFIED scoped】T1018：f_shift=N²(N+5)/(6(N+2)(N+4)), f_angle=4N²(N+5)/((N+4)(N+6)(N+8)); [N]=0，[N²]=5/48（共同 normalizations stripped）；16 exact evaluations。不可忽略 Laurent convolution。

## Z-865｜背景零跡與量子 response 的區分（v3.28）
【PROVED scoped / OPEN numerical】T1019：regular first-N RF local trace at h=0 zero，R'_H at fixed background not fixed by this; C h ∇c witness nonzero。

## Z-866｜GB 非齊次 canonical particular solution 的 Cotton 零投影（v3.28）
【CONDITIONAL PROOF】T1020：若 H=H_inv+(S,F) 且指定 local D-dimensional hypotheses, L_p=(G,F)；K²c generator weight3，僅一導數，GB internal gradient → S1,S2,Q1,Q2，ℓ=0。45 metric pairings and 405 full-D checks。D-dimensional cocycle/jet mixing OPEN。

## Z-867｜Cotton 診斷優先路徑（v3.28）
【OPEN】T1021：13/108 未消除，不反填；優先 independent EM/EE sparse Q3、actual D-dimensional cohomology and fixed-background response。歷史總帳不變，full BRST/HV/MS/forest/all-orders OPEN。


## Z-868｜單係數 Cotton 稀疏探針（v3.29）
【PROVED scoped】T1022：T:Q=(0,0,-24)，p=0；w3=-(T:U0)/24，無需多係數擬合。

## Z-869｜替代 support-shell 精確積分（v3.29）
【VERIFIED / KNOWN method】T1023：426 monomial checks，EE9、EM14 slices 重新積分全部吻合；共用局部幾何核。

## Z-870｜完整維數普通勢項 Cotton probe（v3.29）
【VERIFIED scoped】T1024：原始完整 D numerator，qV/qE 兩位置，18 shifted/unshifted scalar comparisons；EE/EM/ES Q3=(1/18,-1/12,1/18)。

## Z-871｜三階曲率標記定向審核（v3.29）
【VERIFIED scoped】T1025：19 directions，五個圖塊 Q3 及 EE Wick 交叉驗證，總和0。

## Z-872｜Cotton 剩餘障礙（v3.29）
【OPEN】T1026：EE=37/540、EM=61/540，殘差13/108保留。避免重複同核 cubature；獨立幾何核與完整 D BV/lower-jet extraction 待完成。

## Z-873｜Duhamel 獨立重建粗熱核（v3.30）
【PROVED scoped / KNOWN method】T1027：從 RNC inverse metric、radial connection 的 δΔ 經 Duhamel bridge 得 P2=Ω/2、P3=∇Ω/6、w2=C/(12t)、w3=∇C/(48t)，與 T924 一致。非新完整 marked graph。

## Z-874｜完整線性曲率基底檢驗（v3.30）
【VERIFIED】T1028：10+24 RF basis，816 exact integrand/time comparisons、340 radial/trace/divergence checks。未重用歷史熱核實作；RNC、curvature basis 前提共用。

## Z-875｜O(N) singlet BV 資訊商（v3.30）
【PROVED scoped】T1029：(F,G)_D|=(F_ext,G_ext)_4+N∫(f_h g_K−f_K g_h)，canonical density, product invariant slice，120 exact contractions；regular minimal insertion internal source −N/2∫√g(R r_L+E4 r_H)。維數解析延拓及非最小 sector 另驗。

## Z-876｜EH Hessian 內跡等價外部純跡（v3.30）
【PROVED scoped】T1030：(H_EH,D U)_ext=H_EH,4(U_ext+g τ/2)，RF product、covariant Euler Hessian。288 symbol/adjoint checks。T994 candidate shift S2=43/384,Q1=−1/48，ℓ=0；不修改反場或鬼場總帳。

## Z-877｜Laurent 與剩餘障礙（v3.30）
【PROVED algebra / OPEN physical】T1031：30 convolution checks；[N²]f_H=5/48 與 double-pole 可形成有限差額（不宣稱實際 pole）。13/108 OPEN；獨立 marked endpoint source、fixed-background EH h-response、Laurent/forest/nonminimal extraction 優先。

## Z-878｜展開 Lovelock Euler Hessian（v3.31）
【KNOWN method / PROVED variation formula】T1032：直接 δR、δRic、δQ、δJ 加 inverse/volume variation，重建完整 RF product V4，不重用 delta 實作。

## Z-879｜完整插入區塊獨立驗證（v3.31）
【VERIFIED scoped】T1033：N=0..4，420 full matrix probes，包含純 contact 與純 symbol。T49/T55 一致；非完整圖積分。

## Z-880｜FP 強形式對稱 jet 接觸項（v3.31）
【PROVED scoped / priority unverified】T1034：F(Lieξ h)=F_sym+(ℛh)ξ/2 on RF；120 strong and 120 weak product-rule exact checks。U=−F 時反號。不可重複加到已分部積分的弱形式。

## Z-881｜獨立端點驗收與未解項（v3.31）
【OPEN】T1035：新 strong oracle 可用以核對完整端點組裝，尚未積分。13/108 不改；fixed-background EH response、Laurent/forest/nonminimal 仍待完成。

## Z-882｜FP 密度散度的自由指標重建（v3.32）
【KNOWN divergence identity / scoped application】T1036：保留 right Lie tensor 的自由 FP 指標與 trace reversal，先做 densitized covariant divergence 再積分。RF 線性額外曲率階的 volume correction 零；不能重複加入 T1034 接觸。

## Z-883｜EE 強弱端點積分（v3.32）
【VERIFIED scoped】T1037：稀疏 Cotton witness 9/9 strong/weak rational comparisons, 9/9 combined relative-time integrands equal. 共用歷史 endpoint jets，非完整獨立圖。

## Z-884｜EM 直接端點與多項式對稱化（v3.32）
【VERIFIED scoped】T1038：EM 14/14 integrated coefficient matches；精確八階 stencil、728/728 polynomial jet term comparisons。共用歷史 jets。

## Z-885｜Cotton 障礙仍未消除（v3.32）
【OPEN】T1039：r=13/108 unchanged。優先 fixed-background EH quantum h-response 與 D-dimensional ST/Laurent/forest，或獨立重建 shared jets；不重跑同一 witness 的強弱形式。物理總帳不變。


## Z-886｜固定規範 EH 量子度規變分（v3.33）
【PROVED scoped / KNOWN method】T1040：constant total metric M=I+tH, gauge background fixed; δG=−GδQG, δghost=−H/w². Original linear-split vertices unchanged. Flat constant-H sector only.

## Z-887｜普通 EH 常數量子響應實算（v3.33）
【VERIFIED scoped / priority unverified】T1041：three independent raw [N] coefficients (−1/6,−1/12,7/12) in (tr H p²p·c, (p·Hp)(p·c), p²p·Hc). Old unperturbed trace first-N zero does not imply its variation zero. Not physical finite ST coefficient.

## Z-888｜完整維數變分與 Feynman 位移驗證（v3.33）
【VERIFIED scoped】T1042：36 ungrouped numerator checks, 9 first-N direct/shift comparisons. Laurent simple pole could retain first-N; unit pole example only, not actual forest. Exact symbolic rational arithmetic.

## Z-889｜完整 EH 響應未完成（v3.33）
【OPEN】T1043：general h momentum, RF curvature and full BV Laurent/forest/nonminimal. Cotton r=13/108 unchanged. No historical physical ledger changes.

## Z-890｜任意動量固定規範 FP 插入（v3.34）
【PROVED scoped】T1044：M e=(q·e)(Hv−v trH/2)+(w·v)He+w(q·He)−q(w·He)；q=0 → w²H。完整 D trace-reversal reduced numerator 16/16 exact comparisons.

## Z-891｜非零動量鬼場線第一維數符號（v3.34）
【VERIFIED scoped / priority unverified】T1045：18-dimensional parity-even scalar basis, rank 18, 18 rational coefficients in `zero_v334_新增推導.md`, 8 holdouts; q=0 controls 3/3. 15 directions invisible at q=0. Not whole EH response.

## Z-892｜三分母維數 jet 與 simplex 積分（v3.34）
【KNOWN method / scoped verification】T1046：first-N angular extraction for Q^m, m≥1, weight derivative 2^{m−1}(m−1)!; three-denominator simplex moment 2i!j!/(i+j+2)!. 5/5 independent shifted integration comparisons, common numerator.

## Z-893｜EH 任意動量立方頂點重建（v3.34）
【PROVED scoped / KNOWN Gamma-Gamma method】T1047：polarized ΓΓ cubic density in T1040 normalization, 12 constant-H and 12 arbitrary-momentum polarization checks. Vertex only, not graviton-loop integration.

## Z-894｜未解完整 EH 響應（v3.34）
【OPEN】T1048：general graviton-line loop integral, RF curvature-dependent response, Laurent/forest/nonminimal ST. Cotton residual 13/108 unchanged, physical ledger unchanged.


## Z-895｜引力線動量守恆（v3.35）
【PROVED scoped】T1049：固定右 FP k 與 w=k+p，EH cubic incoming (q,k−q,−k)，修正 T1047 交接分母為 k²(k−q)²(k+p)²；舊鬼場線不改。

## Z-896｜完整維數 invariant graph 與角矩（v3.35）
【VERIFIED scoped / KNOWN contraction method】T1050：ΓΓ 指標網路化為57個非零 path/cycle 單項式；QQ polynomial ring、完整 vertex 6/6、original endpoint 4/4。

## Z-897｜任意動量引力線實算（v3.35）
【VERIFIED scoped / priority unverified】T1051：18 independent first-N coefficients; rank18, 3 constant controls, 4 holdouts, 5 simplex comparisons. 詳新增推導。

## Z-898｜普通 EH 平坦兩線總響應（v3.35）
【VERIFIED scoped】T1052：鬼場線＋引力線 18 coefficients, q²(q·Hc) cancellation; 4 direct total holdouts. No ST fit.

## Z-899｜曲背景及 Laurent 匹配（v3.35）
【OPEN】T1053：RF curvature response、actual Laurent/forest/nonminimal ST 未完成；Cotton 13/108、歷史物理總帳不改。

## Z-900｜EH 曲率線性響應兩維資訊商（v3.36）
【PROVED scoped】T1054：RF parity-even local weight-three scalar response only C H∇ξ and C∇H ξ; ∇C contractions zero. Explicit diag(5,5) probe rank2. No curved loop value.

## Z-901｜GB 內部跡度規源形式伴隨（v3.36）
【PROVED scoped】T1055：∫J R_C = ∫H^ac[(a−b)JC_abcd∇^bξ^d−b(∇^bJ)C_abcdξ^d]. 16 exact transfer probes. Common BV/pole normalization not fixed.

## Z-902｜平坦兩線符號的十八係數轉移（v3.36）
【VERIFIED scoped】T1056：q=−p−r, r=J momentum. All 18 transferred coefficients in `zero_v336_新增推導.md`; 48 exact probes. Covariant lift ambiguity remains two curvature directions.

## Z-903｜稀疏度規源與 Cotton 殘差的不同投影（v3.36）
【PROVED scoped / OPEN matching】T1057–1058：∇J=∇ξ=0 annihilate curvature-linear ambiguity at the point, but third J jet of transferred flat source survives. No inference that U0 obstruction vanishes. r=13/108 unchanged; actual curved integrals and ST matching OPEN.


## Z-904｜Cotton 探針的三階純量曲率特解（v3.37）
【VERIFIED scoped】T1059：固定 historical C,D,D2，third sym Weyl jet rank136/200；J3 entries 002=-36096,013=320/3,112=11136。Formal prolongation only.

## Z-905｜三階曲率自由資訊商（v3.37）
【PROVED scoped / priority unverified】T1060：64-dimensional homogeneous kernel maps to all 16-dimensional Sym³₀ and all 9-dimensional tracefree pointwise metric-source tensors. Explicit correction; 17408 unreduced Bianchi/divergence checks +10 direct entries. Free-jet choice cannot establish physical cancellation.

## Z-906｜稀疏三階純量源的 Einstein 像（v3.37）
【PROVED scoped / KNOWN conformal variation】T1061：at ∇J=∇ξ=0, stripped source = δG(g ξ·∇J)/3. Pointwise only; distinct from ℓ(U) obstruction.

## Z-907｜一般平坦度規源的像商（v3.37）
【PROVED scoped / priority unverified】T1062：four metric-only scalar-marker maps, Einstein image rank3, augmented4. Full symbolic identities and explicit gauge witness 5/3. Does not establish full ST breaking.

## Z-908｜未完成的曲背景積分與非齊次匹配（v3.37）
【OPEN】T1063：a,b, complete h c ST, actual Laurent/forest/nonminimal and physical closure. 13/108 unchanged; no new loop integral.

## Z-909｜EH 內跡端點的 Weyl 勢項零（v3.38）
【PROVED scoped】T1064：trace-reversed A 的 external block 純跡，ℛ(RA)=0，排除兩個 ordinary potential placements；156 complete-D comparisons。

## Z-910｜右引力線普通勢項的曲率響應（v3.38）
【VERIFIED scoped / priority unverified】T1065–1066：raw first-N (a_pot,b_pot)=(13/24,1/24)，10 angular/simplex、8 holdouts、3 full-D original numerator checks。Only ordinary potential, not full curved response.

## Z-911｜普通勢項的非齊次度規源（v3.38）
【PROVED scoped】T1066：formal adjoint stripped coefficients a_pot−b_pot=1/2, −b_pot=−1/24. Sparse point ∇J=∇ξ=0 annihilates this sector, not full operator.

## Z-912｜完整曲率響應待完成（v3.38）
【OPEN】T1067：remaining curvature cubic contact, geometry, ordering, actual Laurent/forest/nonminimal. Full a,b not yet known; Cotton 13/108 unchanged.

## Z-913｜Ricci-flat EH 背景協變弱三次作用量（v3.39）
【KNOWN / PROVED scoped】T1068：聯絡差恆等式及分部積分，RF 下無獨立裸 Weyl 三點弱頂點；不消除協變導數交換及熱核幾何。

## Z-914｜EH 強形式二階導數排序接觸（v3.39）
【VERIFIED scoped / priority unverified】T1069–1070：左線 test-leg 強形式相對 symmetric second jet 的 raw contact (-5/24,1/12)；6 dense vertex, 8 angular/shift (2 rank +6 holdout), 3 full-D numerator comparisons. 不得再加至完整有序弱形式。

## Z-915｜鬼場線變分 FP 排序接觸零（v3.39）
【PROVED scoped】T1071：RA exterior pure trace, ℛ(RA)=0，FP contact proportional to ℛ(h)ξ，在 sole graviton 線恆零；其他幾何未排除。

## Z-916｜完整曲背景響應及分帳（v3.39）
【OPEN】T1071：一致規約下的全部幾何與曲率係數、ST/Laurent/forest/nonminimal；Cotton 13/108 不變。歷史物理總帳不變。


## Z-917｜FP 右端強形式排序接觸（v3.40）
【VERIFIED scoped / priority unverified】T1072–1073：raw B_contact=−ℛ(sym(e,c))/2，first-N (3/16,−1/16)，6 angular/shift,3 full-D numerator checks。不可重複加至弱形式。

## Z-918｜強形式兩接觸分帳（v3.40）
【PROVED algebra scoped】兩接觸和 (−1/48,1/48)；含普通勢項小計 (25/48,1/16)，僅 strong sym-jet 分帳，非完整 a,b。

## Z-919｜三線雙插入點高斯幾何資訊商（v3.40）
【KNOWN Gaussian / PROVED scoped】T1074：cov V，detV=4abc/S。Weyl tracefree phase 之 tilted expectation 等於 mean phase；額外多項式透過完整 source differentiation。1026 exact comparisons +3 determinant checks。不可丟棄 phase derivatives。

## Z-920｜完整曲背景響應（v3.40）
【OPEN】T1075：完整連接、frame、world、endpoint geometry integration；a,b，ST/Laurent/forest 及 13/108 未解，物理總帳不變。


## Z-921｜獨立導數槽與徑向聯絡生成式（v3.41）
【PROVED scoped / priority unverified】T1076：分離外場導數槽與路由；徑向聯絡可化為 raw first-N 路由微分，因 i^(-2) 與 −1/2 相乘為 +1/2。固定槽二次多項式的中心差分為精確導數。

## Z-922｜外部鬼場聯絡（v3.41）
【VERIFIED scoped】T1077：兩線 raw (1/8,1/24)、(17/48,−1/48)。原始 FP 獨立導數槽，角矩／simplex、dense full-D 交叉驗證。

## Z-923｜外部度規聯絡與 b 抵消（v3.41）
【VERIFIED scoped】T1078：兩線 raw (−7/48,−1/24)、(−1/4,1/48)。四外場聯絡和 (1/12,0)，含普通勢項弱規約小計 (5/8,1/24)，不得加強形式接觸。12 angle/simplex comparisons、12 dense full-D numerator checks。

## Z-924｜內線幾何與完整 ST（v3.41）
【OPEN】T1079：內線聯絡、平行輸運、測地距離、標架及其餘完整曲背景 a,b；Laurent/forest/nonminimal BV/ST，Cotton 13/108 不變，物理總帳不變。

## Z-925｜雙路由微分的未微分平行輸運（v3.42）
【PROVED scoped / priority unverified】T1080：P(Z,Y)−I=Ω_ij Z^i Y^j/2；raw −1/2 mixed routing derivative，外場導數槽獨立。僅乘上已微分的平坦核，不包含導數作用於 P。

## Z-926｜兩中間線輸運的實際積分（v3.42）
【VERIFIED scoped】T1081 ghost (−1/24,1/48)，grav (−13/48,1/8)，合計 (−5/16,7/48)。6 angle/simplex（含2非對角 holdouts）、6 full-D numerator checks；第一次執行逾時，另一留出探針已實際通過。

## Z-927｜聯絡與標記輸運的端點合併（v3.42）
【PROVED scoped】T1082：兩端 ∇P=D_i=Ω_ij(Y−X)^j/2；mixed ∇X_i∇Y_j(KP)=K_XiYj P+K_Xi D_j+K_Yj D_i+KΩ_ij/2。336 symbolic identities；尚未積分標記端點。

## Z-928｜弱規約部分總帳（v3.42）
【PROVED algebra scoped】T1083：ordinary potential + external connections + unmarked middle transport=(5/16,3/16)。不可重複加入強形式接觸。

## Z-929｜完整曲背景響應及 ST（v3.42）
【OPEN】T1084：標記端點、內線聯絡、world/frame 與 full a,b、Laurent/forest/nonminimal ST。Cotton 13/108 及物理總帳不變。


## Z-930｜非徑向線標記獨立導數槽（v3.43）
【PROVED scoped / priority unverified】T1085：D_i=Omega_ij(Y-Z)^j/2；獨立 signed slots 與 raw Fourier 座標微分，單標記精確中心差分，雙標記保留混合接觸。

## Z-931｜中間線六個標記實際積分（v3.43）
【VERIFIED scoped】T1086：ghost Z (13/48,1/48)、Y (-1/4,0)、both (0,0)；grav Z (-7/48,-7/48)、Y (-13/48,-7/48)、both (1/48,5/48)。和 (-3/8,-1/6)。24 paired angle/simplex checks，18 dense full-D checks。

## Z-932｜徑向邊原點消失及遠端積分（v3.43）
【PROVED/VERIFIED scoped】T1087：T Omega=Omega T=0，原點標記及雙端標記零。ghost XZ (1/48,-1/24)、XY (0,-1/12)；grav XZ (11/48,0)、XY (11/48,1/48)。和 (23/48,-5/48)。12 paired angle/simplex、12 dense full-D；修正 grouped trace 乘數，原始 rank 日誌保留。

## Z-933｜有序弱規約 bundle 小計（v3.43）
【PROVED algebra scoped】T1088：新增標記總和 (5/48,-13/48)，含既有弱小計後 (5/12,-1/12)。指定兩圖 bundle sector 完成分帳；不額外加入 strong ordering contacts。

## Z-934｜world/frame 及完整非齊次 ST（v3.43）
【OPEN】T1089：world function 標記及未標記、derivative-index frame/world metric、完整 a,b、實際 Laurent/forest/nonminimal BV/ST 尚待；Cotton 13/108、物理總帳不變。


## Z-935｜世界函數 Fourier 約化與徑向端點零（v3.44）
【PROVED scoped / priority unverified】T1090：每端至多一個導數，radial world value/single/mixed marks zero；middle world transforms to −C_iajb Z^aZ^b m_i m_j/(3(m²)^2)。

## Z-936｜世界函數四個積分（v3.44）
【VERIFIED scoped】T1091：ghost (0,0)×2，grav unmarked (−1/18,1/36), Z mark (1/36,−1/18)，sum (−1/36,−1/36)。12 paired integrals，24 dense vertex，52 radial/Fourier checks。

## Z-937｜逆四腳標架及兩圖四頂點積分（v3.44）
【PROVED/VERIFIED scoped】T1092：e=I+Cxx/6，固定路由、局部導數槽中心極化。ghost Z (0,1/144), Y (1/24,0), grav Z (11/144,1/12), Y (−1/48,1/72)。sum (7/72,5/48)；12 paired integral, 12 dense vertex checks。

## Z-938｜指定弱形式兩圖的 raw 完整曲率分帳（v3.44）
【VERIFIED conditional】T1093：T1088+world+frame=(35/72,−1/144)；不另加 strong contacts。僅適用原有圖、規約、線性曲率及 raw Fourier 正規化。

## Z-939｜協變形式伴隨的排序修正（v3.44）
【PROVED/VERIFIED scoped】T1094：以 T1052 三階實導數係數規約，單曲率導數 raw 係數變號；分部積分、sym blocks、導數指標曲率給額外 (−35/48,−37/48)。合成 (−11/9,−7/9) multiplying JC H∇c and ∇J C Hc. 144 basis component, 10 commutator/RNC comparisons. No physical common normalization claimed.

## Z-940｜完整 ST 與物理極點驗收（v3.44）
【OPEN】T1095：EH raw two graph geometry ledger complete; physical normalization/Laurent/forest/nonminimal and remaining T1016 external Hessian/tadpole sources open. Cotton 13/108 and historical physical total unchanged.

## Z-941｜雙規範可積性與完整背景跡修正（v3.45）
【PROVED scoped / priority unverified】T1096：由 DηAξ−DξAη−A_[ξ,η] 消去未知 Hessian 與 tadpole；一般含 τ_0、div(Jη)τ_0 等及 breaking。規則 first-N trace=0 時 ∫J R'(Kη,ξ) 必對稱，未假定 actual Laurent closure。

## Z-942｜18係數的完整 commuting skew 核（v3.45）
【PROVED/VERIFIED scoped】T1097：2124 ordered monomials，564 sorted groups 全零，48 independent Fourier exchange probes。新的診斷不依賴 metric Hessian。

## Z-943｜曲背景 skew 獨立決定 b（v3.45）
【PROVED/VERIFIED scoped】T1098：包含 scalar J 三階交換；完整 6656 coefficient checks，A_flat first jet=−Z/144，second=0；C=Cs0,D=Dbase0,P0^1=1 時 unit b=32、flat=−2/9，唯一 b_diff=1/144 符合已實算 b_raw=−1/144。a 不可辨識。非新 loop。

## Z-944｜零階 skew 的自然張量排除（v3.45）
【PROVED analytic scoped】T1099：∇⁴J、C Hess J、∇C grad J、J∇²C、J C² 的 rank2 antisymmetric contractions 為零；因此指定 local symmetric-jet lift 的完整 weighted gauge skew 為零。不是完整 ST 或物理 pole 證明。

## Z-945｜對稱雙規範 Hessian 最小驗收（v3.45）
【PROVED algebra / OPEN physical】T1100：q=−p 時 stripped flat response =−7/12(p²)² ξ·η−1/3 p²(p·ξ)(p·η)。待獨立實算 exterior H_L、共同 normalization、Laurent/forest/nonminimal。13/108 與物理總帳不變。


## Z-946｜GB determinant 的規範軌道 Noether 縮減（v3.46）
【PROVED formal / priority unverified】T1101：RF EH saddle Q0K=0，2GF†=KM⁻¹，V_G K=−Lie†T_G；沿總度規微分同胚拉回，僅 F 改變。GB 插入 trace 1/2 Tr GV，正規化由 tree action 給定。循環 trace 與 regulator 相容性仍待物理證明。

## Z-947｜雙規範混合二階 determinant identity（v3.46）
【PROVED/VERIFIED scoped】T1102：四項 trace 公式；12 一般矩陣直接 inverse derivative 驗證。J p⁴ 不受 orbit tadpole 或 C=∂s∂t F 的較低動量項影響。

## Z-948｜實算雙規範 Hessian 最高符號（v3.46）
【VERIFIED scoped actual loop】T1103：[N] transverse 7/24，longitudinal 11/24；4 angle/Feynman、32 full-D 原始分子比對。與 T1100 的 −1/2 乘數預測吻合，不從 ST 反填。非完整低階 Hessian。

## Z-949｜off-shell 規範軌道 trace 恆等式（v3.46）
【PROVED formal】T1104：2GF†=(K−GW_S)M⁻¹；Dξ L=−Tr(M⁻¹ A G W_G)+Tr(M⁻¹ A G V G W_S)。12 trace +12 inverse Ward 精確驗證。可取得 arbitrary h 的 single-gauge projection，實際低階積分未完成。

## Z-950｜指定最高符號的單極點條件提取（v3.46）
【PROVED algebra / OPEN physical】T1105：兩 raw rational total N=0 為零；單位單極點且 N=−2ε 時 finite transverse −7/12、longitudinal −11/12。未匹配實際 forest/Laurent、非最小 sector；Cotton 13/108 不改。


## Z-951｜Einstein 局部微分算子資訊核（v3.47）
【PROVED scoped / priority unverified】T1106：非零 p 的 E_p kernel=K_p；對多項式符號 S_ii 除 p_i，唯一重建 Y 主符號，再協變逐階降低，得 E U≡0 iff U=KY。非單一波動解或非局部算子結論。

## Z-952｜Cotton 相容商的 Einstein 像空間保持（v3.47）
【PROVED scoped】T1107：12 source / 11 homogeneous，ker E=2 由 T1007 的兩個 Y 張成。image ranks 10/9，商同構，ℓ=13/108 不能由 Einstein 投影消去。24 RF probes leading ranks 2,2,3,3。

## Z-953｜二階鬼場 Cotton 殘差探針（v3.47）
【VERIFIED exact formal jets】T1108：固定原稀疏 C,D，改 ξ=P1=P3=0、P2=pp⊗e0。E(U−U_*)_{13}=13/18 for p=e0；另一探針 02=−13/18 for p=e1。無需三階 J 延拓；U_* 是齊次相容參考非修改圖係數。

## Z-954｜已知內部來源與 tadpole 的局部消去（v3.47）
【PROVED conditional / OPEN integral】T1109：同一探針使 T1056/T1094 EH source、T994 internal trace shift、轉移後 tadpole 消失。指定 regular ST 目標 (H_L Kξ+E U_*)_13=−13/18；尚未直接積分，其他 Laurent/breaking 保留。

## Z-955｜任意單規範 trace 微分（v3.47）
【PROVED formal / VERIFIED matrices】T1110：四項 trace decomposition，16 arbitrary h derivative +16 differentiated inverse Ward checks；W_S=0 不可丟棄 W_S'。直接 metric 計算需獨立分子，不能重用 T983 假裝獨立驗證。物理 13/108、full ST/forest/all-loop OPEN。

## Z-956｜一階自伴 Hessian 主符號相容方程（v3.48）
【PROVED scoped】T1111：局部一階 self-adjoint correction 必須滿足 B(p)K_p=G E_p Q，B_i skew。十組 quadratic unisolvent p 給 400×180 exact system；rank180，Q3 增廣 rank181。僅 order≤1 correction，其他來源固定。

## Z-957｜四維零階來源的二十維可吸收空間（v3.48）
【PROVED exact algebra / priority unverified】T1112：40 source → admissible 20；S_abc STF + g_ac v_b+g_bc v_a−2g_ab v_c。20 exact completions，12 holdouts；tracefree hook dimension16，obstruction rank16。非完整低階 covariant lift。

## Z-958｜Cotton 五列反證（v3.48）
【PROVED analytic / VERIFIED exact】T1113：skew B 的五列證書恒零，T1108 Q3 的 RHS=36，r-scaled=13/3。排除一階吸收，不排除高階曲率交換及其他 ST 來源。

## Z-959｜規範軌道 trace 的原始 source 縮併（v3.48）
【PROVED formal】T1114：Tr(Z A B W_t)=<t,U_B ξ>，直接 component sum。36 exact identities，非新 loop。T1110 四項可重寫 ordinary EH/GB Euler response；不可重用同一反場分子當成獨立 Hessian 驗證。

## Z-960｜獨立驗收與高階完成邊界（v3.48）
【OPEN physical / method】T1115：未完成 T1109 曲背景獨立 metric integral；下一步需 unreduced determinant Hessian 獨立分子及高階 gauge-annihilating principal 的 covariant descendants。Laurent/forest/nonminimal 與 13/108 不改。

## Z-961｜二階規範零模的十維雙 epsilon 分類（v3.49）
【PROVED exact symbol / priority unverified】T1116：800×550 rank540，kernel10，完整雙 epsilon C_S(p)h，S symmetric；十個獨立基底精確張成。

## Z-962｜自由二階係數梯度的相容商（v3.49）
【PROVED scoped】T1117：rank[A R]=rank[A D]=rank[A R D]=200，rank A=180；hook 上 Ld permᵀ=4Lq。任意 S_i=Q_ab,i/4 可補償16 hook 的 order-two 符號；16 completions、12 holdouts。非完整局部或全域算子。

## Z-963｜自然二階 Hessian Cotton 障礙（v3.49）
【PROVED conditional】T1118：weight-four natural S=cJg，55 polarized Weyl identities；scalar descendant rank4 與 hook obstruction16 交零。自然 weight-six order≤2 correction 不可單獨吸收非零 Cotton；不排除更高階及其他來源。

## Z-964｜三階自然主符號唯一候選（v3.49）
【PROVED exact principal / OPEN completion】T1119：130 patterns、dimension8、joint rank7；一個 skew gauge-null generator，16 arbitrary p probes。低階完成待證。

## Z-965｜四至六階自然主符號篩選（v3.49）
【PROVED scoped principal】T1120：132 patterns、dimension8、joint rank6，order4 有2候選、24 holdouts；order5=0、order6=2 analytic。不能加總作完整解空間。

## Z-966｜獨立 metric 積分與高階 descendant 邊界（v3.49）
【OPEN physical】T1121：無新 loop；高階 self-adjoint descendants、T1109 independent unreduced Hessian、Laurent/forest/nonminimal、13/108 仍 OPEN。物理總帳不改。

## Z-967｜不變作用量 Hessian 的階數消去引理（v3.50）
【PROVED scoped / priority unverified】T1122：Noether identity H_I K=−(Lie_ξ)^†T_I，鬼場階數≤1；完整不變 Hessian 的扣除保留 HK 的 order≥2 係數。

## Z-968｜六階自然符號的完整協變 lift（v3.50）
【PROVED scoped】T1123：∫|∇Ric|²、∫|∇R|² 的 RF Hessian，principal rank2/gauge-null；以 T1120 完備性消去全部 order6，order5 不存在。

## Z-969｜曲率三次不變量的四階與三階完整 lift（v3.50）
【PROVED exact symbol + covariant completion】T1124：I1,I2,I3 的 principal rank2/kernel(-1,0,12)；H_{−I1+12I3} 四階符號零、三階非零（96 entries, skew/gauge defects zero），張成 T1119 唯一候選；20 holdouts、96 polar checks。

## Z-970｜自然 weight-six Hessian 孤立修正全階排除（v3.50）
【PROVED conditional】T1125：以完整 invariant Hessian 逐階消去 order6/4/3，不改鬼場 order≥2，剩 order≤2 與 T1118 矛盾。非零 hook Cotton 不可由指定類別的孤立 Hessian 修正吸收；不排除其他 ST 來源及非局部/evanescent 擴展。

## Z-971｜獨立物理積分邊界（v3.50）
【OPEN physical】T1126：無新 loop；T1109/1114 independent unreduced determinant projection、完整 ST 源與 Laurent/forest/nonminimal、13/108 OPEN，歷史總帳不變。

## Z-972｜普通 EH 內部跡完整維數泡圖（v3.51）
【PROVED exact graph / priority unverified】T1127–1128：原 T1017 分子，完整 I_H/I0=ND(D−4)x(p·c)/[8(D−2)(D−1)]，兩種解析約化吻合；120 full-D original vertex checks、6 rational D checks。共同因子剝離。

## Z-973｜高階維數極點提取差額（v3.51）
【PROVED scoped】T1129：完整相對泡圖 [N²]=1/12，舊 radial-log 5/48 差1/48；[N]仍零；N=−2ε 時完整一圈 O(ε)，若額外單極點乘整圖則有限1/3，非5/12。未證額外極點存在。

## Z-974｜完整 Gamma 徑向提升（v3.51）
【KNOWN method / applied】T1130：Schwinger/Gamma 通式與精確共同 Γ(ε) recurrence，先保留全部解析因子再提 Laurent，不能把凍結對數分子當高階 jet。

## Z-975｜canonical Laurent Cotton 零商（v3.51）
【PROVED conditional】T1131：若完整 local H,L 有指定 D canonical 表示，外部 Kc 商逐 N 恆零，任意純量 Laurent convolution 仍零。非 cohomology 完備性證明，不排除實際不相容減除或 evanescent cocycles。

## Z-976｜固定非最小反場的 Legendre 平移（v3.51）
【PROVED conditional / OPEN physical】T1132：保留 B，固定線性 bar c*B、B* 獨立時，loop 不依賴非最小反場，B=0 projection 無此 bracket；規約轉換、獨立曲背景 metric integral、完整 forest/normalization、13/108 OPEN。


## Z-977｜RF EH+FP 完整維數熱跡（v3.52）
【PROVED scoped / KNOWN D4】T1133–1134：tr E²=3J、tr Ω²=−(D+2)J (Sym²)、−J (V)，weighted c(D)=(D²−33D+540)/720；53/90−5N/144+N²/720。275 dense RF/dimension inputs×7=1925，higher N is specified heat-density lift, not full off-shell C1.

## Z-978｜孤立 GB 單反項 Laurent 極點不受耦合高階 jet 影響（v3.52）
【PROVED conditional】T1135：regular B0=0、IR-safe simple pole、L0=−2B1 時，c(−2ε)L/ε 的 simple pole=c0 L0，finite=c0 L1−2c1 L0；coupling lift−MS finite=(5/72)L0。不是 T853 finite-GB two-loop forest。

## Z-979｜Cotton 孤立單插入的極點匹配目標（v3.52）
【CANDIDATE conditional】T1136：若 L0=T983 U 且正反項符號與共同正規化，ℓ pole=689/9720、coupling-only finite shift65/7776。不可直接與13/108相減，不是完整二圈物理值。

## Z-980｜全反項方向微分與二圈 master 配對（v3.52）
【PROVED formal / KNOWN method】T1137：(S,D_C H)=−(C,H)，(S,J2+D_C H)=−(H+C,H+C)/2+(C,C)/2；完整 C2/evanescent/bracket Laurent 必須匹配。孤立 GB C,C=0 仍有非齊次源。

## Z-981｜實際森林與獨立 metric loop 的邊界（v3.52）
【OPEN physical】完整 off-shell C1、實際 full forest、unreduced curved GB Hessian、normalization、13/108 OPEN；物理總帳不改，首創性未確認。

## Z-982｜完整離殼背景最小 EH Hessian（v3.53）
【PROVED scoped / known method】T1138：保留 Euler 密度和升指標變分，Q=P(−Δ−E)，E h=2ℛh+rh+hr−Rh−2g(r:h)/(D−2)−r tr h+Rg tr h/(D−2)。固定背景 linear split de Donder；不是 arbitrary quantum field Hessian。

## Z-983｜任意背景 a4 完整維數曲率平方係數（v3.53）
【PROVED scoped / KNOWN D4 / priority unverified】T1139：analytic trE、trE²、connection trace gives (A,B,C) full D, in GB basis D4=(53/90,7/20,1/120). Bulk modulo total divergence; 840 dense checks. Chosen lift finite shifts=(5/72,−29/24,−13/48), not actual full scheme difference.

## Z-984｜普通 EH 完整平坦 Kc 反場泡圖（v3.53）
【PROVED exact raw graph / priority unverified】T1140–1141：一般 T，I/I0=f_t trT p²(p·c)+f_u(p·Tp)(p·c)+f_v p²(p·Tc), f=(D(D−4)/[8(D−2)(D−1)],(4−D²)/[8(D−1)],(D²−D−3)/[4(D−1)]). Full dimensional Beta and unshifted tensor reductions agree; 180 original/shifted checks; reproduces internal T1127. No signed common physical factors or curved lower symbols.

## Z-985｜背景截面的 BV 資訊核與 Ricci 反項場映射（v3.53）
【PROVED scoped】T1142：G:X=a Ric²+bR², X=a Ric−(2b+a)gR/(D−2). At fixed split generator K·barΔh contributes no background field-only density but nonzero flat Kc, so background restriction not injective. 12 probes. Does not fix actual quantum-field BV map.

## Z-986｜完整反項及森林邊界（v3.53）
【OPEN physical】T1143：ordinary curved Kc lower symbols, full fixed-background quantum and antifield counterterms, signed normalization, actual full forest and unreduced GB metric Hessian OPEN. 13/108 and physical ledger unchanged. Total1036 exact checks; academic priority unverified.

## Z-987｜普通 Ricci-flat Kc 曲率基底（v3.54）
【PROVED scoped】T1144：局部宇稱偶 weight3 RF 背景截面，唯一新曲率方向 R(Kξ)，∇C ξ contraction zero by trace/divergence. 不包含 Ricci off-shell。

## Z-988｜雙熱核弱頂點幾何極點方法（v3.54）
【PROVED scoped / KNOWN ingredients / priority unverified】T1145：兩 radial kernels，joint Gaussian 2ab，保留各線端點 derivative slot；先在同一幾何類合併時間端點項再積分，兩套 129-node exact cubature。420 moment checks.

## Z-989｜普通 RF D4 Kc 曲率實際極點（v3.54）
【PROVED raw graph scoped / priority unverified】T1146：potential1/3, bundle−1/2, frame1/8, external connection2/3, external frame1/6, sum19/24 multiplying R K in symmetric jet derivative convention. Independent potential Fourier−1/3, relative i³ vs i. 56 holdouts, 10 cubature class checks, 3 flat controls. Common physical factor stripped; not full D finite.

## Z-990｜普通 Kc 協變排序與規範資訊商（v3.54）
【PROVED scoped】T1147：U=−Hess(div ξ)/2+3ΔKξ/8+5RKξ/4=K(3Δξ/8−grad div ξ/4)+RKξ/2. [U]=[RK/2] mod im K. Available linear split-field map X(h)=3Δh/8−Hess(tr h)/4+5Rh/4. 108 contracted checks; not actual full canonical generator.

## Z-991｜完整固定背景反項的剩餘資訊（v3.54）
【OPEN physical】T1148：off-shell Ricci-dependent Kc, D-dependent finite curvature, higher quantum/antifield/ghost sectors, common normalization, full forest, unreduced GB metric Hessian and 13/108 OPEN. Physical ledger unchanged; novelty unverified.

## Z-992｜離殼普通 Kc 代數曲率基底及熱核（v3.55）
【PROVED scoped】T1149：7 個曲率×一階 ghost jet 張量方向；off-shell E, ghost E=r, R/6, VVM marked factors, volume；RF radial world correction vanishes at ≤1 origin derivative. No curvature-gradient coefficients assumed.

## Z-993｜離殼 Kc 七方向實際 UV 極點（v3.55）
【PROVED raw graph scoped / priority unverified】T1150：sym jet (19/24,1/3,7/8,−11/12,−13/12,1/12,11/24) in defined basis B1..B7. 42 holdouts,420 moments,2 RF controls; 18 independent original momentum potential probes. D4, common factors stripped, not full off-shell BV.

## Z-994｜離殼 Kc 有序一階 jet 與場／鬼映射（v3.55）
【PROVED scoped】T1151：ordered (5/4,5/24,5/8,−11/12,−13/12,1/12,11/24); explicit K gauge-normal and K(rξ)/24 plus X_C K. 54 commutator/RNC,24 holdout,12 map checks. Equality only for first ghost jet; gradient source not fixed.

## Z-995｜曲率梯度四方向分類（v3.55）
【PROVED scoped / coefficients OPEN】T1152：105 pairings reduce by Bianchi to sym(∇_a Ric_bc)ξ^c, ξ·∇ Ric_ab, g ξ·∇R, sym(∇R⊗ξ), exact rank4 and combined rank4 on 16 cubic metric probes. Actual gradient graph not computed.

## Z-996｜完整離殼背景截面與 BV 森林邊界（v3.55）
【OPEN physical】T1153：4 gradient coefficients, higher quantum sectors, full-D curvature finite, signed normalization, actual forest, unreduced GB Hessian, Cotton13/108 OPEN; physical ledger unchanged, priority unverified.


## Z-997｜離殼曲率梯度熱核（v3.56）
【PROVED scoped / known method】T1154：∇Riem weight3 heat correction w/t+V+P+t a1; a1 includes −(x−y)^j divΩ_j/6. Non-RF linearized heat PDE 256 entries; marked jets explicit.

## Z-998｜普通 Kc 四個曲率梯度係數（v3.56）
【PROVED raw graph scoped / priority unverified】T1155：sym=(1/12,1/4,1/4,1/8) in D1..D4, exact weak graph,420 moments,36 holdout comparisons. No ST fit.

## Z-999｜曲率梯度協變排序（v3.56）
【PROVED scoped】T1156：ordered=(−1/3,3/4,1/4,1/8), gauge-normal=(1/24,0,1/4,1/8); 108 exact comparisons.

## Z-1000｜完整普通離殼背景 Kc 局部極點（v3.56）
【PROVED raw graph scoped】T1157：complete D4 background-section two-point raw operator by combining T1141/T1150/T1155. Physical common normalization and full D finite remain OPEN.

## Z-1001｜截面場鬼映射的完整候選（v3.56）
【PROVED scoped representation / candidate full BV】T1158：U=X'(Kξ)+K Y, X'=X_C−Rh/8+g δR[h]/4, Y=3Δξ/8−grad div ξ/4+rξ/24+Rξ/8; 36 checks. Covariant total metric generator may separately match background density, not uniquely actual full fixed-gauge BV.

## Z-1002｜更高量子場與森林待辦（v3.56）
【OPEN physical】T1159：higher h and c*cc, full-D finite, common normalization, full forest, independent GB Hessian, Cotton13/108. Physical ledger unchanged; priority unverified.

## Z-1003｜平坦鬼場反場三角圖（v3.57）
【PROVED raw scoped / priority unverified】T1160: D4 stripped c*cc triangle 13 parity-even cubic antisymmetric coefficients; vector (1/6,1/12,1/3,5/24,0,1/12,1/12,1/4,−1/24,1/12,0,0,0). Original FP contraction and two integration rules. Physical common normalization OPEN.

## Z-1004｜場無關鬼場映射資訊商（v3.57）
【PROVED scoped】T1161: two natural flat weight-two linear ghost maps yield bracket image rank2; with raw W augmented rank3, nonzero W not in image.

## Z-1005｜Jacobi 非閉合診斷（v3.57）
【PROVED scoped / physical anomaly not established】T1162: W alone fails field-independent first-order Jacobi, sparse witness −5e0/6+19e1/24. Field dependence and additional BV sources not excluded.

## Z-1006｜量子度規相依鬼場映射滿秩（v3.57）
【PROVED flat symbol / candidate BV】T1163: 21 h-dependent ghost-map contraction symbols, derivative along K gives rank13, explicit solution for W, kernel dimension8 in coefficient parameterization. Can match arbitrary flat bracket remainder without changing background Y, not actual full higher-h map.

## Z-1007｜完整 BV 森林驗收邊界（v3.57）
【OPEN physical】T1164: signed normalization, curved c*cc, exterior quantum metric response, full-D finite and actual forest, unreduced GB Hessian, Cotton13/108 OPEN; physical ledger unchanged.

## Z-1008｜曲率鬼場三點圖的 11 維基底（v3.58）
【PROVED scoped】T1165: parity-even algebraic curvature×first derivative bracket basis 11; linewise before antisymmetry dimension22. Full rank exact probes and index classification.

## Z-1009｜三條熱核普通勢項（v3.58）
【PROVED raw scoped / priority unverified】T1166–1167: a1 potential-only c*cc triangle raw total (2/3,−1/3,1/8,−1/4,−1/8,1/24,−1/3,1/24,−13/144,13/72,−1/36). Ghost line insertions exchanged, not individually antisymmetric. 90 shifted comparisons,24 holdout,24 exchange,36 original contractions; incomplete geometry and common sign.

## Z-1010｜曲率代數鬼場映射資訊商（v3.58）
【PROVED restricted】T1168: algebraic curvature maps h-dependent7+independent2 rank9 in 11 space, ℓ_W=w1/2+w2 and ℓ_r=w5−w3; potential subtotal (0,−1/4). No BRST anomaly claim; derivative maps/geometry open.

## Z-1011｜曲率梯度反場基底（v3.58）
【PROVED basis / coefficients OPEN】T1169: two independent ∇Ric,∇R antisymmetric scalar contractions; 105 pairings,24 metric cubic jets. No gradient graph integral yet.

## Z-1012｜完整曲背景及 BV 森林待辦（v3.58）
【OPEN physical】Remaining geometry and gradient, common signs, full-D finite, higher quantum response, forest, unreduced GB Hessian, Cotton13/108. Physical ledger unchanged; academic priority unverified.

## Z-1013｜獨立導數槽的 FP 頂點（v3.59）
【PROVED scoped】T1170: independent slot s and routing w require original F(Lie), cannot cancel w−k=s before route derivatives. General D gives DH+HD^T. Direct matrix checks detect misuse.

## Z-1014｜八階角矩與位移比較（v3.59）
【PROVED scoped method / novelty unverified】T1171: homogenize unit-sphere denominator polynomials before fixed-degree Gaussian division. 990 moments,108 original batches,12 flat controls,36 shift,6 assembled shift,3 transport exchange.

## Z-1015｜外場聯絡及未標記中間輸運（v3.59）
【PROVED raw scoped / priority unverified】T1172: 22 coefficients in two geometric slices, 12 dual-rule holdouts, signed full normalization and other geometry OPEN. See complete table in T1172.

## Z-1016｜部分鬼場曲率商（v3.59）
【PROVED partial / anomaly not established】T1173: partial subtotal with potential gives (−1/32,−5/24), not Cotton13/108.

## Z-1017｜剩餘幾何與森林（v3.59）
【OPEN physical】T1174: marked transport, internal connection, world/frame/density, gradient, ordering, common normalization, full-D finite, actual forest, exterior quantum response and unreduced GB Hessian OPEN. Physical ledger unchanged.


## Z-1018｜內線獨立導數槽與端點次序（v3.60）
【PROVED scoped】T1175: middle/radial marks; radial double sign depends on index order; origin mark retained.

## Z-1019｜鬼場三角圖內線標記積分（v3.60）
【PROVED raw scoped / priority unverified】T1176: five rank11 fits,55 entries,15 angle/shift holdouts,36 independent original polynomial comparisons,6 middle exchange checks.

## Z-1020｜部分 Ricci 商抵消（v3.60）
【PROVED partial】T1177: mark quotient (-1/4,5/24), subtotal (-9/32,0); not full ST closure.

## Z-1021｜歷史槽審核及剩餘幾何（v3.60）
【OPEN physical】T1178: V3.41/42 source inspection only, other historical audit open; world/frame/density/gradient/ordering, full-D finite, normalization, exterior h response, forest, unreduced GB Hessian, Cotton13/108 OPEN.


## Z-1022｜標架、密度與 Van Vleck 線核（v3.61）
【PROVED scoped / known geometry】T1179–1180: frame all derivative slots, volume route derivative, VVM momentum kernel accounts for all separation marks.

## Z-1023｜離殼世界函數跡項（v3.61）
【PROVED scoped】T1181: trace term retained; radial single/mixed zero; middle unmarked and marked integrations with independent angular/Dirichlet checks.

## Z-1024｜代數曲率批次積分（v3.61）
【PROVED raw scoped / priority unverified】T1182: 44 entries, 4 rank11 fits, 12 holdout groups; total raw ell=(-11/48,7/72), partial Ricci zero not preserved.

## Z-1025｜梯度標架密度短符號（v3.61）
【PROVED scoped / verification limitation】T1183: 304 entire orbit checks; explicit invariant frame polynomial and 12 zero gradient probes. Slow direct run timed out after 1 holdout, separately checked.

## Z-1026｜梯度勢項（v3.61）
【PROVED raw scoped / priority unverified】T1184: gradient a1 includes divΩ; middle (0,-5/48), radial (0,0) in real derivative convention; 6 heldouts.

## Z-1027｜梯度 VVM（v3.61）
【PROVED raw scoped / priority unverified】T1185: middle (-1/36,1/144), radial (0,0), 4 heldouts. Partial gradient (-1/36,-7/72).

## Z-1028｜剩餘梯度與批次策略（v3.61）
【OPEN physical】T1186–1187: 48 dense checks; gradient world/bundle/ordering, common sign, full-D finite, exterior quantum response, forest, unreduced GB Hessian and Cotton13/108 OPEN. Physical ledger unchanged; batch related subchannels.


## Z-1029｜梯度 bundle 三線積分（v3.62）
【PROVED raw scoped / priority unverified】T1188: external −1/24,−1/48; middle singles −1/24,+1/48; other bundle zero; partial dense timeout, sparse holdouts pass.

## Z-1030｜梯度世界函數零總和（v3.62）
【PROVED raw scoped】T1189: full antisymmetric world total zero, per-slice fit not valid, three fresh dual-rule holdouts. Gradient total (−1/9,−7/72).

## Z-1031｜完整梯度多項式及有序 jet 審核（v3.62）
【PROVED scoped】T1190: 592 endpoint polynomial,1024 vector jet,184 flat contraction comparisons.

## Z-1032｜26 維鬼場來源協變相容商（v3.62）
【PROVED scoped / priority unverified】T1191: rank24/26 combined map with 32 columns; both independently evaluated quotient constraints vanish. Isolated source compatible, not full BV.

## Z-1033｜聯合 Kc、c*cc 線性映射反證（v3.62）
【PROVED scoped】T1192: α−γ=1/3 vs 0, for any relative λ with Kc raw norm1. Exact rank3 vs4. Only restricted linear-antifield generator class excluded.

## Z-1034｜高反場 Euler 項的構造性補償（v3.62）
【PROVED existence / CANDIDATE actual】T1193: two EOM directions a3,a9 suffice for arbitrary λ and fixed T1158 map. Not an actual loop coefficient; other sectors of canonical generator open.

## Z-1035｜批次結束與實際 BV 區分（v3.62）
【PROVED scoped / OPEN physical】T1194: listed triangle geometry done, isolated compatibility and joint restricted obstruction + existence extension. Physical normalization and complete BV diagram still open.

## Z-1036｜剩餘研究通道（v3.62）
【OPEN】T1195: actual higher-antifield counterterms, exterior quantum h response, signed graph factors, full-D finite, complete forest, independent GB Hessian, Cotton13/108. No physical ledger changes; do not repeat finished geometry unless discrepancy.


---

## Z-1037｜交叉高反場箱圖（v3.63）
【PROVED raw scoped】T1196–1197: independent Lie/FP numerator, 42 full basis coefficients, two integration methods and original checks; cross only.

## Z-1038｜常數反場非零資訊（v3.63）
【PROVED scoped】T1197: four constant-K functions, cross three nonzero; c*Kcc generator cannot generate this slice.

## Z-1039｜高反場局部映射資訊商（v3.63）
【PROVED existence / CANDIDATE actual】T1198: 6/32/12 generators, rank39/42 combined, cross fits; cross-only diagnostic not physical.

## Z-1040｜第二箱圖與完整 Wick 縮併（v3.63）
【PROVED raw scoped】T1199: parallel graph 42 coefficients, exact full sum, constant-K (−5/48,0,1/12,−1/4).

## Z-1041｜Gaussian 消元及共同相對圖因子（v3.63）
【PROVED scoped / priority unverified】T1200: exact trace-log and 144 independent finite Grassmann comparisons; λ=-1, μ=1 in named conventions, absolute scale not fixed.

## Z-1042｜三來源共用 BV 生成元（v3.63）
【PROVED existence / CANDIDATE actual】T1201: 82×93 rank74, actual normalization unique and matches all 82 rows. Three restrictions only; no full BV claim.

## Z-1043｜高反場 UV 通道縮減（v3.63）
【PROVED scoped / priority unverified】T1202: formal trace-log, θ=k·c, θ²=0; r≥4 and mixed r=3 no simple D4 local log at minimal slice. Pure A³ remains open.

## Z-1044｜審核及未約化行列式區分（v3.63）
【PROVED scoped】T1203: 28 direct/shift/exchange groups, 990 moments, 12 map and 56 joint projection groups, 144 finite Gaussian checks. Preliminary cross-only correction retained.

## Z-1045｜下一批高反場及森林（v3.63）
【OPEN】T1204: mixed K c* ccc, (c*)² cccc, K³c³, exterior h response, full-D finite, forest, unreduced GB Hessian, Cotton13/108.

## Z-1046｜高反場 trace-log 獨立路由與控制（v3.64）
【PROVED scoped】T1205: two symmetrized raw vertex matrices with independent c* momentum; four A² exact previous-box controls (ratio2). Signed physical normalization still OPEN.

## Z-1047｜混合 AB 平坦係數（v3.64）
【COMPUTED / priority unverified】T1206: 64 complete parity-even anti-ghost contractions; exact rank64, 64 fit, 10 holdouts, one independent unreduced shifted probe. Raw trace only.

## Z-1048｜雙 c* B² 非零反例與係數（v3.64）
【COMPUTED / priority unverified】T1207: B0 zero does not imply common odd factor in B1; 36 complete coefficients, nonzero trace. Four distinct holdouts, four c* exchanges and one independent shifted probe. Early zero hypothesis false.

## Z-1049｜三次 A trace 的零值定理（v3.64）
【PROVED scoped / priority unverified】T1208: Tr(M_T M_U M_V)=0 via 1000 full basis traces and O(4), then first-order ghost alternation and route decomposition prove A³ flat local log identically zero; 192 node checks. Not finite or arbitrary h claim.

## Z-1050｜雙積分及計算修正（v3.64）
【PROVED scoped】T1209/T1211: distinct degree10 and12 rules, two Feynman shift checks, saved fit/holdout vectors; timeouts and initial failures preserved.

## Z-1051｜新高反場聯合 BV 與森林（v3.64）
【OPEN】T1210: extend 82-row common generator test to new high-source coefficients with actual signed factors, curved high sources, arbitrary h response, full-D finite/forest, unreduced GB Hessian and Cotton13/108.

## Z-1052｜量子度規相依高反場映射（v3.65）
【PROVED scoped】T1212: 62/32 new candidates, h-only ranks48/15, insufficient individually; 16 exact holdouts.

## Z-1053｜新高反場 BRST 變分（v3.65）
【PROVED scoped】T1213: seven Fzzccc directions; shared existing Fstar; 24 exact held-out evaluations. No independent graph-by-graph adjustment.

## Z-1054｜高反場相對圖因子（v3.65）
【PROVED scoped】T1214: rho=sigma=−1/2 from trace-log and Fourier, independently tested by 48 finite Grassmann integrals (45 nonzero).

## Z-1055｜182 係數共同 BV 生成元（v3.65）
【PROVED existence / CANDIDATE full】T1215: 182×194 rank140 augmented140; exact signed target and solution, kernel54; unique relative factors agree independently. Specified restrictions only.

## Z-1056｜代數曲率高反場資訊商（v3.65）
【PROVED scoped / priority unverified】T1216: complete 945 metric pairings, signed orbit and Bianchi quotient; ranks KK/AB/B²=6/2/0 general,2/1/0 RF. Concrete tensor rank lower bound. B² independent curvature term absent.

## Z-1057｜剩餘曲率與森林（v3.65）
【OPEN】T1217–1218: 8 general (3 RF) independent curved high-source coefficients, arbitrary h, full-D finite, forest, unreduced GB Hessian, Cotton13/108. No new loop integration or historical ledger change.


## Z-1058｜普通高反場曲率勢項逐點零（v3.66）
【PROVED scoped / priority unverified】T1219: common scalar ghost factors in every ordinary a1 insertion imply full ghost alternation of A²/AB zero; 6720 check groups.

## Z-1059｜rooted 獨立鬼場聯絡導數槽（v3.66）
【PROVED scoped】T1220: independent route derivative, unreduced Lie vertex, exact first-order angular and Feynman mean shift formulas, explicit rooted partial convention.

## Z-1060｜外部鬼場聯絡八方向分帳（v3.66）
【CANDIDATE partial / verified integral in stated convention】T1221: raw A²=(0,0,−1/4,−1/24,1/4,1/24), AB=(0,0); rank6/2, six holdouts, two shift checks. Not total curvature coefficients.

## Z-1061｜獨立頂點與失敗紀錄（v3.66）
【PROVED scoped】T1222: 480 unreduced and control checks, initial array axis fix, wrapper timeout provenance.

## Z-1062｜高反場剩餘幾何及森林（v3.66）
【OPEN】T1223: remaining internal bundle/transport, frame/measure/Van Vleck/world function and covariant ordering; total 8 curvature coefficients and 190-source test, arbitrary h, full-D forest, unreduced GB Hessian, Cotton13/108. Physical ledger unchanged.


## Z-1063｜三鬼場純量單路由秩二消去（v3.67）
【PROVED scoped / priority unverified】T1224: determinant of three l_i·c_j with l_i in span(k,δ) vanishes; covers stated scalar measure, unmarked VVM and full scalar world AB, not bundle/frame. 4320+2304 node checks.

## Z-1064｜體積密度及未標記 VVM 積分（v3.67）
【CANDIDATE partial / verified integral in stated convention】T1225: raw KK density=(0,0,1/12,1/24,0,0), VVM unmarked=(0,0,−1/36,−1/72,0,0); rank6, two holdouts and shift each, 3456 raw Taylor comparisons. AB zero.

## Z-1065｜完整 VVM Fourier 零定理（v3.67）
【PROVED scoped】T1226: difference-only scalar correction with full derivative marks leaves common ghost factors; full AA/AB VVM zero. Marked inferred as negative unmarked, not independently fitted. 3 independent edge holdouts, 308160 polynomial node checks.

## Z-1066｜世界函數的獨立雙端動量方法（v3.67）
【PROVED scoped / method priority unverified】T1227: W_ab(k)=Ric_ab/(6k²)−C_iajb k^i k^j/[3(k²)^2], position auxiliary route derivatives act AFTER attaching each endpoint momentum; all ordinary marks included. Radial edges zero at weight two with at most one derivative at root.

## Z-1067｜世界函數完整積分（v3.67）
【CANDIDATE partial / verified integral in stated convention】T1228: KK=(0,0,13/72,1/16,1/12,−5/24), AB=0; rank6, two new holdouts with endpoint reversal and Feynman shift, 2048 direct AA comparisons.

## Z-1068｜高反場曲率總帳及剩餘接口（v3.67）
【OPEN】T1229–1230: partial raw KK=(0,0,1/72,1/16,1/3,−1/6), AB=0. Complete scalar partitions, remaining bundle/transport, frame, ordering and 190-source test. Full-D finite/forest, arbitrary h, unreduced GB Hessian and Cotton13/108 open. Physical ledger unchanged.


## Z-1069｜根點逆標架的全部導數槽變分（v3.68）
【CANDIDATE / verified integral in stated convention】T1231: raw KK frame=(0,0,19/144,5/96,0,3/16), AB=(0,−1/16); rank6/2, distinct cubatures/shift,1260 original Taylor checks and720 orientation checks. Initial argument-order issue/timeout preserved.

## Z-1070｜未標記 bundle 雙路由與雙引力線秩二定理（v3.68）
【PROVED scoped / verified integral】T1232–1233: raw KK transport=(0,0,5/24,5/48,5/24,−1/24); AB unmarked and non-FP-FP marked branches zero by 3 FP slots attached to only 2 graviton lines; extends single-injection scalar rank argument. Frame not covered.

## Z-1071｜內線 bundle 完整單端與雙端積分（v3.68）
【CANDIDATE / verified integral in stated convention】T1234–1235: KK single=(0,0,0,0,−5/6,1/6), double=(0,0,−1/12,−1/24,1/12,−1/6), AB both zero. Physical signed derivative slots, radial root marks retained. 2448 unreduced bundle Taylor checks,1536 commutator components,5424 AB zero samples.

## Z-1072｜八個高反場原始曲率係數總帳（v3.68）
【CANDIDATE / verified scoped integral】T1236: KK raw=(0,0,13/48,17/96,−5/24,−1/48), AB=(0,−1/16). All listed geometry partitions summed independently of BV target. Real curvature factors KK −1/2, AB +1/2 as T1239.

## Z-1073｜附加零導數高反場 Euler 投影（v3.68）
【PROVED scoped】T1237: exhaustive 105 pairings each, rank2 KK and rank1 AB, no RF image. Isolated EOM projections, not arbitrary compatible full generators; no need in actual joint solution.

## Z-1074｜根點有序協變 jet 與生成元曲率矩陣（v3.68）
【PROVED scoped / method priority unverified】T1238: integration by parts of ordered root derivatives, evaluate remaining radial parallel constant fields with ∇²X=ΩX/2; D 8×194 matrix, 12 independent flat +8 curvature-map holdout groups; no loop coefficient input.

## Z-1075｜190列共同 BV 驗收與八項真正交叉預測（v3.68）
【PROVED scoped】T1239–1240: M0 190×194 rank140 augmented140; V365 old solution unchanged, D ker(L)=0 on 54 directions (432 zeros). New eight curvature rows uniquely predicted by old solution and match actual integrations. Enlarged M190×197 rank143 augmented143, all 3 extra coefficients zero; relative factors uniquely −1/2,+1/2 agree independent Fourier signs. 3 affine kernel checks. Not arbitrary h, full-D forest or physical renormalization proof.

## Z-1076｜完成 h=0 最小來源局部極點截面及下一接口（v3.68）
【OPEN outside scoped result】T1241–1242: all specified 190 coefficient rows matched, previous higher-source zero channels consistent with generator at most two antifield factors. Actual arbitrary quantum h response, full-D finite/forest, independent unreduced GB Hessian, Cotton13/108 remain OPEN. Academic priority unverified; physical ledger unchanged.


## Z-1077｜固定背景常數共形傳播子分解（v3.69）
【PROVED scoped】T1243: exact G(a)=a^(3-D/2)(G0-Gg)+Gg; M(a)=aM0; trace monomial response by single gauge-line replacements. 90 dense inverse comparisons.

## Z-1078｜普通 Kc 完整 D 維共形響應（v3.69）
【PROVED scoped / priority unverified】T1244: pure-gauge line exact scalar-bubble-relative coefficients; derivative D4=(1/6,1/6,−7/12); full D and first evanescent jets, 60 original vertex checks. Not absolute finite part.

## Z-1079｜鬼場三角圖共形響應（v3.69）
【COMPUTED scoped / priority unverified】T1245: 13 raw coefficients, 5 dual-method holdouts, 24 same-H direct vertex checks; opposite-momentum sign corrected and rerun. Not joint matched yet.

## Z-1080｜一般常數量子度規 Kc 響應（v3.69）
【COMPUTED scoped / priority unverified】T1246: full 11 directions, separate actual graviton/ghost insertions; rank11, 12 dual-method holdout comparisons, 40 Hessian checks, 6 conformal controls.

## Z-1081｜190列生成元截斷不足（v3.69）
【PROVED scoped】T1247: old 54-dimensional kernel image rank6 augmented7 in constant metric Kc; five nonzero quotient coordinates, not physical anomaly.

## Z-1082｜二次度規重定義的構造性擴充（v3.69）
【PROVED existence / CANDIDATE full】T1248: all 105 pairings, quadratic h image rank11; explicit extension matches 201 scoped rows, original 190 unchanged. Triangle derivative not yet jointly fitted.

## Z-1083｜外部量子度規剩餘接口（v3.69）
【OPEN】T1249–1250: general/nonconstant h responses, common generator jets, full-D finite/forest, independent unreduced GB Hessian, Cotton13/108. Physical ledger unchanged; priority unverified.


## Z-1084｜二次鬼場映射與214來源共同驗收（v3.70）
【PROVED existence / scoped】T1251: tr(h)Y1(h,c) extension rank13, augmented13; corrected old h-linear response includes constant Y1 bracket coboundary. All 214 restrictions, 12 holdouts.

## Z-1085｜雙 c* 規範線實際積分（v3.70）
【COMPUTED / priority unverified】T1252: 36 gauge sum coefficients =2 old raw B², exact fit, distinct degree14 rules and separate holdouts after timeout.

## Z-1086｜雙 c* 純規範飽和（v3.70）
【PROVED scoped / priority unverified】T1253: FP0 vanishes on ker F, first B jet mixed slots contains common θ; four-ghost alternation kills any physical line. 160 node checks, 152 nonzero pure gauge.

## Z-1087｜任意正共形參數的局部縮放（v3.70）
【PROVED scoped】T1254: W_B2(a)=a^-4 W_B2(1), all conformal derivatives; only fixed flat background local log.

## Z-1088｜剩餘外部響應及森林（v3.70）
【OPEN】T1255: 250-row target (214+36), KK/AB metric responses, arbitrary h, full-D finite/forest, unreduced GB Hessian, Cotton13/108. Historical physical ledger unchanged.


## Z-1089｜250來源共同生成元（v3.71）
【PROVED existence scoped】T1256: B² conformal new quadratic h map rank15 augmented15, 12 holdouts, explicit shared extension preserving214 old rows.

## Z-1090｜雙線規範齊次 jet（v3.71）
【PROVED scoped / priority unverified】T1257: exact incoming covariance Taylor jets and common denominator trace splits, no BV fit.

## Z-1091｜KK 規範分解及飽和反例（v3.71）
【COMPUTED scoped / priority unverified】T1258:42×3 coefficient matrix, 30/37/14 nonzero, three distinct-rule holdouts, exact old raw trace sum. Pure gauge saturation false.

## Z-1092｜AB 雙物理線零定理（v3.71）
【PROVED scoped / COMPUTED】T1259: two physical FP slots suppress B to order2, A to order1; PP local log zero. 64×2 raw coefficients, 3 dual-rule holdouts, 8 full/single controls. GG and mixed nonzero.

## Z-1093｜任意正常數共形 AA/AB 局部極點（v3.71）
【PROVED scoped / priority unverified】T1260: AA=a^-2 G+a^-1 M+P, AB=a^-3 G+a^-2 M; all derivatives from finite exact vectors. 288 scaled covariance checks; 106 signed first derivative rows saved.

## Z-1094｜剩餘外部度規及森林（v3.71）
【OPEN】T1261–1262:356-row target, A³ conformal split, arbitrary/nonconstant h, full-D finite/forest, unreduced GB Hessian and Cotton13/108. Historical physical ledger unchanged. No independent shifted integral of new splits, no novelty claim.


## Z-1095｜KK 共形交叉生成元與共同匹配（v3.72）
【PROVED scoped existence】T1263: old Kzhcc→KK sc* cross with sign fixed by odd K; new tr(h) KKhc block rank30 augmented30, 12 exact holdouts, same old generator.

## Z-1096｜AB 共形交叉生成元與356條驗收（v3.72）
【PROVED scoped existence】T1264: old zzhccc→AB cross plus Lie and bracket terms; new tr(h) Kzhcc rank48 augmented48, 12 holdouts; 356 matched rows, not full functional BV.

## Z-1097｜純三次反場任意共形局部極點零定理（v3.72）
【PROVED scoped / priority unverified】T1265: degree≤3 polynomial in a of trilinear principal trace, 4×10³ complete basis identities; first-order ghost alternation and routing derivative argument; 576 direct nodes and144 trace controls. All a>0 at D4 constant conformal slice, not arbitrary nonconformal.

## Z-1098｜一般常數度規鬼場三角圖響應（v3.72）
【COMPUTED scoped / priority unverified】T1266: δC=−S/k² and δG=−GδQG; complete52 basis, 104 independent partition entries, 4 dual-rule holdouts, two shifted probes, 8 conformal controls. Actual integral, no BV fit.

## Z-1099｜獨立密集原始 Hessian／Lie 審核（v3.72）
【PROVED scoped】T1267: direct ten-basis Q^-1 derivative and Lie tensors independently reproduce 24/24 nonzero raw numerator comparisons.

## Z-1100｜一般常數三角圖二次鬼場映射及395約束（v3.72）
【PROVED scoped existence / CANDIDATE full】T1268: 52×93 new map rank52 augmented52, replacement h² ghost representative preserves old13 conformal rows; 395 scoped coefficient matches total. 12 map and12 conformal holdout comparisons. Not full unrestricted BV.

## Z-1101｜後續一般度規與森林（v3.72）
【OPEN】T1269–1270: general constant KK/AB/B² first response, nonconformal A³, nonconstant h, full-D finite/forest, independent GB Hessian, Cotton13/108. Physical ledger unchanged; do not repeat completed constant conformal trace classes.


## Z-1102｜一般常數度規的固定背景規範分解（v3.73）
【PROVED scoped】T1271: F K=k²I; gauge/ker F direct sum, Gg independent of constant g, F Gp=0. Eight independent dense nonconformal exact Hessian checks.

## Z-1103｜純三次反場任意正定常數度規零定理（v3.73）
【PROVED scoped / priority unverified】T1272: principal N_T has only off-diagonal gauge/complement blocks since R=g^-1 symmetric; odd trace identically zero. 80 nonzero off-block and8000 complete triple traces, first-order route and ghost alternation. No general nonconstant h claim.

## Z-1104｜非共形 B² 純規範飽和及 AB 雙非規範排除（v3.73）
【PROVED scoped】T1273: common odd θ on mixed B1, pure gauge only B²; 12 finite anisotropic dense splits. AB PP O(t³), excluded at degree2 by order argument.

## Z-1105｜B² 逆度規有限四次齊次式（v3.73）
【PROVED scoped / priority unverified】T1274: exact J_R quadratic, full log quartic in g^-1, no g-dependent graviton integral. 9 algebraic node-array checks and3 finite SPD integrals,3 derivative controls; all constant metric orders via inverse expansion.

## Z-1106｜三類一般常數響應閉合縮併求值（v3.73）
【COMPUTED scoped / CANDIDATE full invariant table】T1275: exact ghost and graviton mark jets, Wick contraction formula; nine actual dual-rule/conformal probes, not an expanded full independent coefficient table nor a new BV match.

## Z-1107｜Feynman 位移陣列引用缺陷及修正（v3.73）
【PROVED scoped / audit limitation】T1276: copy per-line route offsets before in-place accumulation; 5 new shift partition checks pass, two original V364 shifted probes still pass corrected version. Initial failure/timeouts retained; other historical code not exhaustively audited.

## Z-1108｜待完成獨立係數及 BV 森林（v3.73）
【OPEN】T1277: 395 prior matches unchanged, full independent nonconformal coefficient extraction/joint fit, nonconstant h, full-D finite/forest, independent GB Hessian, Cotton13/108. No physical ledger changes.


## Z-1109｜一般度規高反場十指標基底（v3.74）
【PROVED scoped】T1278: all ten-slot metric pairings, field projections, exact Gram rank and actual rank witnesses; D4 independent dimensions200/330/95.

## Z-1110｜十三個維數相依方向（v3.74）
【PROVED scoped / priority unverified】T1279: 2/6/5 D4 Gram relations are independent nonzero D5 polynomials, full dimensions202/336/100 for integer D>=5. Loop coefficients in dimensional continuation OPEN.

## Z-1111｜625 個一般常數度規響應係數（v3.74）
【COMPUTED scoped / priority unverified】T1280: exact independent raw integrals, 200/330/95 coefficients;9 distinct-cubature holdouts,18 conformal controls. No BV target refit.

## Z-1112｜一般二次度規高反場共同生成元（v3.74）
【PROVED existence / CANDIDATE full BV】T1281–1282: new maps ranks46/103/172, augmented equal, all new target blocks match with old representative retained;24 new common-map holdouts and24 old conformal-map checks.

## Z-1113｜可逆探針座標及精確模數重建（v3.74）
【PROVED scoped / method priority unverified】T1282/T1284: solve in integer sample coordinates via invertible full-rank evaluation map; modular rational reconstruction only accepted after exact multiplication, all31 AB nonpivot dependencies certified.

## Z-1114｜878 個截面驗收及剩餘森林（v3.74）
【OPEN full / PROVED scoped】T1283–1284: 878 stored coefficient restrictions verified, constant metric only; nonconstant h, full-D Laurent with13 evanescent directions, actual forest, unreduced GB Hessian and Cotton13/108 OPEN. Historical physical ledger unchanged.


## Z-1115｜任意外部動量 EH/FP 插入（v3.75）
【PROVED scoped】T1285: Q4=8 cubic Gamma-Gamma vertex; polynomial Q4(k,u) and actual ghost M2(S,u,w). 40 original tensor checks.

## Z-1116｜離殼 Hessian 的 Ward 餘項（v3.75）
【PROVED scoped / known identity】T1286: Q(A,L_c g)+E·L_c A=0; explicit nonzero offshell Euler witness (2,−8,6),15 symbolic checks. Constant gauge split not naively extendable.

## Z-1117｜非常數 Kc 的57個新增係數（v3.75）
【COMPUTED scoped / priority unverified】T1287: 68 full directions, 57 new, all exact two partitions;5 dual-method holds,6 constant controls. No BV refit.

## Z-1118｜468個導數方向與7個新 evanescent 關係（v3.75）
【PROVED scoped / priority unverified】T1288: dimensions 57/103/132/151/25, 7 independent new Gram directions D5, total20 with V374. Loop coefficients not inferred.

## Z-1119｜非常數三角圖103個新增係數（v3.75）
【COMPUTED scoped / priority unverified】T1289: full155=52+103, independent loop fit, four holdouts/exchange, two shifts and six constant controls. Not matched jointly.

## Z-1120｜受限 Kc 生成元障礙（v3.75）
【PROVED restricted / OPEN full BV】T1290: corrected old Lie X contribution, h² rank33 aug34; old190 kernel37/38. No claim complete canonical basis or anomaly.

## Z-1121｜規範 Euler 理想及二探針餘類（v3.75）
【PROVED restricted / OPEN source audit】T1291: kernel+gauge rank56 aug57; p=0 F=0 two direct integration probes same raw1/6, residual difference−1/3; exact old-kernel row identity. Not GB Cotton13/108.

## Z-1122｜非常數高反場剩餘及森林（v3.75）
【OPEN】T1292–1293: 160 new raw coefficients, 878 prior matched restrictions retained;308 derivative directions still to integrate. Complete generator/nonminimal/source audit, full-D coefficients/forest, unreduced GB Hessian and Cotton13/108 open. Physical ledger unchanged.


## Z-1123｜四平坦係數餘類定位（v3.76）
【PROVED scoped / historical map】T1294: dO=−2M23+4M40+4M41−4M42, predicted1/3 vs actual0. Background X0/gauge/nonminimal slice diagnostics; superseded by corrected cross-projection.

## Z-1124｜BV 座標符號勘誤（v3.76）
【PROVED scoped】T1295: W=-actual c*cc, positive hmap corresponds to −zY1; Kc cross-projection must negate hflat. 48 independent polynomial bracket checks. Prior V369/V375 cross-projection sign corrected.

## Z-1125｜68個非常數 Kc 共同匹配（v3.76）
【PROVED existence scoped】T1296: fixed old rep h² rank33/aug33; original two probes both1/6; replace old11 by68, block count935. Remaining other shared-map sign conventions not independently rederived.

## Z-1126｜B² 非常數 M2 一階符號約化（v3.76）
【PROVED scoped / priority unverified】T1297: marked B1 equals2k² constant ghost derivative at r+u; 480 direct pair checks. Grav insertion zero at this grade by common ghost alternation and principal order.

## Z-1127｜B² 全25新增係數為零（v3.76）
【COMPUTED scoped / priority unverified】T1298: fixed relative star momentum n, 25 actual zero residual integrals, rank25, four holdouts/star exchange, degree14 direct comparison,3 constant controls,96 node comparisons. Not yet BV matched.

## Z-1128｜錯誤及重現紀錄（v3.76）
【PROVED scoped】T1299: retain sign diagnostics, wrong cubature degree/node count and timeout logs; deterministic fit recovered, final controls completed. No graph target refit.

## Z-1129｜剩餘非常數與森林（v3.76）
【OPEN】T1300: 185/468 new derivative integral directions, 283 KK/AB remain; triangle103 and B²25 joint map open. Full-D20, arbitrary h, full forest, Cotton13/108 open. Physical ledger unchanged.


## Z-1130｜非線性鬼場括號座標符號（v3.77）
【PROVED scoped】T1301: W=−actual, F=−zY gives hdelta−cob; 32 independent finite BV brackets,30 nonzero. V372 +cob extension corrected.

## Z-1131｜155 三角圖完整一階響應生成元（v3.77）
【PROVED scoped existence】T1302: include Lie_c S and EOM GS; rank79 augmented79, 8 holdouts. Replace V372 quadratic ghost representative, no loop change.

## Z-1132｜120 雙鬼場反場生成元核穩定（v3.77）
【PROVED scoped】T1303: rank46 unchanged, augmented46, 8 probes/3 constant controls. Old V374 representative already satisfies all120; same kernel by rank inclusion, every constant solution (fixed x) also works.

## Z-1133｜1063 共同分塊驗收（v3.77）
【PROVED stored block / CANDIDATE full BV】T1304: 190+68+155+200+330+120=1063. No repeated rows; KK/AB historical cross signs not independently fully audited.

## Z-1134｜KK/AB 非常數度規插入求值（v3.77）
【CANDIDATE verified probe / method】T1305: explicit M2/Q4 marked route, 2 constant controls,2 new dual-rule probes. Not 283-dimensional fit.

## Z-1135｜逐頂點與 simplex 位移驗證（v3.77）
【PROVED scoped calculation checks】T1306: 864 independent low-order Taylor comparisons, 9 oriented shift comparisons. No full independent shifted totals or overflow bound for arbitrary integer data.

## Z-1136｜剩餘通道（v3.77）
【OPEN】T1307: 185/468 derivative integral directions; 283 KK/AB remain (132+151). 1063 stored constraints matched. Full-D20, arbitrary h, full forest, Cotton13/108 OPEN. Physical loop ledger unchanged, priority unverified.


## Z-1137｜按度規動量階數與固定相對動量（v3.78）
【PROVED scoped】T1308: KK n=2r+p+q+u; pure u² requires r=t=−u/2 with p=q=0, AB all independent non-h momenta zero. Subtract actual u0 and u2 at same independent momentum.

## Z-1138｜純 u² 積分及混合反場秩二零值（v3.78）
【PROVED scoped / verified integral】T1309–1310: KK19 coefficients, total nonzero only indices5,7,16=1/24,1/24,1/12; AB9 all zero from actual fit and analytic det(l_i·c_j)=0; 4 holdouts. No u1 inference.

## Z-1139｜完整一次 u 積分（v3.78）
【PROVED scoped / verified integral】T1311: KK113,AB142, exact rational reconstruction; global inversion half-node rule for even integrands; six holdouts. All283 new coefficients complete,105 nonzero total. 468/468 derivative directions in specified first h scope.

## Z-1140｜度規相依鬼場反場 adjoint（v3.78）
【PROVED scoped】T1312: Z_K=u(T:S)−2ST(r+u); 32 independent Lie contraction controls,31 nonzero. Extended KK/AB maps with actual momenta; 32 constant map controls,20 pure-u² checks. Full inherited graded sign audit not yet independent.

## Z-1141｜完整 KK/AB 共同映射及核不變（v3.78）
【PROVED existence within specified map】T1313: 332/481 rows rank103/172 augmented same; exact nonpivot certificates and16 fresh holdouts; old h2 representative already matches all. Fixed old x, all constant-compatible h2 representatives satisfy full first h restriction. No new cubic generator needed in tested class.

## Z-1142｜1346分塊乘積與獨立全圖位移（v3.78）
【PROVED scoped】T1314: total1346 stored restrictions exactly matched. Independent full KK and AB Feynman shifts, AB60 individual terms checkpointed; all pass. Physical totals unchanged.

## Z-1143｜下一階段：完整維數及森林（v3.78）
【OPEN】T1315: full-D20 evanescent directions, arbitrary nonlinear h and full functional BV, complete physical forest, unreduced GB Hessian, Cotton13/108. Historical cross-projection signs still not fully independently rederived. Academic priority unverified.


## Z-1144｜任意維數純規範 B² 及形式角矩（v3.79）
【PROVED scoped】T1316–1317：D>2 split and θ exterior factor proof dimension independent; unit-sphere gauge-projected B1 formal chain jets, 192 original matrix controls. No D4 Gram reliance.

## Z-1145｜100 個 B² 常數量子度規完整 D 係數（v3.79）
【PROVED scoped / candidate priority】T1318: full unreduced metric basis symbolic Wick,28 nonzero functions,72 zero, exact monomial rebuild and95 previous D4 probe matches. D5/6 actual unreduced covariance integrals 4/4, gauge split20/20 (T1319), three nonzero Gram probes.

## Z-1146｜B² 非常數度規27方向的形式零定理（v3.79）
【PROVED scoped】T1320: marked M2 B1 exact formal chain equality and full fixed-n residual zero before sphere integration; all27 derivative directions zero including2 Gram. No 4D identity.

## Z-1147｜36 個原始 B² 完整 D 係數（v3.79）
【PROVED scoped】T1321:14 nonzero functions, all36 old D4 coefficients agree,18 conformal controls at actual D. Initial inconsistent fixed-d symbolic D test retained and corrected.

## Z-1148｜七個 Gram 方向及136 個角矩 Laurent lift（v3.79）
【PROVED in specified complement】T1322: five constant pivots identically zero, two derivative directions zero. 136 exact angular numerator Laurent expansions; 14/28 nonzero finite lifts. Separation basis dependent, no full finite amplitude or forest.

## Z-1149｜B² 對低反場 Cotton 的直接路徑限制（v3.79）
【PROVED scoped】T1323: two c* fixed source factors preserved under dynamical Wick contractions, at most one removed by a single BV bracket; excludes direct contribution to c*-free Kc projection in specified single insertion/bracket. Not full BV decoupling.

## Z-1150｜剩餘完整維數及森林（v3.79）
【OPEN】13 Gram directions KK3 AB10, other actual D coefficients, full C1, arbitrary nonlinear h, complete forest and unreduced GB Hessian/Cotton13/108. Prior1346 D4 constraints unchanged; historical physical ledger unchanged; priority unverified.


## Z-1151｜全維數對稱張量鏈圖及 KK、AB 原始積分（v3.80）
【PROVED scoped / method priority unverified】T1324: full covariance crossed and trace contractions, Wick with D cycles;42/64 base exact D functions, all106 D4 old coefficients match. No D4 identities.

## Z-1152｜常數度規完整維數兩線分帳（v3.80）
【PROVED scoped】T1325–1326: KK202 and AB336 full coefficients each for ghost/gravity marks, Q4 precontracted 62 kernel monomials, 1060 D4 probe comparisons and12 D5/6 actual original integrals. No BV fit.

## Z-1153｜一般維數非常數 ΓΓ 核與 M2 插入（v3.80）
【PROVED scoped】T1327: 51 cubic chain terms, constant limit exact17,24 D3–6 original vertex checks,198 precontracted kernel terms,62/242/741 Taylor jets; independently routed pre/post endpoints.

## Z-1154｜D−4 路由餘項與角矩有限項的限制（v3.80）
【PROVED scoped / candidate mechanism】T1328: exact307 raw KK exchange-defect coefficients O(D−4), fixed-root exterior antisym projection. Homogeneous divergence identity and (4/D−1)q² counterexample prove stripped numerator finite lift need not be routing invariant. Precise full radial repair remains OPEN.

## Z-1155｜完整非常數高反場符號維數積分（v3.80）
【PROVED in named angular convention】T1329: 288 full-D additional derivative directions, both ghost/gravity, 566 D4 probe comparisons,5 independent D5 actual integrals incl K swap; all u0 symbolic restrictions agree. KK gravity explicit exchange projection, raw defect kept.

## Z-1156｜20 個 Gram 方向的實際係數（v3.80）
【PROVED in specified RREF complement】T1330: KK2 and AB2 constant nonzero functions; all five new derivative pivots zero; with B² all20 resolved,4 nonzero/16 zero. Basis/route/regularization dependent, no physical Cotton cancellation inferred.

## Z-1157｜932 個高反場角矩 Laurent lift（v3.80）
【PROVED scoped】T1330: 932 total KK/AB full-D angular functions,538 nonzero finite lifts; 1758 disaggregated coefficient functions,1095 total with B². Both raw and signed values stored. Not full finite forest.

## Z-1158｜完整徑向減除、路由與 Cotton（v3.80）
【OPEN】T1331: priority full radial/IR/IBP restoration, full-D low-source/curved C1, actual source-compatible forest/BV projections. Arbitrary nonlinear h and nonminimal sectors, unreduced GB Hessian, Cotton13/108 still open; prior1346 D4 block constraints and historical ledger unchanged. Priority unverified.


## Z-1159｜分母冪次的徑向資訊與全微分（v3.81）
【PROVED scoped / standard integral, application priority unverified】T1332: R_m=(D/2)_(m−2)/Γ(m), finite weight −(H_(m−1)−1). Common auxiliary mass, not entire physical massless finite amplitude.

## Z-1160｜KK 路由差的實際徑向復原（v3.81）
【PROVED scoped / actual probe】T1333: raw D5 defect −25255/2079 restored0; D4 angular finite833/120 plus radial −833/120=0. Four actual exchange controls; not termwise all307.

## Z-1161｜完整徑向 Feynman simplex 驗證（v3.81）
【PROVED scoped】T1334: quadratic simplex expectation and corrected mass moment, original D5 KK weighted shift855331/1080 agrees direct. AB timed out, not counted.

## Z-1162｜GB first-N 保護及完整 meromorphic 計算（v3.81）
【PROVED scoped】T1335: grade-by-grade D4 zero ensures radial weights leave first jet; full massless nonzero-p C-linear principal bubble with all3 numerator grades and Beta functions. Conditional on grade-wise zero for other sectors.

## Z-1163｜GB 主符號新二階縱向 B（v3.81）
【PROVED scoped / candidate novelty】T1336: full f_A,f_B,f_C multiplying scalar bubble; B=−(D−4)^2(D+2)/[8(D−1)], old angular B=0. All3 first jets retained; second jets −29/72,−1/4,1/36. Actual 24 dimension evaluations and two fresh tensor holdouts.

## Z-1164｜孤立 GB 反項及高反場直接來源排除（v3.81）
【PROVED conditional】T1337: explicit raw normalization isolated positive coupling yields B finite −53/90, formal raw ℓ_B-weight −212/405; different Laurent/loop order, no direct subtraction from13/108. Fixed minimal source count excludes direct high-source Gram insertion to Kc and single bracket to metric hc; not entire forest.

## Z-1165｜剩餘完整森林與徑向總帳（v3.81）
【OPEN】T1338: remaining full-D low-source/curved coefficients, lower GB jet orders, full forest/normalization, all307 termwise repair and complete radial high-source ledger, nonlinear h, nonminimal and Cotton13/108. Physical totals and1346 D4 constraints unchanged.


## Z-1166｜曲率梯度完整徑向與質量變分（v3.82）
【PROVED scoped】T1339: q-linear strict exterior meromorphic slice, six radial grades and full Beta/Gamma derivative, no ST input.

## Z-1167｜非局部梯度完整四基底（v3.82）
【PROVED scoped / priority unverified】T1340: two local and two homogeneous inverse-p² maps, explicit rank4, original three-basis counterexample preserved.

## Z-1168｜完整梯度泡圖係數（v3.82）
【PROVED scoped / candidate physical】T1341: four relative-I0 functions; 32 dimension probes, two D5 holds, independent D6 finite-q derivative with 36 grades. First jets (−5/6,1/3,0,0), second jets (−5/36,11/36,−1/8,1/12).

## Z-1169｜Cotton 部分局部商與非局部有限值（v3.82）
【PROVED algebra / conditional forest】T1342: Q=(D−4)(D²−14D−2)/[36(D−1)], first −7/18, second 2/27. Nonlocal conditional isolated double-pole −53/180,+53/270; not physical forest or local w3.

## Z-1170｜剩餘低階曲率積分（v3.82）
【OPEN】T1343: C²p and C∇C including w3, full radial/forest/metric response, Cotton13/108 remain open. Historical ledger and 1346 D4 constraints unchanged.

## Z-1171｜Cotton 零階普通勢項的完整徑向約化（v3.83）
【PROVED scoped / candidate physical】T1344–T1346: actual original indexed D-dimensional massive local Taylor, both marker placements, independent shifted and unshifted radial checks; combined Q3=N/36, second jet zero. Not complete massless form factor.

## Z-1172｜三階曲率標記的完整維數抵消（v3.83）
【PROVED scoped】T1347: exact simplex means including mass derivative; sparse Cotton raw coordinate Q3 blocks (−N/180,7N/180,−N/30,0), total identically0; same formal RF jet, no general curved loop claim.

## Z-1173｜八階球面矩的非等半徑分離（v3.83）
【PROVED method / novelty unverified】T1348: degree8 pair support cannot use equal radius alone; unequal radii recover partitions6+2 versus4+4; 70 exact monomials, D5/D6 independent unshifted radial third-mark checks.

## Z-1174｜54項幾何外層時間密度及徑向因子化（v3.83）
【PROVED scoped / historical kernels】T1349: all54 reduced first-N densities polynomial degree≤3, 108 endpoint checks, total g=2r(14r²−63r+48)/27, ∫=13/27. Product Gaussian normalizations leave common radial Gamma; no new first-N outer endpoint pole in named reduced slices; higher-N geometry and completeness not proved.

## Z-1175｜Cotton 剩餘接口（v3.83）
【OPEN】T1350: named w3=55/108 and formal residue13/108 unchanged. Independent full curved kernel and metric-side construction, C²p, full-D low-source, actual regulated forest/nonminimal remain open; no physical ledger change.


## Z-1176｜非局域場方程截圖的守恆及弱場審核（v3.84）
【PROVED scoped / known heat kernel】T1351: Gaussian source and erf potential in static linear approximation; R² Euler derivative and log dimensional caveats. No exact black hole regularity claim.

## Z-1177｜指數形狀因子的協變候選作用量（v3.84）
【CANDIDATE model / PROVED flat projection】T1352: Ricci-quadratic G:γ_a(□)Ric, entire γ_a(0)=−a; flat Hessian reproduces exponential;12 exact principal checks. No unique UV action or coherent-state derivation.

## Z-1178｜非局域 invariant Hessian 的 Cotton 鬼場 jet 排除（v3.84）
【PROVED scoped】T1353: general differentiable invariant metric functional under covariant boundary/domain; H_I K ghost order≤1, hence cannot supply original isolated −13/18 at T1108. RF Ricci-quadratic Hγ K=0. Nonhomogeneous GB insertion can retain nonzero partial coefficient, full forest open.

## Z-1179｜同一平坦 form factor 的曲背景不唯一性（v3.84）
【PROVED scoped / priority unverified】T1354: L_b=□+bℛ; same flat quadratic operator, difference a² b A†PℛA on RF, TT witness 3/2. No b chosen from target.

## Z-1180｜GB 混合 principal trace 恆等式（v3.84）
【PROVED scoped / candidate loop ingredient】T1355: −Tr(G0 B G0 V)/2=(3/2)J q_N, angular mean (3/2)Jq(D−4)/D. 21 exact probes,11 nonzero; expanded Euler and block 360 basis checks. Frozen principal integrand only, not local log, different derivative/loop weight, no Cotton number inferred.

## Z-1181｜保留13/108假說與雙路驗收（v3.84）
【OPEN】T1356: original inhomogeneous ST and independent metric −13/18 probe vs independently specified nonlocal candidate. No new w3 or forest, no completed UV model; 1346 D4 constraints,20 Gram directions and physical ledger unchanged.


## Z-1182｜任意正則局部 EH 內跡外部響應的 Cotton 探針排除（v3.85）
【PROVED scoped】T1357: weight3 local response, ξ=∇ξ=∇_(3)ξ=0 and ∇J=0; ghost-order2 requires ∇J. 14 derivative allocations; excludes only J×regular local response, not Laurent mixing, other sources or full graph.

## Z-1183｜非局域候選的 EFT 階數及局部 canonical lift（v3.85）
【PROVED scoped / known methods】T1358: ω=2+2L+Σ(d_v−2), original single GB weight6 vs extra a (8), a²b (10); leading terms are perturbative covariant metric redefinitions. Same-coordinate offshell and full resummation not equivalent by this alone.

## Z-1184｜指數形狀因子凍結混合跡的有限徑向積分（v3.85）
【PROVED scoped / original candidate】T1359: I_b=3J(D−4)/D (4π)^(-D/2) a^(1−D/2)(D/2−2+2^(1−D/2))/(D/2−1). First N jet 3J/[8(4π)^2 a]. 36 exact matrices, two analytic integrations,10 quadrature controls. No C∇C or actual full loop.

## Z-1185｜同步 pullback 抵消及 GB raw 離殼 Euler 鏈式項（v3.85）
【PROVED scoped / priority unverified】T1360: simultaneous inverse/vertex variation cancels12/12; chain term J/4[Nq/(D−2)−(D(D−1)/2−1)q_N], angle first N=−3Jq/16. 296 tensor and16 trace checks. Frozen polynomial scaleless, not complete physical contribution.

## Z-1186｜13/108 的獨立預測仍未完成（v3.85）
【OPEN】T1361: original H0 needs T1109 independent curved metric determinant and complete Laurent/forest; nonlocal H1 needs specified full action and matching. No coefficient fitted, no decision r correct or erroneous,1346 D4/20 Gram unchanged.


## Z-1187｜度規側 frozen-J 雙規範完整 meromorphic 泡圖（v3.86）
【PROVED scoped】T1362: f_T=−N(N³−3N²−44N−56)/[32(N+2)(N+3)], f_L=N(2N²+11N+11)/[4(N+2)(N+3)]; first jets 7/24,11/24 unchanged, second −1/72,11/144. Actual selected metric integral, inherited T1103 numerator, not Cotton.

## Z-1188｜有尺度 bubble 係數直接抽取（v3.86）
【PROVED scoped / method priority unverified】T1363: retain only constant and X coefficient at Y=0 after perpendicular moments, I21/I11=−(D−3)/p². Four independent exact symbolic integral checks; no radial grade dependence.

## Z-1189｜完整 bubble 的條件孤立 GB Laurent（v3.86）
【PROVED conditional】T1364: pole T/L=−371/1080,−583/1080; finite differences vs angle 583/12960,1643/12960 at common bubble normalization. Not Cotton or full forest.

## Z-1190｜任意外部離殼度規的 GB 內部矩陣降維（v3.86）
【PROVED scoped / priority unverified】T1365: quadratic reduced action E4(1+τ/2+τ²/8−tr H²/4)+G^{ab}[tr(∂H∂H)−∂τ∂τ]. Zero internal momentum, no mixed fields. G term vanishes at RF but derivative must remain.

## Z-1191｜GB zero-mode 混合 Hessian 及外部三次頂點（v3.86）
【PROVED scoped】T1366: mixed blocks 4P Hess τ, 4I P Hess h; 24+24 independent expanded Lovelock dual checks. Third vertex includes δ_h(√g G^{ab}) term, gauge specialization only before loop/adjoints. Nonzero internal momentum not covered.

## Z-1192｜Cotton 獨立曲背景投影及森林（v3.86）
【OPEN】T1367: actual T1109 C∇C single-gauge metric loop not computed; finite internal momentum/mixed vertex, regulator and full forest remain. 13/108 and historical ledger unchanged; no nonlocal fit.


## Z-1193｜任意內部導數的 GB Euler 雙重變分（v3.87）
【PROVED scoped / method priority unverified】T1368: exact four-coefficient metric/inverse/density/Riemann algebra, includes E/M/I and internal derivatives; raw densitized V' = 2T'', division correction explicit. No loop.

## Z-1194｜廣義 delta 與 affine Ward 獨立核對（v3.87）
【PROVED scoped】T1369:18 full four-coefficient expanded/delta and exchange checks,18 affine Ward checks; 12 nonzero each; D4 topological zero.

## Z-1195｜Cotton 型二階鬼場三次頂點降階（v3.87）
【PROVED scoped】T1370: differentiated naturality T''[A,Kξ]=−T'[Lieξ A] at ξ=∂ξ=0; explicit first/second Lie jets, all internal derivative slots;48+48 curvature/Euler checks,41/35 nonzero. Not actual Cotton loop.

## Z-1196｜進度及原理論有限驗收（v3.87）
【OPEN】T1371: local vertices advanced; actual independent C∇C integral, full regulated kernel, full-D low-source/curved C1, forest/nonminimal BV and nonlinear h remain. Cotton13/108,1346 D4 and20 Gram unchanged. No all-order renormalizability claim.


## Z-1197｜外部 V3.67.1 度規 Cotton 獨立分支驗收（v3.88）
【引用／審核】T1372: user external source nested unchanged, 4173 SHA, isolated rerun complete saved 840 checkpoint closure and 267 double audit. Raw (229/9,−538/9), reference combined (15,−30), both conditional targets FAIL. No independent reintegration of all840 tasks; preserve branch version identities. Not a physical r determination.

## Z-1198｜EM 有序雙標記座標熱核（v3.88）
【已證明／方法首創性待查】T1373: independent heat bridge mean and covariance, direct qV/qE real-coordinate endpoint formula; sparse integrals +4,−2. Include covariance ±d_N B_ee/3 for E mark, not simply mean multiplication.

## Z-1199｜EM 普通勢項三維基底直接座標配準（v3.88）
【已驗證指定分帳】T1374: rank3, five fresh coordinate probes and two original full-D Fourier first-N controls; qV=(1/24,1/96,−1/6), qE=(1/96,5/192,1/12); same historic values.

## Z-1200｜EM 原始右序高階標記熱核（v3.88）
【已證明／方法首創性待查】T1375: Gaussian conditional covariance keeps divergence/contact for arbitrary mark jets. 6 directional, 2 sparse full jet,4 fresh general RF comparisons,791 moments. EM higher mark S3=31/60, Q3=7/180 confirmed. Initial degree6 insufficient and full-ray timeout preserved; whole-jet exact replacement.

## Z-1201｜雙 Cotton 探針的零階係數不敏感商（v3.88）
【已證明指定探針】T1376: all Q1,Q2,Q3 corrections have sum zero; rows of S3,S4,Q3 sensitivity (−12,−8,6),(24,16,−6). Rank2, sum 12s3+8s4 plus higher/other terms. External measured sum −15 cannot be fixed by any orderzero coefficients alone; no fitted physical correction. Conditional mixed background gauge trace alternative.

## Z-1202｜剩餘相容障礙（v3.88）
【未解】T1377: independent external raw metric computed but conditional mismatch; focus insensitive sum, C²p S3/S4 geometry and consistent background gauge / regulated Laurent / forest. r=13/108 partial ledger unchanged; full BV/all-loop OPEN. No new complete metric integration.


## Z-1203｜混合手徵雙背景投影（v3.89）
【PROVED scoped】T1378: M(t) affine, rank3 at mixed pair, 12 exact controls.

## Z-1204｜共享低階修正的左零診斷（v3.89）
【PROVED conditional】T1379: Y'_0−5Y'_1=165 under shared three-source correction hypothesis; not measured.

## Z-1205｜手徵隔離積分（v3.89）
【VERIFIED scoped】T1380: s3=−11/12,s4=−4/9, new isolating projectors, 192 evaluations,74 holdouts,18 potential shift comparisons; inherited kernels.

## Z-1206｜新背景獨立重建（v3.89）
【VERIFIED scoped】T1381: two flat and two reference entries reproduced from archived algorithms. New curved total OPEN.

## Z-1207｜差量與既有積分的可識別商（v3.89）
【PROVED algebraic plan】T1382: affine difference, measured row-span reuse; 840→760→582 pending jobs, 108 fully reused orbits. Not a computed total.

## Z-1208｜待積分安全接口（v3.89）
【OPEN】T1383: bound-safe arithmetic, new curved sum and contrast, full BV and forest. No ledger change, priority unverified.


## Z-1209｜全方向共變資訊商（v3.90）
【PROVED scoped / priority unverified】T1384: pairings span parity-even invariant homogeneous angular Taylor functional; exact measured-span reconstruction across directions/probes; aggregate target may be identifiable while individual rows are not.

## Z-1210｜g2/g3 差量閉合（v3.90）
【PROVED scoped / conditional on archived engine】T1385: 174+151 residual rows in measured span, exact rank71/81 and all old response relations; two new direct holdouts. Delta g2=(-3626/135,-91/135), g3=(-859/270,143/180).

## Z-1211｜g5 聚合可識別性（v3.90）
【PROVED scoped / conditional on archived engine】T1386: old rank25, six p0 direct rows (4 old holdouts,2 add rank), combined rank27; p1 aggregate of ten individually unidentifiable rows in span; fresh p1 control. Delta=(-9992/675,-17269/5400).

## Z-1212｜雙背景不可由舊資訊閉合（v3.90）
【PROVED scoped / OPEN integral】T1387: exact rank266 old, both target sums outside span; selected joint 491 independent rows, 213 new weighted jobs required, CRT exact all-column identities. No new double job complete; no minimality claim.

## Z-1213｜剩餘雙背景驗收式（v3.90）
【PROVED conditional / OPEN】T1388: Ynew=(-153/10,-6469/216)+d; shared-source contrast requires d0−5d1=32999/1080. No calculated double delta; Cotton13/108 and forest unresolved, physical ledger unchanged.


## Z-1214｜逐分割詞積分證書（v3.91）
【PROVED scoped】T1389: disjoint original word subsets with fixed reversal factors, exact additive reconstruction and no duplicate coverage.

## Z-1215｜雙背景首筆部分實算（v3.91）
【PROVED scoped / archived kernel; OPEN full job】T1390: p0 index24 three-line301/270, four-line−173/180, first two-line−43/270. 13 two-line words missing. 0/213 full jobs.

## Z-1216｜對照量仍需213項（v3.91）
【PROVED scoped / OPEN】T1391: all selected new-job coefficients in d0−5d1 nonzero; no minimality claim. No physical change.


## Z-1217｜首筆完整雙背景積分（v3.92）
【PROVED scoped / archived kernel】T1392: p0/index24=8/45, all 44 representatives measured.

## Z-1218｜高階作用量 Ward 降階（v3.92）
【KNOWN identity / PROVED scoped application】T1393: invariant vertex Ward; polynomial division requires one extra s order; 36 raw checks. Gauge fixing excluded.

## Z-1219｜GB 單純規範腿零通道（v3.92）
【PROVED scoped】T1394: flat GB quadratic vertex zero, cubic single gauge vertex zero, 7/44 word representatives excluded.

## Z-1220｜第二筆完整積分及剩餘計畫（v3.92）
【PROVED scoped / OPEN】T1395: p0/index26=28, 37 measured +7 exact zeros; 211 pending. Weighted partial sum not final delta.


## Z-1221｜純規範腿完整矩陣 Ward 降階（v3.93）
【PROVED scoped】T1396: include both internal legs and s² lower phase; 1728 exact raw slots. Only two-mark GB selected for production.

## Z-1222｜GB 三點直接線性曲率雙線性（v3.93）
【PROVED scoped / priority unverified】T1397: quadratic Lovelock Euler cross, exact archive normalization, 191052 raw slots pass.

## Z-1223｜GB 平坦曲率次數過濾（v3.93）
【PROVED scoped】T1398: n marks require inverse/volume≤n−2, each curvature≤n−1; 200376 exact raw slots. Not EH/GF truncation.

## Z-1224｜新增逐線雙背景完整積分（v3.93）
【VERIFIED scoped】T1399: p0 31=−2591/360,32=2587/900,42=3101/540; p1 22=−14/135. Coverage all words.

## Z-1225｜完整跡分裂 Ward 與第一維數 routing（v3.93）
【PROVED scoped / known Ward, application priority unverified】T1400: simultaneous metric/background covariance, one-GB angular shift difference O(N²), split recurrence across line groups. 24 complete slots on both probes verified. Not full regulated BV.

## Z-1226｜目標 t²s 低階變分零門（v3.93）
【PROVED scoped】T1401: h Lie term zero; B,C momentum and Lie gates, nine jobs need only background gauge; histogram 9/31/90/70/13. 23 allowed background words; no universal speed claim.

## Z-1227｜15/213 完整目標總帳（v3.93）
【VERIFIED scoped / OPEN】T1402: 13 new distinct values (4 direct incl1 split holdout,9 split-only); 198 missing. Exact weighted partial sums, no final contrast. Cotton13/108 and full BV/forest unresolved.


## Z-1228｜三標記 Ward 低階跡的齊次次數分離（v3.94）
【PROVED scoped】T1403: diagonal-background F3, bidegree(2,4),(3,3) exactly contains all needed B/C Lie and momentum terms. Same frozen first-N covariant trace.

## Z-1229｜共同低階不變量資訊商（v3.94）
【PROVED scoped / priority unverified】T1404: 466 nonzero candidate rows span exact rank122 (71+51),344 exact dependent certificates; 2 extra zero rows. Not complete double totals or global minimum.

## Z-1230｜五項獨立低階實算控制（v3.94）
【VERIFIED scoped】T1405: raw values371/2,147/2,−154/15,0,0 agree with initial span and invariant zeros. No full new four-mark holdout.

## Z-1231｜25個單一低階閘門目標（v3.94）
【VERIFIED scoped】T1406: 25 complete actual background+lower split totals; no line decomposition. 40/213 after this stage.

## Z-1232｜七個共用低階工作（v3.94）
【VERIFIED scoped】T1407: seven complete targets with exact prior lower reuse, new background and new lower trace. Actual measured basis rank31,47/213 complete.

## Z-1233｜剩餘低階加權基底（v3.94）
【PROVED algebraic plan / OPEN integrals】T1408: 91 unmeasured basis values (50+41) +166 background gauge totals. Exact final target/contrast weights; all91 active. No final Cotton13/108 or BV/forest result.


## Z-1234｜背景規範通用特徵跨度限制（v3.95）
【PROVED scoped】T1409: all213 selected full features independent modulo prime, hence over Q; same generic features alone give no inter-row relation. Extra gauge-specific identity remains possible.

## Z-1235｜全 Taylor 槽的齊次資訊商（v3.95）
【PROVED scoped / priority unverified】T1410: B shift sector a+b, C shift sector a, sector4 exchanges with2. Exact raw slots, all measured dependencies and target projections certified; 79→45 unknown directions.

## Z-1236｜多槽測量選擇（v3.95）
【PROVED scoped plan】T1411: 25 traces cover45 directions by exact full-column target representations, no minimality claim. Frozen selection before numerical integration.

## Z-1237｜完整低階跡通道閉合（v3.95）
【VERIFIED scoped】T1412: 37 actual new solving low traces, 2 independent holdouts, final measured ranks83/51, 122 required original basis values all known;73 dependencies,67 zero slots. No new full four-mark direct ledger.

## Z-1238｜11個新完整目標與精確聚合（v3.95）
【PROVED conditional on existing Ward/engine】T1413: 58/213 complete, only155 BG remain; full affine d expression two independent assemblies, no missing term assumed zero.

## Z-1239｜最終背景規範對照接口（v3.95）
【OPEN】T1414: remaining155 BG contrast, complete regulated BV/forest and all-order proof; original 13/108 not yet determined. Historical ledger unchanged.


## Z-1240｜24個新背景規範實算（v3.96）
【VERIFIED scoped】T1415: 24 actual BG traces,23 words each,432 N0 slots zero;82/213 complete,131 BG remain. Two exact aggregate routes.

## Z-1241｜鬼場空間背景規範變分跡（v3.96）
【PROVED scoped / priority unverified】T1416: GA†W=(K−GE)M⁻¹, compressed BG trace identity with L,Z,S. Requires invertibility and cyclic trace; not full integrated loop.

## Z-1242｜外部再變分及 Noether 降階（v3.96）
【PROVED scoped】T1417: exact h derivative; E_h,J_h from gradients/Hessians for linear gauge generator.68 exact matrix controls; stationarity does not eliminate derivative. Off-shell ray terms retained.

## Z-1243｜原始 GF 因子正規化核對（v3.96）
【VERIFIED scoped】T1418: full covariant derivatives, square-free mark algebra, raw −16 F^T sqrt b b⁻¹ F;216/216 exact nonzero matrix slots. Not a full curved integral.

## Z-1244｜剩餘131項 BG 對照（v3.96）
【OPEN】T1419: affine d partial (39.386046280468335,152.60269675925926), conditional remaining contrast 754.1820671454576. All131 pending weights nonzero, no additional count reduction proven. Original13/108/BV/forest unresolved.


## Z-1245｜背景規範32項新目標（v3.97）
【已驗證指定圖規約】T1420：32 BG 實算、736 words、576 N0 slots、兩路總帳。114/213 closed,99 pending; low unchanged.

## Z-1246｜規範頂點三因子分帳（v3.97）
【已證明指定規約】T1421：pure η mark belongs to exactly one factor δA†,δW,δA; 432 raw slots and72 actual split-loop coefficient comparisons. A/W data retained. Ghost-domain cyclicity not yet tested.

## Z-1247｜鬼場三標記階數截斷（v3.97）
【已證明指定形式條件／首創性待查】T1422：flat EH/GB gradient orders 1,2 imply ord Z≥2. Cubic BG uses G,M^-1,S through degree1, V through2 in A and1 in W, gradient jets E2,J3. Does not presume stationary rays; physical implementation open.

## Z-1248｜精確不變作用量截斷控制（v3.97）
【已驗證代數】T1423：12 invariant models,192 coefficient comparisons. Finite matrices, not curved physical loops.

## Z-1249｜99項 BG 及最終判定（v3.97）
【未解】T1424：known delta approx(38.4100364246,145.901400463), conditional remaining contrast721.65159552. Actual residual,13/108, Laurent/BV/forest and all-order proof OPEN. No coefficient fit.


## Z-1250｜99個剩餘背景規範實測（v3.98）
【已驗證指定角矩通道】T1425：99 new BG actual, all213 targets complete,2277 words/1782 N0 slots, original Ward and low channel. No target fitting; prior114 unchanged.

## Z-1251｜雙背景差量精確閉合（v3.98）
【已驗證指定規約】T1426：d=(303/10,-11/216); d0−5d1=32999/1080, independent integer rational sum check. Conditional shared-source contrast passes, not original direct target.

## Z-1252｜混合手徵完整度規總帳（v3.98）
【已驗證指定規約】T1427：new raw=(254/9,-241/4), EUstar=(-119/9,121/4), Ynew=(15,-30)=Yold; residual unchanged. Individual groups differ.

## Z-1253｜滿秩低階來源唯一條件定位（v3.98）
【已證明條件性／來源未定】T1428：rank3 matrix and measured compatibility, unique (δs3,δs4,δw3)=(5/4,0,-13/108); effective(1/3,-4/9,7/18) only under low-source-only ansatz. Historical coefficients unchanged. Extra projected nonhomogeneous sources may be equivalent.

## Z-1254｜仿射家族的可辨識性界與下一個來源檢驗（v3.98）
【已證明指定條件／物理未解】T1429：under prior affine jet argument Y(t) constant; new t alone cannot identify origin. Independent nonhomogeneous source calculation, complete regulated BV/Laurent/forest/all-order proof remain OPEN. Priority unverified.


## Z-1255｜固定線性規範輔助 B 消去（v3.99）
【已證明指定規約／既有 BV 線性恆等式應用】T1430: reduced GF and antighost terms cancel; Schur inverse and common coupling-independent congruence preserve GB trace;24 finite matrix controls. No general regulator assertion.

## Z-1256｜四探針規範固定錯置的直接反證（v3.99）
【已驗證指定局部探針】T1431: GF=(-10/3,112/9,-131/18,395/36), 24 flat and256 third-jet freedom controls; no common GF multiple solves original residual.

## Z-1257｜GB regular first-N 路由保護（v3.99）
【已證明條件式／方法首創性待查】T1432: spherical divergence gives (D−4) radial flux, GB strict D4 zero supplies second N; two actual full shifted BG evaluations,72 slots pass. Not full Laurent or geometry completeness.

## Z-1258｜反鬼場三階齊次鑑別（v3.99）
【已證明條件投影／待獨立圖】T1433: conditional G2_3=23/36, G1_3=23/54, G1_5=−5/9; complete 14 targets, 96 holdouts. No graph coefficient inferred.

## Z-1259｜條件修正後完整 canonical 代表（v3.99）
【已證明指定局部類別】T1434: rank11, explicit 13 coordinates, 192 holdout matrix rows; old quotient13/108, shift−13/108, repaired0. S3 piece canonical but entire shift is not. No change to historical physical ledger.

## Z-1260｜剩餘物理來源與獨立 FP 圖（v3.99）
【未解】T1435: all213 double-background values closed; actual original source/ghost geometry in common coordinate gauge, regulated BV and forest OPEN. No fit to Cotton. Academic priority unverified.


## Z-1261｜完整 FP 二變數高階標記（v4.00）
【已證明指定規約／已實算】T1436: direct unrestricted FP left row and exact p/q bi-degree coefficient with denominator terms, original T55 blocks, no source-target fit.

## Z-1262｜直接鬼場平坦高階標記分帳（v4.00）
【已驗證指定子通道】T1437: G2=(0,0,3/2,0), G1=(0,0,−1/12,0,1/2,0), 20 RF sectors and280 rays, ranks4/6; extra curved geometry not included.

## Z-1263｜完整維數徑向 degree-eight 矩檢驗（v4.00）
【已證明指定多項式／已驗證】T1438: actual full-D original FP matrices, fixed radial direction N polynomial and exact70-monomial rule,24 first-N and5400 node controls. Not all-loop claim.

## Z-1264｜標記內跡的零總和與非零分帳（v4.00）
【已證明指定線性標記】T1439: two scalar invariants exhaust internal trace. MM:EM:ES radial=1:−3:2; individual FP trace corrections nonzero but total zero; explicit RF corrections. No generalization to curved geometry.

## Z-1265｜新實測總帳與幾何鑑別（v4.00）
【已證明條件減法／物理未解】T1440: new known G2_3=13/12,G1_3=1/3,G1_5=−23/12; remaining G1_5 old−37/72 vs repaired49/36. Remaining geometry not integrated; no changes to historical source, 213/213 unchanged, complete BV/forest OPEN.


## Z-1266｜雙稀疏鬼場鑑別投影（v4.01）
【PROVED scoped】T1441: sparse RF rows (0,0,-24,0,±12,0) isolate G1_3,G1_5. Internal scalar contribution zero on selected probes; G2 transverse chiral rank3 isolate G2_3.

## Z-1267｜額外幾何 FP 係數導數的精確極化（v4.01）
【VERIFIED scoped / inherited kernels】T1442: 336 signed p-geometry +54 gradient evaluations; G1_3 geometry205/432,G1_5 geometry−101/72. Fixed gauge FP adjoint; not new full curved graph.

## Z-1268｜協變對稱噴流的插入位置交換公式（v4.01）
【PROVED scoped / priority unverified】T1443: arbitrary n exact telescoping formula with curvature on all derivative slots; 256 curvature and2560 ghost whole-tensor checks. Raw angular ordering corrections 397+322 new rays, G1_3−1/108,G1_5 8/9,G2_3−13/36. G2 geometry reuses V389 original six raw probes.

## Z-1269｜三個歷史鬼場係數的指定幾何閉合（v4.01）
【VERIFIED scoped】T1444: G2_3=1/72,G1_3=115/144,G1_5=−175/72, distinct from corrected targets. Original named source kernels and linear FP adjoint shared; independent complete curved graph remains open.

## Z-1270｜三係數共同修正的度規－鬼場聯合無解（v4.01）
【PROVED conditional / OPEN physical source】T1445: ghost 3×3 response determinant−1/4; joint rank3 augmented4, inconsistent when only S3,S4,Q3 change. Historical U retained implies extra RHS metric source +R on four probes if common regulated projection otherwise valid. Not a calculated new source; full independent curved FP, regulated BV, Laurent and forests OPEN.


## Z-1271｜固定背景 FP 的座標雙標記構造（v4.02）
【已證明指定規約／已驗證】T1446：完整協變 F 與座標簡化，Laplace-Ricci 鬼算符，270+1386 slots。非新物理係數。

## Z-1272｜雙背景 FP 圖的11項完整分配（v4.02）
【已證明指定圖／已驗證】T1447：V0=0；兩標記11個位置，shifted inverses、完整 subset inverse 交叉，13488 slots；密度 Z_W=Z W^-1 精確抵消右端，左端 W 保留。T1448 外部六階有理 Taylor 核對。

## Z-1273｜內維數旁觀方向資訊商（v4.02）
【已證明指定圖／已驗證】T1449：5活躍+ s spectator, 16×5 與5×1 通道；396 slots。形式 N0 radial 不可提前刪除。

## Z-1274｜獨立座標 FP 對稱雙標記角積分（v4.02）
【已驗證指定非RF控制】T1450：21 nodes、11 partitions、解析 N derivative、44 off-grid 比較；N0 全零，N1=67/2 stripped normalization。不是歷史三個鑑別係數。

## Z-1275｜後續 RF 投影與 BV 來源（v4.02）
【未解】原始 ghost sign/normalization 配準、RF g2–g5 極化與一般五變數 angular extraction；非齊次 BV、完整 Laurent/forest/all-order proof。歷史係數不改，學術首創性未確認。


## Z-1276｜座標 GB 線性曲率正規化（v4.03）
【VERIFIED scoped】T1451: 17 actual coordinate matrices, 13328 slots, Vcoordinate=T55/2 for specified RF curvature; quadratic momentum certificate and holdouts. Relative stripped factor, not full physical coupling sign.

## Z-1277｜獨立單背景 RF 角積分配準（v4.03）
【VERIFIED scoped】T1452: −5/12,+5/12, relative half of T55 raw;140 nodes and8 holdout comparisons. N0 zero.

## Z-1278｜非 RF 座標 GB 單標記與快速 Feynman 角矩（v4.03）
【PROVED scoped / priority unverified】T1453: direct quadratic GB Euler polarization, 4650 matrix slots; exact simplex/moment formula and spectator degree5 cleared N polynomial. Nine full coordinate numerator controls, two shifted/unshifted and three short/long angular controls. No full two-mark claim.

## Z-1279｜獨立 RF G1_5 單背景閉合（v4.03）
【VERIFIED scoped】T1454: 26 actual single mark integrals; g5 ξ1=−5/18,g3 ξ3=5/18,g2 ξ4 target identically zero. Net stripped single part0; full G1_5 pending double mark.

## Z-1280｜雙背景 RF 投影精確計畫（v4.03）
【PROVED plan / OPEN physical】T1455: 440 contraction features, 24 nonzero target entries, 520 polarized pairs→192 measured-direction plan, exact rational coverage. 1048 independent derivative-slot checks across both plans. Double values not yet measured. Full regulated FP/BV/Laurent/forest unresolved; historical physical ledger unchanged.


## Z-1281｜稀疏雙背景資訊商（v4.04）
【已證明指定特徵覆蓋】T1456：192→66，全部440欄精確有理數證書，非最小性證明。

## Z-1282｜完整座標 FP 圖規範 Ward（v4.04）
【已證明指定規約／首創性待查】T1457：原始頂點自然性6496槽；6完整未積分圖的 off-diagonal commutator，固定路由差非零，first-N GB路由保護才消去。不是完整 BV 方程。

## Z-1283｜純規範低階聚合與新實算（v4.04）
【已驗證指定規約】T1458：236 gauge+22 genuine；模 rank383 非精確上界。1168獨立特徵比較；29實算低階、26既有、20代數零；條件已知合計21091/45306。

## Z-1284｜線性與零對角合併（v4.04）
【已證明指定特徵覆蓋】T1459：22→13 genuine，所有440欄精確不變。13仍待角積分；不回填目標。

## Z-1285｜雙背景 Feynman 求積與維數階數（v4.04）
【已證明指定多項式／已驗證規則】T1460：P6−LΔP4，10/20 simplex nodes、5/25/85 angular nodes，325 monomial checks；153 actual fixed-direction dimension holdouts。全圖13項實際角積分仍未完成。

## Z-1286｜最終獨立鬼場圖接口（v4.04）
【未解】T1461：I=21091/45306+Σ13 weight_i I_i，在指定 Ward 保護及 stripped FP 規約。完整物理正規化、13/108來源、BV/Laurent/forest/all-loop OPEN。


## Z-1287｜原始三變數座標 FP 頂點多項式（v4.05）
【已證明指定規約／已實作】T1462：actual GB/EH/GF Hessian, polynomial momentum interpolation, exact FP endpoints and first-N spectator quotient, retain original 11 words. No fitted U.

## Z-1288｜最後13項雙背景角積分閉合（v4.05）
【已驗證指定圖】T1463：actual [q1²q2³p¹] extraction; original denominator expansion, 501 degree10 sphere nodes per job. 13/13,143 N0 slots zero. Original V402 control all11 words,44 noncollinear raw recombination controls.

## Z-1289｜全部雙背景替代 Feynman 求積（v4.05）
【已驗證指定圖】T1464：13 actual shifted re-integrations,143/143 exact word comparisons,143 additional N0 zero. Independent denominator/angle procedure, shared raw graph vertices. No full physical scheme claim.

## Z-1290｜獨立 G1_5 鑑別與歷史差量（v4.05）
【已驗證指定圖／共同規約條件】T1465：weighted genuine −4253/22653, lower21091/45306, single0, stripped5/18. T986 sign and V403 principal reference factor−2 give G1_5=−5/9, old named−175/72, difference15/8, repaired target exact. Not fitted; old ledger retained.

## Z-1291｜V401 聯合無解範圍與剩餘獨立來源（v4.05）
【已證明條件／物理未解】T1466：new ghost row matches V398 δs3=5/4 when δs4=0; cannot identify δw3 from G1_5. V401 algebra remains conditional on named heat kernel; independently evaluate G2_3,G1_3; full BV/Laurent/forest/all-order OPEN. Priority unverified.


## Z-1292｜G1_3 同探針和投影與低階重用（v4.06）
【PROVED scoped plan】T1467: -(x+y)/48; exact440-column feature cover, 8 new+2 prior double; combine single and Ward targets. No physical target used.

## Z-1293｜獨立 G1_3 完整指定座標圖（v4.06）
【VERIFIED scoped】T1468: 8 actual double,6 new single,5 zero; all8 alternative Feynman integrations. coordinate -23/108, normalized23/54. Difference -161/432.

## Z-1294｜Q3 的雙診斷資訊商（v4.06）
【PROVED conditional】T1469: δw3=2(ΔG1_3+ΔG1_5/6)=-13/108; independent of δs3,δs4 within 3-source response. No full source attribution.

## Z-1295｜G2_3 二曲率探針與對稱標記資訊商（v4.06）
【PROVED scoped / priority unverified】T1470: basis difference/24 isolates G2_3. RF quartic solve and84 free jets,1360 direct checks,2604 zero feature checks; 618→322 feature orbits. Exact quadratic ghost Ward lower coefficient extraction. No minimality claim.

## Z-1296｜獨立 G2_3 與七方程聯合相容性（v4.06）
【VERIFIED scoped / conditional repair】T1471: 12 actual primary,15 new single,15 zero,3 alternative and2 mark exchange controls; coordinate -23/72, normalized23/36. All3 diagnostics match V398; Fg^-1 d=(5/4,0,-13/108), joint rank=augmented rank3 and7 zeros.

## Z-1297｜命名熱核與直接座標圖差異定位（v4.06）
【OPEN】T1472: historical named and coordinate projections differ; conditional repair now supported, original ledger retained. Need independent source/geometry discrepancy localization and full regulated BV/Laurent/forest. No all-loop proof or academic priority claim.


## Z-1298｜直接 Lie 反場源與完整維數投影（V4.07）
【已驗證指定規約】T1473：移除左 FP，原始 Lie source，20 finite-D exact checks（完整內部跡），共同相對規約保留。

## Z-1299｜九圖項原始雙背景反場角積分（V4.07）
【已驗證指定圖】T1474：36 original rational numerator/first-N derivative controls；3 independent shifted Feynman directions,27 words exact.

## Z-1300｜直接反場源 Ward 資訊商（V4.07）
【已證明指定規約／首創性待查】T1475：6 complete unintegrated commutator controls,4 nontrivial routing differences; protected first-N angular log naturality, constant-ghost gauge reductions. Not full BV.

## Z-1301｜Cotton 直接來源的獨立實算（V4.07）
【已驗證指定圖／共同規約條件】T1476：15 genuine double,28 distinct new primary single directions,16 exact reuse; 273 orbit certificate and169 gauge. Stripped7/3, U02=-14/3, w3=7/18, delta_w3=-13/108. No target used, not only FP artifact; named geometric block attribution remains OPEN.

## Z-1302｜常鬼場單標記五階來源零定理（V4.07）
【已證明指定規約／原創候選】T1477：O(3) five parity-even contractions,5 full-rank exact zero integral directions imply U1_0=0 universally in specified exterior first-N source map. Independence of g5 choice and two Ward background-variation terms. No academic priority claim.

## Z-1303｜剩餘真正物理問題（V4.07）
【未解】T1478：direct S3/S4, historical specific heat-kernel/vertex discrepancy, regulated BV/Laurent/forest, on-shell EH 2-loop comparison and all-loop proof. Historical named ledger preserved.


## Z-1304｜直接 C²∇ξ 反場係數資訊商（V4.08）
【已證明指定規約／原創候選】T1479：四探針 rank3，兩投影分離 S3,S4；4636 特徵比對，7896 自由 quartic jet 零檢查。S1 消去、S2 不辨識，非設零。

## Z-1305｜線性鬼場雙標記 Ward 資訊商（V4.08）
【已證明指定規約】T1480：1035→322 對稱收縮，u³t¹ 精確 Ward 約化至 A1,A3。6768 比對、9 mark swap；182 gauge rows、8 genuine。

## Z-1306｜S3/S4 直接來源實算（V4.08）
【已驗證指定圖／共同相對規約】T1481：8雙標記、18新單標記、8重用、55曲率零；18 alternate、36 raw。stripped(−1/6,2/9)→(1/3,−4/9)。與 T1476 w3=7/18、V398/V406 相符，Δ=(5/4,0,−13/108)。

## Z-1307｜歷史具名分帳歸因與完整 BV（V4.08）
【未解】T1482：三直接來源均閉合於指定模型；具體 EE/MM/ES/EM 幾何分項尚待共同座標對帳，勿強行配平。Full regulated BV/Laurent/forest/physical two-loop/all-loop OPEN。首創性待查。

## Z-1308｜歷史粗熱核 PDE 獨立核對（V4.09）
【已證明指定規約】T1483：Ricci-flat 線性 C,∇C、共同徑向框架，T924 平行輸運與世界函數修正滿足線性熱方程。126 probes、9072 exact scalar comparisons。未包含端點及標記算子實作；既有熱核理論的具體核對。

## Z-1309｜歷史分帳正倍率不可行資訊商（V4.09）
【已證明指定資料／原創應用候選】T1484：五個非零整塊倍率的單/雙改動皆不相容；ell=(-1184,-1482,-1899) 將全六塊非負錐與修正目標嚴格分離，ell·t=−949/2。不能唯一歸因；一般線性分離已知，應用首創性未查。

## Z-1310｜共同二階標記算子差異定位（V4.09）
【代數式已證明／實際歸因未解】T1485：V0=0 下 GVG 二次標記只含 GV_abG 及四項 G P_a G V_b G 等；下一輪配準歷史二背景頂點、端點/密度/鬼場項。完整 BV/forest、EH 兩圈、全圈仍 OPEN。


## Z-1311｜四重混合 GB 作用量對帳（V4.10）
【已驗證指定樣本／方法】T1486：獨立 square-free 作用量密度四標記係數，Riem²−4Ric²+R²，128/128 raw cube 槽（58非零），共同 stripped factor8；不是完整圖或物理正規化證明。

## Z-1312｜RNC 常座標量子擾動接觸項（V4.10）
【已證明指定前提／應用候選】T1487：RF M4×flat N，δR_lower=0；V4=J[PhP+(tr h_E−tr h_I)P/2]，混合接觸−Jh+Jh=0。125矩陣/4750槽與 T1032/T55/閉式驗收；不能推及完整微分算子。首創性未確認。

## Z-1313｜歷史實作差異歸因（V4.10）
【未解】T1488：下一步共同密度配對之弱/強端點、導數指標連接與 frame/propagator 變分；不得由局部接觸式直接指認歷史分帳。BV/Laurent/forest/physical two-loop/all-loop OPEN。


## Z-1314｜EE phase/world 端點獨立對帳（V4.11）
【指定程式樣本已驗證】T1489：T927 polynomial→四點精確差分→右端聯絡→Gaussian product rule；57600/57600 槽，47229非零，歷史 T939 actual generator 相符。未證完整 EE 分帳。

## Z-1315｜一般背景 EH/GF 密度算子（V4.11）
【已證明指定規約／既有變分公式之應用】T1490：K=W[P(Δh+2ℛh)+E]，E=h Ric+Ric h−Rh−tr(h)G（含升指標配對）；192/192 原始單標記槽，RF 時 E=0。學術首創性不聲稱。

## Z-1316｜RF 極化 Ricci 資訊商（V4.11）
【已證明線性共同 jet／原創應用候選】T1491：Σ Ric_lin=0 ⇒ Σ E_lin=0；不可對各非 RF 射線先丟棄修正後任意加權。96/96 RF RNC 原點槽。歷史分帳具體差異、完整 BV/forest/all-loop 仍 OPEN。

## Z-1317｜ES 形式跡與外端收縮（V4.12）
【已證明指定跡／指定樣本已驗證】T1492：S_hat=diag(I4,−2I_N/N)，tr=2；外部跡反轉零但 Lie ghost derivative 不必為零。108/108 s=t=1，84 非零。非全圈積分。

## Z-1318｜鬼場端點多項式重建（V4.12）
【指定程式樣本已驗證】T1493：獨立 phase polynomial differentiation + right A + Gaussian，1920/1920 slots，896 nonzero；共享 T924 phase 幾何。

## Z-1319｜背景依賴分帳投影及 RF intertwining（V4.12）
【解析式已證明／應用候選】T1494：Π_g=h−g tr_g h/4；一、二背景變分非零，160係數恆等式，8/8混合非零。RF 共同密度算子 KΠ=Π* K，GΠ*=ΠG；分帳必須展開投影或同步 frame 變換。尚未完成分帳實算，不可歸因歷史差量；完整 BV/forest/all-loop OPEN。


## Z-1320｜GB 插入背景依賴五項分帳（V4.13）
【已證明指定算子／應用候選】T1495：V0=0 ⇒ 二標記 P_i*VP_j 只需 P 的一階變分；Fourier input-side shift，不早丟 X/MI。14/14 block Ward。

## Z-1321｜主符號共同分帳及兩標記重建
【指定圖實算驗證】T1496：3主符號、23原 genuine 方向之新分帳，207原圖項完全重建，1656 N0零；23/23 X flat/dressed不同。非新獨立物理探針。

## Z-1322｜離殼資訊商至 RF 分帳
【指定模型已實算／方法候選】T1497：42 unique actual lower、92 unique Rlin=0，321000 raw scalar slots；X/MI 三個完整 RF 探針皆零。EE、MM、EM、EI、II 新帳，非全 BV。

## Z-1323｜ES first-N 徑向／顯式拆分
【解析乘積法與指定圖驗證／應用候選】T1498：N0=0 ⇒ radial=W'F0/d0, explicit=W0F'/d0；principal 2/2、207 EI split words、210 lower entries。RF external routing protection as stated。差量 S3: MM1/3, ESr1/12, ESe5/6；w3: EM−1/6, ESr1/36, ESe1/54；S4 六分帳均0。

## Z-1324｜剩餘精確歸因邊界
【OPEN】T1499：具體歷史幾何子項、完整 regulated BV/Laurent/forest/physical EH two-loop/all-loop 未完成，未覆寫歷史物理帳；首創性不聲稱。

## Z-1325｜平坦高階曲率標記完整維數對帳（V4.14）
【指定探針實算驗證】T1500：3 Weyl inputs × n2/n3，30/30 精確（21非零），ES拆分。正式獨立 C,q 標記，不是一般 off-shell Fourier ray；不重證 T929。

## Z-1326｜歷史幾何子項編輯資訊商
【已證明指定代數模型／應用候選】T1501：四類分帳 532480 組合精確枚舉，只有 radial 3 解，最少3項；無一項任意倍率解。不採擬合修正。

## Z-1327｜共同九類倍率左核證書
【已證明指定代數模型／應用候選】T1502：rank 9/10，左核 l^T A=0、l^T b=6701/3，故共享倍率不可行。非獨立物理缺項辨識。

## Z-1328｜下一步具體張量收縮對帳
【OPEN】T1503：EM Cotton/ES explicit S3 個別收縮與導數位置；全 BV/Laurent/forest/physical EH two-loop/all-loop OPEN。歷史物理總帳不改，首創性未確認。

## Z-1329｜EM 仿射勢能橋（V4.15）
【解析約化／指定探針驗證】T1504：分離 mark 與 potential 梯度，保留散度，15 exact evaluations，合計 Q=(5/96,7/192,-1/12) 與歷史一致。

## Z-1330｜ES explicit 雙導數仿射勢能橋
【解析約化／指定探針驗證】T1505：15 exact evaluations，Q=(1/24,-1/48,0)，Cotton -1/9+1/9=0，並非個別項零。

## Z-1331｜尚未閉合邊界
【OPEN】T1506：歷史分帳內具體幾何差異仍未定位；共享外端源規約，不宣稱完全獨立物理驗證；全 BV/Laurent/forest/physical EH two-loop/all-loop OPEN，首創性未確認。

## Z-1332｜非 RNC 座標 GB 密度 Hessian（V4.16）
【指定探針驗證】T1507：二次座標拉回及非等比例縮放，獨立第一類 Γ/曲率變分，160 matrices/5040 entries（2836 nonzero）匹配 T55；非完整圈積分。

## Z-1333｜完整弱形式散度通量
【解析恆等式／應用候選】T1508：RF product 的 ∇_i A^{ij}=0，四類 weak contraction 及 II contact；60 強弱測試、240 曲率散度檢查。MM ordered 弱形式不得再加入交換接觸。

## Z-1334｜共同密度標架的雙背景端點資訊商
【已證明代數恆等式／應用候選】T1509：K_c=F* K_f F、V_c=F* V_f F ⇒ Q_c=F^{-1}Q_f F^{-*}。V0=0 時混合變分僅 Q_f,ab 和四個一階端點項，無 F_ab；40 exact matrix tests。不是歷史程式實際符合該條件的證明。

## Z-1335｜完整組裝橋仍待對帳
【OPEN】T1510：V413 差量不變，尚未定位具體歷史缺項。改做相同 regulator/jet 的完整 assembled bridge，BV/Laurent/forest/physical EH two-loop/all-loop OPEN。歷史總帳不改，首創性未確認。

## Z-1336｜Gaussian 弱橋單／雙導數統一約化（V4.17）
【已證明解析恆等式／應用候選】T1511：以條件 Gaussian IBP 將左右線單、雙弱導數寫成 s,r,q 與 W 的一、二階微分，288 exact polynomial tests。保留標記散度及端點條件，不等於新物理係數。

## Z-1337｜EM 傳播橋未分部積分端點驗證
【指定探針驗證】T1512：24 line phase/world × slice × orientation records，V,X,Y,XY 96/96，alternate time values 24/24。未含完整外端 Lie 與 right frame connection。

## Z-1338｜ES explicit 雙弱導數橋驗證
【指定探針驗證】T1513：24 records，96/96，alternate time 24/24。初測 Gaussian 層級不一致已修正，非歷史缺項。9-point polynomial exact stencil。

## Z-1339｜完整外端組裝及圈殘數仍待對帳
【OPEN】T1514：V413 差量不變；不重跑 isolated line phase/world。完整 Lie/FP、右標架、共同座標 bridge 及 BV/Laurent/forest/physical EH two-loop/all-loop OPEN。歷史總帳不改，首創性未確認。

## Z-1340｜完整 Lie 端點的對偶矩陣配對（V4.18）
【已證明代數恆等式／應用候選】T1515：<A,P(Hh+hH^T)>=<H^T P(A)+P(A)H,h>；保留 full-D trace，ES explicit 只外部 derivative slots；96/96 實際 phase/world 橋與完整端點收縮，62 nonzero。

## Z-1341｜直接座標 Duhamel 熱核
【已證明解析恆等式／應用候選】T1516：在 linear RF RNC jet，trace/div/lap h=0，W=−∫d^T h(μ)d dr/(4s)，Θ=∫d^i Γ_i(μ)dr；原始座標 Christoffel + Gaussian IBP，無須先輸入標架相位。Affine potential 平均 s(E(X)+E(Y))/2。

## Z-1342｜線性 RF 座標與標架粗熱核等價
【解析證明及有限精確驗證】T1517：Θ=P−h(X)/2+h(Y)/2，W historical world formula；68 basis probes、2244/2244 scalar/vector/induced tensor entries；初測浮點除法修正。非完整圈積分。

## Z-1343｜完整共同座標雙背景橋
【OPEN】T1518：V413 差量不變；優先直接構造共同 GVG 二背景組裝與 regulated residue，不重跑 isolated phase/world。BV/Laurent/forest/physical EH two-loop/all-loop OPEN。學術首創性未確認。


## Z-1344｜共同 Schwinger／角積分維數轉換（V4.19）
【解析證明／應用候選】T1519：R_m(N)=∏_{j=2}^{m+1}(1+N/(2j))；每階 N0=0 時一階相等，二階差量 (H_{m+1}−1)a_m/2。共同 Γ(−N/2) 因子另計，非物理全規約。

## Z-1345｜完整 first-N 規約對帳
【指定圖精確驗證】T1520：23 double×9 words、1449 block words、207 ES split；42 distinct actual lower +92零；三完整 RF 係數及 V413 歷史差量不變。

## Z-1346｜單背景二階維數多項式
【已計算／指定規約】T1521：42 distinct actual lower 七分帳 N²，D13 留出1512/1512；角積分分母 log derivative197/120。不能沿用 first-N Ward 權重求 RF N²。

## Z-1347｜雙背景二階旁觀方向引擎
【解析公式及精確實算】T1522：Q''_SS=2Q_uv，P''_sing=−8e_Se_S^T−uu^T，二階 Wick 及 logden29/40；23實算總方向/207 words/828 orders，54獨立有理數 jet。

## Z-1348｜高階資訊商及路由反例
【解析證明／應用候選】T1523：23×5 order slopes rank5，轉換斜率截斷 rank=min(r,5)；Cotton174/181 first-N zero 但 N² 差量不同。B_i=N k_i/(k²)^2 的散度=N²/(k²)^2，first-N 路由保護不能自動延拓。

## Z-1349｜完整 N² RF 與 Laurent/forest 邊界
【OPEN】T1524：雙背景 N² 七分帳及 N² RF Ward 尚未測量；優先證明共同 regulated Ward 或改用直接特徵計畫，確認 physical normalization，再完成 Laurent/forest。歷史缺項、BV、physical EH two-loop/all-loop OPEN；首創性未確認。

## Z-1350｜有限路由平移的二階通量修正
【解析證明／應用候選】T1525：同 T1475 off-diagonal primitive，E_N=−NΣ_j⟨(n·Q)(Q·∂)^(j−1)f_{−4+j}⟩/j!；[N²]E=−[N]J。15 symbolic controls；實際 primitive 未逐一重積分，首創性待查。

## Z-1351｜實際二階 Ward 障礙
【指定圖精確反例】T1526：36 個充分零 Lie gauge directions N1=0，33 兩規約 N² 非零；54 raw rational Taylor checks；不是物理 BV 失效證明。

## Z-1352｜輔助質量代數不保持反例
【解析證明】T1527：相等 massless k²/(k²)^3 與1/(k²)^2 的 denominator-only mass completion 差量 −μ²/(k²+μ²)^3，stripped N/4；乘 evanescent N 為 N²/4。共同 auxiliary mass 不自動恢復 Ward。

## Z-1353｜原始單背景直接 N² 目標
【指定圖精確實算】T1528：七個單背景 targets 不含 gauge-double Ward；3新實算/108留出，52舊實算條目/137代數零條目。拒絕更大新 double plan，16相同輸入重用。

## Z-1354｜三個完整 RF N² 直接來源
【指定規約完成】T1529：358 unique double (335新+23舊),3222 words/12888 orders；120005 compressed feature comparisons，三個 N1=(1/3,−4/9,7/18)；angle N²=(11/12,−175/432,−127/432)，Schwinger N²=(23/90,−7/72,−79/1080)。不使用 Ward 約化，不含共同徑向因子或 N-dependent physical normalization。

## Z-1355｜單極點 Laurent 有限項與二階可識別資料
【解析公式／應用候選】T1530：simple pole×source finite = Z0/(4π)^2 {c_−1[−2u2−(γ+L+2z1)u1]−2c0u1}；extra pole order p 需 source N^(p+1)（指定其他 valuation）。使用實測 N2，不是實際 forest 已閉合。

## Z-1356｜物理 BV/forest 與完整規約邊界
【OPEN】T1531：三目標 fixed-routing total N2 CLOSED；N2 seven-block、完整物理 normalization、regulator-covariant Ward、其他 BV 來源、實際 Laurent/forest、歷史具體缺項、physical EH two-loop/all-loop OPEN。原始 receipts 保留，不重跑 358 方向。學術首創性未確認。

## Z-1357｜協變輔助質量缺失背景變分
【解析證明／應用候選】T1532：K_m=K+m²W_gP_g、M_m=M+m²g（FP covector output）；C'_h 密度配對閉式，二背景僅單質量標記與 GB 單標記相乘。背景自然性不等於量子 BRST，首創性未查。

## Z-1358｜單質量標記的高階維數資訊
【解析證明】T1533：R_mass=−(N/2)(2+N/2)_j/(j+2)!，A_j(0)=0 時 [N²]R_mass A_j=−[N]A_j/[2(j+2)]。一階資訊不能直接丟棄質量標記。

## Z-1359｜實際 Ward 二階反例的修復
【指定圖精確實算】T1534：36 零Lie、33 非零差量全部精確抵消，3 零保持；14230 independent density matrix slots、36 raw N jets。不是全量子 BV 證明。

## Z-1360｜完整 RF 二階協變質量目標
【指定規約完成】T1535：358 distinct mass corrections/2148 words/8592 orders；三 N²=(1/3,−29/72,−1/8)，直接與恢復背景 Ward 約化全部相符；N1 不變，歷史 first-N 差量未修復。

## Z-1361｜共同作用量與徑向配準不重複乘 −2
【解析證明／指定規約】T1536：S_EH=−2a_D E，positive GB，unit metric antifield，ghost scalar normalization cancellation；∂λΓsource=+a_D^−2 contracted GVG。V420 diagnostic U 與 actual raw B=−U/2；Γ(−N/2)B 的 leading finite=U1，不能再將 diagnostic −2 當作額外物理倍率。完整其他源規約仍需匹配。

## Z-1362｜已知 GB 單反項 Laurent 卷積
【指定規約解析＋文獻引用】T1537：c0=53/90 (Bern et al. 2017 eq.2, T1133 RF heat coefficient)，positive isolated insertion pole=c0u1，finite=−2c0u2−c0 L u1+c_f u1；具體三來源見表。c_f=0 或 chosen heat lift5/72；auxiliary L 非 physical RG。未計算全森林或 R³ benchmark。

## Z-1363｜交接邊界
【OPEN】T1538：完成指定圖 N² background Ward 及孤立 GB product；metric/ghost companion、regulator quantum BRST breaking、完整反項及 forest、歷史 first-N 缺項、on-shell EH two-loop、all-loop OPEN。學術首創性待查。保留原始 V420 資料，禁止無差異時重跑已閉合方向。


## Z-1364｜鬼場雙背景二階及協變質量
【指定圖精確實算】T1539：FP endpoint 33 genuine+9 gauge，462 ordinary words/252 mass words；363 prior N1 對帳。8非零缺陷全抵消、1原零保持。背景自然性，非 quantum BV。

## Z-1365｜分離單背景圈階數後的維數展開
【解析證明＋指定圖實算】T1540：A(D)R1+B(D)R2，同一 denominator 16(D−2)^2D(D+2)，N2 subtract 17/12 N1 then radial correction；116 distinct lower/60 actual/56 Rlin-zero、120 holdouts、9 alternate routing、90 raw dimension comparisons。

## Z-1366｜三個 FP 二階 RF 診斷
【指定規約完成】T1541：G23,G13,G15 的 N1=(23/36,23/54,−5/9)，N2=(−5/144,−61/432,1/8)。背景自然性約化，未驗證全 FP 基底或全 gauge direct plan。孤立 Laurent product conditional on V421 normalization。

## Z-1367｜三來源模型的二階資訊缺口
【代數證明】T1542：F_g partial prediction 與 measured 差 (−29/144,−1/16,1/36)。不等於 BV 殘差；其他9外部方向及內部跡、F1U1 必須保留，不反填 physical u2。

## Z-1368｜固定背景質量的量子 BRST 破缺
【解析證明／標準擴充方法應用候選】T1543：sR=m²[a<h,C L_c(g+h)>+b(<B,gc>−<bar c,g sc>)] 非零；緊支撐平坦測試。引入 odd ρ, sρ=m², S_{m,ρ}=S+m²R0−ρsR0，classical extended master exact。Quantum identity requires anomaly-free prescription, insertion m²∂ρ L 未實算。固定背景 quantum h 不同於 background mark。

## Z-1369｜交接邊界
【OPEN】T1544：完整12來源 N2/內部跡、metric companion、ρ breaking loop、完整 offshell CT/forest、歷史 first-N 缺項、on-shell EH two-loop/all-loop。原創性未確認，不重複已閉合的三鬼場與三反場診斷。

## Z-1370｜RF 完整低階 FP 投影的十四欄響應
【指定基底代數證明／精確檢查】T1545：完整12外部+2內部總跡映射，三階 sym coefficient arrays 與 ordered jet product rule；14個歷史鬼場輸出重現。17586 ordered、90 symbol、336 holdout checks。矩陣在 v423_full_fp_map.json。適用指定 RF basis，非 offshell 全 BV。

## Z-1371｜五個高導數反場來源的二階維數資料
【指定圖直接實算】T1546：N2=(5/24,0,−1/6,5/24,−1/6)。8完成原始探針/10，兩未完成因超時；兩獨立全D收據含樣本及多項式。初始批次主路徑逐維數資料未落盤，保留完成值日誌；逐組 checkpoint 修正。不能宣稱全10完成。

## Z-1372｜三個二階 FP 鑑別的精確相容
【指定模型閉合】T1547：高階五欄獨立實算給 (−29/144,−1/16,1/36)，加 V421 三低階來源與 V422 直接FP全部一致，無殘差反填。8/12外部 N2 已直接計算，非全 BV。

## Z-1373｜外部 FP 的剩餘資訊商與最小觀測
【解析證明／原創應用候選】T1548：剩餘6欄rank4，q=(s1,s2+tauA/4,w1+tauB/2,w2)，外部純量與內跡的固有核源自 F(fg_E)=−grad f。四鬼場殘差 d 的逆為 (2d1,2d2,2(d1−d2+d3),2(d2+d4))，另加兩直接跡即可識別。此為指定模型，首創性未確認。

## Z-1374｜交接與未解
【OPEN】T1549：補四外部、兩內跡，metric companion、rho 插入、完整 BV/forest、歷史 first-N 缺項及 massless EH two-loop/all-loop。勿重跑三已閉合 FP 診斷或五高階係數，除非需獨立補收據或發現矛盾。


## Z-1375｜既有方向的精確特徵重用與擴充
【指定圖實算】T1550：164 double, 114 prior+50 new; grade1/3 新5實算+5代數零，合計170重用列；450 ordinary+300 mass words，39 independent raw coefficients，180 lower holdouts。初始選取錯誤不影響實際 directional receipts；保留失敗記錄。

## Z-1376｜鍵值排序與共同規約的四探針驗收
【代數證明／指定圖實算】T1551：按 (axis,sign) 排序，而非儲存順序。w=(−7/9216,5/9216,5/2304,0)，左核 λ=(−1,1,−1,1)；單、雙 raw 因子 −4、−2。三部分 null N1,N2 均0；四探針重建 s1=(−1/16,−3/16), s3/s4 完全重現 V421。初始 −473/9216、−7117/73728 作廢。55633 feature comparisons。

## Z-1377｜外部總跡的識別與二階零抵消
【解析證明＋指定圖精確重建】T1552：tr_E U1=J tr H(s1+4s2)。T=2I 兩個幾何探針 row=(1024,4096,0,0)，兩均 (−64/3,0)；15792 free quartic checks。s2=(1/96,3/64)，歷史差量1/128，原三 FP 診斷不可見；N2 trace=0 非個別項0。共享積分庫，非兩獨立 loop engines。

## Z-1378｜剩餘來源及孤立 Laurent 卷積
【條件代數】T1553：10/12 external N2; 剩 w1,w2,tauA,tauB rank3；G2_1 predicted(1/18,−133/1152)，G2_2=(23/1152+tauA1/8,79/4608+tauA2/8)，尚未獨立積分。孤立 GB MS pole/finite s1(−53/1440,53/240), s2(53/8640,−53/960)。非全森林。

## Z-1379｜交接與未解
【OPEN】T1554：w1,w2,內跡 tauA,tauB、新1/128獨立 FP 對帳、metric companion、m²∂rho 插入、完整 BV/forest、歷史具體缺項、physical EH two-loop/all-loop。原創性未確認，不重複已閉合方向。詳細完整推導與證書見 V424。


## Z-1380｜非零 ∇J 的滿秩 C∇C 新探針
【指定 RF 幾何與代數證明】T1555：C=cv(diag(1,2,−3),0)，DC=Dbase[0]，∇J=160e1；RNC g5 rank496/free64；三探針 M=[[0,160,10],[160,0,−20],[160,0,10]]。舊 w3 sparse probe 全特徵精確重現。

## Z-1381｜完整外部 C∇C 來源及留出驗證
【指定圖直接實算】T1556：23新雙標記、2新單標記、3新 Rlin-zero、60205 feature entries、72 lower holdouts；第三探針 N1/N2=(100/3,−50/3)。w1=(53/288,−37/384)，w2=(1/36,−1/192)，w3 不變。歷史差量−19/864、1/432。12/12 specified exterior coefficients，非全 BV。

## Z-1382｜常鬼場五階單標記的二階零定理
【指定 ansatz 證明／應用候選】T1557：完整 parity-even orbit feature space rank12，滿秩測量的 N1,N2 全零 ⇒ 線性 functional identically zero。g5 自由延拓不影響當前二階 C∇C 外部來源。依賴指定圖及協變 mass，首創性未確認。

## Z-1383｜兩內跡識別與十二條無跡 FP 驗收關係
【條件代數】T1558：M=[A B]，B rank2、B_A=A_s2/4、B_B=A_w1/2，左零化內跡 rank12。14 affine FP predictions，G2_2=(23/1152,79/4608)+tauA/8，G0_4=(−5/24,5/48)−tauB/2。三實算診斷重現，其餘待測。單靠 FP 無法獨立分離 s2/tauA 或 w1/tauB；需要直接跡探針。孤立 Laurent 卷積非 full forest。

## Z-1384｜交接與未解
【OPEN】T1559：兩直接內跡、獨立 FP 驗證、度規伴隨圖、m²∂rho、完整 BV/forest、歷史缺項、massless on-shell EH two-loop/all-loop。避免重跑12個已閉合外部來源；原創性未確認。證書與復現步驟見 V425。


## Z-1385｜內部跡純量 pairing 資訊商
【指定基底方法候選／解析證明】T1560：scalar feature pairings 取 exterior test slots 自成對之子集後去對，保留 orbit multiplicity，獨立 derivative-slot reconstruction。不能把外部積分值沿用內跡。A/ B 的 trace targets 40 double+4 actual lower+4 curvature-zero，588 quartic free-jet checks。

## Z-1386｜兩個內部總跡的直接實算與常鬼場零定理
【指定圖直接實算／零定理】T1561：τA=(5/12,−19/48)，τB=(0,7/24)。600 words，2242 features，1008 polynomial checks，90 full-D raw word comparisons，78 Taylor coefficients。A 第二幾何探針精確重建。B j0 scalar feature matrix rank3，N1/N2 全零，故指定內跡常鬼場單標記五階 functional 為 O(N³)。

## Z-1387｜一階反場歷史差量的完全資訊核抵消
【代數證明／直接數值支持】T1562：ΔτA=−1/32，ΔτB=1/24；Δs2=1/128，Δ(s2+τA/4)=0。Δ(w1+τB/2)=−1/864。十四個 RF source through N² 全取得，但非全 off-shell BV。

## Z-1388｜完整十四維 FP 預測及內跡 Laurent
【條件代數】T1563：rank M=11，kernel dim3。14 FP predictions 中3項已獨立實算、11項待測。τA isolated MS pole/constant/log=(53/216,1007/2160,−53/216)，τB=(0,−371/1080,0)，非全 forest。

## Z-1389｜交接與未解
【OPEN】T1564：11個獨立 FP directions（優先 G0_1、G2_2、G0_4）、metric companion、m²∂rho、full BV、forest、歷史 missing term、massless EH two-loop/all-loop。不要重跑14個已閉合 source；新方法學術首創性未確認。


## Z-1390｜G2 四探針的精確可識別資訊商
【指定 RF 幾何與代數證明】T1565：四曲率／ghost p 探針響應 rank4，舊 G2_3 全特徵重現；2個新 probe 的2604自由延拓分量皆零，618 full/322 orbit features，2628 Ward 特徵比對。精確矩陣證書，不使用 FP 預測選取積分。

## Z-1391｜完整 G2 指定 FP 一、二階相容性
【指定圖獨立 FP 積分重建】T1566：46新 double、0新 lower；506 ordinary/276 mass，90 raw dimension checks。G2_1=(1/18,−133/1152)，G2_2=(83/1152,−149/4608)，G2_3=(23/36,−5/144)，G2_4=(7/72,−79/288)。新三投影與反場預測相符；G2_4 為先前 FP 資料的新重建；依賴背景 Ward，不是完整 BV。累積6/14 FP。

## Z-1392｜G0 三背景必要組裝檢查與第六階資訊障礙
【結構證明／指定圖未積分控制】T1567：grade6 包含(g2,g2,g2,ξ0)，不能沿用五階 source zero theorem 刪除。91 outer/109 expanded ordinary words，123單質量/36雙質量 variants 為組裝計數；576 exact matrix entries；D4 91 words 全零、D5 41 nonzero，與獨立 block inverse 總向量一致。尚未完成 cubic UV 或任何 G0 coefficient；首創性未確認。

## Z-1393｜交接與未解
【OPEN】T1568：四個剩餘 G1、四個 G0、cubic UV/RF sixth jet、metric companions、m²∂ρ、full BV、forest、歷史缺項、massless EH two-loop/all-loop。不可重跑已閉合14 source 或6 FP directions，除非新矛盾。詳 V427。

## Z-1394｜G1 六探針的精確資訊商
【指定幾何與代數證明】T1569：兩組曲率梯度、6探針滿秩，舊個別特徵及 G1_3/5 projector 全重現。6528 free-jet zero components；不得以反場預測值選取 FP 積分。

## Z-1395｜G1 精確特徵與重用積分計畫
【指定圖方法候選／精確證書】T1570：42不同新 double、2新 lower，940 weighted double rows、291 lower rows；413600+8856 exact feature entries、3504 Ward feature controls、90原始維數控制及28 polynomial checks。Ward 假設沿用 V421/V422，非所有規範方向實算。

## Z-1396｜完整 G1 及 G2 的獨立 FP 對帳
【指定圖數值閉合】T1571：G1_1=(275/1728,419/3456)，G1_2=(−19/1728,35/3456)，G1_4=(−37/288,55/192)，G1_6=(−7/144,1/64)，後者重用 FP 收據。累積10/14 independent FP diagnostics，非全 BV。

## Z-1397｜三背景協變質量二階矩陣及完整未積分組裝
【解析變分／有限維數精確控制】T1572：二階 density mass jet 的 Leibniz closed form，975 matrix entries。D4/D5 各109 ordinary+123 single mass+36 double mass variants，與獨立 combined block inverse 吻合。D5 三個 mass-count sector 均非零；不是 cubic UV integral，不得提前刪除雙質量項。

## Z-1398｜交接與未解
【OPEN】T1573：cubic UV engine、RF sixth jet、四個 G0、metric companions、m²∂ρ、complete BV/forest、historical missing term、massless EH two-loop/all-loop；14 source、10 FP 已閉合方向勿重跑，除非新矛盾。首創性未確認。


## Z-1399｜六階 RNC Ricci-flat 延拓與自由核零定理
【解析證明／精確驗證】T1574：Γ^[5]=γ6−g2γ4−g3γ3+(g2²−g4)γ2；六階線性方程 rank750、90 free。齊次徑向 gauge h 滿足 linear Ricci=0 時，2Ric(x,x)=−n(n+1)tr h ⇒ tr=div=Δh=0；指定 single_0 七類 pairing 的 homogeneous ambiguity 消失。4組×90 free 驗證。B4=−g4/2+3g2²/8，H 由同 metric Riemann jet 直接構造。

## Z-1400｜三背景必要投影資訊約化
【指定幾何與精確代數】T1575：G0四探針滿秩，八類 geometric targets；triple_222 4096 pairings→734 exchange orbits；G0_1 79非零欄，G0_2/3/4 全零。10192 checks；不是任意三背景圖本身為零。

## Z-1401｜G0 三方向無 Ward 直接積分及單背景零定理
【指定圖數值閉合】T1576：110新 double、3新 lower；1210 ordinary+660 mass、27076 feature checks、90 independent raw controls。single_0 rank7，4 curvature-zero+3 measured-zero，N1,N2全零。G0_2=(7/72,−1/72)、G0_3=(11/72,−17/288)、G0_4=(−5/24,−1/24)，事後與預測吻合，13/14 FP；非完整 BV。

## Z-1402｜多重輔助質量徑向 Gamma 因子
【解析積分約化／固定維數控制】T1577：C_mr=R_m(N)(−N/2)_r/(m+2)_r；r≥1 時 rising factorial 只是一階 N 零點，故 r=2 可進入 N²。36 double mass variants 在 D5/7 各12非零；180 fixed-D receipts、9 shifted controls、7710 raw components。非完整三背景 UV 或 G0_1 Taylor。G0_1 的220個支援列全734欄重建，未實算完整圈積分，非最小性證明。

## Z-1403｜交接與未解
【OPEN】T1578：只剩 G0_1 獨立 FP（預測 −18,13/4），cubic ordinary/single/double mass N1/N2 engine 與其餘 G0_1 lower/double；其他13 FP/14 source 勿重跑。metric companions、BRST insertion、BV/forest、歷史缺項、massless EH two-loop/all-loop OPEN。首創性未確認。


## Z-1404｜G0_1 lower 的條件式完整資訊商
【精確代數／條件數值重建】T1579：114 prior+339 Ward+35 algebraic zero，119594 features、1168 Ward checks；raw lower=(676/27,−1135/216)。295 direct plan 未實算；新 genuine lower/double=0。Triple target (−433/27,98/27) 只由舊預測作驗收，不是測量。

## Z-1405｜齊次 Gaussian 多維除差
【解析證明／原創候選】T1580：對 |a|=m，tensor divided difference at squares 0²…a_i² 提取 [y^a]Q；weights W_b=Σ_{a≥b} μ_a/∏d(a_i,b_i)。m0..7 792 even monomial checks。避免 dense rational inverse；未主張首創。

## Z-1406｜三背景完整協變調節器分子與 UV 積分器
【指定圖解析組裝／有限精確控制】T1581：109+123+36 variants；9 cubic GB phases，4356 raw phase/4900 endpoint comparisons。V=7 初始 k input/output error 修正並獨立重算，其他1335 slots unchanged。

## Z-1407｜完整三背景稀疏控制
【指定方向數值實算】T1582：3592角矩 nodes，268 variants，1340 N0 zero；raw ordinary=(7/48,−8387/80640)、single mass=(0,−61/2240)、double mass=(0,83/80640)，sum=(7/48,−25/192)。30 old-angle alternative comparisons，shared numerator。非 G0_1 target。

## Z-1408｜交接與未解
【OPEN】T1583：G0_1 lower 已閉合（Ward scope），triple formal 0/220。下一步 exact sparse symmetry/gauge reduction 或真正 direct target積分。十四 source、13 FP 勿重跑。metric companion、quantum BRST insertion、full BV/forest、historical missing、physical EH two-loop/all-loop OPEN；學術首創性未確認。

## Z-1409｜三背景精確線性資訊商
【精確代數】T1584：220×734 original rows→160 support，modular pivot rank177，QQ equality 全欄；非最小性。

## Z-1410｜三階背景 Ward 降階
【解析條件定理／原創候選】T1585：T3[L_vg,h,k]c = L_vT2[h,k]c−T2[L_vh,k]c−T2[h,L_vk]c−T2[h,k]L_vc；u³w²z² 下輸出項零，其餘由 B24 與 B22,2 特徵係數提取。每方案1464獨立 feature checks，指定背景自然性及協變調節器，非 quantum BV。

## Z-1411｜13真正支援及完整低階
【精確代數／條件數值】T1586：3300 gauge+220 direct candidate，310 selected=297 gauge+13 genuine；227540 scalar features。96 prior double+336 gauge，28 prior single+34 zero，115598 lower feature comparisons。9 genuine lower computed in 18 plan, expanded no additional；gauge raw=(31/4,170231/1872), combined lower=(3541/108,481183/5616)。浮點LP失敗修復為 exact modular/QQ。

## Z-1412｜輸入穩定群角矩約化
【解析證明／原創候選】T1587：signed coordinate stabilizers preserving external slots up to net + sign, spectator reflection, exact orbit weight sum；3592→868 或2360，full vs orbit row164 all268/1340 agree. 首創未確認。

## Z-1413｜正式 cubic 五方向及實際 Ward control
【指定圖數值實算】T1588：164,165,166,167,168 actual N1/N2；每268 words、1340 zero N0 slots。Nonzero gauge control cubic=(17/48,−1/24) agrees independent double; finite control, not whole BV.

## Z-1414｜交接
【OPEN】T1589：5/13 formal direct measured, known raw=(−9505/2457,−42097/1404); missing 169,170,171,172,174,176,177,178。G01=(19010/2457−2m1,42097/702−2m2), missing weighted M unknown; comparison target only (31618/2457,79631/2808)。其餘13 FP/14 source 勿重跑。metric, ρ, BV/forest, historical missing, physical EH two-loop/all-loop OPEN。

## Z-1415｜相同標記圖項交換資訊商
【解析對稱／精確控制】T1590：h1=h2,q1=q2，同時交換 masks, ordered chain, flags, equal external degrees2。268→142 orbit reps；6 full receipt controls 88440 chunk slots each3 integer moments. 非最小性或首創性證明。

## Z-1416｜八個正式 cubic 方向
【指定圖實算】T1591：169,170,171,172,174,176,177,178；8×268 variants reconstructed,10720 slots N0=0；1766 actual representative entries+378 via exact relabeling. 13/13 cumulative, integer chunk aggregation all17420 slots. 完整數值見 V432 audit。

## Z-1417｜指定 RF FP 全閉合
【條件數值對帳】T1592：lower raw=(3541/108,481183/5616), cubic=(−2569/108,−490309/5616), total=(9,−13/8), G01=(−18,13/4). 14 FP/14 source measured,28 coefficient residuals zero. Map rank11, kernel3; not full quantum BV. Historical ΔG01=−137/12.

## Z-1418｜度規質量插入保留規則
【解析組裝／下一步候選】T1593：background-only C_g derivative if mask excludes quantum mark. 201 archived split BG receipts same23 reversal words; formal variants 23+40+20+3=86. (−N/2)_r=−(r−1)!N/2+O(N²) implies potentially O(N²) triple-mass with O(N) numerator; not proof nonzero. Metric UV OPEN。

## Z-1419｜交接
【OPEN】T1594：14 sources/14 FP fixed RF N,N² closed; no rerun. Next metric covariant mass and N², rho insertion, full quantum BV, forest, physical EH two-loop, historical exact missing and all-loop OPEN. Academic priority unverified.


## Z-1420｜度規完整維數二階資訊商
【解析／指定規約】T1595：spectator s=N−1，sector multiplicity 1,s,s(s+1)/2−1；W及raw scale合成[32(D−2)]^L。m=L+M−2−r，Γ(r−N/2)/Γ(−N/2)=(−N/2)_r；r0:N²=b−La/2，r≥1:N²=−(r−1)!a/2，需N0逐項為零。Gaussian union 1827 nodes。學術首創性未確認。

## Z-1421｜三重質量非零反例
【指定圖實算】T1596：1:28 r3=121/5040，三個變體−1/1008、5/336、17/1680，unshifted vs shifted Feynman simplex逐項相符。九個BG中八個r3非零，不能按質量數量提前刪除。

## Z-1422｜九個度規背景二階目標
【指定圖實算】T1597：9×86 variants，27舊N1分組吻合；344 full-D trace controls（190非零），12 full-D phase checks（9非零）。N²詳V433 audit，非全物理規範化。

## Z-1423｜度規協變 split-Ward 降階
【解析條件／指定圖實算】T1598：F[g,b]同時微分同胚下共軛trace不變；依固定線性分裂 F_g=−F_b−lower，背景質量頂點不含quantum mark；23實際lower、13輸入代數零，9/213完整目標。全局量子BRST不等於背景Ward。

## Z-1424｜直接四標記驗收
【獨立圖組裝／條件數值】T1599：0:62=(−5203/120,−3091/80)，1:28=(7/5,197/120)，直接F_g與split重組N,N²精確相符。1337圖項，6477 N0 time slots。其餘七組使用split，不宣稱直接四標記積分。

## Z-1425｜交接
【OPEN】T1600：9/213 V398目標，9/201 BG receipts升級；204 V398及其他度規群未完成。下一輪重用低階特徵、優先完成完整度規投影，rho插入、BV、forest、historical missing、physical EH two-loop/all-loop OPEN。14 source/14 FP 不重跑。原創性未確認。


## Z-1426｜度規低階 N² 收縮資訊商
【解析條件／精確代數】T1601：O(4) parity-even contraction features complete at each dimension order; 852 terms,379 input+2 invariant zeros,471 nonzero; rank71+51,23 measured basis,99 single target additional. Exact full-column certification.

## Z-1427｜同一圈積分的多槽資訊商
【解析／原創候選】T1602：T=CA implies all dimension jets reconstructed from the same feature relation; retain multiple phase Taylor slots; 134 selected slots reconstruct122 target basis with61 actual additional jobs, no minimality claim. Measured 61/61; 852/852 lower terms. Historical N1 is check only.

## Z-1428｜度規二階新實算
【指定圖實算／條件】T1603：20 complete new mixed targets, 29/213 cumulative; 4695 graph-slot records, 22535 zero time slots. Exact results and receipts V434 audit. No full quantum BV.

## Z-1429｜加權低階與交接
【條件結果／OPEN】T1604：For the 213 new V390 directions ONLY, the two fixed weighted lower sums (N,N²) are [['-84962384802338928346691560856286989748584305430358437162383359764293/599762628713928527717570939569591694717309818031375036510463254400', '-5046634667944798844874597110492051652188480476385419232169510400756691/52997206828176229903770813932876647933202285738772412317106389388800'], ['-489367/25920', '-15805153/518400']]. Two independent sums (all targets and multi-slot weights) agree exactly. These exclude the old 266 first-N basis and reused terms. Remaining mixed targets 184; remaining other metric groups and old first-N basis N², rho, BV, forest, physical EH two-loop, historical missing, all-loop OPEN. Originality unconfirmed.


## Z-1430｜完整度規方向符號排列篩查
【精確代數／排除】T1605：213 個完整目標的保守 signed-permutation/scale test gives no whole-job reuse. No independence claim beyond tested symmetries.

## Z-1431｜角矩對稱軌道權重合併
【解析／方法】T1606：群不變被積函數的離散權重合併。336168→179852 nodes on 184 planned jobs; 3 exact full-node controls. Standard orbit-sum principle, originality not claimed.

## Z-1432｜度規二階實算新增
【指定圖實算／條件】T1607：17 new targets, total 46/213; 1462 variants, 7106 zero N0 slots. Split-Ward assembly with V434 lower coefficients. Not full BV.

## Z-1433｜剩餘通道交接
【OPEN】T1608：167 remaining targets, other metric groups/old basis N², rho, BV, forest, EH two-loop, historical missing, all-loop OPEN.


## Z-1434｜協變特徵獨立支援復核
【精確代數／歷史證書復核】T1609：1753特徵、266舊基底與213新支援；有限域秩479，選定行有理數獨立。不可用同一特徵的線性重用代替新測；未排除額外物理約束。

## Z-1435｜度規背景二階批次實算
【指定圖實算／條件】T1610：10新完整目標，累積56/213。860圖、4180零階槽、30歷史分組檢查；沿用 V434 low 與 V435 orbit 規約，不是完整 BV。

## Z-1436｜未解通道交接
【OPEN】T1611：157個指定背景目標，其他度規組及舊基底、rho/BV/forest/EH兩圈、全圈仍 OPEN。


## Z-1437｜十個度規二階背景方向
【指定圖實算／條件】T1612：10個新背景及完整 Fg，66/213。860圖、4180零階槽、30歷史分組核對。沿用 V434 low 與 V435 orbit，不是完整 BV。

## Z-1438｜固定投影支援分離
【精確代數／原證書重整】T1613：213方向恰分83、130兩個不相交支援，已測28、38，未測55、92。保留未知背景的線性形式，低階總和全已知。舊基底與重用項 N² 未補完。

## Z-1439｜交接
【OPEN】T1614：剩147指定背景，其他度規組及舊基底、rho/BV/forest/EH兩圈、全圈仍 OPEN。


## Z-1440｜精確角矩分段及收據重組
【已證明／一般有限加總】T1615：按不相交完整節點區段保存三階整數矩，合計後施加共同徑向與維數正規化。拒收缺段或重疊。控制1:28逐圖相符。不是新物理恆等式。

## Z-1441｜九個第一投影度規二階方向
【指定圖實算／條件】T1616：九新背景及完整Fg，75/213，774圖、3762零階槽、18歷史分組比對、9完整歷史N1比對。沿用既有Ward。

## Z-1442｜交接
【OPEN】T1617：第一投影37/83、第二38/130，未測46與92。舊基底與其他度規組 N²、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1443｜共用頂點及逐段原子收據
【已證明／有限加總】T1618：共用預計算，逐段保存整數矩；控制1:28的678原始槽及86圖、418階數槽相符。不主張物理首創性。

## Z-1444｜第一投影新增12個二階方向
【指定圖實算／條件】T1619：87/213，1032圖、5016零階槽、36歷史分組與12完整歷史N1比對。沿用既有 Ward。

## Z-1445｜交接
【OPEN】T1620：第一投影49/83、第二38/130。未完成區段[]不計入結果。舊基底與其他度規組 N²、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1446｜分段續算與覆蓋審核
【已證明／既有有限加總應用】T1621：52區段完整覆蓋；不完整合併拒收。非新物理恆等式。

## Z-1447｜八個第一投影度規二階方向
【指定圖實算／條件】T1622：95/213，688圖、3344零階槽、10032原始矩重組、24歷史分組及8完整N1相符。沿用既有Ward，未新增獨立四標記控制。

## Z-1448｜交接
【OPEN】T1623：第一投影57/83、第二38/130，剩26、92；其他度規組及舊基底N²、rho/BV/forest/EH兩圈、全圈仍OPEN。


## Z-1449｜分段整數積分續接
【既有方法應用／已驗證】T1624：56區段、8個1239節點方向完整覆蓋。未主張新物理恆等式。

## Z-1450｜八個第一投影二階實算
【指定圖實算／條件】T1625：688圖、3344零階槽、10032原始矩重組、24歷史背景分組及8完整N1相符。沿用既有Ward。

## Z-1451｜固定投影交接
【OPEN】T1626：103/213；第一65/83，第二38/130，剩18、92。舊基底、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1452｜分段整數積分續接
【既有方法應用／已驗證】T1627：56區段、8個1239節點方向完整覆蓋。未主張新物理恆等式。

## Z-1453｜八個第一投影二階實算
【指定圖實算／條件】T1628：688圖、3344零階槽、10032原始矩重組、24歷史背景分組及8完整N1相符。沿用既有Ward。

## Z-1454｜固定投影交接
【OPEN】T1629：111/213；第一73/83，第二38/130，剩10、92。舊基底、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1455｜第一投影最後十個新增方向
【指定圖實算／條件】T1630：70區段、860圖項、4180零階槽、12540原始矩重組，所有歷史N1相符。沿用既有Ward。

## Z-1456｜第一投影新增支援加權閉合
【精確代數／指定圖實算】T1631：83/83新增方向，A_new N=1322835835071371998981133446894894191698507235215809327726734136299671/9716154585165642149024649221027385454420419052108275591469504721280，N²=9031562346299237182281319604597360131001794533355639379200615602847097/194323091703312842980492984420547709088408381042165511829390094425600。按圖、質量插入數、傳播線及逐方向重組一致。非完整物理反項。

## Z-1457｜舊支援定位及交接
【精確稽核／OPEN】T1632：舊基底非零支援55+10互斥，65原始job核對，六個N1加重用線數重現；舊及另行重用N²仍OPEN。新121/213，第一83/83第二38/130。BV/forest/EH兩圈/全圈OPEN。


## Z-1458｜舊基底與重用權重合併資訊商
【精確代數／既有證書應用】T1633：raw w+u f，55/10基底加97/131重用，合併101/132，1753欄舊特徵證書壓縮101/122。N1精確重現。非最小性。

## Z-1459｜舊 Fg 直接協變質量圖
【解析組裝／指定規約】T1634：h,eta quantum、B,C背景；44/35/7/0 mass variants，共86，依V433 direct規約。

## Z-1460｜舊基底二階實算及精確加權
【指定圖實算／條件】T1635：12完整舊方向；1032圖、5112零階槽、15336原始矩核對。第一 fixed mixed projection N1=303/10，N2已知常數16908976815218797122096056183156175296393355660811137289132579482113417/194323091703312842980492984420547709088408381042165511829390094425600，未測保留。

## Z-1461｜交接
【OPEN】T1636：第一新83/83、合併舊12/101；第二新38/130、合併舊0/122。其他度規、rho/BV/forest/EH兩圈、全圈未證明。


## Z-1462｜舊 Fg 四標記二階實算續接
【指定圖實算／條件】T1637：12新方向，1032圖、5112零階槽、15336原始矩重組。原作用量及 Gaussian 規約不變。

## Z-1463｜第一投影已測二階加權更新
【精確代數／條件】T1638：已知常數8535518569147092810295944990614650881023361043047556174317521396899937/194323091703312842980492984420547709088408381042165511829390094425600，未測77個舊方向保留未知數。N1=303/10僅限指定混合投影。

## Z-1464｜交接
【OPEN】T1639：第一新83/83、舊24/101；第二新38/130、舊0/122。其他度規、rho/BV/forest/EH兩圈與全圈未證明。


## Z-1465｜舊 Fg 四標記二階實算續接
【指定圖實算／條件】T1640：12新方向，1032圖、5112零階槽、15336原始矩重組。原作用量及 Gaussian 規約不變。

## Z-1466｜第一投影已測二階加權更新
【精確代數／條件】T1641：已知常數618645279789206159474410513244437308202799041925149290142769393691739/582969275109938528941478953261643127265225143126496535488170283276800，未測65個舊方向保留未知數。N1=303/10僅限指定混合投影。

## Z-1467｜交接
【OPEN】T1642：第一新83/83、舊36/101；第二新38/130、舊0/122。其他度規、rho/BV/forest/EH兩圈與全圈未證明。


## Z-1468｜舊 Fg 四標記二階實算續接
【指定圖實算／條件】T1643：12新方向，1032圖、5112零階槽、15336原始矩重組。原作用量及 Gaussian 規約不變。

## Z-1469｜第一投影已測二階加權更新
【精確代數／條件】T1644：已知常數3204098952023314958125516374939093569335840497560801292297869898460009/83281325015705504134496993323091875323603591875213790784024326182400，未測53個舊方向保留未知數。N1=303/10僅限指定混合投影。

## Z-1470｜交接
【OPEN】T1645：第一新83/83、舊48/101；第二新38/130、舊0/122。其他度規、rho/BV/forest/EH兩圈與全圈未證明。


## Z-1471｜舊 Fg 四標記二階實算續接
【指定圖實算／條件】T1646：16新方向，1376圖、6816零階槽、20448原始矩重組。原作用量及 Gaussian 規約不變。

## Z-1472｜第一投影已測二階加權更新
【精確代數／條件】T1647：已知常數41494336271040695845406741471058175754633898418131679580022092302877/1281251154087776986684569128047567312670824490387904473600374248960，未測37個舊方向保留未知數。N1=303/10僅限指定混合投影。

## Z-1473｜交接
【OPEN】T1648：第一新83/83、舊64/101；第二新38/130、舊0/122。其他度規、rho/BV/forest/EH兩圈與全圈未證明。


## Z-1474｜舊 Fg 四標記二階實算續接
【指定圖實算／條件】T1649：16新方向，1376圖、6816零階槽、20448原始矩重組。原作用量及 Gaussian 規約不變。

## Z-1475｜第一投影已測二階加權更新
【精確代數／條件】T1650：已知常數-57892501507093459397238803148355302355437726293299311975172757227031/6406255770438884933422845640237836563354122451939522368001871244800，未測21個舊方向保留未知數。N1=303/10僅限指定混合投影。

## Z-1476｜交接
【OPEN】T1651：第一新83/83、舊80/101；第二新38/130、舊0/122。其他度規、rho/BV/forest/EH兩圈與全圈未證明。


## Z-1477｜舊 Fg 四標記二階實算續接
【指定圖實算／條件】T1652：21新方向，1806圖、8946零階槽、26838原始矩重組。原作用量及 Gaussian 規約不變。

## Z-1478｜第一投影已測二階加權更新
【精確代數／條件】T1653：已知常數25331/540，第一投影全部184個固定方向閉合；上述精確分數就是指定混合投影的完整 N2。最後一個方向0:106原始 N2=31487/20，權重1/36；加入前100個舊方向的已知常數6863/2160，得到6863/2160+31487/720=25331/540。最終 N1=303/10。N1=303/10僅限指定混合投影。完整新舊帶符號分組加總經 audit_full_projection.py 精確核對。

## Z-1479｜交接
【OPEN】T1654：第一新83/83、舊101/101；第二新38/130、舊0/122。其他度規、rho/BV/forest/EH兩圈與全圈未證明。


## Z-1480｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1655：8方向，688圖，3344零階槽，10032原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1481｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1656：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=2612971/64800，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。

## Z-1482｜交接
【OPEN】T1657：第一投影184/184；第二新46/130、舊0/122，尚餘84、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1483｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1658：12方向，1032圖，5016零階槽，15048原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1484｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1659：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=7358633/518400，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。

## Z-1485｜交接
【OPEN】T1660：第一投影184/184；第二新58/130、舊0/122，尚餘72、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1486｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1661：16方向，1376圖，6688零階槽，20064原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1487｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1662：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=20504411/1036800，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。新增增量對帳，未測權重不變。

## Z-1488｜交接
【OPEN】T1663：第一投影184/184；第二新74/130、舊0/122，尚餘56、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1489｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1664：16方向，1376圖，6688零階槽，20064原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1490｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1665：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=44632139/1036800，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。沿用增量對帳，未測權重不變。

## Z-1491｜交接
【OPEN】T1666：第一投影184/184；第二新90/130、舊0/122，尚餘40、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1492｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1667：4方向，344圖，1672零階槽，5016原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1493｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1668：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=5959343/207360，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。沿用增量對帳，未測權重不變。

## Z-1494｜交接
【OPEN】T1669：第一投影184/184；第二新94/130、舊0/122，尚餘36、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1495｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1670：12方向，1032圖，5016零階槽，15048原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1496｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1671：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=35942111/1036800，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。沿用增量對帳，未測權重不變。

## Z-1497｜交接
【OPEN】T1672：第一投影184/184；第二新106/130、舊0/122，尚餘24、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1498｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1673：12方向，1032圖，5016零階槽，15048原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1499｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1674：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=19222637/345600，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。沿用增量對帳，未測權重不變。

## Z-1500｜交接
【OPEN】T1675：第一投影184/184；第二新118/130、舊0/122，尚餘12、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。


## Z-1501｜第二投影新增背景 N² 實算
【指定圖實算／條件】T1676：12方向，1032圖，5016零階槽，15048原始矩重組，沿用 V434 低階及 split-Ward。未完成區段不納入。

## Z-1502｜第二投影精確驗收與剩餘式
【已證明／既有收據代數】T1677：完整歷史 N1=-11/216；N²=C+ΣuB+ΣvG，C=20445227/345600，全部低階已納入；未知背景及舊直接圖保留符號，兩分組重組同值。不是獨立物理驗證。沿用增量對帳，未測權重不變。

## Z-1503｜交接
【OPEN】T1678：第一投影184/184；第二新130/130、舊0/122，尚餘0、122。其餘度規組、rho/BV/forest/EH兩圈及全圈仍OPEN。舊方向節點計畫已建，99個同編號輸入均不相同，不混用。


## Z-1504｜第二投影舊直接四標記實算
【指定圖實算／條件】T1679：8個舊方向、688圖、3408零階槽；舊與新同編號不混用。沿用既有規約。

## Z-1505｜第二投影加權剩餘式
【已證明／收據代數】T1680：C=19515023/345600，完整歷史 N1=-11/216，未測舊方向114。分組與增量對帳相符，第一投影不變。非獨立物理驗證。

## Z-1506｜交接
【OPEN】T1681：第一184/184；第二新130/130、舊8/122。其餘度規組及rho/BV/forest/EH兩圈、全圈仍OPEN。


## Z-1507｜第二投影舊直接四標記實算
【指定圖實算／條件】T1682：12個舊方向、1032圖、5112零階槽；舊與新同編號不混用。沿用既有規約。

## Z-1508｜第二投影加權剩餘式
【已證明／收據代數】T1683：C=2424799/64800，完整歷史 N1=-11/216，未測舊方向102。分組與增量對帳相符，第一投影不變。非獨立物理驗證。

## Z-1509｜交接
【OPEN】T1684：第一184/184；第二新130/130、舊20/122。其餘度規組及rho/BV/forest/EH兩圈、全圈仍OPEN。


## Z-1510｜第二投影舊直接四標記實算
【指定圖實算／條件】T1685：8個舊方向、688圖、3408零階槽；舊與新同編號不混用。沿用既有規約。

## Z-1511｜第二投影加權剩餘式
【已證明／收據代數】T1686：C=8197609/172800，完整歷史 N1=-11/216，未測舊方向94。分組與增量對帳相符，第一投影不變。非獨立物理驗證。

## Z-1512｜交接
【OPEN】T1687：第一184/184；第二新130/130、舊28/122。其餘度規組及rho/BV/forest/EH兩圈、全圈仍OPEN。


## Z-1513｜第二投影舊直接四標記實算
【指定圖實算／條件】T1688：4個舊方向、344圖、1704零階槽；舊與新同編號不混用。沿用既有規約。

## Z-1514｜第二投影加權剩餘式
【已證明／收據代數】T1689：C=1319821/34560，完整歷史 N1=-11/216，未測舊方向90。分組與增量對帳相符，第一投影不變。非獨立物理驗證。

## Z-1515｜交接
【已證明／確定函數相同輸入判準】T1690：2632個頂點請求有1998種完全不同的輸入；634項重複，三標記無完全相同輸入。尚未實施跨方向快取或驗證加速。
【OPEN】T1690：第一184/184；第二新130/130、舊32/122。其餘度規組及rho/BV/forest/EH兩圈、全圈仍OPEN。


## Z-1516｜第二投影舊直接四標記實算
【指定圖實算／條件】T1691：6個舊方向、516圖、2556零階槽；舊與新同編號不混用。沿用既有規約。

## Z-1517｜第二投影加權剩餘式
【已證明／收據代數】T1692：C=429997/57600，完整歷史 N1=-11/216，未測舊方向84。分組與增量對帳相符，第一投影不變。非獨立物理驗證。

## Z-1518｜交接
【已證明／局部多線性張量降秩】T1693：固定動量、規約下的標記頂點係數對各場多線性；2520個形式張量請求秩1854，精確重建2520項，4個實際頂點控制677376係數相符。三標記無降秩，未實施整圈降秩或速度測試。
【OPEN】T1693：第一184/184；第二新130/130、舊38/122。其餘度規組及rho/BV/forest/EH兩圈、全圈仍OPEN。


## Z-1519｜第二投影舊四標記實算
【指定圖實算／條件】T1694：6個舊方向、516圖、2556零階槽，完整分段及歷史一階核對相符。

## Z-1520｜精確加權剩餘式
【已證明／收據代數】T1695：C=-10931597/518400，完整歷史 N1=-11/216，剩78舊方向；第一投影不變。未知項不作符號推斷。

## Z-1521｜同步標記置換
【已證明／局部代數】T1696：固定旗標及量子腿，外部場與動量同步置換保持全標記係數；V463 84待測方向的形式秩排序前後同為1746/2352，三標記672/672。EH/GB兩實算控制共338688槽相符；非整圖降秩或獨立物理驗證。
【OPEN】第一184/184；第二新130/130、舊44/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1522｜第二投影舊四標記實算
【指定圖實算／條件】T1697：4個舊方向、344圖、1704零階槽，完整分段及歷史一階核對相符。

## Z-1523｜精確加權剩餘式
【已證明／收據代數】T1698：C=-1139011/19200，完整歷史 N1=-11/216，剩74舊方向；第一投影不變。未知項不作符號推斷。

## Z-1524｜固定權重續算排程
【已證明／有限和】T1699：改變有限支援計算順序不改變精確總和；非零元數乘積只作排程指標，不主張物理等價或實際加速。未測權重保持不變。
【OPEN】第一184/184；第二新130/130、舊48/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1525｜第二投影舊四標記實算
【指定圖實算／條件】T1700：4個舊方向、344圖、1704零階槽，完整分段及歷史一階核對相符。

## Z-1526｜精確加權剩餘式
【已證明／收據代數】T1701：C=-31483073/518400，完整歷史 N1=-11/216，剩70舊方向；第一投影不變。未知項不作符號推斷。

## Z-1527｜固定權重續算排程
【已證明／有限和】T1702：改變有限支援計算順序不改變精確總和；非零元數乘積只作排程指標，不主張物理等價或實際加速。未測權重保持不變。
【OPEN】第一184/184；第二新130/130、舊52/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1528｜第二投影舊四標記實算
【指定圖實算／條件】T1703：4個舊方向、344圖、1704零階槽，完整分段及歷史一階核對相符。

## Z-1529｜精確加權剩餘式
【已證明／收據代數】T1704：C=-29115749/518400，完整歷史 N1=-11/216，剩66舊方向；第一投影不變。未知項不作符號推斷。

## Z-1530｜固定權重續算排程
【已證明／有限和】T1705：改變有限支援計算順序不改變精確總和；非零元數乘積只作排程指標，不主張物理等價或實際加速。未測權重保持不變。
【OPEN】第一184/184；第二新130/130、舊56/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1531｜第二投影舊四標記實算
【指定圖實算／條件】T1706：4個舊方向、344圖、1704零階槽，完整分段及歷史一階核對相符。

## Z-1532｜精確加權剩餘式
【已證明／收據代數】T1707：C=-9080929/518400，完整歷史 N1=-11/216，剩62舊方向；第一投影不變。未知項不作符號推斷。

## Z-1533｜固定權重續算排程
【已證明／有限和】T1708：改變有限支援計算順序不改變精確總和；非零元數乘積只作排程指標，不主張物理等價或實際加速。未測權重保持不變。
【OPEN】第一184/184；第二新130/130、舊60/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1534｜第二投影舊四標記實算
【指定圖實算／條件】T1709：8個舊方向、688圖、3408零階槽，完整分段及歷史一階核對相符。

## Z-1535｜精確加權剩餘式
【已證明／收據代數】T1710：C=-11861239/518400，完整歷史 N1=-11/216，剩54舊方向；第一投影不變。未知項不作符號推斷。

## Z-1536｜固定權重續算排程
【已證明／有限和】T1711：改變有限支援計算順序不改變精確總和；非零元數乘積只作排程指標，不主張物理等價或實際加速。未測權重保持不變。
【OPEN】第一184/184；第二新130/130、舊68/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1537｜第二投影舊四標記實算
【指定圖實算／條件】T1712：8個舊方向、688圖、3408零階槽，完整分段及歷史一階核對相符。

## Z-1538｜精確加權剩餘式
【已證明／收據代數】T1713：C=11767111/518400，完整歷史 N1=-11/216，剩46舊方向；第一投影不變。未知項不作符號推斷。

## Z-1539｜固定權重續算排程
【既有定理應用／交接驗證】T1714：沿用既有有限和順序不變性，不另算作原創證明。待測集合以固定權重證書交叉核對，未測權重保持不變。
【OPEN】第一184/184；第二新130/130、舊76/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1540｜第二投影舊四標記實算
【指定圖實算／條件】T1715：8個舊方向、688圖、3408零階槽，完整分段及歷史一階核對相符。

## Z-1541｜精確加權剩餘式
【已證明／收據代數】T1716：C=-7861789/518400，完整歷史 N1=-11/216，剩38舊方向；第一投影不變。未知項不作符號推斷。

## Z-1542｜跨版本原始收據與固定權重驗收
【既有定理應用／交接驗證】T1717：19個歷史版本177方向、794段、226206原始矩重組、75402零階槽精確一致；逐版集合互斥、累積列無遺失，固定權重不變。這是收據重組驗證，不另算作原創證明。
【OPEN】第一184/184；第二新130/130、舊84/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1543｜第二投影舊四標記實算
【指定圖實算／條件】T1718：8個舊方向、688圖、3408零階槽，完整分段及歷史一階核對相符。

## Z-1544｜精確加權剩餘式
【已證明／收據代數】T1719：C=90353/19200，完整歷史 N1=-11/216，剩30舊方向；第一投影不變。未知項不作符號推斷。

## Z-1545｜剩餘支援與固定權重驗收
【既有定理應用／交接驗證】T1720：本輪待測支援與 V471 一致，新增方向互斥，完整分段驗收後才計入，未測權重不變。不是新原創定理。
【OPEN】第一184/184；第二新130/130、舊92/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1546｜第二投影舊四標記實算
【指定圖實算／條件】T1721：8個舊方向、688圖、3408零階槽，完整分段及歷史一階核對相符。

## Z-1547｜精確加權剩餘式
【已證明／收據代數】T1722：C=3428051/518400，完整歷史 N1=-11/216，剩22舊方向；第一投影不變。未知項不作符號推斷。

## Z-1548｜剩餘支援與固定權重驗收
【既有定理應用／交接驗證】T1723：本輪待測支援與 V472 一致，新增方向互斥，完整分段驗收後才計入，未測權重不變。不是新原創定理。
【OPEN】第一184/184；第二新130/130、舊100/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1549｜第二投影舊四標記實算
【指定圖實算／條件】T1724：8個舊方向、688圖、3408零階槽，完整分段及歷史一階核對相符。

## Z-1550｜精確加權剩餘式
【已證明／收據代數】T1725：C=-3385027/259200，完整歷史 N1=-11/216，剩14舊方向；第一投影不變。未知項不作符號推斷。

## Z-1551｜剩餘支援與固定權重驗收
【既有定理應用／交接驗證】T1726：本輪待測支援與 V473 一致，新增方向互斥，完整分段驗收後才計入，未測權重不變。不是新原創定理。
【OPEN】第一184/184；第二新130/130、舊108/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1552｜第二投影舊四標記實算
【指定圖實算／條件】T1727：14個舊方向、1204圖、5964零階槽，完整分段及歷史一階核對相符。

## Z-1553｜指定投影完整二階係數
【已證明／收據代數】T1728：C=50057/4320，完整歷史 N1=-11/216，剩0舊方向；第一投影不變。R_g=0；固定規約下兩投影閉合，不作完整物理結論。

## Z-1554｜全部舊支援歷史鏈終局驗收
【既有定理應用／交接驗證】T1729：本輪待測支援與 V474 一致，223個舊方向全支援、932份分段、284994個原始矩重組、94998個零階槽、669個歷史分組核對全部通過。不是新原創定理。
【OPEN】第一184/184；第二新130/130、舊122/122，其他度規組、rho/BV/forest/物理EH兩圈、全圈仍OPEN。


## Z-1555｜共同質量平坦 Taylor 五係數
【已證明／指定圖條件】T1730：原 V264 分子、位移/未位移解析 Gamma 積分一致；N²=(-11/320,-3/64,11/160,23/240,-1/12)。不同於 massless/I0 規約。原創性未確認。

## Z-1556｜平坦組直接驗收
【指定圖實算】T1731：五個原始座標探針秩5，十係數相符，四個 H0K6 指定平坦結果閉合，N²=(-4252/135,9902/135,-10231/675,103507/1350)。

## Z-1557｜二階混合縱向診斷及 Laurent 選階
【已證明／指定圖與代數】T1732：2β+δ=N²/480+O(N³)，S(pv^T+vp^T)=2(2β+δ)x²(p·v)(xI−pp^T)。原與混合 xi7 的 N² 純規範部分非零。孤立 raw Laurent 代數已列。非完整 BV 殘差、非 rho 實算、非物理森林。
【OPEN】g2,g3,g5 及其他度規組 N²、rho/BRST、完整 BV、forest、物理 EH 兩圈、全圈。


## Z-1558｜單背景 g5 原始方向 N²
【指定圖實算】T1733：45方向共同輔助質量三標記圖，歷史兩線三線N1皆相符；原始兩投影N²=34/27,-739/36。

## Z-1559｜單背景 g5 混合特徵商
【已證明／條件式精確線性表示】T1734：沿用V390不變量，59欄，秩25原始，秩27足夠兩目標，秩30覆蓋全46混合方向；5新基底2留出，四目標精確表示。既有不變量定理非新原創。

## Z-1560｜單背景 g5 四目標閉合
【指定圖條件】T1735：混合N²=-3307/225,-527429/21600；普通/質量分組均閉合。其他g2,g3、rho/BV/forest/物理EH兩圈、全圈 OPEN。


## Z-1561｜g2、g3 四目標資訊商
【已證明／條件式精確線性表示】T1736：原始與混合各兩目標；g2秩71支援65，g3秩81支援78。全歷史與目標精確特徵、一階分組相符。既有不變量定理非新原創。

## Z-1562｜三階動量極化抽取
【已證明／形式級數】T1737：[z³]F(z)=[t²s]F(t+s)/3。既有二項式定理的應用，非新原創；用於同向參數實算，歷史一階控制相符。

## Z-1563｜單背景二階八目標閉合
【指定圖條件】T1738：g2: 65/65，剩0；g3: 78/78，剩0。八個指定目標完整係數見 audit.json。

## Z-1564｜五組完整度規差量與勘誤
【已證明／收據代數】T1739：ΔM0=25N/9+277N²/200，ΔM1=−17N/36−391N²/675，均至 O(N³)。V398 文字筆誤 −25/36 不改歷史數值、Y 或條件修正。此為度規差量，非完整 BV。

## Z-1565｜絕對雙背景權重消除
【已證明／條件式線性表示】T1740：w'=w−(w_e/r_e)r，1753欄關係精確驗證，44個缺測中十個權重取消；剩34個非零方向待測。非新原創不變量定理。rho、完整 BV、forest、物理 EH 兩圈、全圈 OPEN。


## Z-1566｜絕對雙背景四標記實算
【指定圖實算／條件】T1741：18新方向、51完整分段、歷史一階及原始矩重組相符。

## Z-1567｜絕對雙背景第一投影閉合
【已證明／收據代數】T1742：probe0 N2=4921/270；probe1 已知 N2=-13807/17280，剩16個非零支援。未測項不外推。

## Z-1568｜五組絕對度規合成
【已證明／指定收據】T1743：probe0 原始 N2=-3869/540、混合 N2=-31211/5400；probe1 保留共同未知和。全部歷史一階與 V398、背景差量與 V478 相符。非新原創定理；EUstar、rho、BV、forest、物理EH兩圈、全圈 OPEN。


## Z-1569｜絕對雙背景四標記實算
【指定圖實算／條件】T1744：16新方向、45完整分段、歷史一階及原始矩重組相符。

## Z-1570｜絕對雙背景精確總和
【已證明／收據代數】T1745：probe0 N2=4921/270；probe1 已知 N2=727/540，剩0個非零支援。未測項不外推。

## Z-1571｜五組絕對度規合成
【已證明／指定收據】T1746：probe0 原始 N2=-3869/540、混合 N2=-31211/5400；probe1 剩0個未知權重；若為零，四個五組響應均閉合。全部歷史一階與 V398、背景差量與 V478 相符。非新原創定理；EUstar、rho、BV、forest、物理EH兩圈、全圈 OPEN。


## Z-1572｜ρhh 插入零階化
【已證明／指定調節器代數】T1747：固定背景，緊支援或零邊界通量；分部積分消除量子度規導數，平坦內動量消失。400等式、200常數鬼場控制與非零反例。既有 BRST/矩陣微分的應用，不主張新原創定理。完整ρ圈插入、EUstar、BV、forest仍OPEN。


## Z-1573｜B Schur 補與線性 ρhc 抵消
【已證明／指定規約】T1748：匹配的 de Donder gauge fermion，固定背景及零邊界通量；由 C_g 配對分部積分，B 消去交叉項抵消 −ρ a_D C(h,L_c g)。30局部曲背景等式、64輔助場等式。非新原創定理。

## Z-1574｜鬼場消去與曲背景有效插入
【已證明／條件代數】T1749：外部 bar c=B=antifields=0 且 c 一次，ghost Gaussian shift 給 Q_eff=Q−R M^{-1}J−(R M^{-1}J)^T；平坦 V=0 時 hc 微分僅留 P Q P V_H。曲背景四項須保留，150 exterior algebra 控制。未實算曲背景。

## Z-1575｜平坦七導數 ρ 圈值
【指定圖實算／條件】T1750：Rρ(N)=−N²(N+1)(N+4)/960，N²=−1/240。72原始 GB cubic 矩陣實算、150等式，兩路徑向積分；完整函數抵消 V476 平坦純規範係數。不宣稱學術首創。

## Z-1576｜四個平坦 xi7 投影與 Laurent 對帳
【已證明／指定收據及符號】T1751：四個平坦 xi7 rho N² 值 −8/135,7/30,−167/2700,1259/5400，逐項抵消 V476。標準孤立 raw MS 常數 −53/5400 抵消 +53/5400，非完整 forest。曲背景 rho、EUstar、BV、forest、物理EH兩圈、全圈 OPEN。


## Z-1577｜真曲率第一背景標記的四項約化
【已證明／指定方向】T1752：g=I+εI exp(−ipx)、p=t e0、v=e0、H=e0e0 常數。δR=(D−1)p²，前三項只需 V_B，第四項只需 V_HB。一般非恆定 H 不適用該約化。

## Z-1578｜曲背景混合鬼場直接積分
【指定方向實算】T1753：R3=N²(N+1)(N+3)/960，N²=1/320。72原始 trace 等式、兩種徑向計算。不是從 Ward 殘差取得；曲背景混合項不恆零。

## Z-1579｜曲背景兩度規線直接積分
【指定方向實算】T1754：R1+R2=N²(N+1)(N+3)(N+4)(N+8)/3840，各 N²=1/80。72 trace、8原始 EH cubic、雙徑向方法。

## Z-1580｜曲背景 GB 四次接觸插入
【指定方向實算】T1755：常數 H 的坐標變換給 V_HB=−V_B/2；10原始四次頂點、36 trace、36 V_H 零控制，R4=N²(N+1)(N+3)(N+4)/1920，N²=1/160。

## Z-1581｜完整單方向四項合成
【已證明／指定收據】T1756：Rsum=N²(N+1)(N+3)(N²+14N+44)/3840，N²=11/320；孤立 raw Laurent 有限值583/7200，無 N1 極點。非完整曲背景投影、BV 或 forest。首創性未核。


## Z-1582｜第一背景標記七項乘積公式
【已證明／指定作用量】T1757：T1749 的背景導數化為七項；一般獨立動量仍待積分。

## Z-1583｜曲背景 Q_B 及零鬼動量降階
【已證明】T1758：Q_B 直接由 C_g 變分及 Lie derivative 生成。p=0 時 Q=0、RJ 兩項橫向消失，唯 Q_B 接觸項留存。

## Z-1584｜任意極化橫向矩陣跡
【已證明／指定子通道】T1759：跡因子 (n−2)(n+2)/n [xy−tr XY−(n−1)tr B*y/4]。60 原始跡、120 橫向零矩陣、60 Q 零矩陣。

## Z-1585｜零鬼動量七導數雙不變量公式
【已證明／指定子通道】T1760：f1=N²(N+1)(N+4)/(480(N+2))、f2=−N²(N+1)(N+4)/1920。球面只需二階矩，雙徑向路徑一致。

## Z-1586｜真曲率非共形 N² 貢獻與共形盲區
【已證明／指定收據】T1761：B=e1e1,H=I,v=e0 得 N²=1/480、孤立 Laurent 53/10800；B=H=I 則 N²=0。非完整 BV 或 forest，學術首創未核。


## Z-1587｜一般獨立動量 Q_B 矩陣閉式
【已證明／指定作用量】T1762：利用 W 上 symmetric completeness 將 Q_B trace 化為 Gram[(s·v)F−4p^TKv]。48 原始分數跡核對。

## Z-1588｜一般 Q_B 有限角矩積分規則
【已證明／指定單項】T1763：R=(s0²)^3 dN/480 E[G]，W=Π−uu^T；至多十階球矩。不是一般七項合成。

## Z-1589｜非共線真曲率 Q_B 直接積分
【已證明／指定 probe】T1764：R=−N²(N+1)²(N+4)(N+6)/(120(N+2))，N²=−1/10；孤立 Laurent −53/225，非完整 forest。

## Z-1590｜Q_B 角矩資訊商
【已證明／固定單項規約】T1765：固定 D 下可由 s0²,E G 重建積分；其他六項完備性、BV、forest 尚未證明；首創未核。


## Z-1591｜背景 gauge 與 mass 的 Fourier Hessian
【已證明／指定作用量】T1766：由線性 connection 與逆度規微分直接得 F'_B、A_B,gauge 與 mass C'_B，不可與 A_H 混用。

## Z-1592｜有限多項式資訊商及 spectator 維數上界
【已證明／指定非共線 probe】T1767：22 個 k monomials，contact n*trace degree≤4、propagator n²*trace degree≤6。由 P Q P 降階與有限 spectator equality patterns 證明；D8/D10 額外控制。不是一般背景完備性。

## Z-1593｜四條傳播線直接積分
【已證明／指定 probe】T1768：R_AH=N²(N+1)/48（各線），R_AB=N³(N+1)(N+4)/(120(N+2))（各線），N² gauge/EH/mass 合計零；獨立 simplex 交叉驗證。

## Z-1594｜GB quartic 直接積分及鬼混合零值
【已證明／指定 probe】T1769：R_GB=N²(N+1)(N+4)/480；R_mixed=0 由 Mp=0 代數降階，72 原始 trace 控制。

## Z-1595｜非共線完整七項 rho 合成
【已證明／指定 probe】T1770：R_sum=−N²(N+1)(4N²+27N+24)/480，N²=−1/20，孤立 Laurent −53/450。一般曲背景投影、EUstar、完整 BV、forest、全圈仍 OPEN；首創未核。


## Z-1596｜外積投影角矩降階
【標準代數應用】T1771：E∧^rW=binom(n,r)/binom(d,r)∧^rΠ，三階含N。

## Z-1597｜一般 Q_B 全維數解析積分
【已證明／指定作用量；原創候選】T1772：R_QB=N²(s²)^3[(s·v)Ftilde−4pᵀKtilde v]/480；420角矩分量核對。

## Z-1598｜無分母多項式資訊商
【已證明／原創候選】T1773：五塊 homogeneous polynomial，nR/N²最高三次；直接Taylor階乘收縮。

## Z-1599｜十二個實際 Q_B 投影
【已證明／指定jets】T1774：g2+g3+g5 N²=−373/135,−5291/2700,1711/270,11551/1800；差量241/300,433/5400。另六項、雙背景、EUstar、BV、forest、全圈OPEN；首創未核。


## Z-1600｜五階反對稱投影鬼混合降階
【標準代數應用／原創候選】T1775：Gram D3=rank5 delta；Rζ,Jζ 閉式；兩路由等積分。

## Z-1601｜四塊維數資訊商及精確 Gaussian 核
【已證明／指定規約；原創候選】T1776：G=G0+NE+2NS/n+4N(N+1)T/n²，G0(z=0)=0；80 原始跡等式、81 徑向核。無插值。

## Z-1602｜十二個實際鬼混合全維數投影
【已證明／指定 jets】T1777：N² 合計653/90,6821/1080,−2731/180,−743/48。與 Q_B 部分合成差量−737/5400,−2449/10800，不是全 BV。

## Z-1603｜七導數 Laplacian–simplex 統一法及 N² 下界
【已證明／限定規約；標準數學應用】T1778：所有七項至少 O(N²)，固定四維外腿、GB Euler、共同質量、解析 spectator 延拓；不推及全 BV。實際 A_H/A_B/contact、雙背景、EUstar、BV、forest、全圈 OPEN；首創未核。


## Z-1604｜任意 Hessian 逆度規跡降階
【標準代數應用／原創候選】T1779：PQP=(p·v)P−LP−PL*，GB 橫向基底收縮；兩背景 mass 路由相等。

## Z-1605｜背景輔助質量六塊外積分子
【已證明／指定規約；原創候選】T1780：D3–D5 六塊精確式，無 Gram 分母，120 原始矩陣與轉置等式。

## Z-1606｜背景 mass 實際全維數投影
【已證明／指定 jets】T1781：12 個全維數；N² 合計79/135,3287/8100,−79/54,−8071/5400。QB+ghost+mass 部分差量−5117/16200,−2791/10800。EH/gauge、A_H、contact、雙背景、EUstar、BV、forest、全圈 OPEN；首創未核。


## Z-1607｜一般背景及量子傳播線路由反射合併
【已證明／指定規約】T1782：k→s−k 或 −b−k，Hessian 轉置及 GB Gram 對稱；兩路相等，共同質量、平移不變規約。480 原始等式。

## Z-1608｜背景傳播線二階抵消反例
【已證明／指定探針；原創候選】T1783：b=e0,p=v=e1,B=e1e1ᵀ,H=e0e0ᵀ，兩路 N²=−13/240，反證一般 O(N³)。實際 EH/gauge/AH/contact 未算；BV、forest、全圈 OPEN，首創未查。


## Z-1609｜規範固定 Hessian 低秩外積降階
【已證明／指定規約；原創候選】T1784：F、F'_B covectors 與 PQP，rank3–5 wedge 縮併，dummy spectator multiplicity N−1，30/30 原始跡。

## Z-1610｜背景規範固定全維數實際投影
【已計算／指定規約】T1785：12/12 exact rational full-D actual jets，均 O(N²) 且二階非零；V4.89 probe full-D control 1/1，original denominator kernels 7/7。

## Z-1611｜四類部分合成
【已證明／算術】T1786：delta0=811/8100，delta1=−497/6480。EH/AH/contact 未算，不是完整 BV；forest、all-loop OPEN。首創未查。


## Z-1612｜EH/GB 分離齊次多項式與維數完備重建
【已證明／指定規約；原創候選】T1787：45 EH、150 GB、4 Q 方向；乘 n² 後 sector degree≤6；50 raw matrix controls，36 D12 controls。

## Z-1613｜背景 EH 十二投影及五類部分合成
【已計算／指定規約】T1788：12/12 full-D actual jets；18 Taylor control、3 prior probe control；delta0=223/1080，delta1=−1897/10800。AH/contact 未算，不是 BV residual。

## Z-1614｜量子 EH 與背景 EH 交換公式
【已證明／指定規約；原創候選】T1789：R_AH(b,p;B,H,v)=−R_AB,EH(b+p,−p;H,B,v)，30 raw trace equalities。必須重做 Taylor contraction，不可直接取負舊數字；AH 實際投影 open。首創未查。


## Z-1615｜量子 EH 交換後的 Taylor 資訊商收縮
【已證明／指定規約】T1790：交換動量與極化，simplex kernel 參數交換不變；36 D12 sector controls、18 Taylor checks、3 prior-probe checks。

## Z-1616｜量子 EH 十二實際投影
【已計算／指定規約】T1791：12/12 full D；六類 delta0=16/135、delta1=−1841/5400；contact 尚未積分，非 BV residual。

## Z-1617｜GB contact spectator orbit
【已證明／指定物理支撐；原創候選】T1792：T(D)=Σ binom(D−5,j)(a_j−c_j/(D−2)), j=0..2；D7 兩代表元，12 other-D controls，15 raw trace checks；contact jets 未算。首創未查。


## Z-1618｜Lovelock 二階 EOM 的背景 jet 選擇律
【已證明／指定規約；應用原創候選】T1793：接觸圖 bubble 與 Q 不含 b；以 H 為輸出變分腿，GB EOM 對 B 最多二階導數，故 deg_b≤2。g3、g5 八實際投影全維數零。標準二階性參考 arXiv:1302.2151；首創未查。

## Z-1619｜二次 bubble 與 GB 接觸項四個非零 jets
【已計算／指定規約】T1794：K=−q A/6+q p^T C p/30+q²tr C/120；D7 orbit 與原始 GB raw phase；四個 N² 值 −2/45、−1/45、2/15、7/45；D5 direct 2/2、unshifted kernels 6/6。原始輸出路徑錯誤已修正，原始 log 保留。

## Z-1620｜單背景七類指定實際投影閉合
【已合成／指定規約】T1795：84/84 全維數係數對帳，原始／混合差量 N² 為 19/135、−1721/5400。不是完整 BV 殘差。雙背景、EUstar、BV、森林及全圈 OPEN。


## Z-1621｜雙背景二階矩陣變分及 trace 合併
【已證明／指定規約】T1796：P_BC=P A_C P A_B P+P A_B P A_C P−P A_BC P；三個基本 trace words，38 標記配置。

## Z-1622｜雙背景 g3 與 H 共頂點導數選擇律
【已證明／指定規約；原創候選】T1797：6 配置恆零，末 word 轉置及 inverse 展開後全計29基本項類別（未拆作用量分項）。完整配置見 structure_certificate.json；非最小物理不變量數。

## Z-1623｜雙背景 Q_BC 局部頂點
【已證明／指定規約】T1798：C''_BC 顯式式與 Qhat_BC=(s·v)C''−C''L−L^T C''；24 exact ring controls。原始 tr(g2g3)=0，mixed 非零。

## Z-1624｜一般局部破缺泡圖角平均及四個雙背景 Q_BC 投影
【已證明／已計算指定 N²；原創候選】T1799：R_QBC=N² q³ Tr(P Qhat_BC P D3_Π)/480，q D3_Π 無投影分母。actual N² original0=−19/270,mixed0=−133/540,original1=1/18,mixed1=13/90；4/4 old single-background controls。部分差量 −19/540、−1241/5400，非完整 BV。其他28類未算；未獨立重算新積分，首創未查。


## Z-1625｜Q_BC 局部泡圖全維數有限重建
【已證明／指定規約】T1800：deg[(N+2)² R/N²]≤6；D4..10 七點及 D11/12 controls。四個全維數函數及輸運/Lie 分量見 qbc_full_certificate.json；重現 V494 N²。

## Z-1626｜混合 Q_C V_HB 泡圖及雙背景 Taylor 權重
【已證明／指定規約；原創候選】T1801：s=c+p；核 −q A/6+q sᵀKs/30+q² tr K/120；輸運權重 (α+β)!，Lie 權重 β_r a!。44 weight controls；C1/C2 288 direct bilinear controls。

## Z-1627｜GB 接觸頂點 spectator lifting 及混合插入
【已證明／指定規約；原創候選】T1802：固定 4D legs 和 k 的第5軸，兩 symmetric slots 至多兩個不同 spectator labels；D7 原始矩陣 lifting，保守 deg[(N+2)² K]≤7，D5..12 及 D13/14 控制。Q_C V_HB N² original0=−1/10,mixed0=−1/20,original1=−1/10,mixed1=−1/4。兩 D5 原始頂點直接重算。未獨立重算全部物理積分。

## Z-1628｜雙背景兩類與單背景全維數部分合成
【已計算／指定規約】T1803：N² mixed−original 2/135、−2051/5400；Laurent 212/6075、−108703/121500。2/29 double classes completed, 27 open; 非完整 BV/forest 殘差。首創性未核。


## Z-1629｜雙背景局部破缺有效 jet
【已證明／指定規約；原創候選】T1804：以 r=f+p 合併 denominator 動量，但保留 ∂(C'_F ξ) 及 C'_F L∂ξ 的不同導數權重。16 product rule、16 raw GB、16 trace transpose controls。不得以 r 直接代原 p。

## Z-1630｜雙背景 mass 兩類混合傳播線全維數投影
【已計算／指定規約】T1805–1806：沿用 T1781 kernel，固定 4D 外腿，清 (D−2)^3 分母後 degree≤9，D5..14 reconstruction, D15/16 32/32 controls；歷史 V488 12/12 回歸。八個完整 R(N) 見 mixed_mass_certificate.json。2 additional classes mass subterms only, EH/gauge OPEN。

## Z-1631｜V4.96 部分合成
【已計算／指定規約】T1806：N² mixed−original −169/540、−817/1800，Laurent −8957/12150、−43301/40500。完整雙背景仍2/29，兩個額外類別部分完成，P_C V_HB 未算。非完整 BV/forest 殘差。首創性未核。


## Z-1632｜雙背景 EH/gauge 有效 Taylor 核
【已證明／指定規約；原創候選】T1807：T1804 Qeff 合併動量，EH/gauge M(a,k) 與 GB(s,k) 分別二次，45×150 係數矩陣，T1787 simplex 核；歷史 g5ξ2 D5,D7 16/16 回歸。

## Z-1633｜七維代表元與16個全維數雙背景投影
【已計算／指定規約】T1808：固定4D外腿及第五 loop 軸，兩矩陣腿至多兩個 spectator labels；D7 代表元，D8 6個原始係數矩陣逐元素控制；三 P 清分母 degree≤9，D5..14 reconstruction，D15 48/48 sector controls。EH/gauge 各8個完整積分，見兩證書。

## Z-1634｜雙背景4/29及部分合成
【已計算／指定規約】T1809：A_B Q_C 與 A_C Q_B 三分項完整，雙背景4/29，差量559/540、157/2700；Laurent29627/12150、8321/60750。剩25類、P_C V_HB OPEN；非完整 BV/forest，首創未核。


## Z-1635｜GB contact-propagator 的45係數與路由等價
【已證明／指定規約；原創候選】T1810：b² jet 收縮後 V_HB 為 s,k,z 二次齊次，完整45個係數保留混合動量與非對稱矩陣部分。V(s,s−k)=V(s,k)^T 與 M(a,s−k)=M(a,k−p)^T 給兩路等價；36非零跡控制；D5兩組全矩陣獨立生成。

## Z-1636｜P_C V_HB 三分項共12個全維數積分
【已計算／指定規約】T1811：三分母 kernel，先取b²後目標5，EH/gauge δ0、mass δ1，D7代表元，n³清分母 degree≤9，D5..14 reconstruction，D15 36/36 controls，獨立 denominator Taylor 102/102。十二個 O(N²)；見 certificate。

## Z-1637｜雙背景5/29及新部分合成
【已計算／指定規約】T1812：P_C V_HB 完整四投影 1/6、1/12、13/60、59/120；部分差量257/270、1799/5400；孤立 Laurent13621/6075、95347/121500。餘24類；非完整 BV/forest，首創未核。


## Z-1638｜真正二階 Hessian 的質量接觸圖
【已證明／指定規約；已計算】T1813：P_BC 的 A_BC 只有三分母，兩次一階插入為四分母。C'' 與合併 B,C jets 的局部雙線性卷積；四個 mass 全維數函數及 8 holdout、30 C2 元素、8 sector controls。EH/gauge 未算。

## Z-1639｜四分母統一 Gaussian–simplex 核
【已證明／指定規約；應用原創候選】T1814：四分母共同質量，δ=−1,0,1 皆適用，j+δ≥0；徑向 gamma 比與獨立未位移分母展開162/162。只核對兩物理方向切片，完整四分母分子與實際投影未算。

## Z-1640｜雙背景部分合成
【已計算／指定規約】T1815：新增 mass 二階差量23/1080、−1/108，部分 Δ0=1051/1080、Δ1=583/1800；完整仍5/29，A_BC 部分完成，非完整 BV。首創未查。


## Z-1641｜真正二階規範固定 Hessian
【已證明／指定規約；已計算】T1816：雙標記 covariant gauge F_BC 與 wG_BC 完整公式，九項矩陣乘積，四個全維數積分。24組二階、6個歷史一階陣列、12 alternate sector、12 holdout 等核對。保留混合背景 tr(BC) 項。

## Z-1642｜EH 四次 ΓΓ 局部頂點
【已證明／指定規約；方法原創候選】T1817：三逆度規密度二階導數之十個 factorized tensor terms，六個 derivative-leg partitions、雙順序；與原始曲率矩陣3027 elements核對。四個 EH full-D 積分。

## Z-1643｜局部導數資訊商與 homogeneous jet reconstruction
【已證明／指定規約；方法原創候選】T1818：b,c 的局部導數移到 Taylor jets，總動量 a 保留。局部 degree3+j、55 momentum monomials、111 jet keys，滿秩 Newton lower-simplex interpolation，D5/D7 holdouts110990 elements，D5 orbit control，D15兩類24 sector controls。首創未查。

## Z-1644｜真正二階接觸圖閉合與合成
【已計算／指定規約】T1819：A_BC gauge+EH+mass full-D，四個 N² −59/540、1117/1080、59/180、23/60（O0,M0,O1,M1）；部分 Δ0=2263/1080、Δ1=2099/5400；雙背景6/29，整個 P_BC 的兩次一階四分母圖仍未算，非完整 BV。


## Z-1645｜四分母三路由及反向等價
【已證明／指定規約】T1820：BCQ、CBQ、BQC 三種 shifts 各有反向配對，45/45 trace 和 denominator controls，42 nonzero；不把三代表合併。

## Z-1646｜獨立三動量 Taylor 質量核
【已證明／指定規約；方法原創候選】T1821：δ=1 四分母 kernel，380 target exponents，獨立 factorial α!β!γ!，66/66 四物理方向未位移 kernel 控制。首創未查。

## Z-1647｜四逆矩陣維數資訊商與實際投影
【已證明／指定規約；已計算】T1822：spectator parity 與 diagonal/trace 展開證明 mass-mass sectors 清分母後 degree≤8，D5..13 重建，D14,15 48/48 holdouts。三類共12 full-D mass-mass 分項；未閉合任一整類。

## Z-1648｜三類質量—質量部分合成
【已計算／指定規約】T1823：新差量 1163/11340、137/3780；部分 Δ0=49849/22680、Δ1=16063/37800。完整6/29，部分3/29，尚未實算20/29。EH/gauge combinations、EUstar、完整 BV、forest、all-loop OPEN。


## Z-1649｜導數型 Hessian 的線性合併與三路24投影
【已證明／指定規約；已計算】T1824：EHraw+2 gaugeraw，保留 b,c,p 獨立導數及 route prefix，24全維數函數，144/144 holdouts。非分開輸出48個 EH/gauge 分項。

## Z-1650｜額外指標固定區塊代數
【已證明／指定規約；方法原創候選】T1825：反射 odd-set 及置換不變，trace=Tr16+(r−1)Ttl+r Tr5+choose(r,2)T1。局部元素 D7 代表，四分母清分母 degree≤8，36/36 完整 trace 原始控制。學術首創未核。

## Z-1651｜雙導數型稀疏權重及12投影
【已計算／指定規約】T1826：δ=−1，外部次數≤6；初始誤4，獨立控制抓錯後全重算，INVALID_before_fix 不得使用。12 full-D,96/96 holdouts,180/180 kernels,60/60 weights,48/48 native projected blocks。

## Z-1652｜四分母三路與第三基本跡閉合
【已計算／指定規約】T1827：三路完整，third word 9/9，雙背景9/29；Δ0=3083/540、Δ1=517/450，為部分差量，非最終 BV。其餘兩個 words 各10類未完成；EUstar/full BV/forest/all-loop OPEN。


## Z-1653｜第一基本跡的混合破缺頂點交換
【已證明／指定規約；已計算】T1828：有效 Q_X 及 EH/GB 外腿交換，保留獨立導數；8 full-D，48 holdouts、36歷史回歸、24 native blocks。方法首創未核。

## Z-1654｜六類四分母圖的三路共用積分權
【已證明／指定規約；方法原創候選】T1829：BHQ/HBQ/HQB shifts，A_X=A_m+A_partial，A_H 僅 EH，交換兩個背景共用權，不重用已收縮數值；degree≤8。

## Z-1655｜六類四分母完整合成
【已計算／指定規約】T1830：24 mass+24 derivative full-D，336 holdouts、156独立 kernels、72直接 weights、54 native traces。六類完整、24合成函數，未全圖獨立重算。

## Z-1656｜雙背景17/29與未完成邊界
【已計算／指定規約】T1831：新增8類，metric8/10、ghost0/10、contact9/9。部分 Δ0=6389/540、Δ1=2759/900，非完整 BV。A_HB V_C、V_BC 需真正局部四次頂點，未完成；EUstar、BV、forest、all-loop OPEN。


## Z-1657｜局部 EH 四次頂點的最高背景次數選擇
【已證明／指定規約；已計算】T1832：g2 取滿 EH 頂點的二階總動量次數，局部矩陣不依賴其他動量。四個 A_HB V_C 全維數函數為 −N³/[2(N+2)]、−N³/[4(N+2)]、N³/(N+2)、N³/(N+2)（O0,M0,O1,M1），均 O(N³)。16 維數、16 頂點、8 native sector controls。非所有圖一般 O(N³)。

## Z-1658｜RH_B V_C 的一階導數選擇律
【已證明／指定規約】T1833：代數 C'_B 配對與一次 Lie 導數，deg_b≤1，g2 投影全維數恆零。24有限差分配對控制。保留原29類計數，新增一個結構閉合類別。

## Z-1659｜矩形鬼場區塊與局部 GB 頂點有限空間
【已證明／降階方法；待實算】T1834：RGJ 鏈只保留16×5及5×1兩個 rectangular blocks，Tr T=Tr T0+r Tr T1；144等變矩陣跡精確控制，非物理圖。V_BC 的局部算子 j≤2、x 次數1+j，4+10+20係數上界；尚未生成矩陣或積分。雙背景19/29，metric9/10、ghost1/10、contact9/9；部分差量6389/540、2759/900不變。BV/forest/all-loop OPEN。首創性未核。


## Z-1660｜局部雙背景 GB Euler 頂點係數重建
【已驗證／指定規約】T1835：BCX三標記，曲率二次乘積，局部輸入l至多二次；4+50+300矩陣係數，4036原始元素控制。
## Z-1661｜V_BC 度規及鬼場共用三分母核
【已驗證／指定投影】T1836：保留局部背景導數，合併僅分母動量；兩類8全維數函數、60維數控制、24五維區塊。
## Z-1662｜鬼場局部 J_B、J_C 導數資訊商
【已驗證／指定投影】T1837：保留原鬼場導數階乘，再合併剩餘jet。兩類8函數、24頂點、72維數、24五維控制。
## Z-1663｜鬼場四分母三路由矩形降階
【已驗證／指定投影】T1838：48分項函數、24合成投影，384維數、192五維、108權重、48路由、36獨立分母。
## Z-1664｜指定曲背景 rho 完整總帳
【已驗證／指定規約；BV OPEN】T1839：84+116投影、29/29類，原始證書重建總帳。N²差量1098311/120960、61081/21600，非零；平坦另計，EUstar二階、BV、森林、全圈未閉合。歷史圖未全數重積分，首創性未核。詳細推導見本版新增推導。
