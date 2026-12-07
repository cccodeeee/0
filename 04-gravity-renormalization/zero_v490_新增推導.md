# V4.90｜背景規範固定傳播線全維數投影

基線 V4.89 T1783。沿用 T1779 的 P Q P 降階、T1782 的路由等價、T1778 的 simplex Gaussian 積分規約。未使用 Ward 目標。

## T1784｜規範固定 Hessian 的低秩外積表示

在 Frobenius 對稱矩陣空間令 P(X)=X−I tr(X)/(D−2)，L(X)=p(Xv)^T+(Xv)p^T，L*(X)=v(Xp)^T+(Xp)v^T。PQP=(p·v)P−LP−PL*。設 s=b+p、l=−k、r=k−b、n=D−2、N=D−4。

原始規範固定 Hessian 的四倍核 M4=−2(F'_l F_r^T+F_l F'_r^T)−F_l W_g F_r^T，W_g=tr(B)I−2B；此處 F_a 是 symmetric-matrix basis 至 vector 的原始 f2 row representation，F'_a 為 df2。Frobenius covector representation F(a,w)=aw^T+wa^T−(a·w)I，F'_B(a,w)=−B(a+b)w^T−w[B(a+b)]^T+tr(B)(bw^T+wb^T)/2+(a·w)B。由 basis contraction 直接得到兩式，不需動量特殊化。

令 G_H(X,Y)=Gram(s,k) D3(H_W,X_W,Y_W)，W=span(s,k)^perp；此為原始 GB cubic /8 的 Frobenius 雙線性核。對 rank-one Hessian covector pair A,C，trace(P A C^T P Q P V)=G_H(PA,(PQP)C)。對任意 rank-one matrix dyads H=h1 h2^T、X=x1 x2^T、Y=y1 y2^T，G_H=inner(s∧k∧h1∧x1∧y1,s∧k∧h2∧x2∧y2)。線性延伸；若 X 或 Y 為 I，分別縮併得 (n−2) 倍 rank4 wedge；若兩者為 I，(n−2)(n−1) 倍 rank3 wedge。適用所有 fixed 4D support 外腿。

因此規範固定一路分子 T=(1/4) sum_w {−2 G_H(PF'_B(l,w),(PQP)F(r,w))−2 G_H(PF(l,w),(PQP)F'_B(r,w))−G_H(PF(l,w),(PQP)F(r,W_g w))}。依 T1782，兩路各 1/2 合成為一路權重 1。w 向量正交基可取物理 4 方向、loop 額外半徑方向 e4，以及 dummy e5 方向乘 multiplicity N−1。證明：固定外腿支於前四方向，k 的額外分量旋至 e4，剩餘 O(N−1) 不變；w 求和中的 e5..e_{D−1} 皆同值；identity wedge 先保留 D 符號。D=4 控制時取 z=0，並以代數延拓。此方法不做維數擬合。程式以 formal t=1/(N+2) 保留有理係數，t 不是外部動量尺度。外積分子 homogeneous 7，z 偶次。原始 GB 頂點及 Hessian 的30組 exact rational trace 控制全部相等，23非零（raw_control.py）。

## T1785｜十二個實際 Taylor jet 投影

採原始 v367_jets.json（內嵌原始 ZIP）及 v389_external_mixed_jet.json；兩個 H offdiag (1,3),(0,2) 採 half symmetric basis，同 V4.88。對 b,p,k,z,N,t sparse numerator P，將 loop monomial exponent lambda 分組。Feynman simplex shifts k−b,k−s，U=−yb−ws，J=y b²+w s²−U²。對 loop monomial，physical Gaussian moment factorial(h)/(4^(h/2)(h/2)!)，spectator moment (N/2)_m，j=total half Gaussian degree；乘 (−J)^j/j!，simplex y^a w^b integral a!b!/(a+b+2)!，radial −N/2。Taylor 收縮採原始 Fourier 負號及 multi-index factorial。所有運算 QQ exact。probe0 原始逐分項收縮完成；probe1 因初始工具執行超限改用 cache 合併相同 ext exponent 的係數 contraction（線性性恆等），從完整 probe0 checkpoint 繼續。12 rows 均驗證 N^0,N^1 消失、N²非零。

| group | original0 | mixed0 | original1 | mixed1 |
|---|---:|---:|---:|---:|
| g2 | -77/810 | 83/810 | 106/135 | 143/162 |
| g3 | -851/1620 | -79/1080 | 1889/1620 | 101/81 |
| g5 | -101/27 | -3577/900 | 1114/135 | 22289/2700 |
| sum | -157/36 | -63911/16200 | 16529/1620 | 28039/2700 |

full-D each row and dimensional blocks in gauge_certificate.json. Independent integration control: actual generic numerator + simplex on V4.89 probe gives both routes −N²(N+1)(11N+26)/(2880(N+2)), exactly equal to earlier original matrix interpolation + original denominator Taylor method. Seven selected monomial kernels compared against original unshifted denominator series, 7/7 equality. This does not independently validate all twelve full jet integrals.

## T1786｜四類積分部分合成

加入 V4.88 三類 subtotal，原始0 43/60、混合0 1654/2025、原始1 −77/810、混合1 −371/2160；差量 811/8100、−497/6480，isolated Laurent 42983/182250、−26341/145800。尚未加入 EH/AH/contact，不是完整 BV residual。不可由這些差量反推缺項。下一步：EH 背景 Hessian、AH、GB contact。可嘗試把 EH Hessian 的每個 Frobenius covector pair 以 rank-one contraction 分解，並採相同稀疏 Taylor integration kernel。

重現：在本目錄，PYTHONPATH 指向原始 zero_latest 及內嵌 v3671 提取後的 zero_latest，python raw_control.py；python project_gauge.py（已有 gauge_certificate.json 則從已完成 probe 續接，完整重算需移出證書）；python integration_control.py（需同級 v489_work/propagator_certificate.json 或從庫中 v489_rho_work 提取）。基礎外積及 Gaussian 積分為標準，具體 Hessian 降階列原創候選，首創未查。
