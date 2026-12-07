# V5.03｜第一基本跡批次推進：8/10 類閉合

基線 V5.02 T1827 / Z-1652。固定四維物理外腿、共同輔助質量 μ、線性 split、H half-offdiag、Fourier 與孤立 Laurent 106/45 規約。原始分類依 V4.94 structure_certificate.json。B=g2、C=g3。未用 Ward/BV 殘差指定新係數。本輪新增八個完整基本類別，第一基本跡由0/10至8/10，總雙背景9/29至17/29。

## T1828｜第一基本跡的共用動量與極化交換

原 R_metric=μ Tr(P A_H P Q P V)（已合併 T1796 的兩個轉置 word）；∂B∂C 後 V 必至少一標記。排除 C 在 A_H 且 B 在 V 的選擇律恆零配置（T1797）。10類可分2類 Q_X V_Y、6類 P_X V_Y、1類 A_HB V_C、1類 V_BC。後兩類是局部四次頂點，尚未積分。

對 Q_X V_Y，t 為 GB 背景動量，r 為 X 與鬼場 p 的合併動量，s=t+r。Q_X 的 transport 用 r·v，Lie 項用原 p；用 T1804 effective Taylor matrix 保留導數而不直接把 p 替成 r。EH 交換 T1789/T1790：反射 k→−k，EH 的外動量 −s 變 s，GB 外動量 t 變 −t，GB cubic 對該符號及內腿反射不變。Q_X 同時反射其兩個外源動量時為奇函數；交換公式的額外負號與此抵消，故使用原 Q_X。分母 shifts −t,−s 交換 Feynman 參數不改既有三分母核。AH 用 H raw，GB 用 Y 的 jets，Q_X 用 effective 矩陣。AH EHP 的 s_i 展開為 t_i+r_i；GBP 的 external pair 直接用 t，loop pair 不變。權 α!β!，其中 β 已是合併有效矩陣的 jet exponent。規約 raw EH/8,Q/2,GB/8,H/2，乘 Fourier 負號；共除256(2n)^3×jets denominators，n=D−2。徑向 −N/2，sector factor (N/2)_m。以 D7 固定區塊算法取原始/混合各兩探針。清 n^3 後六個矩陣（W及局部頂點各三）之16區塊至多一次 r（此處區塊變數 r=D−5）；其他區塊 W 至多三次、重數至多二次，故度≤6。D5..11 重建，D12,13 48/48 controls。

|term|O0|M0|O1|M1|
|---|---:|---:|---:|---:|
|A_H Q_C V_B|−23/30|−55/36|137/30|49/10|
|A_H Q_B V_C|2/9|239/180|8/15|443/360|

八個 R/N² 在 N=0 有限；完整有理函數見 certificate.json。V5Q0 回歸 V4.92 g5 四投影、D5..13 共36/36。以 D5 原始 EH/GB 係數生成器直接矩陣乘法（不使用 D7 區塊），8×3=24/24 native projected blocks；共用有效 Q 與 Taylor 權，非完整獨立物理圖生成器。最初 d10 保守 float exact 界觸發 assert，改按整數界使用 int64 或 Python 整數乘法，保留 d5..9 的已通過 exact bound 資料。符號解析 N 使用 locals。

## T1829｜六類四分母圖共用三路由

X 是傳播線背景，Y 是 GB 背景，b,c,p 分別為 X,Y,ghost 動量，h=−s=−b−c−p。三個代表：BHQ=Tr(P A_X P A_H P Q P V_Y)，HBQ=Tr(P A_H P A_X P Q P V_Y)，HQB=Tr(P A_H P Q P A_X P V_Y)。shifts 分別 (0,−b,c+p,c)、(0,s,c+p,c)、(0,s,b+c,c)。從 GB 端取 k，A(q,k_local) 的 row/col 動量 −k_local,k_local−q；k_local=k−prefix。最後 V_Y 的 row momentum −(k+c)，其 cubic Gram 可等價用 (c,k)（k+c 反射/平移於 span(c,k) 不變）。每個代表已包含原 metric word 的轉置合併，不額外乘2。P_X 負號使 μ Tr 變 −μ Tr；七階 Fourier 負號抵消，與 V502 四分母的分子權正號一致。B,C 交換用 X=g2,Y=g3 及 X=g3,Y=g2，並非交換已收縮數值。

用 A_X=A_mass+A_partial，A_partial=EH+gauge。AH 永遠只為 EH，不含 gauge/mass。mass raw=2C'_X，A_partial raw=EHraw+2gaugeraw（除8），AHraw/8，Qraw/2，GBraw/8，Hraw/2。mass×AH 的整體分母512(2n)^4×jet denominators，δ=0，徑向 −N/2(1−N/2)，m≤2。partial×AH 的分母2048(2n)^4×jet denominators，δ=−1，徑向 −N/2，m≤3。α!β!γ! 必各自保留。對三組 shifts 直接使用 T1814 Feynman simplex 核，δ=−1 時 numerator external degree≤6，沿用已修正 V502 上界，不刪 degree5,6。固定區塊清 n^4 後 degree≤8（T1825），D5..13 重建，D14,15 controls。質量24個 full-D R，144/144 controls；導數24個 full-D R，192/192 controls。初次 mass run 於 D10 停止，三路並行補齊；dd 於 D8、D12 停止，沿用已存稀疏權重續算至 D15。無未完成維數被算作成功。三路 dd 權重 nonzero entries 1003138,1045852,1049430；mass/derivative 皆保留完整 exact rational sector。

## T1830｜六類完整積分及獨立控制

|route|term|O0|M0|O1|M1|
|---|---|---:|---:|---:|---:|
|BHQ|A2V3|41/60|923/360|13/12|137/90|
|HBQ|A2V3|−2/45|−443/180|−113/60|−431/180|
|HQB|A2V3|−5/18|11/6|−44/9|−91/20|
|BHQ|A3V2|−7/60|139/120|73/180|131/180|
|HBQ|A3V2|13/9|137/90|−403/180|−85/36|
|HQB|A3V2|157/90|827/180|16/15|107/72|
|sum||103/30|829/90|−581/90|−401/72|

48分項及24合成函數全部 O(N²)，見 mass4_certificate.json, dd_certificate.json, composition.json。獨立未位移分母 Taylor 核156/156（131 nonzero）；直接 dd 權重72/72（25 nonzero）；原始曲率 raw EH、GB cubic、獨立 gauge 直接運算與固定區塊跡54/54（48 nonzero），測 D5,6,8、三組非共線整數向量、三路、兩類組合。這些控制不等於所有實際 full-graph 的獨立積分重算。D5 的24個 native projected blocks 是 T1828 兩類，非六類四分母。

## T1831｜部分合成與交接

本輪8類合計 O0=26/9、M0=811/90、O1=−61/45、M1=101/180；mixed−original=551/90、23/12。加 V502 的 Δ0=3083/540, Δ1=517/450，得新部分 Δ0=6389/540、Δ1=2759/900；孤立 Laurent 106/45 倍=338617/12150、146227/20250。兩差量增加，無法據此預測完整 BV 抵消。單背景84/84；雙背景17/29（metric8/10、ghost0/10、contact9/9）。metric 剩 A_HB V_C、V_BC 兩類；二者有三個傳播分母但局部 EH/GB 四次頂點不同於四分母，不得用已完成 A_X A_H 的乘積代替。須保留 B,C 及 H 各自導數，先在局部頂點作齊次係數與原始曲率核對，再用相同三分母 Gaussian 核。尚有 ghost10 類、EUstar N²、完整 BV、forest、物理 EH 二圈與 all-loop 重整化未證明。學術首創性未確認；標準 Feynman simplex、矩陣轉置、外積及 Gaussian 為既有方法，具體資訊商應用列候選。

復現：依歷史目錄 v482_base、v490_work、v491_work、v496_work、v497_work、v502_work 等；庫內 *_rho_work 對應。OPENBLAS_NUM_THREADS=1 python metric_q.py 5 ... 13；python certify.py；python native_control.py；python metric_four_mass.py 5 ... 10；python mass4_resume.py；python certify_mass4.py；python metric_four_derivative.py（自動略過既有完整 dimension files）；python certify_dd.py；python compose.py；python controls.py。所有原始收縮及精確重建證書保存。
