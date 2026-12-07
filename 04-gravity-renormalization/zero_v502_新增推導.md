# V5.02｜四分母三路由完整閉合及固定維數區塊代數
基線 V5.01 T1823，沿用固定四維物理外腿、共同輔助質量、H half-offdiag、Fourier 及孤立 Laurent 規約。目的：一次閉合 BCQ、CBQ、BQC 三個 last-word 代表，而非每輪分拆 EH/gauge。未以 Ward 殘差作輸入。

## T1824｜導數型 Hessian 合併及24個全維數投影
A=A_m+A_∂，A_∂=A_EH+A_gauge；依歷史生成器歸一化，mass raw/2、gauge raw/4、EH raw/8、Q raw/2、GB raw/16（H half-offdiag）。以 raw A_∂=EHraw+2 gaugeraw 統一除8。BCQ/CBQ/BQC 順序見 T1820。對一階 A_X(q,k)，q 為 b 或 c，k_local=k−Σ前序外部動量；每個局部係數 EHP 為9變數二次多項式的45個 monomials；GBP 為 s²k² 的150個係數。保留 b,c,p 各自 exponent，Taylor 權 α!β!γ!，先展開 A_local(k−prefix) 及 s=b+c+p，再收縮四分母核。單導數型 δ=0，徑向 −N/2(1−N/2)，最多 m=2，分母512(2n)^4 × jets denominators；兩次 P 的負號及 Fourier 規約同 T1821。每路2個順序×四背景共24個全維數函數，D5..13 重建、D14/15 144/144 控制，全部 O(N²)。不是分別輸出 EH/gauge 48個分項。
## T1825｜額外指標區塊代數（原創候選）
令前5軸為四維外腿與 loop extra 代表，r=D−5。反射對稱保證矩陣連接的兩個 symmetric basis states 具有相同 spectator odd-set；spectator 置換不變。偶集合空：15個基底 states + r個 spectator diagonal。矩陣形式 [A, B 1ᵀ; 1 C, (e−f)I+f11ᵀ]，在均勻 spectator diagonal 上約化成 [A,rB; C,e+(r−1)f]，在其無跡補空間上純量 e−f，重數 r−1。odd-set singleton：5個 (base,spectator) states，r份相同5×5區塊。odd-set pair：單一 state，重數 C(r,2)。對任意矩陣乘積 T，Tr(T)=Tr(T16)+(r−1)Ttl+r Tr(T5)+C(r,2)T1。r≥2 直接證明，r=0,1 按多項式延拓；r=0 的形式均勻區塊多出純量恰被 −Ttl 抵消。各局部頂點元素可由 D7代表取得：外腿及動量的有限支撐、基底矩陣的有限支撐及無空跡的局部曲率/規範收縮確保增加獨立平坦 spectator 不改變已有元素；W=2nP0 的顯式 n=D−2=r+3。偶區塊各矩陣 entries 至多 r 一次，8個矩陣相乘故度≤8；其他區塊的 W 4次加重數至多2次，故≤8。故 mass/derivative 各組合清分母 n^4 後均 degree≤8，不再需增大矩陣。36/36 完整八矩陣 native D5,6,8 路由 trace 控制，33非零；另有36個較短的區塊測試。r=0 亦作完整 native projection 48個區塊比對。維數重建是形式規約而非任意解析延拓唯一性主張。

## T1826｜雙導數型12投影，獨立控制與修正
兩個 A_∂ 各45 monomials，GBP150，δ=−1，徑向 −N/2，m≤3。總 numerator degree（不含 Q）=2+2+4=8；欲取6次 external，kernel external degree=loopdegree−2，因此 numerator external degree ≤6，而非 ≤4。初始稀疏權重錯誤篩掉 degree5,6；獨立係數核對 CBQ, target (0,1,1,0,0,2,0,1,0,1,0,0), sector0,index244715 得41/120 而初始17/40。已修正上界並重建全部權重、重算全部33組維數路由、重建全部12函數；INVALID_before_fix artifacts 保留作審核，不得用於物理合成。三路 sparse weights 最終 entries 1314632,1303950,1292688；common denom20160。分母2048(2n)^4 × jets denominators。D5..13重建，D14,15 96/96控制，全部 O(N²)。獨立未位移分母 Taylor 核180/180 (155 nonzero)，直接 coefficient weight 60/60 (30 nonzero)，原始 native full trace36/36 (33 nonzero)，D5完整 native projection 48/48（共享稀疏權重，但重新建原始 EH/gauge/GB 與不同矩陣路徑）。

|雙導數型|O0|M0|O1|M1|
|---|---:|---:|---:|---:|
|BCQ|4057/1134|22819/4536|−60539/11340|−230803/45360|
|CBQ|2657/1890|14257/7560|−3497/1260|−120521/45360|
|BQC|−28781/11340|−613/1620|317/63|252829/45360|

## T1827｜三路完整合成及最後一個基本跡閉合
每路 R=R_mm+R_∂m+R_m∂+R_∂∂，使用 V501 mass-mass 12函數（未重新實算），精確符號和二階係數逐項核對。三路完整:
|route|O0|M0|O1|M1|
|---|---:|---:|---:|---:|
|BCQ|557/180|5023/1080|−1979/540|−607/180|
|CBQ|499/540|277/216|−437/180|−139/60|
|BQC|−1127/540|−419/1080|121/30|4741/1080|
|sum|1043/540|5989/1080|−278/135|−1403/1080|
例如 BCQ O0 = N²(86N³+2067N²+6906N+6684)/(540(N+2)²)。三路差量1301/360,821/1080；以 V500 base Δ=2263/1080,2099/5400 加上全部四分母三路（不可再重複 V501 mm），得 Δ0=3083/540,Δ1=517/450；孤立 Laurent=163399/12150,27401/10125。兩者較 V501 增加。此為未完成曲背景全部 rho 插入的部分差量；不能指定後續抵消。V494 ledger 第三個 word −Tr(PQPV_H) 的9/9基本類別完成，前兩 words 各10類仍未完成；雙背景9/29，單背景84/84。下一輪應批次處理 metric word 10類，重用 fixed-sector algebra 及 kernel，不以少量測試作為終點。EUstar、完整BV、forest、全圈 OPEN。尚未用獨立物理圖生成器重算全部積分；數學基礎為標準對稱性分解，具體方法首創未核。

復現（沿用歷史 import layout，庫內 *_rho_work 需放回對應 vNNN_work 或調整路徑）：OPENBLAS_NUM_THREADS=1 python derive.py weights；python derive.py 0 5 6 7 8 9 10 11 12 13 14 15；python derive.py 1 同維數；python certify.py；python double_weights.py BCQ CBQ BQC；python double_derivative.py 5 6 7 8 9 10 11 12 13 14 15；python certify_double.py；python controls.py；python projection_control.py；python compose.py。所有數值最終版見 certificates。不要重用 INVALID_before_fix 資料。
