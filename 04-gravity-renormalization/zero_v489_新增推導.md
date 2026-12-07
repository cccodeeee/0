# V4.89｜背景傳播線二階抵消反例與一般路由合併

基線 V4.88 T1781。沿用 T1757、T1766–1768、T1779 的 Fourier、共同質量、C_N、左 rho 導數及 fixed background split 規約。只驗證背景傳播線，未輸入 Ward 目標。

## T1782｜一般兩條傳播線路由等價

令 s=b+p,h=−s，M(q,k) 表示背景或量子度規 Hessian，row momentum −k、column k−q。因作用量兩次變分對稱，M(q,q−k)=M(q,k)^T。P=C⁻¹、Qhat 均為對稱矩陣。GB cubic V(A,q,l) 的兩內腿動量為 −l、l−q；由 GB cubic Gram(q,l)×D3(A_W,·,·) 可知 V 對兩矩陣腿對稱，且 V(A,q,q−l)=V(A,q,l)，因 W=span(q,l)^⊥ 不變。

背景路由 1 numerator tr(P M(b,k) P Q P V(H,h,k−s))，分母 shifts (−b,−s)。路由 2 numerator tr(P Q P M(b,k−p) P V(H,h,k−s))，shifts (−p,−s)。令 k'=s−k：M(b,k')=M(b,k−p)^T，V(H,h,k'−s)=V(H,h,k−s)，分母三因子互換。整體跡轉置並循環排列後完全相等。M 可為 EH、gauge、mass 各分項，質量分項的額外 μ 不變。

量子路由 1 numerator tr(P M(h,k) P Q P V(B,b,k+b))，shifts (+s,+b)；路由 2 將 M 放在 Q 後並取 k−p，V 不變，shifts (−p,+b)。令 k'=−b−k，則 M(h,k')=M(h,k−p)^T，V(B,b,k'+b)=V(B,b,k+b)，分母三因子互換。故同樣相等。

此證明需共用質量、平坦傳播 P 與 shift-invariant regularization/Taylor 積分規約。可先在收斂區域進行變數替換再解析延拓；不涵蓋任意破壞平移的硬截斷。每路 +1/2，兩路合計只需計算一路、乘 +1。原始控制 D4..8 × 6 組任意物理支撐整數 b,p,v,k,B,H × 4 類：Hessian transpose、GB reflection、GB symmetry、trace equality 共480/480，120 個 trace 中96非零。非數值推測，等價由上述變量替換證明。

## T1783｜背景 A_B 二階抵消反例

選 b=t e0,p=t e1,v=e1,B=e1e1ᵀ,H=e0e0ᵀ；δR=b² tr B−bᵀBb=t²。p·v=1 at t=1，不可省略 Qhat 的 scalar 項。此為固定四維支撐、真曲率、非共線動量。原始 EH、GB cubic 8 倍核、gauge/mass 4 倍核、Q2=2Qhat、W=2nP、n=N+2。由 T1766 gauge4 與 mass4 直接計算兩條各三分項，非 Ward 殘差推算。

有限重建證明：全外腿支於 e0,e1，O(D−2) 不變故 k=(x,y,z,0...) 可表示任意 loop，z²=|k_perp|²。GB cubic 對 loop 最高二次，EH/gauge Hessian 最高二次，mass 無 loop；分子屬於22維 x^a y^b z^c, a+b+c≤4,c even。使用 22 個滿秩點與兩個獨立控制點。維數上界需修正 T1767 的 p·v=0 理由：PQP=(p·v)P−LP−PL*，scalar term 也只保留兩個 P。每個 P 的 Frobenius 或 rank-one 部分至多兩個 spectator labels，總至多四個，B,H 固定前兩方向，不另增 label。固定 k 支於前三方向時，頂點所有非平坦腿與動量支撐有限；額外平坦 spectator 只傳遞指標，沒有空跡（同 T1767），按 equality patterns 分組的 multiplicity 為 (D−3) falling factorial，度數≤4。乘 n² 去分母，degree≤6。D3..9 唯一重建，D10 作獨立控制。非靠多維擬合猜測延拓。

8維×24點×6分項=1152 raw traces，96個獨立 loop 評估等式，D10 的132個係數亦通過。用原始分母 Taylor 展開與獨立 Feynman simplex 位移法（T1768）分別計算六個積分，6/6 相符。每條結果：

- R_EH=11 N²(N−14)(N+1)(N+4)/23040；N²=−77/2880。
- R_gauge=−N²(N+1)(11N+26)/(5760(N+2))；N²=−13/5760。
- R_mass=−11N²(N−2)(N+1)(N²+6N+4)/(23040(N+2))；N²=11/5760。

兩條合計 R_AB=−N²(N+1)(11N²+66N+104)/(960(N+2))，N²=−13/240，孤立 Laurent=−689/5400。反證 R_AB 一般 O(N³) 的猜想，未反證 O(N²)。V4.85 的抵消是指定 probe，不能省略一般實際 jets 的 EH/gauge/mass。

## 待辦及限制

實際 g2/g3/g5 的 EH、gauge、AH、GB contact 仍未計算，V4.88 的部分合計不改。上述新探針僅為判別抵消猜想而採用；下一階段須以單路由方法計算實際 jets。雙背景、EUstar、完整 BV、forest、全圈仍 OPEN。基礎轉置與變量替換是標準方法，具體應用及反例列候選，學術首創性未查。重現：依 V4.85 環境，python propagators.py, shifted_check.py, route_control.py, compose.py。符號解析 N 曾在臨時合成命令失敗，改以 locals={'N':N} 解析；無數值改動。
