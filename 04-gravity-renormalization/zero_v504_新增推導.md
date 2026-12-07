# V5.04｜局部 EH 四次頂點、鬼場選擇律與矩形區塊

基線 V5.03 T1831 / Z-1656；沿用固定四維外腿、線性 split、共同輔助質量 μ、H half-offdiag、七導數 Fourier 負號、孤立 Laurent 106/45。直接讀取 V503 完整庫中的 V481、V487、V494、V503 原始推導與配置清單；實算 jets 使用已歸檔 V367.1 原始與 V389 混合資料。不用 Ward 目標反推。

## T1832｜A_HB V_C 局部二階背景投影

第一基本跡 μ Tr(P A_H P Q P V)，B=g2 落在 A_H，C=g3 落在 V。EH 四次動量頂點總齊次次數2。令 b 為 B 動量，a 為 B+H 合併動量，k 為內腿動量。任一 |α|=2 的係數 [b^α]A_HB(b,a-b,k) 與 a,k 無關（齊次二次多項式）；因此可設 a=k=0，不是近似，也未把 B 導數置零。設 B(x)=Σ B_α x^α，局部矩陣為 Σ α! [b^α]A_HB(B_α,H;b,-b,0)。offdiag 混合單項以 f(e_i+e_j)-f(e_i)-f(e_j)+f(0)，對角以二階中心差分除2。

在 a=k=0 只有 B,H 為兩個導數腿，內腿為常數。T1818 EH 密度 D(g)=√det g (g^-1)^⊗3 的混合導數 D''_{X,Y} 與兩個第一類 Christoffel C(B,b)、C(H,-b) 收縮。用預先構造的六指標 tensor T_{mnrasb}=C(B)_{ams}C(H)_{bnr}-C(B)_{amn}C(H)_{brs}+(B↔H)，再與 D'' 的10個三矩陣張量積項收縮。raw normalization 與 V500 EH 原始曲率生成器相同。程式以保守絕對和界 <2^53 才使用 binary64 整數精確 einsum，結果轉整數；原始曲率生成器作局部抽樣控制。原始、混合各兩探針在 D5、D7 各1個非零背景單項，分別核對動量改變後 b^α 係數不變、零內腿原始頂點相等，共16控制。初始完整 plane 及一般密度收縮兩次逾時，不列為成功；改用專門的6指標收縮才完成。

其餘三分母 shifts (0,-c,-c-p)，對 V_C 的 GB raw8 以外動量 c、迴圈 k 建立 GBP=150 係數，Qraw2 使用 ξ2 的有效一階 jet。EH raw8、GB raw8、Qraw2、H half，除 256(2n)^3 da dv dq（n=D-2），七導數 Fourier 負號。B 的 α! 已在局部矩陣中收縮，C、ghost 有效 jet 的 factorial 各自保留。徑向 -N/2，額外矩 m=0,1 的因子 (N/2)_m。清 n^3 後每個16區塊的六矩陣（3個 W 與3個局部頂點）各至多一次 r=D-5，其他區塊總重數及 W 次數≤6，故 degree≤6；D5..11 重建，D12,13 16/16 holdouts。D5 native 完整矩陣8/8 sector controls，非獨立全部物理積分。

|background|probe|sector m=0|sector m=1|R(N)|N²|
|---|---:|---|---|---|---:|
|original|0|0|2N/(N+2)|-N³/(2(N+2))|0|
|mixed|0|0|N/(N+2)|-N³/(4(N+2))|0|
|original|1|0|-4N/(N+2)|N³/(N+2)|0|
|mixed|1|0|-4N/(N+2)|N³/(N+2)|0|

四個指定投影實算 O(N³)，不是任意極化或所有局部 EH 圖的普遍定理。係數清 n³ 後由精確度數上界唯一重建。N²差量不變。

## T1833｜R_HB V_C 的結構性零值

從 T1749 之 R_H：R(h)=-a_D∫[C_g(η,L_ζ h)+C_g(h,L_ζ η)]。C_g 是純代數配對，不含背景導數；R_HB 的 B 標記只改變配對 C'_B。每個 Lie 導數恰為一階微分，故 momentum conservation 後的總動量與個別鬼動量最多一次。更明確：Qhat_B(H,X;ζ)=(b+r)·ζ C'_B(H,X)-C'_B(H,T(r,Xζ))-C'_B(X,T(r,Hζ))（r=內鬼動量；T(r,w)=rwᵀ+wrᵀ）。在 R_HB V_C 圖取迴圈動量從 V_C 一端出發，所有其他局部頂點與三條分母只依賴 c,p,k；b 只與 H 的 h=-b-c-p 合併於 R_HB。因而 deg_b≤1，對 B=g2 的二階 Taylor jet 投影恆為0。原 V494 選擇律僅排除了 C=g3 同 RH 頂點，未排除此配置；此次補上，不計作新的數值物理積分。24個有限差分矩陣配對控制，並非原始全圖重算。此結論比 O(N³) 更強：在所選 jets 下全維數恆零。新記錄仍保留29類歷史分母，其中一類證明零，避免變更分母使完成度失真。

## T1834｜鬼場—度規矩形矩陣固定區塊及 V_BC 交接

取物理4維與迴圈第5軸為 active 空間 U=R^5，額外 r=D-5 spectator 空間 S。鬼場向量 U⊕S；對稱度規 Sym²(U⊕S) 包含 active 15維、spectator trace 1維、單 spectator 指標 U⊗S、spectator traceless sector。R_H: vector→tensor，J:tensor→vector，M^{-1}:vector→vector 在 spectator 反射及置換下等變。對單軸反射，兩個不同 spectator 指標的張量與向量的奇偶模式不同，不能互相映射；spectator traceless diagonal 也不能與 active 向量或單 spectator 向量耦合（置換對稱）。因此僅有兩組矩形區塊：R_0 16×5、J_0 5×16、G_0 5×5；R_1 5×1、J_1 1×5、G_1 1×1，後一組重數 r。用 spectator diagonal 的共同分量為第16座標（不是歸一化跡），R_0 末行等於代表元 R_{aa,U}，J_0 末列為 r J_{U,aa}。tensor→tensor 的16、5區塊沿用 V502。對含一段 R G J 的任何合規跡，有 Tr T=Tr T0+r Tr T1；原本 spectator traceless 與雙 spectator sector 的貢獻恆零。D≥7 直接證明，r=0,1 用相應缺失 sector 或多項式延拓。此為結構性恆等式，未要求 R、J 互為轉置。144組精確合成矩形跡核對全部通過且非零（D7..12、兩個插入順序）；使用隨機等變矩陣，不是實際鬼場物理圖。今後九個鬼場非零候選類別可共用此降階。

V_BC 最後 metric 局部四次 GB 頂點仍未實算。可利用二階 Lovelock Euler 密度，固定輸出腿 Y，另一量子腿 X 的動量 l，將局部算子寫為 Σ_{j=0}² U_j(x)[l^⊗j]；背景 B(x), C(x) 分別2、3次。總導數4，故每個 U_j 為 (5-(4-j))=1+j 次齊次 x 多項式。可分別使用4、10、20個齊次單項係數，保留各 j 的動量分量；l=-k-t,t=b+c 在局部 jets 上作合併 Taylor，不能把背景導數 b,c 直接都替成 t。這只是可證明的有限空間上界和下一階段實作方案；尚未構造 U_j 或做積分。不可宣稱 V_BC 零。

## 交接

單背景84/84（沿用）。雙背景19/29（metric9/10、ghost1/10以恆零證明閉合、contact9/9），共2類新閉合。仍剩 metric V_BC 一類、鬼混合九類；本輪未完成所有剩餘類別，主要障礙是真正的局部 GB 四次頂點需要保留不同背景梯度、鬼混合需要構建矩形物理頂點，非單純沿用四分母結果。部分 Δ0=6389/540、Δ1=2759/900；孤立 Laurent 338617/12150、146227/20250。無變動，不是完整 BV 殘差。EUstar、完整 BV、forest、物理 EH 二圈及 all-loop OPEN。學術首創性未確認。復現：python v504_work/metric_local.py，python v504_work/ghost_blocks.py（需歷史 v*_work 與 V367.1 raw 模組）；庫內 v504_rho_work 對應。原始錯誤／中斷日誌保留。
