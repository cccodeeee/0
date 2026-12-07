# V4.90 審核
- 原始規範固定矩陣跡 30/30，23 nonzero；12/12 actual projections, 80 polarization components; full-D V4.89 end-to-end control 1/1, original denominator kernel 7/7.
- 初始 raw_control import 缺 verify_v367_engine_bounds，補原始嵌套 ZIP 的 PYTHONPATH 後通過；初始長時間執行 probe1 中斷，使用 probe0 checkpoint 與稀疏線性 cache 重啟 probe1 完成。未把中斷當完成。
- 本輪只完成 background gauge，EH/AH/contact 仍 OPEN。所有規約同 V4.89。兩種積分方法共享分子，僅一個完整探針交叉驗證；未獨立重算全部 12 個投影。原創首創性未確認。完整 BV、forest、全圈未證明。
