# 命题 C · 单向匹配与反向分量
# Proposition C · Reverse coupling from a one-way target

两份独立的 XeLaTeX 源文件与两份 PDF 的公式编号和页码相同。第 4 页给出完整假设，第 5–12 页为证明，第 13–14 页为数值检验与适用范围。文献比较见配套会话。
The two standalone XeLaTeX sources match the separately distributed PDFs. Page 4 states the hypotheses. Pages 5–12 give the proofs. Pages 13–14 give the numerical tests and limitations. The accompanying conversation compares related work.

## 文件 / Contents

- QK-Reverse-Coupling-ZH.tex, QK-Reverse-Coupling-EN.tex — 中文和英文报告 / Chinese and English reports
- comparison.pdf, figure.py — 可直接编译的矢量图及重绘程序 / embedded vector figure and plotting script
- checks/check_design.py, checks/check_blocks.py — 枚举、秩与符号核对 / enumeration, rank and symbolic checks
- checks/extra_checks.py — 有理数核验和变号定位 / exact early coefficients and numerical root finding
- checks/trajectory.py — 同步训练与直接训练的完整和分组计算 / dense and grouped integration of both flows
- checks/sample.csv, checks/trajectories.csv — 表格所用采样点和全部轨迹 / selected points and all sampled trajectories
- checks/*.log — 本次复跑输出 / outputs from this run
- checks/pilot_cut_audit.csv — 第 2 页引用的历史实验汇总，来自 QK-Theory-Checks 的 cut_audit.csv。该表只用于研究背景，下面的总体梯度流脚本不重训早期 Adam 实验。
  Historical summary for page 2, copied from cut_audit.csv in QK-Theory-Checks. The population-flow scripts below do not retrain the earlier Adam pilot.

## 复核 / Reproduction

在解压目录中使用 Python 3.12 和独立环境。先检查文件校验和。若需保留原始结果，可在副本上运行，仿真会覆盖两张轨迹 CSV。
Use Python 3.12 in a virtual environment. Check hashes before rerunning. Work on a copy to preserve the included CSVs, which the simulation overwrites.

```bash
sha256sum -c SHA256SUMS
cd checks
python3 -m pip install -r requirements.txt
python3 check_design.py
python3 check_blocks.py
python3 extra_checks.py
python3 trajectory.py
cd ..
```

预期结果为最难层秩 63，在原构造 γ = 0.2、α = 1280 时，联合流的 αG₅₁ 约为 0.325194，理论极限为 0.324372。直接流的绝对读数低于 1e-8。数值末位可能随环境变化。分组计算依赖对称性，在对称性被破坏后须使用 dense=True。
Expect rank 63 on the hardest comparisons. For the original design at γ = 0.2 and α = 1280, the joint flow gives αG₅₁ near 0.325194 with limit 0.324372. The direct value has magnitude below 1e-8. Last digits can vary by platform. Use dense=True for initializations breaking the symmetry.

## 编译 / Typesetting

重绘图是可选的。需要 DejaVuSans.ttf 和 DejaVuSans-Bold.ttf，默认路径为 /usr/share/fonts/truetype/dejavu，也可通过 DEJAVU_DIR 指定。报告需要 XeLaTeX、DejaVu Sans、中文 Noto Serif CJK SC 和 Noto Sans CJK SC、英文 Liberation Serif 和 Liberation Sans。
Redrawing the figure is optional. Set DEJAVU_DIR to the directory containing DejaVuSans.ttf and DejaVuSans-Bold.ttf if it differs from the Linux default above. The documents use XeLaTeX, DejaVu Sans, Noto Serif CJK SC and Noto Sans CJK SC for Chinese, and Liberation Serif and Liberation Sans for English.

```bash
python3 figure.py
for lang in ZH EN
do
  xelatex -halt-on-error "QK-Reverse-Coupling-$lang.tex"
  xelatex -halt-on-error "QK-Reverse-Coupling-$lang.tex"
done
```
