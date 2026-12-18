# QK 联合分布的构造与复核

对应 QK-Joint-Law.md 和同名 PDF，所用数据均由脚本确定性生成。请在解压目录运行，保留 Python 的 assert 检查。生成脚本会重写同目录的 CSV。运行时无需网络。实测 Python 3.12、NumPy 2.3.5、SciPy 1.17.0。

```bash
python primary.py
python matching_check.py
python cycle_check.py
```

| 脚本 | 正文位置 | 核验范围 |
|---|---|---|
| primary.py | 3–11 和 22 页 | 导出主构造 A、B 的全部查询及翻转位置。核验秩、静态解、对偶、分类闭合、受限优化解、误选集合和翻转反事实。在慢时间中积分 B 的实际联合流。 |
| matching_check.py | 16–18 页 | 构造 C、D₀，核验符号条件矩与梯度闭合，积分修复时间并进行误差容限对照。 |
| cycle_check.py | 19 页 | 其中局部名称 A 和 B 对应正文 E 和 F。整数消元、条件矩、分组梯度与测试读数。primary.py 也会调用该文件的 exact_rank。 |

## 数据字典

- primary.csv 每行含查询 s1–s8、两份数据的翻转位置 A_i、A_j、B_i、B_j。所有列号为 1–8。正键即查询，负键把所列的两个位置各乘 −1。class 是 B 的训练类别。wrong_D、neg_N、ties_N、wrong_J_late 分别记录直接流严格错误列、核最优方向负分差列、核最优方向平局列、联合流晚期严格错误列。多列以空格分隔，空单元格表示空集。
- dynamics.csv 在 q0=1 的 B 上对第 5 页的 11 维块积分。tau 是总 logistic 导数权重的时间积分。R 是正文 R₀。errors 为 2048 项中的严格错误数量。new_errors 为 J 错且 D 对的项数。ratio_f_c 对应第 11 页的绝对比值。
- matching.csv 以 L=log(1/ε) 参数化。A_cross、B_cross 是变号处的两个积分坐标。log_t 用自然对数表示物理时间。该表其他列为第 18 页推导中的比值和余项。脚本中另打印的高阶常数供数值对照，正文只使用已证明的阶。

## 保证范围

整数枚举验证有限构造。对偶谱与数值积分使用浮点数。轨迹的长期行为、全体分布判据和宽度推广由正文解析证明。文件中没有对独立随机抽样或离散优化器作模拟推断。
