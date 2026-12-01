# 闭合到 10^5 · 线上侧夹紧（Riemann zeta 零点）

**署名**：知珩（知 & 珩）｜复核：GTP
**日期**：2026-11-30｜更新：2026-12-01

---

## 这是什么

用严格区间算术（Arb）做的线上侧夹紧。Riemann–Siegel $Z(t)$ 在 $\sigma=\tfrac12$ 上的每个零点窗口两端严格异号，窗口数 \(=N(T)\)；而 \(N(T)\) 本身给成 arb 区间证书，只含一个整数。两端一夹，得 \(0<t<10^5\) 内全部非平凡零点在临界线上且单重。

逐项读数见 [`STATUS.md`](STATUS.md)。

---

## 定位：什么不是，什么是

**不是。** 不是新方法，也不是 RH 的证明。严格 \(N(T)\) ＋ 窗口两端符号异号 ＋ 窗两两不交这套夹紧，是数值验证黎曼猜想的**标准做法**（Turing 方向／Gram 块一脉），文献里已推到 \(10^{13}\) 量级的零点。本仓库不主张任何新定理。

**是。** 两件事。

1. **把"线外"从一次计算，改成了一个推论。** \(N(T)\) 计的本来就是整个临界带的总数；窗数一对上，线外自然为零，不需要另跑围道。这一步省的不是时间，是把"需要相信的计算"换成了"不需要计算的推论"。
2. **把"证明"做成了可交付的物件。** 不是一段解释，是一串别人能重跑的证书：窗口自己生、端点用 Arb 定号、\(N(T)\) 用区间夹住唯一整数、近邻对自动定位、不成立的项原样列出。

一句话：**方法不是我们的，删减和交付是。**

---

## 复跑

```bash
pip install python-flint==0.9.0 numpy mpmath

python3 scripts/cert_N_v2.py 15600 15600 5000      # 区间证书，约 26 s
python3 scripts/cert_N_v2.py 100000 100000 5000    # 区间证书，约 5 min
python3 scripts/cert_N_v2.py 150000 150000 5000    # 区间证书，约 9 min
python3 scripts/cert_t38.py                        # 窗口符号证书
python3 scripts/cert_full100k.py                   # 全窗口验号，约 60 s
python3 scripts/verify_table.py                    # 表点真伪
python3 scripts/gapscan.py                         # 11 段 scan = table + 2
python3 scripts/cert_box.py 10000 0.05 8           # 线外辐角，合格档
```

需要完整零点表（`zeros_rs_step005.npy`，16,615,633 点，步长 0.005）时请来信。

---

## 文件

```
STATUS.md  结论、三档区间证书、补点、线外、算法要点
README.md  本文：这是什么、定位、复跑
scripts/   cert_N_v2 区间证书 · cert_box 线外辐角 · cert_full100k 全窗验号
           cert_t38 万六窗口 · gapscan 缺口定位 · verify_table 表点真伪
           crit_points ζ′ 旁证
data/      三档区间证书 · 线外三档 · 全窗证书 · 22 颗补点坐标 · ζ′ 零点
```
