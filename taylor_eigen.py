# -*- coding: utf-8 -*-
"""
Flip 分支 —— 计算 A = J(E_*)|_{h=h_*} 的特征值与特征向量
============================================================
依据：原问题.md（同目录）

约定：
    - 所有 S, I, s, i 必须带下标 n 或 *，无独立变量。
    - 平衡点记号：S_star / I_star（即 S_*, I_*）。
    - Flip 分支点 h = h_* 满足：
        tr(A)  = 2 + h_* P
        det(A) = 1 + h_* P + h_*² Q
      其中 P, Q 不全为 0（非退化 Flip 需 P, Q ≠ 0）。

模型（含常数死亡率 d，仅出现在 g 方程）：
    f(S_n, I_n) = r*S_n*(1 - S_n/k) - β*S_n*I_n + μ*I_n + c*I_n/(b + I_n)
    g(S_n, I_n) = β*S_n*I_n - (d+μ)*I_n - c*I_n/(b + I_n)

输出：
    - 特征多项式  p(λ) = λ² - tr(A)·λ + det(A)
    - Flip 条件：p(-1) = 0  ⇔  4 + 2h_*P + h_*²Q = 0
    - 两根  λ_1 = -1,  λ_2 = tr(A) + 1 = 3 + h_*P
    - λ_1 = -1 对应特征向量 v_1
    - λ_2 = 3 + h_*P 对应特征向量 v_2
    - 结构化验证：(A+I)v_1 与 (A-λ_2I)v_2 的每个分量
    - LaTeX 形式

依赖：sympy
"""

import sympy as sp

# ============================================================
# 1. 符号定义
# ============================================================
S_star, I_star = sp.symbols('S_star I_star')
r, k, beta, mu, c, b, d = sp.symbols('r k beta mu c b d', positive=True, real=True)
h_star = sp.symbols('h_*', positive=True, real=True)
P, Q   = sp.symbols('P Q', real=True)
lam    = sp.symbols('lambda')    # 特征值占位

# ============================================================
# 2. A = J(E_*)|_{h = h_*}
# ============================================================
a11 = 1 + h_star*(r*(1 - 2*S_star/k) - beta*I_star)
a12 = h_star*(-beta*S_star + mu + c*b/(b + I_star)**2)
a21 = h_star*beta*I_star
a22 = 1 + h_star*(beta*S_star - (d + mu) - c*b/(b + I_star)**2)

A = sp.Matrix([[a11, a12],
               [a21, a22]])

# 一些常用表达式
trA   = sp.simplify(A.trace())
detA  = sp.simplify(A.det())
a22p1 = sp.simplify(a22 + 1)            # = 2 + h_*(βS* - (d+μ) - bc/(b+I*)²)
detAplusI = sp.simplify((A + sp.eye(2)).det())   # = det(A+I) = 1 + tr + det

# 显式紧凑记号
M = a12                                 # = h_*(-βS* + μ + bc/(b+I*)²)
N = a21                                 # = h_*·βI*
L = a22p1                               # = 2 + h_*(βS* - (d+μ) - bc/(b+I*)²)

print('=' * 72)
print('A = J(E_*)|_{h=h_*}')
print('=' * 72)
sp.pprint(A)
print()

print('=' * 72)
print('关键记号（用于紧凑表达）')
print('=' * 72)
print(f"  L := a22 + 1  =  {L}")
print(f"  M := a12      =  {M}")
print(f"  N := a21      =  {N}")
print(f"  (注意: a11 - (tr+1) = -L，即 a11 - λ_2 = -L)")

# ============================================================
# 3. 特征多项式与 Flip 条件
# ============================================================
char_poly = sp.expand((lam*sp.eye(2) - A).det())
print()
print('=' * 72)
print('特征多项式')
print('=' * 72)
print(f"  p(λ) = det(λI - A) = λ² - tr(A)·λ + det(A)")
print(f"  p(λ) = λ² - (2+h_*P)·λ + (1+h_*P+h_*²Q)")

p_at_m1 = sp.simplify(char_poly.subs(lam, -1))
print()
print('=' * 72)
print('Flip 条件  p(-1) = 0')
print('=' * 72)
print(f"  p(-1) = 1 + tr(A) + det(A) = 1 + (2+h_*P) + (1+h_*P+h_*²Q)")
print(f"        = 4 + 2 h_* P + h_*² Q")
print(f"  → Flip 分支条件：  4 + 2 h_* P + h_*² Q = 0")
print(f"  → 数值上等价于  det(A + I) = 1 + tr(A) + det(A) = 0")

# ============================================================
# 4. 特征值（Vieta 关系）
# ============================================================
lam1 = sp.Integer(-1)
lam2 = sp.simplify(trA + 1)   # = 3 + h_* P
print()
print('=' * 72)
print('特征值')
print('=' * 72)
print(f"  λ_1 = -1")
print(f"  λ_2 = tr(A) + 1 = {lam2}")
print(f"  检验 λ_1 + λ_2 = tr(A) ：{sp.simplify(lam1 + lam2 - trA) == 0}")
print(f"  检验 λ_1·λ_2 = det(A) (施加 Flip 条件后) ：{sp.simplify(lam1*lam2 - detA)}")

# ============================================================
# 5. 特征向量 —— 由 (A+I)v_1 = 0,  (A-λ_2 I)v_2 = 0 构造
# ============================================================
# 对 2×2 矩阵 (A+I) = [[a11+1, a12], [a21, a22+1]]，解 (A+I)v = 0。
# 由第 2 行：a21·x + (a22+1)·y = 0
#   取 y = a21, x = -(a22+1)   →   v_1 = ( -(a22+1),  a21 )^T
#   当 a21 ≠ 0 (本模型中 a21 = h_*·βI_* > 0) 时非平凡。
# 验证第 1 行：需 (a11+1)(a22+1) - a12·a21 = 0，即 det(A+I) = 0，正是 Flip 条件。

v1 = sp.Matrix([-(a22 + 1), a21])
v1 = sp.simplify(v1)

# 对  (A - λ_2 I) = [[a11-λ_2, a12], [a21, a22-λ_2]]
#   其中 a11-λ_2 = -a22-1 = -L,  a22-λ_2 = -a11-1
# 由第 1 行：(a11-λ_2)·x + a12·y = 0
#   即 -(a22+1)·x + a12·y = 0
#   取 x = a12, y = a22+1   →   v_2 = ( a12,  a22+1 )^T
# 验证第 2 行：需 a21·a12 - (a11+1)(a22+1) = 0，即 -det(A+I) = 0，Flip 条件。

v2 = sp.Matrix([a12, a22 + 1])
v2 = sp.simplify(v2)

# 验证：把 (A+I) v_1 和 (A - λ_2 I) v_2 的两个分量显式算出来
# 我们期望每个矩阵乘积的某个分量为 0（结构），另一分量为 ±det(A+I)
res1_first  = sp.simplify((A[0,0] + 1)*v1[0] + A[0,1]*v1[1])
res1_second = sp.simplify(A[1,0]*v1[0] + (A[1,1] + 1)*v1[1])

res2_first  = sp.simplify((A[0,0] - lam2)*v2[0] + A[0,1]*v2[1])
res2_second = sp.simplify(A[1,0]*v2[0] + (A[1,1] - lam2)*v2[1])

print()
print('=' * 72)
print('特征向量（直接由 (A+I)v=0 与 (A-λ_2 I)v=0 构造）')
print('=' * 72)
print(f"  v_1 = {tuple(v1)}")
print(f"  v_2 = {tuple(v2)}")

print()
print('=' * 72)
print('结构化验证  (A+I) v_1 与 (A-λ_2 I) v_2')
print('=' * 72)
print("  (A+I) v_1 的两个分量：")
print(f"    第 1 分量  = {res1_first}")
print(f"              = {sp.factor(res1_first)}")
print(f"    第 2 分量  = {res1_second}  （= 0，由构造保证）")
print()
print("  (A-λ_2 I) v_2 的两个分量：")
print(f"    第 1 分量  = {res2_first}  （= 0，由构造保证）")
print(f"    第 2 分量  = {res2_second}")
print(f"              = {sp.factor(res2_second)}")
print()
print(f"  det(A+I) 显式 = {sp.factor(detAplusI)}")
print()
print("  结论：在 Flip 条件 det(A+I) = 0 下，两式均为零向量，")
print("        即 A·v_1 = -v_1,  A·v_2 = (3+h_*P)·v_2 严格成立。")

# ============================================================
# 6. 显式展开 (a22+1) 与 v_1, v_2
# ============================================================
print()
print('=' * 72)
print('显式形式（与原问题符号对齐）')
print('=' * 72)
print(f"  L = a22+1 = 2 + h_* [ β S_* - (d+μ) - c b / (b+I_*)² ]")
print(f"  M = a12   = h_* [ -β S_* + μ + c b / (b+I_*)² ]")
print(f"  N = a21   = h_* β I_*")
print()
print(f"  v_1  =  ( -L,  N )^T")
print(f"  v_2  =  (  M,  L )^T")

# ============================================================
# 7. LaTeX
# ============================================================
print()
print('=' * 72)
print('LaTeX 形式（直接复制到 .md）')
print('=' * 72)

A_latex = (
    r"\begin{pmatrix}"
    r"1 + h_*\!\left[r\!\left(1-\dfrac{2S_*}{k}\right) - \beta I_*\right] & "
    r"h_*\!\left[-\beta S_* + \mu + \dfrac{c\,b}{(b+I_*)^{2}}\right] \\[10pt]"
    r"h_*\,\beta I_* & "
    r"1 + h_*\!\left[\beta S_* - (d+\mu) - \dfrac{c\,b}{(b+I_*)^{2}}\right]"
    r"\end{pmatrix}"
)

L_latex = (
    r"2 + h_*\!\left[\beta S_* - (d+\mu) - \dfrac{c\,b}{(b+I_*)^{2}}\right]"
)
M_latex = (
    r"h_*\!\left[-\beta S_* + \mu + \dfrac{c\,b}{(b+I_*)^{2}}\right]"
)
N_latex = r"h_*\,\beta I_*"

v1_latex = (
    r"\begin{pmatrix} -L \\[4pt] N \end{pmatrix} "
    rf"= \begin{{pmatrix}} -\!\left({L_latex}\right) \\[4pt] {N_latex} \end{{pmatrix}}"
)
v2_latex = (
    r"\begin{pmatrix} M \\[4pt] L \end{pmatrix} "
    rf"= \begin{{pmatrix}} {M_latex} \\[4pt] {L_latex} \end{{pmatrix}}"
)

print(f"  A = {A_latex}")
print()
print(r"  记号  L = " + L_latex + r", \quad M = " + M_latex + r", \quad N = " + N_latex)
print()
print(r"  特征多项式  p(\lambda) = \lambda^2 - (2+h_*P)\,\lambda + (1+h_*P+h_*^{2}Q)")
print()
print(r"  Flip 条件  p(-1) = 0 \;\Longleftrightarrow\; 4 + 2h_*P + h_*^{2}Q = 0")
print()
print(r"  特征值  \lambda_1 = -1,\quad \lambda_2 = 3 + h_*P")
print()
print(r"  v_1 \;(\text{for }\lambda=-1) = " + v1_latex)
print()
print(r"  v_2 \;(\text{for }\lambda=3+h_*P) = " + v2_latex)
print()
print("  验证（结构化）：")
print(r"  (A+I)\,v_1 = (-\det(A+I),\ 0)^{\!\top}")
print(r"  (A-\lambda_2 I)\,v_2 = (0,\ -\det(A+I))^{\!\top}")
print(r"  \;\Longrightarrow\; Flip 条件 \det(A+I)=0 时 v_1, v_2 严格为特征向量。")
