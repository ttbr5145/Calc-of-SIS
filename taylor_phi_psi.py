# -*- coding: utf-8 -*-
"""
泰勒展开 —— 计算 φ(S_n, I_n) 和 ψ(S_n, I_n)
=============================================
依据：原问题.md（同目录下）

模型（含常数死亡率 d，仅出现在 g 方程）：
    s_{n+1} = s_n + h * f(S_n, I_n)
    i_{n+1} = i_n + h * g(S_n, I_n)
    f(S_n, I_n) = r*S_n*(1 - S_n/k) - β*S_n*I_n + μ*I_n + c*I_n/(b + I_n)
    g(S_n, I_n) = β*S_n*I_n - (d+μ)*I_n - c*I_n/(b + I_n)

约定：所有 S, I, s, i 必须带下标 n 或 *，无独立变量。
平衡点记号：S_star / I_star（即 md 中的 S_*, I_*）。

输出：
    - 一阶、二阶偏导（在 E_* = (S_*, I_*) 处）
    - J(E_*) 矩阵（含 "1+" 在对角线）
    - φ(S_n, I_n), ψ(S_n, I_n) 的二阶展开（系数在 E_* 取值，大写自变量）
    - Φ(s_n, i_n), Ψ(s_n, i_n)：把 (S_n-S_*), (I_n-I_*) 直接代为 s_n, i_n
    - 完整离散方程 (s_{n+1}, i_{n+1})^T = J (s_n, i_n)^T + h (Φ, Ψ)^T
    - LaTeX 形式（方便直接复制到 markdown）

依赖：sympy
"""

import sympy as sp

# ============================================================
# 1. 符号定义（全部带下标 n 或 *，无独立变量）
# ============================================================
S_n, I_n = sp.symbols('S_n I_n')
S_star, I_star = sp.symbols('S_star I_star')   # 平衡点 E_* = (S_*, I_*)
h, r, k, beta, mu, c, b, d = sp.symbols(
    'h r k beta mu c b d', positive=True, real=True
)

# ============================================================
# 2. 模型 f, g（与 md 第 2 节一致）
# ============================================================
f = r*S_n*(1 - S_n/k) - beta*S_n*I_n + mu*I_n + c*I_n/(b + I_n)
g = beta*S_n*I_n - (d + mu)*I_n - c*I_n/(b + I_n)

# ============================================================
# 3. 一阶偏导
# ============================================================
f_S = sp.diff(f, S_n); f_I = sp.diff(f, I_n)
g_S = sp.diff(g, S_n); g_I = sp.diff(g, I_n)

# ============================================================
# 4. 二阶偏导
# ============================================================
f_SS = sp.diff(f, S_n, 2)
f_SI = sp.diff(f, S_n, I_n)
f_II = sp.diff(f, I_n, 2)
g_SS = sp.diff(g, S_n, 2)
g_SI = sp.diff(g, S_n, I_n)
g_II = sp.diff(g, I_n, 2)

# ============================================================
# 5. 代入 E_* = (S_*, I_*)
# ============================================================
sub = [(S_n, S_star), (I_n, I_star)]
f_S_e  = sp.simplify(f_S.subs(sub))
f_I_e  = sp.simplify(f_I.subs(sub))
f_SS_e = sp.simplify(f_SS.subs(sub))
f_SI_e = sp.simplify(f_SI.subs(sub))
f_II_e = sp.simplify(f_II.subs(sub))
g_S_e  = sp.simplify(g_S.subs(sub))
g_I_e  = sp.simplify(g_I.subs(sub))
g_SS_e = sp.simplify(g_SS.subs(sub))
g_SI_e = sp.simplify(g_SI.subs(sub))
g_II_e = sp.simplify(g_II.subs(sub))

# ============================================================
# 6. 输出
# ============================================================
def section(title, body):
    print()
    print('=' * 64)
    print(title)
    print('=' * 64)
    print(body)

section('一阶导 在 E_*',
    f"  f_{{S_n}}(E_*) = {f_S_e}\n"
    f"  f_{{I_n}}(E_*) = {f_I_e}\n"
    f"  g_{{S_n}}(E_*) = {g_S_e}\n"
    f"  g_{{I_n}}(E_*) = {g_I_e}")

section('二阶导 在 E_*',
    f"  f_{{S_n S_n}}(E_*) = {f_SS_e}\n"
    f"  f_{{S_n I_n}}(E_*) = {f_SI_e}\n"
    f"  f_{{I_n I_n}}(E_*) = {f_II_e}\n"
    f"  g_{{S_n S_n}}(E_*) = {g_SS_e}\n"
    f"  g_{{S_n I_n}}(E_*) = {g_SI_e}\n"
    f"  g_{{I_n I_n}}(E_*) = {g_II_e}")

# ============================================================
# 7. 偏差  s_n = S_n - S_*,  i_n = I_n - I_*
# ============================================================
s_n = S_n - S_star
i_n = I_n - I_star

# ============================================================
# 8. φ, ψ（二阶，系数在 E_* 取值，大写自变量 S_n, I_n）
# ============================================================
phi = (sp.Rational(1, 2) * f_SS_e * s_n**2
       + f_SI_e * s_n * i_n
       + sp.Rational(1, 2) * f_II_e * i_n**2)
psi = (sp.Rational(1, 2) * g_SS_e * s_n**2
       + g_SI_e * s_n * i_n
       + sp.Rational(1, 2) * g_II_e * i_n**2)

section('φ(S_n, I_n)  紧凑形式',
    f"  φ = ½·f_{{S_n S_n}}·(S_n - S_*)² + f_{{S_n I_n}}·(S_n - S_*)(I_n - I_*) + ½·f_{{I_n I_n}}·(I_n - I_*)²\n"
    f"    = ½·({f_SS_e})·(S_n - S_*)² + ({f_SI_e})·(S_n - S_*)(I_n - I_*) + ½·({f_II_e})·(I_n - I_*)²\n"
    f"    = {sp.simplify(phi)}")

section('ψ(S_n, I_n)  紧凑形式',
    f"  ψ = ½·g_{{S_n S_n}}·(S_n - S_*)² + g_{{S_n I_n}}·(S_n - S_*)(I_n - I_*) + ½·g_{{I_n I_n}}·(I_n - I_*)²\n"
    f"    = ½·({g_SS_e})·(S_n - S_*)² + ({g_SI_e})·(S_n - S_*)(I_n - I_*) + ½·({g_II_e})·(I_n - I_*)²\n"
    f"    = {sp.simplify(psi)}")

# ============================================================
# 9. Φ, Ψ（小写自变量 s_n, i_n）
#    由于 s_n ≡ S_n - S_*, i_n ≡ I_n - I_*，把 φ,ψ 中
#    (S_n - S_*) 直接代为 s_n, (I_n - I_*) 直接代为 i_n
#    二阶系数在 E_* 取值后是常数，可直接用 s_n, i_n 重建
# ============================================================
Phi = (sp.Rational(1, 2) * f_SS_e * s_n**2
       + f_SI_e * s_n * i_n
       + sp.Rational(1, 2) * f_II_e * i_n**2)
Psi = (sp.Rational(1, 2) * g_SS_e * s_n**2
       + g_SI_e * s_n * i_n
       + sp.Rational(1, 2) * g_II_e * i_n**2)

section('Φ(s_n, i_n)  紧凑形式',
    f"  Φ = ½·f_{{S_n S_n}}·s_n² + f_{{S_n I_n}}·s_n·i_n + ½·f_{{I_n I_n}}·i_n²\n"
    f"    = ½·({f_SS_e})·s_n² + ({f_SI_e})·s_n·i_n + ½·({f_II_e})·i_n²\n"
    f"    = {sp.simplify(Phi)}")

section('Ψ(s_n, i_n)  紧凑形式',
    f"  Ψ = ½·g_{{S_n S_n}}·s_n² + g_{{S_n I_n}}·s_n·i_n + ½·g_{{I_n I_n}}·i_n²\n"
    f"    = ½·({g_SS_e})·s_n² + ({g_SI_e})·s_n·i_n + ½·({g_II_e})·i_n²\n"
    f"    = {sp.simplify(Psi)}")

# ============================================================
# 10. J(E_*)  1 + h·∂ 形式
# ============================================================
J = sp.Matrix([
    [1 + h*f_S_e, h*f_I_e],
    [h*g_S_e,     1 + h*g_I_e]
])

print()
print('=' * 64)
print('J(E_*)  矩阵  (1 + h·∂ 形式)')
print('=' * 64)
sp.pprint(J)
print()
print(f"  J11 = {sp.simplify(J[0, 0])}")
print(f"  J12 = {sp.simplify(J[0, 1])}")
print(f"  J21 = {sp.simplify(J[1, 0])}")
print(f"  J22 = {sp.simplify(J[1, 1])}")

# LaTeX
print()
print('=' * 64)
print('LaTeX 形式（直接复制到 .md）')
print('=' * 64)
print(f"  φ  = {sp.latex(sp.simplify(phi))}")
print()
print(f"  ψ  = {sp.latex(sp.simplify(psi))}")
print()

# Φ, Ψ 的 LaTeX 手动构造（用 s_n, i_n 表达，与 sympy 输出数学等价）
Phi_latex = (r"-\frac{r}{k}s_{n}^{2} - \beta\, s_{n} i_{n}"
             r" - \frac{c\,b}{(b+I_{*})^{3}}\, i_{n}^{2}")
Psi_latex = (r"\beta\, s_{n} i_{n}"
             r" + \frac{c\,b}{(b+I_{*})^{3}}\, i_{n}^{2}")
print(f"  Φ  = {Phi_latex}")
print()
print(f"  Ψ  = {Psi_latex}")
print()
print(f"  J(E_*) = {sp.latex(J)}")

# 验证：完整离散方程
print()
print('=' * 64)
print('完整离散方程  (s_{n+1}, i_{n+1})^T = J (s_n, i_n)^T + h (Φ, Ψ)^T')
print('=' * 64)
S_next = J[0, 0]*s_n + J[0, 1]*i_n + h*Phi
I_next = J[1, 0]*s_n + J[1, 1]*i_n + h*Psi
print(f"  s_{{n+1}} = {sp.expand(S_next)}")
print(f"  i_{{n+1}} = {sp.expand(I_next)}")
