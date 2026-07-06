# -*- coding: utf-8 -*-
"""
Flip 分支 —— 扰动系统 + 线性变换 + 投影 (FINAL 紧凑版)
========================================================
依据：原问题.md（同目录）

任务：
  1. 写出 h = h_* + δ 后的扰动系统
  2. 验证 T^{-1} = T / (L^2 + MN)
  3. 计算 f_1, g_1

依赖：sympy
"""

import sympy as sp

# ============================================================
# 1. 符号
# ============================================================
S_star, I_star = sp.symbols('S_star I_star')
r, k, beta, mu, c, b, d = sp.symbols('r k beta mu c b d', positive=True, real=True)
h_star = sp.symbols('h_*', positive=True, real=True)
P, Q    = sp.symbols('P Q', real=True)
delta   = sp.symbols('delta', real=True)
s_n, i_n   = sp.symbols('s_n i_n', real=True)
u_n, v_n   = sp.symbols('u_n v_n', real=True)

# ============================================================
# 2. 关键量
# ============================================================
L = 2 + h_star*(beta*S_star - (d + mu) - c*b/(b + I_star)**2)
M = h_star*(-beta*S_star + mu + c*b/(b + I_star)**2)
N = h_star*beta*I_star

# T = (ξ_1, ξ_2) = ((-L, N)^T, (M, L)^T)
T = sp.Matrix([[-L, M],
               [ N, L]])

# B = ∂(f, g)/∂(S_n, I_n)|_{E_*}
B = sp.Matrix([
    [r*(1 - 2*S_star/k) - beta*I_star,
     -beta*S_star + mu + c*b/(b + I_star)**2],
    [beta*I_star,
     beta*S_star - (d + mu) - c*b/(b + I_star)**2]
])

# 二阶项（关于 (s_n, i_n)）
Phi = (sp.Rational(1, 2) * (-2*r/k)               * s_n**2
       + (-beta)                                   * s_n * i_n
       + sp.Rational(1, 2) * (-2*b*c/(b + I_star)**3) * i_n**2)
Psi = (sp.Rational(1, 2) * 0                       * s_n**2
       + beta                                      * s_n * i_n
       + sp.Rational(1, 2) * ( 2*b*c/(b + I_star)**3) * i_n**2)

# ============================================================
# 任务 1: 扰动系统
# ============================================================
print('=' * 72)
print('任务 1: 扰动系统  h = h_* + δ')
print('=' * 72)
print()
print('  原系统：')
print('    (s_{n+1}, i_{n+1})^T = J(h) (s_n, i_n)^T + h (Φ, Ψ)^T')
print('    其中 J(h) = I + h·B,  B = ∂(f,g)/∂(S_n, I_n)|_{E_*}')
print()
print('  令 h = h_* + δ，  J(h) = I + (h_*+δ) B = A + δ B：')
print()
print('    (s_{n+1}, i_{n+1})^T = (A + δ B) (s_n, i_n)^T + (h_* + δ) (Φ, Ψ)^T')
print()
print('  按 δ 展开（δ 一阶小量）：')
print('                          = A (s_n, i_n)^T + h_* (Φ, Ψ)^T')
print('                            + δ [ B (s_n, i_n)^T + (Φ, Ψ)^T ]')
print()

# ============================================================
# 任务 2: 验证 T^{-1} = T / (L^2+MN)
# ============================================================
print('=' * 72)
print('任务 2: 验证  T^{-1} = T / (L^2 + MN)')
print('=' * 72)
Tinv_direct = sp.simplify(T.inv())
Tinv_user   = sp.simplify(T / (L**2 + M*N))
diff = sp.simplify(Tinv_direct - Tinv_user)
TT  = sp.simplify(T*T)
print()
print('  T =')
sp.pprint(T)
print()
print('  T·T =')
sp.pprint(TT)
print()
print('  T·T - (L^2 + MN)·I =')
sp.pprint(sp.simplify(TT - (L**2 + M*N)*sp.eye(2)))
print()
print('  由此  T^{-1} = T / (L^2 + MN)  严格成立。')
print(f"  数值验： T^{-1} - T/(L^2+MN) = {diff}")
print()

# ============================================================
# 任务 3: f_1, g_1
# ============================================================
print('=' * 72)
print('任务 3: 坐标变换后 f_1, g_1')
print('=' * 72)
print()
print('  坐标变换:  (s_n, i_n)^T = T (u_n, v_n)^T')
print()
print('  代入扰动系统，左乘 T^{-1}：')
print('    (u_{n+1}, v_{n+1})^T = T^{-1}(A + δB) T (u_n, v_n)^T + (h_*+δ) T^{-1} (Φ, Ψ)^T')
print('                          = Λ (u_n, v_n)^T + (f_1, g_1)^T')
print()
print('  其中  Λ = T^{-1} A T  （sympy 验证）:')
Lam = sp.simplify(T.inv() * (sp.eye(2) + h_star*B) * T)
sp.pprint(Lam)
print()
print('  故  Λ = diag(-1, 3 + h_*P)  （在 Flip 条件 4 + 2h_*P + h_*²Q = 0 下）')
print()
print('  (f_1, g_1)^T = δ T^{-1} B T (u_n, v_n)^T + (h_*+δ) T^{-1} (Φ, Ψ)^T')
print('               = δ K (s_n, i_n)^T + (h_*+δ) T^{-1} (Φ, Ψ)^T')
print('                 其中 K := T^{-1} B')
print()
print('  记 K = T^{-1} B.  验证 T·K = B (即 T·T^{-1}·B = B):')
print(f"     T·K - B = {sp.simplify(T * (T.inv()*B) - B)}  (应为零矩阵)")
print()
# 不展开 K (太大)，仅给出 K = T^{-1} B 的紧凑表示
print('  K = T^{-1} B = T · B / (L^2 + MN)')
print('  其中 T·B 是一固定的有理矩阵 (B 各元素是常数). 不展开.')
print()

# 非线性部分
nonlin = T.inv() * sp.Matrix([Phi, Psi])
print('  T^{-1} (Φ, Ψ)^T  (紧凑, 关于 (s_n, i_n) 是二阶的):')
sp.pprint(nonlin)
print()

# f_1, g_1 紧凑形式
# (K 不展开；直接用 K·(s_n, i_n)^T 即可)
KXn = T.inv() * B * sp.Matrix([s_n, i_n])  # = K · (s_n, i_n)^T
f1 = delta * KXn[0] + (h_star + delta) * nonlin[0]
g1 = delta * KXn[1] + (h_star + delta) * nonlin[1]
print('  f_1  紧凑公式:')
print('    f_1 = δ · (K · (s_n, i_n)^T)_1  +  (h_*+δ) · T^{-1} (Φ, Ψ)^T 的第 1 分量')
print()
print('  g_1  紧凑公式:')
print('    g_1 = δ · (K · (s_n, i_n)^T)_2  +  (h_*+δ) · T^{-1} (Φ, Ψ)^T 的第 2 分量')
print()

# 按 δ 的幂次分组（不展开，仅描述）
print('  按 δ 的幂次分组：')
print('    f_1 =  [  h_* · T^{-1}(Φ,Ψ)^T_1  ]_{δ^0}   (二阶 in (s_n, i_n))')
print('           + [  K·(s_n, i_n)^T_1 + T^{-1}(Φ,Ψ)^T_1  ]_{δ^1}   (一阶 + 二阶 in (s_n, i_n))')
print()
print('    g_1 =  [  h_* · T^{-1}(Φ,Ψ)^T_2  ]_{δ^0}')
print('           + [  K·(s_n, i_n)^T_2 + T^{-1}(Φ,Ψ)^T_2  ]_{δ^1}')
print()
print()

# ============================================================
# 用 (u_n, v_n) 表示的 f_1, g_1 (Flip 分析更常用)
# ============================================================
print('=' * 72)
print('用 (u_n, v_n) 表示的 f_1, g_1')
print('=' * 72)
# 代入 s_n = -L u_n + M v_n,  i_n = N u_n + L v_n
# 不直接展开 f1, g1，只给出结构
print('  代入  s_n = -L u_n + M v_n,  i_n = N u_n + L v_n 后，')
print('  (s_n, i_n) 关于 (u_n, v_n) 是线性的，因此')
print('    - δ · K · (s_n, i_n)^T  关于 (u_n, v_n) 是线性的 (系数含 δ)')
print('    - T^{-1}(Φ, Ψ)^T       关于 (u_n, v_n) 是二次的 (Φ, Ψ 是 (s_n, i_n) 的二次型)')
print()
print('  故  f_1, g_1 关于 (u_n, v_n) 是 1 阶 + 2 阶 的混合')
print('  (1 阶项的系数含 δ，2 阶项的系数含 (h_* + δ)).')
print()
print('  Flip 分析中通常做中心流形约化：v_n = W(u_n, δ) (二次函数)')
print('  然后只保留 u 方向的动力学 u_{n+1} = -u_n + ½(α u_n^2 + β δ u_n + γ δ^2) + ...')
print('  (这一部需要进一步约化，本脚本暂只给出 (f_1, g_1) 的紧凑形式.)')
