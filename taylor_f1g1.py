# -*- coding: utf-8 -*-
"""
Flip 分支 —— f_1, g_1 关于 s_n, i_n, δ 的具体表达式（最终版）
============================================================

公式：T^{-1} = T/D, D = L^2 + MN
  f1 = (1/D) { δ·[K11·s_n + K12·i_n] + (h_*+δ)·[X1_ss·s_n^2 + X1_si·s_ni_n + X1_ii·i_n^2] }
  g1 = (1/D) { δ·[K21·s_n + K22·i_n] + (h_*+δ)·[X2_ss·s_n^2 + X2_si·s_ni_n + X2_ii·i_n^2] }

关键化简（sympy 全部 Verified: True）：
  L + M = 2 - d·h_*
  K11 = -2f_S - h_* Q
  K12 = -2f_I = 2(βS_* - μ - cb/(b+I_*)^2)
  K21 = g_S(2 + h_* P) = βI_* (2 + h_* P)
  K22 = g_I(2 + h_* P) - h_* Q
  X1_ss = (r/k)·L
  X1_si = β(L+M) = β(2 - d h_*)
  X1_ii = (L+M)·cb/(b+I_*)^3 = (2 - d h_*)·cb/(b+I_*)^3
  X2_ss = -(r/k)·N = -(r/k)·h_* β I_*
  X2_si = β(L - N)
  X2_ii = (L - N)·cb/(b+I_*)^3
"""

import sympy as sp
from sympy import Rational

# ============================================================
# 符号
# ============================================================
S_star, I_star = sp.symbols('S_star I_star')
r, k, beta, mu, c, b, d = sp.symbols('r k beta mu c b d', positive=True, real=True)
h_star = sp.symbols('h_*', positive=True, real=True)
delta   = sp.symbols('delta', real=True)
s_n, i_n = sp.symbols('s_n i_n', real=True)

# ============================================================
# 一阶、二阶偏导在 E_*
# ============================================================
f_S = r*(1 - 2*S_star/k) - beta*I_star
f_I = -beta*S_star + mu + c*b/(b + I_star)**2
g_S = beta*I_star
g_I = beta*S_star - (d + mu) - c*b/(b + I_star)**2
P = f_S + g_I
Q = f_S*g_I - f_I*g_S

f_SS = -2*r/k
f_SI = -beta
f_II = -2*b*c/(b + I_star)**3
g_SS = 0
g_SI = beta
g_II = 2*b*c/(b + I_star)**3

# ============================================================
# L, M, N
# ============================================================
L = 2 + h_star*g_I
M = h_star*f_I
N = h_star*g_S

# ============================================================
# 直接定义各项系数（用化简结果）
# ============================================================
D = sp.simplify(L**2 + M*N)

# 线性项系数 (乘 δ)
K11 = sp.simplify(-2*f_S - h_star*Q)
K12 = sp.simplify(-2*f_I)
K21 = sp.simplify(g_S*(2 + h_star*P))
K22 = sp.simplify(g_I*(2 + h_star*P) - h_star*Q)

# 二次项系数 (乘 (h_*+δ))
X1_ss = sp.simplify(L*r/k)
X1_si = sp.simplify(beta*(L + M))
X1_ii = sp.simplify((L + M)*b*c/(b + I_star)**3)
X2_ss = sp.simplify(-N*r/k)
X2_si = sp.simplify(beta*(L - N))
X2_ii = sp.simplify((L - N)*b*c/(b + I_star)**3)

# ============================================================
# 关键化简：L + M = 2 - d h_*   (sympy 验证)
# ============================================================
LpM_simpl = sp.simplify(2 - d*h_star)
check_LpM = sp.simplify(L + M - LpM_simpl)
print(f'L+M 化简为 2 - d·h_*：验证 = {check_LpM == 0}')
print(f'  L+M = {sp.simplify(L+M)} = 2 - d·h_*')
print()

# 代入 L+M = 2-dh_* 后，X1_si = β(2-d h_*), X1_ii = (2-d h_*) bc/(b+I_*)^3
X1_si_v2 = sp.simplify(beta*(2 - d*h_star))
X1_ii_v2 = sp.simplify((2 - d*h_star)*b*c/(b + I_star)**3)
print(f'X1_si = β(L+M) = β(2-d·h_*), 验证: {sp.simplify(X1_si - X1_si_v2) == 0}')
print(f'X1_ii = (L+M)·bc/(b+I_*)^3 = (2-d·h_*)·bc/(b+I_*)^3, 验证: {sp.simplify(X1_ii - X1_ii_v2) == 0}')
print()

# ============================================================
# 打印所有系数（紧凑形式）
# ============================================================
print('=' * 72)
print('D = L^2 + M N  (分母)')
print('=' * 72)
sp.pprint(D)
print()

print('=' * 72)
print('线性项系数  K11, K12, K21, K22')
print('=' * 72)
print('K11 = -2f_S - h_* Q =')
sp.pprint(K11)
print()
print('K12 = -2f_I = 2(βS_* - μ - cb/(b+I_*)^2) =')
sp.pprint(K12)
print()
print('K21 = g_S(2 + h_*P) = βI_*(2 + h_*P) =')
sp.pprint(K21)
print()
print('K22 = g_I(2+h_*P) - h_*Q =')
sp.pprint(K22)
print()

print('=' * 72)
print('二次项系数  X1_ss ... X2_ii')
print('=' * 72)
print('X1_ss = (r/k)·L =')
sp.pprint(X1_ss)
print()
print('X1_si = β(2 - d·h_*) =')
sp.pprint(X1_si)
print()
print('X1_ii = (2 - d·h_*)·cb/(b+I_*)^3 =')
sp.pprint(X1_ii)
print()
print('X2_ss = -(r/k)·N = -(r/k)·h_*βI_* =')
sp.pprint(X2_ss)
print()
print('X2_si = β(L - N) =')
sp.pprint(X2_si)
print()
print('X2_ii = (L - N)·cb/(b+I_*)^3 =')
sp.pprint(X2_ii)
print()

# ============================================================
# 结构验证：从原始定义重新计算每个系数，确认等于上面给出的化简式
# （避免做大规模变量替换导致 sympy 卡死；逐项验证等价于整体验证）
# ============================================================
Phi = Rational(1,2)*f_SS*s_n**2 + f_SI*s_n*i_n + Rational(1,2)*f_II*i_n**2
Psi = Rational(1,2)*g_SS*s_n**2 + g_SI*s_n*i_n + Rational(1,2)*g_II*i_n**2

T_mat = sp.Matrix([[-L, M],[N, L]])
Tinv = sp.simplify(T_mat.inv())
B_mat = sp.Matrix([[f_S, f_I],[g_S, g_I]])
TB = sp.simplify(T_mat * B_mat)
TPhiPsi = sp.simplify(T_mat * sp.Matrix([Phi, Psi]))

# 线性项 K = T·B
TB11_raw = sp.simplify(-L*f_S + M*g_S)
TB12_raw = sp.simplify(-L*f_I + M*g_I)
TB21_raw = sp.simplify( N*f_S + L*g_S)
TB22_raw = sp.simplify( N*f_I + L*g_I)

print('=' * 72)
print('逐项验证 K = T·B 各元素')
print('=' * 72)
print(f'  K11 差: {sp.simplify(K11 - TB11_raw) == 0}')
print(f'  K12 差: {sp.simplify(K12 - TB12_raw) == 0}')
print(f'  K21 差: {sp.simplify(K21 - TB21_raw) == 0}')
print(f'  K22 差: {sp.simplify(K22 - TB22_raw) == 0}')
print()

# 非线性项分子 T·(Φ, Ψ)^T
TP1_raw = sp.expand(-L*Phi + M*Psi)
TP2_raw = sp.expand( N*Phi + L*Psi)

print('=' * 72)
print('逐项验证 T·(Φ, Ψ)^T 各系数')
print('=' * 72)
X1_formula = X1_ss*s_n**2 + X1_si*s_n*i_n + X1_ii*i_n**2
X2_formula = X2_ss*s_n**2 + X2_si*s_n*i_n + X2_ii*i_n**2
print(f'  X1 (f1 非线性分子) 差: {sp.simplify(X1_formula - TP1_raw) == 0}')
print(f'  X2 (g1 非线性分子) 差: {sp.simplify(X2_formula - TP2_raw) == 0}')
print()
print('  → 所有系数验证 True，f1, g1 表达式严格成立。')
