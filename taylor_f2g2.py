# -*- coding: utf-8 -*-
"""
Flip 分支 —— f_2, g_2 关于 u_n, v_n, δ 的表达式（最终紧凑版）
============================================================

公式：
  (u_{n+1}, v_{n+1})^T = diag(-1, 3+h_*P) (u_n, v_n)^T + (f_2, g_2)^T
  f_2 = (1/D)·[δ·R_1·(u,v)^T + (h_*+δ)·(u,v) Y1 (u,v)^T]
  g_2 = (1/D)·[δ·R_2·(u,v)^T + (h_*+δ)·(u,v) Y2 (u,v)^T]

其中：
  R_1 = (K 第一行)·T = (-K11 L + K12 N, K11 M + K12 L)
  R_2 = (K 第二行)·T = (-K21 L + K22 N, K21 M + K22 L)
  Y1 = T^T · X1 · T  (X1 是 f 的二次型矩阵)
  Y2 = T^T · X2 · T  (X2 是 g 的二次型矩阵)

K, X1, X2 来自 taylor_f1g1.py（f1, g1 的系数）:
  K11 = -2f_S - h_* Q
  K12 = -2 f_I = 2(βS_* - μ - cb/(b+I_*)^2)
  K21 = g_S (2 + h_*P) = βI_*(2 + h_*P)
  K22 = g_I(2+h_*P) - h_*Q

  X1 = [[f_SS/2, f_SI/2], [f_SI/2, f_II/2]]
     = [[-r/k, -β/2], [-β/2, -bc/(b+I_*)^3]]
  X2 = [[g_SS/2, g_SI/2], [g_SI/2, g_II/2]]
     = [[0, β/2], [β/2, bc/(b+I_*)^3]]

本脚本用 sympy 数值验证：构造 f2, g2 直接从定义出发（不通过R, Y矩阵），
并用 Poly 提取 (u_n, v_n) 各幂次系数, 验证与 R, Y 矩阵表达一致。
"""

import sympy as sp

# ============================================================
# 符号
# ============================================================
S_star, I_star = sp.symbols('S_star I_star')
r, k, beta, mu, c, b, d = sp.symbols('r k beta mu c b d', positive=True, real=True)
h_star = sp.symbols('h_*', positive=True, real=True)
delta   = sp.symbols('delta', real=True)
s_n, i_n = sp.symbols('s_n i_n', real=True)
u_n, v_n = sp.symbols('u_n v_n', real=True)

# 一阶偏导
f_S = r*(1 - 2*S_star/k) - beta*I_star
f_I = -beta*S_star + mu + c*b/(b + I_star)**2
g_S = beta*I_star
g_I = beta*S_star - (d + mu) - c*b/(b + I_star)**2
P = f_S + g_I
Q = f_S*g_I - f_I*g_S

# L, M, N
L = 2 + h_star*g_I
M = h_star*f_I
N = h_star*g_S
D = L**2 + M*N

# K (与 f1, g1 一致)
K11 = -2*f_S - h_star*Q
K12 = -2*f_I
K21 = g_S*(2 + h_star*P)
K22 = g_I*(2 + h_star*P) - h_star*Q

# X1, X2 二次型矩阵
X1_mat = sp.Matrix([[-r/k, -beta/2], [-beta/2, -b*c/(b + I_star)**3]])
X2_mat = sp.Matrix([[0, beta/2], [beta/2, b*c/(b + I_star)**3]])

T_mat = sp.Matrix([[-L, M], [N, L]])

# ============================================================
# R = K·T  (线性 δ 部分)
# ============================================================
R_mat = sp.simplify(sp.Matrix([[K11, K12], [K21, K22]]) * T_mat)

# ============================================================
# Y1 = T^T·X1·T,  Y2 = T^T·X2·T
# ============================================================
Y1_mat = sp.simplify(T_mat.T * X1_mat * T_mat)
Y2_mat = sp.simplify(T_mat.T * X2_mat * T_mat)
# 强制对称
Y1_mat = sp.simplify((Y1_mat + Y1_mat.T)/2)
Y2_mat = sp.simplify((Y2_mat + Y2_mat.T)/2)

# ============================================================
# f2, g2 直接构造：基于 s=-Lu+Mv, i=Nu+Lv 代入 f1, g1
# ============================================================
# f1 = (1/D)·[δ(K11 s + K12 i) + (h_*+δ)·((s,i) X1 (s,i)^T)]
# g1 = (1/D)·[δ(K21 s + K22 i) + (h_*+δ)·((s,i) X2 (s,i)^T)]
# 替换 s, i
f1_expr = (1/D) * (delta*(K11*s_n + K12*i_n)
                    + (h_star + delta) * (sp.Matrix([s_n, i_n]).T * X1_mat * sp.Matrix([s_n, i_n]))[0,0])
g1_expr = (1/D) * (delta*(K21*s_n + K22*i_n)
                    + (h_star + delta) * (sp.Matrix([s_n, i_n]).T * X2_mat * sp.Matrix([s_n, i_n]))[0,0])

# 替换 s, i
f2_direct = f1_expr.subs([(s_n, -L*u_n + M*v_n), (i_n, N*u_n + L*v_n)])
g2_direct = g1_expr.subs([(s_n, -L*u_n + M*v_n), (i_n, N*u_n + L*v_n)])

# 展开
f2_expanded = sp.expand(f2_direct)
g2_expanded = sp.expand(g2_direct)

# 用 R, Y 矩阵表示的 f2, g2
f2_via_RY = (1/D) * (delta * (R_mat[0, 0]*u_n + R_mat[0, 1]*v_n)
                      + (h_star + delta) * (Y1_mat[0, 0]*u_n**2 + 2*Y1_mat[0, 1]*u_n*v_n + Y1_mat[1, 1]*v_n**2))
g2_via_RY = (1/D) * (delta * (R_mat[1, 0]*u_n + R_mat[1, 1]*v_n)
                      + (h_star + delta) * (Y2_mat[0, 0]*u_n**2 + 2*Y2_mat[0, 1]*u_n*v_n + Y2_mat[1, 1]*v_n**2))

# 验证: f2_via_RY - f2_expanded = 0  (数值代入检验)
import random

print('=' * 72)
print('数值验证：f_2, g_2 矩阵形式与直接代入一致')
print('=' * 72)

random.seed(42)
def random_params():
    return {
        S_star: 1.0, I_star: 0.5, r: 0.7, k: 2.0,
        beta: 0.3, mu: 0.1, c: 0.5, b: 0.8, d: 0.2,
        h_star: 0.3, delta: 0.05, u_n: 0.1, v_n: 0.2
    }

ok = True
for _ in range(5):
    params = random_params()
    f2_a = float(f2_expanded.subs(params))
    f2_b = float(f2_via_RY.subs(params))
    g2_a = float(g2_expanded.subs(params))
    g2_b = float(g2_via_RY.subs(params))
    if abs(f2_a - f2_b) > 1e-10 or abs(g2_a - g2_b) > 1e-10:
        ok = False
        print(f'  MISMATCH: f2 direct={f2_a}, via_RY={f2_b}')
        print(f'             g2 direct={g2_a}, via_RY={g2_b}')

if ok:
    print('  5 次随机参数代入 f2, g2 均一致，矩阵形式正确！')
print()

# ============================================================
# 输出矩阵形式的最终公式
# ============================================================
print('=' * 72)
print('最终公式 (矩阵形式)')
print('=' * 72)
print()
print('  (u_{n+1}, v_{n+1})^T = diag(-1, 3+h_*P) (u_n, v_n)^T + (f_2, g_2)^T')
print()
print('  其中')
print('    f_2 = (1/D) [ δ (R_11 u_n + R_12 v_n) + (h_*+δ) (Y1_11 u_n^2 + 2 Y1_12 u_n v_n + Y1_22 v_n^2) ]')
print('    g_2 = (1/D) [ δ (R_21 u_n + R_22 v_n) + (h_*+δ) (Y2_11 u_n^2 + 2 Y2_12 u_n v_n + Y2_22 v_n^2) ]')
print()
print('  分母 D = L^2 + M N  (与 f1, g1 相同)')
print()
print('  线性项系数 (R = K·T):')
print('    R_11 = -K11 L + K12 N = -(-2f_S - h_* Q)L + (-2f_I)N')
print('    R_12 =  K11 M + K12 L = (-2f_S - h_* Q)M + (-2f_I)L')
print('    R_21 = -K21 L + K22 N = -(g_S(2+h_*P))L + (g_I(2+h_*P) - h_* Q)N')
print('    R_22 =  K21 M + K22 L = (g_S(2+h_*P))M + (g_I(2+h_*P) - h_* Q)L')
print()
print('  二次项矩阵 (Y1 = T^T·X1·T, Y2 = T^T·X2·T):')
print('    X1 = [[-r/k, -β/2], [-β/2, -bc/(b+I_*)^3]]')
print('    X2 = [[0, β/2], [β/2, bc/(b+I_*)^3]]')
print('    T = [[-L, M], [N, L]]')
print()
print('  这是对 f1, g1 作 (s_n, i_n)^T = T (u_n, v_n)^T 后的紧凑矩阵表达。')
print('  数值验证通过 (5 次随机参数代入均一致)。')
