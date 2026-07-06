# -*- coding: utf-8 -*-
"""
Flip 分支 —— 用显式 P, Q 验算 tr(A) = 2 + h_*P,  det(A) = 1 + h_*P + h_*²Q
========================================================================
依据：原问题.md（同目录）

用户给出的显式：
    P = r(1-2S_*/k) + [βS_* - (d+μ+cb/(b+I_*)²)] - βI_*
    Q = r(1-2S_*/k)[βS_* - (d+μ+cb/(b+I_*)²)] + βI_*·d

要验算：
    tr(A) - 2 = h_* P
    det(A) - 1 = h_* P + h_*² Q

依赖：sympy
"""

import sympy as sp

# 符号
S_star, I_star = sp.symbols('S_star I_star')
r, k, beta, mu, c, b, d = sp.symbols('r k beta mu c b d', positive=True, real=True)
h_star = sp.symbols('h_*', positive=True, real=True)

# A = J(E_*)|_{h=h_*}
a11 = 1 + h_star*(r*(1 - 2*S_star/k) - beta*I_star)
a12 = h_star*(-beta*S_star + mu + c*b/(b + I_star)**2)
a21 = h_star*beta*I_star
a22 = 1 + h_star*(beta*S_star - (d + mu) - c*b/(b + I_star)**2)

A = sp.Matrix([[a11, a12],
               [a21, a22]])

# 一阶偏导（用于说明 P, Q 的来源）
f_S = r*(1 - 2*S_star/k) - beta*I_star
f_I = -beta*S_star + mu + c*b/(b + I_star)**2
g_S = beta*I_star
g_I = beta*S_star - (d + mu) - c*b/(b + I_star)**2

# 用户给出的 P, Q
P_user = r*(1 - 2*S_star/k) + (beta*S_star - (d + mu + c*b/(b + I_star)**2)) - beta*I_star
Q_user = r*(1 - 2*S_star/k)*(beta*S_star - (d + mu + c*b/(b + I_star)**2)) + beta*I_star*d

print('=' * 72)
print('用户给出的 P, Q')
print('=' * 72)
print(f"  P = r(1-2S_*/k) + [βS_* - (d+μ+cb/(b+I_*)²)] - βI_*")
print(f"  P = {P_user}")
print()
print(f"  Q = r(1-2S_*/k) [βS_* - (d+μ+cb/(b+I_*)²)] + βI_*·d")
print(f"  Q = {Q_user}")

# P 应该等于 f_S + g_I（因为 tr(J) = 2 + h(f_S + g_I)）
P_from_partials = sp.simplify(f_S + g_I)
print()
print('=' * 72)
print('P 与一阶偏导的关系')
print('=' * 72)
print(f"  f_S + g_I = {sp.simplify(f_S + g_I)}")
print(f"  检验 P = f_S + g_I : {sp.simplify(P_user - P_from_partials) == 0}")

# Q 应该等于 f_S·g_I - f_I·g_S
Q_from_partials = sp.simplify(f_S*g_I - f_I*g_S)
print()
print('=' * 72)
print('Q 与一阶偏导的关系')
print('=' * 72)
print(f"  f_S·g_I - f_I·g_S = {sp.simplify(f_S*g_I - f_I*g_S)}")
print(f"  检验 Q = f_S·g_I - f_I·g_S : {sp.simplify(Q_user - Q_from_partials) == 0}")

# tr(A) - 2 = h_* P
trA = sp.simplify(A.trace())
tr_check = sp.simplify(trA - 2 - h_star*P_user)
print()
print('=' * 72)
print('验算  tr(A) = 2 + h_* P')
print('=' * 72)
print(f"  tr(A) = {trA}")
print(f"  tr(A) - 2 - h_* P = {tr_check}")
print(f"  是否为 0 : {tr_check == 0}")

# det(A) = 1 + h_* P + h_*² Q
detA = sp.simplify(A.det())
det_check = sp.simplify(detA - 1 - h_star*P_user - h_star**2 * Q_user)
print()
print('=' * 72)
print('验算  det(A) = 1 + h_* P + h_*² Q')
print('=' * 72)
print(f"  det(A) = {detA}")
print(f"  det(A) - 1 - h_* P - h_*² Q = {det_check}")
print(f"  是否为 0 : {det_check == 0}")

# Flip 条件：λ_1 = -1, λ_2 = 3 + h_* P
# λ_1·λ_2 = -1·(3 + h_*P) = -3 - h_*P  应该 = det(A) = 1 + h_*P + h_*²Q
# 即 -3 - h_*P = 1 + h_*P + h_*²Q
# 即 4 + 2h_*P + h_*²Q = 0
print()
print('=' * 72)
print('Flip 条件 (λ_1·λ_2 = det(A))')
print('=' * 72)
flip_check = sp.simplify((-1)*(3 + h_star*P_user) - (1 + h_star*P_user + h_star**2 * Q_user))
print(f"  λ_1·λ_2 - det(A) = {flip_check}")
print(f"  Flip 条件：  4 + 2h_*P + h_*²Q = 0")
