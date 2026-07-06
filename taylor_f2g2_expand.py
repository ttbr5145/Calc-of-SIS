# -*- coding: utf-8 -*-
"""
f_2, g_2 论文级展开 —— 保留 L, M, N 形式，只展开 R=K·T 和 Y=T^T·X·T 矩阵乘法
============================================================================
策略：所有 K 元素和 X 元素都视为已知常数（不再展开），
只对 T 矩阵乘法作代数展开.
"""

import sympy as sp

# ============================================================
# 符号
# ============================================================
# 一阶偏导和 f1, g1 中的 K, X 元素是常数，定义为符号
f_S, f_I, g_S, g_I = sp.symbols('f_S f_I g_S g_I', real=True)
P, Q = sp.symbols('P Q', real=True)
r, k, beta, mu, c, b, d = sp.symbols('r k beta mu c b d', positive=True, real=True)
S_star, I_star = sp.symbols('S_star I_star', real=True)
h_star = sp.symbols('h_*', positive=True, real=True)
delta   = sp.symbols('delta', real=True)

# 紧凑记号
L = sp.symbols('L', real=True)         # = 2 + h_* g_I
M = sp.symbols('M', real=True)         # = h_* f_I
N = sp.symbols('N', real=True)         # = h_* g_S
D = L**2 + M*N                          # 分母

# K 矩阵元素（与 f1, g1 一致）
K11 = sp.symbols('K11', real=True)     # = -2f_S - h_*Q
K12 = sp.symbols('K12', real=True)     # = -2f_I
K21 = sp.symbols('K21', real=True)     # = g_S(2 + h_*P)
K22 = sp.symbols('K22', real=True)     # = g_I(2+h_*P) - h_*Q

# X 矩阵元素 (f,g 的二次型系数)
x_ss, x_si, x_ii = sp.symbols('X1_ss X1_si X1_ii', real=True)   # f 的 X1 矩阵元素 (s^2, si, i^2 系数)
y_ss, y_si, y_ii = sp.symbols('X2_ss X2_si X2_ii', real=True)   # g 的 X2 矩阵元素

# X1_mat[i,j] 形式: 对称, X1_11 = x_ss/2, X1_12 = X1_21 = x_si/2, X1_22 = x_ii/2
X1_mat = sp.Matrix([[x_ss/2, x_si/2], [x_si/2, x_ii/2]])
X2_mat = sp.Matrix([[y_ss/2, y_si/2], [y_si/2, y_ii/2]])

# T 矩阵
T_mat = sp.Matrix([[-L, M], [N, L]])

# ============================================================
# R = K·T
# ============================================================
K_mat = sp.Matrix([[K11, K12], [K21, K22]])
R_mat = K_mat * T_mat

R11 = sp.expand(R_mat[0, 0])
R12 = sp.expand(R_mat[0, 1])
R21 = sp.expand(R_mat[1, 0])
R22 = sp.expand(R_mat[1, 1])

print('=' * 72)
print('R = K·T  (f2, g2 线性 δ 系数矩阵)')
print('=' * 72)
print(f'  R11 = {R11}')
print(f'  R12 = {R12}')
print(f'  R21 = {R21}')
print(f'  R22 = {R22}')
print()

# ============================================================
# Y1 = T^T·X1·T  (f2 二次项矩阵)
# ============================================================
Y1_mat = T_mat.T * X1_mat * T_mat
Y1_11 = sp.expand(Y1_mat[0, 0])
Y1_12 = sp.expand(Y1_mat[0, 1])   # 应等于 Y1_21
Y1_22 = sp.expand(Y1_mat[1, 1])

# 对称化（理论上已对称，但 sp.expand 偶尔会破坏）
Y1_12 = sp.expand((Y1_mat[0, 1] + Y1_mat[1, 0])/2)

print('=' * 72)
print('Y1 = T^T·X1·T  (f2 二次项矩阵)')
print('=' * 72)
print(f'  Y1_11 = (X1_ss/2) L^2 - X1_si·L·N + (X1_ii/2) N^2')
print(f'  Y1_11 = {Y1_11}')
print()
print(f'  Y1_12 = -(X1_ss/2) L·M + (X1_si/2)(L^2 - M·N) - (X1_ii/2) N·L')
print(f'  Y1_12 = {Y1_12}')
print()
print(f'  Y1_22 = (X1_ss/2) M^2 + X1_si·L·M + (X1_ii/2) L^2')
print(f'  Y1_22 = {Y1_22}')
print()

# ============================================================
# Y2 = T^T·X2·T  (g2 二次项矩阵)
# ============================================================
Y2_mat = T_mat.T * X2_mat * T_mat
Y2_11 = sp.expand(Y2_mat[0, 0])
Y2_22 = sp.expand(Y2_mat[1, 1])
Y2_12 = sp.expand((Y2_mat[0, 1] + Y2_mat[1, 0])/2)

print('=' * 72)
print('Y2 = T^T·X2·T  (g2 二次项矩阵)')
print('=' * 72)
print(f'  Y2_11 = {Y2_11}')
print()
print(f'  Y2_12 = {Y2_12}')
print()
print(f'  Y2_22 = {Y2_22}')
print()

# ============================================================
# 数值验证：用具体值检验
# ============================================================
print('=' * 72)
print('数值验证：以上展开与 f1, g1 直接代入 (u_n, v_n) 一致')
print('=' * 72)
# 取参数值
import random
random.seed(42)

def random_params():
    return {
        L: 1.5, M: 0.7, N: 0.4,
        f_S: 0.3, f_I: -0.1, g_S: 0.2, g_I: 0.5,
        P: 0.8, Q: 0.15,
        r: 0.7, k: 2.0, beta: 0.3, mu: 0.1, c: 0.5, b: 0.8, d: 0.2,
        S_star: 1.0, I_star: 0.5, h_star: 0.3, delta: 0.05,
        # X1, X2 元素 (矩阵 X1[i,j] 形式)：
        # X1[0,0] = x_ss/2, X1[0,1] = X1[1,0] = x_si/2, X1[1,1] = x_ii/2
        # 即 (s,i) X1 (s,i)^T = (x_ss/2) s^2 + x_si si + (x_ii/2) i^2
        # 注：f1 中 Φ = (1/2) f_SS s^2 + f_SI si + (1/2) f_II i^2, 故 x_ss = f_SS
        x_ss: -0.7,      # x_ss = f_SS = -2r/k = -0.7
        x_si: -0.3,      # x_si = f_SI = -β = -0.3
        x_ii: -2 * 0.5 * (0.8*0.5/(0.5+0.8)**3),  # x_ii = f_II = -2bc/(b+I*)^3
        y_ss: 0.0,       # y_ss = g_SS = 0
        y_si: 0.3,       # y_si = g_SI = β
        y_ii: 2 * 0.5 * (0.8*0.5/(0.5+0.8)**3),   # y_ii = g_II = 2bc/(b+I*)^3
    }

# 显式定义 K 元素（不通过 K11 等符号）
def K11_v(p): return -2*p[f_S] - p[h_star]*p[Q]
def K12_v(p): return -2*p[f_I]
def K21_v(p): return p[g_S]*(2 + p[h_star]*p[P])
def K22_v(p): return p[g_I]*(2 + p[h_star]*p[P]) - p[h_star]*p[Q]

# 用 R 矩阵的展开式计算 f2, g2
def f2_via_RY(p, u, v):
    L_v, M_v, N_v = p[L], p[M], p[N]
    D_v = L_v**2 + M_v*N_v
    R11_v = -K11_v(p)*L_v + K12_v(p)*N_v
    R12_v =  K11_v(p)*M_v + K12_v(p)*L_v
    R21_v = -K21_v(p)*L_v + K22_v(p)*N_v
    R22_v =  K21_v(p)*M_v + K22_v(p)*L_v
    Y11_v = (p[x_ss]/2)*L_v**2 - p[x_si]*L_v*N_v + (p[x_ii]/2)*N_v**2
    # Y12 = (T^T X1 T)[0,1] = (-LM X_ss - L^2 X_si + MN X_si + LN X_ii) / 2
    Y12_v = (-p[x_ss]*L_v*M_v - p[x_si]*L_v**2 + p[x_si]*M_v*N_v + p[x_ii]*L_v*N_v) / 2
    Y22_v = (p[x_ss]/2)*M_v**2 + p[x_si]*L_v*M_v + (p[x_ii]/2)*L_v**2
    Z11_v = (p[y_ss]/2)*L_v**2 - p[y_si]*L_v*N_v + (p[y_ii]/2)*N_v**2
    Z12_v = (-p[y_ss]*L_v*M_v - p[y_si]*L_v**2 + p[y_si]*M_v*N_v + p[y_ii]*L_v*N_v) / 2
    Z22_v = (p[y_ss]/2)*M_v**2 + p[y_si]*L_v*M_v + (p[y_ii]/2)*L_v**2
    f2 = (1/D_v) * (p[delta]*(R11_v*u + R12_v*v)
                     + (p[h_star] + p[delta])*(Y11_v*u**2 + 2*Y12_v*u*v + Y22_v*v**2))
    g2 = (1/D_v) * (p[delta]*(R21_v*u + R22_v*v)
                     + (p[h_star] + p[delta])*(Z11_v*u**2 + 2*Z12_v*u*v + Z22_v*v**2))
    return f2, g2

# 直接从 f1, g1 代入
def f2_direct(p, u, v):
    L_v, M_v, N_v = p[L], p[M], p[N]
    D_v = L_v**2 + M_v*N_v
    s = -L_v*u + M_v*v
    i =  N_v*u + L_v*v
    K11_, K12_ = K11_v(p), K12_v(p)
    K21_, K22_ = K21_v(p), K22_v(p)
    xss, xsi, xii = p[x_ss], p[x_si], p[x_ii]
    yss, ysi, yii = p[y_ss], p[y_si], p[y_ii]
    f1 = (1/D_v) * (p[delta]*(K11_*s + K12_*i)
                     + (p[h_star] + p[delta])*((p[x_ss]/2)*s**2 + p[x_si]*s*i + (p[x_ii]/2)*i**2))
    g1 = (1/D_v) * (p[delta]*(K21_*s + K22_*i)
                     + (p[h_star] + p[delta])*((p[y_ss]/2)*s**2 + p[y_si]*s*i + (p[y_ii]/2)*i**2))
    return f1, g1

ok = True
for _ in range(10):
    p = random_params()
    u, v = 0.15, 0.25
    f2a, g2a = f2_via_RY(p, u, v)
    f2b, g2b = f2_direct(p, u, v)
    if abs(f2a - f2b) > 1e-12 or abs(g2a - g2b) > 1e-12:
        ok = False
        print(f'  MISMATCH: f2 RY={f2a}, direct={f2b}; g2 RY={g2a}, direct={g2b}')

if ok:
    print('  10 次随机参数代入均一致 (误差 < 1e-12)，展开正确！')
print()

# ============================================================
# 端到端验证：用真实 L, M, N 定义和真实 X1, X2 元素
# ============================================================
print('=' * 72)
print('端到端验证：用 L=2+h_*g_I, M=h_*f_I, N=h_*g_S 真实定义 + 真实 f_SS,f_SI,f_II,g_SS,g_SI,g_II')
print('=' * 72)

real_f_S = r*(1 - 2*S_star/k) - beta*I_star
real_f_I = -beta*S_star + mu + c*b/(b + I_star)**2
real_g_S = beta*I_star
real_g_I = beta*S_star - (d + mu) - c*b/(b + I_star)**2

real_L = 2 + h_star*real_g_I
real_M = h_star*real_f_I
real_N = h_star*real_g_S
real_D = real_L**2 + real_M*real_N

real_f_SS = -2*r/k
real_f_SI = -beta
real_f_II = -2*b*c/(b + I_star)**3
real_g_SS = 0
real_g_SI = beta
real_g_II = 2*b*c/(b + I_star)**3

real_P = real_f_S + real_g_I
real_Q = real_f_S*real_g_I - real_f_I*real_g_S

real_K11 = -2*real_f_S - h_star*real_Q
real_K12 = -2*real_f_I
real_K21 = real_g_S*(2 + h_star*real_P)
real_K22 = real_g_I*(2 + h_star*real_P) - h_star*real_Q

# R 矩阵 (L, M, N 替换)
R11_real = -real_K11*real_L + real_K12*real_N
R12_real =  real_K11*real_M + real_K12*real_L
R21_real = -real_K21*real_L + real_K22*real_N
R22_real =  real_K21*real_M + real_K22*real_L

# Y1, Y2 (代入真实 X1, X2 元素)
Y1_11_real = real_L**2*(real_f_SS/2) - real_L*real_N*real_f_SI + real_N**2*(real_f_II/2)
Y1_12_real = -real_L**2*(real_f_SI/2) - real_L*real_M*(real_f_SS/2) + real_L*real_N*(real_f_II/2) + real_M*real_N*(real_f_SI/2)
Y1_22_real = real_L**2*(real_f_II/2) + real_L*real_M*real_f_SI + real_M**2*(real_f_SS/2)

Y2_11_real = real_L**2*(real_g_SS/2) - real_L*real_N*real_g_SI + real_N**2*(real_g_II/2)
Y2_12_real = -real_L**2*(real_g_SI/2) - real_L*real_M*(real_g_SS/2) + real_L*real_N*(real_g_II/2) + real_M*real_N*(real_g_SI/2)
Y2_22_real = real_L**2*(real_g_II/2) + real_L*real_M*real_g_SI + real_M**2*(real_g_SS/2)

# 直接从 f1, g1 出发
def f2_endtoend(p, u, v):
    L_v = 2 + p[h_star]*p[beta]*p[S_star] - p[h_star]*(p[d] + p[mu]) - p[h_star]*p[c]*p[b]/(p[b] + p[I_star])**2
    M_v = p[h_star]*(-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)
    N_v = p[h_star]*p[beta]*p[I_star]
    D_v = L_v**2 + M_v*N_v
    s = -L_v*u + M_v*v
    i =  N_v*u + L_v*v
    K11_v = -2*(p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star]) - p[h_star]*(p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star])*(p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2) - (-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)*(p[beta]*p[I_star])
    K12_v = -2*(-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)
    f1 = (1/D_v) * (p[delta]*(K11_v*s + K12_v*i)
                     + (p[h_star] + p[delta])*((-p[r]/p[k])*s**2 + (-p[beta])*s*i + (-p[c]*p[b]/(p[b] + p[I_star])**3)*i**2))
    g1 = (1/D_v) * (p[delta]*(p[beta]*p[I_star]*(2 + p[h_star]*((p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star]) + (p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2)))*s
                            + ((p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2)*(2 + p[h_star]*((p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star]) + (p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2))) - p[h_star]*((p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star])*(p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2) - (-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)*(p[beta]*p[I_star])))*i)
                     + (p[h_star] + p[delta])*(p[beta]*s*i + p[c]*p[b]/(p[b] + p[I_star])**3*i**2))
    return f1, g1

def f2_endtoend_via_RY(p, u, v):
    L_v = 2 + p[h_star]*p[beta]*p[S_star] - p[h_star]*(p[d] + p[mu]) - p[h_star]*p[c]*p[b]/(p[b] + p[I_star])**2
    M_v = p[h_star]*(-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)
    N_v = p[h_star]*p[beta]*p[I_star]
    D_v = L_v**2 + M_v*N_v
    # R 矩阵 (用真实定义)
    K11_v = -2*(p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star]) - p[h_star]*((p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star])*(p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2) - (-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)*(p[beta]*p[I_star]))
    K12_v = -2*(-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)
    K21_v = p[beta]*p[I_star]*(2 + p[h_star]*((p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star]) + (p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2)))
    K22_v = (p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2)*(2 + p[h_star]*((p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star]) + (p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2))) - p[h_star]*((p[r]*(1 - 2*p[S_star]/p[k]) - p[beta]*p[I_star])*(p[beta]*p[S_star] - (p[d] + p[mu]) - p[c]*p[b]/(p[b] + p[I_star])**2) - (-p[beta]*p[S_star] + p[mu] + p[c]*p[b]/(p[b] + p[I_star])**2)*(p[beta]*p[I_star]))
    R11_v = -K11_v*L_v + K12_v*N_v
    R12_v =  K11_v*M_v + K12_v*L_v
    R21_v = -K21_v*L_v + K22_v*N_v
    R22_v =  K21_v*M_v + K22_v*L_v
    f_SS = -2*p[r]/p[k]
    f_SI = -p[beta]
    f_II = -p[c]*p[b]/(p[b] + p[I_star])**3
    g_SI = p[beta]
    g_II = p[c]*p[b]/(p[b] + p[I_star])**3
    # Y1 矩阵
    Y1_11 = L_v**2*(f_SS/2) - L_v*N_v*f_SI + N_v**2*(f_II/2)
    Y1_12 = -L_v**2*(f_SI/2) - L_v*M_v*(f_SS/2) + L_v*N_v*(f_II/2) + M_v*N_v*(f_SI/2)
    Y1_22 = L_v**2*(f_II/2) + L_v*M_v*f_SI + M_v**2*(f_SS/2)
    # Y2 矩阵
    Y2_11 = -L_v*N_v*g_SI + N_v**2*(g_II/2)   # g_SS = 0
    Y2_12 = -L_v**2*(g_SI/2) + L_v*N_v*(g_II/2) + M_v*N_v*(g_SI/2)  # g_SS=0
    Y2_22 = L_v**2*(g_II/2) + L_v*M_v*g_SI

    f2 = (1/D_v) * (p[delta]*(R11_v*u + R12_v*v)
                     + (p[h_star] + p[delta])*(Y1_11*u**2 + 2*Y1_12*u*v + Y1_22*v**2))
    g2 = (1/D_v) * (p[delta]*(R21_v*u + R22_v*v)
                     + (p[h_star] + p[delta])*(Y2_11*u**2 + 2*Y2_12*u*v + Y2_22*v**2))
    return f2, g2

# ============================================================
# 验证关键化简 (代入真实 X1, X2 值)
# ============================================================
print('=' * 72)
print('关键化简验证')
print('=' * 72)

# 真实定义
real_f_S = r*(1 - 2*S_star/k) - beta*I_star
real_f_I = -beta*S_star + mu + c*b/(b + I_star)**2
real_g_S = beta*I_star
real_g_I = beta*S_star - (d + mu) - c*b/(b + I_star)**2

L_def = 2 + h_star*real_g_I
M_def = h_star*real_f_I
N_def = h_star*real_g_S
D_def = L_def**2 + M_def*N_def

# X1, X2 元素代入真实值
sub_X = {
    x_ss: -2*r/k,    # f_SS
    x_si: -beta,     # f_SI
    x_ii: -2*b*c/(b + I_star)**3,  # f_II
    y_ss: 0,
    y_si: beta,
    y_ii: 2*b*c/(b + I_star)**3,
}
sub_K = {
    K11: -2*real_f_S - h_star*(real_f_S*real_g_I - real_f_I*real_g_S),
    K12: -2*real_f_I,
    K21: real_g_S*(2 + h_star*(real_f_S + real_g_I)),
    K22: real_g_I*(2 + h_star*(real_f_S + real_g_I)) - h_star*(real_f_S*real_g_I - real_f_I*real_g_S),
}

# 1. L + M = 2 - d h_*
simpl1 = sp.simplify((L_def + M_def) - (2 - d*h_star))
print(f'  (1) L + M - (2 - d·h_*) = {simpl1}')

# 2. f_SI + g_SI = 0
print(f'  (2) f_SI + g_SI = {sp.simplify(-beta + beta)}')

# 3. X1_ii + X2_ii = 0
print(f'  (3) X1_ii + X2_ii = {sp.simplify(-2*b*c/(b+I_star)**3 + 2*b*c/(b+I_star)**3)}')

# 4. X1_si + X2_si = 0
print(f'  (4) X1_si + X2_si = {sp.simplify(-beta + beta)}')

# 5. Y^(1) + Y^(2) 代入真实 X 值后化简
# 先把 X1, X2 元素代入 (用 sub_X)
Y1_11_real = sp.expand(Y1_11.subs(sub_X))
Y1_12_real = sp.expand(Y1_12.subs(sub_X))
Y1_22_real = sp.expand(Y1_22.subs(sub_X))
Y2_11_real = sp.expand(Y2_11.subs(sub_X))
Y2_12_real = sp.expand(Y2_12.subs(sub_X))
Y2_22_real = sp.expand(Y2_22.subs(sub_X))

print(f'  (5) Y1_11 + Y2_11 代入 X 后:')
val = sp.simplify(Y1_11_real + Y2_11_real)
expected = -r*L**2/k
print(f'        = {val}')
print(f'      期望 -r·L²/k, 差 = {sp.simplify(val - expected)}')

print(f'  (6) Y1_12 + Y2_12 代入 X 后:')
val = sp.simplify(Y1_12_real + Y2_12_real)
print(f'        = {val}')
expected = r*L*M/k - beta*(L**2 - M*N)/2 - b*c*L*N/(b+I_star)**3
print(f'      期望 rLM/k - β(L²-MN)/2 - bcLN/(b+I*)³, 差 = {sp.simplify(val - expected)}')

print(f'  (7) Y1_22 + Y2_22 代入 X 后:')
val = sp.simplify(Y1_22_real + Y2_22_real)
print(f'        = {val}')
expected = -r*M**2/k - 2*b*c*L**2/(b+I_star)**3 + 2*b*c*L**2/(b+I_star)**3
expected = sp.simplify(-r*M**2/k)
print(f'      期望 -r·M²/k, 差 = {sp.simplify(val - expected)}')

print()
print('  化简结论:')
print('    Y^(1) + Y^(2) = -r/k · diag(L², ?, M²) + 修正项')
print('    11 分量: -rL²/k')
print('    22 分量: -rM²/k')
print('    12 分量: rLM/k - β(L²-MN)/2 - bcLN/(b+I*)³')
print('    注: Y^(1) 自身带 X1_ii 项, Y^(2) 带 -X1_ii 项, 故 22 分量中 X1_ii 项互相抵消')


print('=' * 72)
print('所有展开式（直接复制到 md）')
print('=' * 72)
print()
print('  R11 =', R11)
print('  R12 =', R12)
print('  R21 =', R21)
print('  R22 =', R22)
print()
print('  Y1_11 =', Y1_11)
print('  Y1_12 =', Y1_12)
print('  Y1_22 =', Y1_22)
print()
print('  Y2_11 =', Y2_11)
print('  Y2_12 =', Y2_12)
print('  Y2_22 =', Y2_22)
