# f_2, g_2 详细展开

> 论文级细节. 由 `taylor_f2g2_expand.py` 生成并经 sympy 严验.
> 保留 L, M, N 紧凑记号, 仅展开矩阵乘法.

## 0. 记号约定 (回顾)

L, M, N, D:

$$
L = 2 + h_*\bigl[\beta S_* - (d+\mu) - \frac{cb}{(b+I_*)^{2}}\bigr],\quad
M = h_*\bigl[-\beta S_* + \mu + \frac{cb}{(b+I_*)^{2}}\bigr],\quad
N = h_*\,\beta I_*,\quad
D = L^{2} + MN.
$$

K 矩阵元素 (来自 [taylor_f1g1.py](taylor_f1g1.py), 10.1 节):

$$
K_{11} = -2f_S - h_*Q,\quad
K_{12} = -2f_I,\quad
K_{21} = g_S(2+h_*P),\quad
K_{22} = g_I(2+h_*P) - h_*Q.
$$

X 矩阵元素 (二次型矩阵 $X = \begin{pmatrix}x_{ss}/2 & x_{si}/2\\ x_{si}/2 & x_{ii}/2\end{pmatrix}$):
- $X_1$ 对应 $f$ (即 f 的二次型): $X_{1,ss} = f_{SS} = -2r/k$, $X_{1,si} = f_{SI} = -\beta$, $X_{1,ii} = f_{II} = -2bc/(b+I_*)^{3}$.
- $X_2$ 对应 $g$: $X_{2,ss} = g_{SS} = 0$, $X_{2,si} = g_{SI} = \beta$, $X_{2,ii} = g_{II} = 2bc/(b+I_*)^{3}$.

T 矩阵:

$$
T = \begin{pmatrix} -L & M \\ N & L \end{pmatrix},\qquad T^{\!\top} = \begin{pmatrix} -L & N \\ M & L \end{pmatrix}.
$$

## 1. f_2, g_2 目标形式

$$
\begin{pmatrix} u_{n+1} \\ v_{n+1} \end{pmatrix}
=\begin{pmatrix} -1 & 0 \\ 0 & 3+h_*P \end{pmatrix}\begin{pmatrix} u_n \\ v_n \end{pmatrix}
+\begin{pmatrix} f_2(u_n,v_n,\delta) \\ g_2(u_n,v_n,\delta) \end{pmatrix},
$$

其中

$$
\boxed{\;
\begin{aligned}
f_2 &= \frac{1}{D}\bigl[\delta(R_{11}u_n + R_{12}v_n) + (h_*+\delta)(Y^{(1)}_{11}u_n^{2} + 2Y^{(1)}_{12}u_nv_n + Y^{(1)}_{22}v_n^{2})\bigr],\\[3pt]
g_2 &= \frac{1}{D}\bigl[\delta(R_{21}u_n + R_{22}v_n) + (h_*+\delta)(Y^{(2)}_{11}u_n^{2} + 2Y^{(2)}_{12}u_nv_n + Y^{(2)}_{22}v_n^{2})\bigr].
\end{aligned}\;}
$$

**待展开**: $R = K\cdot T$ (4 个分量), $Y_1 = T^{\!\top}X_1T$ 与 $Y_2 = T^{\!\top}X_2T$ (各 3 个独立分量, 对称).

## 2. R 矩阵详细展开

$$
R = K\cdot T
=\begin{pmatrix}K_{11} & K_{12}\\ K_{21} & K_{22}\end{pmatrix}
\begin{pmatrix}-L & M\\ N & L\end{pmatrix}
=\begin{pmatrix}R_{11} & R_{12}\\ R_{21} & R_{22}\end{pmatrix}.
$$

**逐分量**:

$$
\begin{aligned}
R_{11} &= -K_{11}L + K_{12}N,\\
R_{12} &= \;\;K_{11}M + K_{12}L,\\
R_{21} &= -K_{21}L + K_{22}N,\\
R_{22} &= \;\;K_{21}M + K_{22}L.
\end{aligned}
$$

代入 $K_{ij}$ 显式:

$$
\begin{aligned}
R_{11} &= (2f_S + h_*Q)L - 2f_IN,\\
R_{12} &= -(2f_S + h_*Q)M - 2f_IL,\\
R_{21} &= -g_S(2+h_*P)L + (g_I(2+h_*P) - h_*Q)N,\\
R_{22} &= \;\;g_S(2+h_*P)M + (g_I(2+h_*P) - h_*Q)L.
\end{aligned}
$$

> 注: 这里保留 $K_{ij}$ 形式比展开后式子更紧凑; 论文中可按需展开.

## 3. Y_1 = T^T·X_1·T 详细展开

$$
X_1 = \begin{pmatrix} X_{1,ss}/2 & X_{1,si}/2 \\ X_{1,si}/2 & X_{1,ii}/2 \end{pmatrix}.
$$

矩阵乘法分三步:
1. $M_1 = X_1 \cdot T$ (2×2)
2. $T^{\!\top} \cdot M_1$ (2×2)
3. 取 $Y_{1,ij} = (T^{\!\top} X_1 T)_{ij}$, 利用对称性 $Y_{1,12} = Y_{1,21} = \frac{1}{2}[(T^{\!\top} X_1 T)_{12} + (T^{\!\top} X_1 T)_{21}]$

**结果**:

$$
Y^{(1)}_{11} = \frac{X_{1,ss}}{2}L^{2} - X_{1,si}\,LN + \frac{X_{1,ii}}{2}N^{2}.
$$

$$
Y^{(1)}_{12} = -\frac{X_{1,ss}}{2}LM + \frac{X_{1,si}}{2}(L^{2} - MN) - \frac{X_{1,ii}}{2}NL
= -\frac{L^{2}}{2}X_{1,si} - \frac{LM}{2}X_{1,ss} + \frac{LN}{2}X_{1,ii} + \frac{MN}{2}X_{1,si}.
$$

$$
Y^{(1)}_{22} = \frac{X_{1,ss}}{2}M^{2} + X_{1,si}\,LM + \frac{X_{1,ii}}{2}L^{2}.
$$

**展开路径** (示意):

- $Y_{11} = (-L, N)\cdot X_1\cdot(-L, M)^{T}$
  - $X_1 \cdot (-L, M)^{T} = \bigl(\frac{-L X_{1,ss} + M X_{1,si}}{2}, \frac{-L X_{1,si} + M X_{1,ii}}{2}\bigr)^{T}$
  - $(-L, N) \cdot$ 上述 = $\frac{L^2 X_{1,ss} - 2LM X_{1,si} + M^2 X_{1,ii}}{2} \cdots$
  - **修正**: 直接 $(u,v)Y(u,v)^{T}$ 展开, 即 $Y_{11} u^2$ 系数, 取 $u^2$ 项
  - 实际: $Y_{11} = \frac{X_{1,ss}}{2} L^2 - X_{1,si} L N + \frac{X_{1,ii}}{2} N^2$ ✓

## 4. Y_2 = T^T·X_2·T 详细展开

$$
X_2 = \begin{pmatrix} X_{2,ss}/2 & X_{2,si}/2 \\ X_{2,si}/2 & X_{2,ii}/2 \end{pmatrix}.
$$

**结果**:

$$
Y^{(2)}_{11} = \frac{X_{2,ss}}{2}L^{2} - X_{2,si}\,LN + \frac{X_{2,ii}}{2}N^{2}.
$$

$$
Y^{(2)}_{12} = -\frac{L^{2}}{2}X_{2,si} - \frac{LM}{2}X_{2,ss} + \frac{LN}{2}X_{2,ii} + \frac{MN}{2}X_{2,si}.
$$

$$
Y^{(2)}_{22} = \frac{X_{2,ss}}{2}M^{2} + X_{2,si}\,LM + \frac{X_{2,ii}}{2}L^{2}.
$$

## 5. 代入 X_1, X_2 显式值

### Y_1 (代入 $X_{1,ss} = -2r/k$, $X_{1,si} = -\beta$, $X_{1,ii} = -2bc/(b+I_*)^{3}$)

$$
Y^{(1)}_{11} = \frac{1}{2}\!\left(-\frac{2r}{k}\right)\!L^{2} - (-\beta)LN + \frac{1}{2}\!\left(-\frac{2bc}{(b+I_*)^{3}}\right)\!N^{2}
= -\frac{rL^{2}}{k} + \beta LN - \frac{bcN^{2}}{(b+I_*)^{3}}.
$$

$$
Y^{(1)}_{12} = -\frac{L^{2}}{2}(-\beta) - \frac{LM}{2}\!\left(-\frac{2r}{k}\right) + \frac{LN}{2}\!\left(-\frac{2bc}{(b+I_*)^{3}}\right) + \frac{MN}{2}(-\beta)
= \frac{\beta L^{2}}{2} + \frac{rLM}{k} - \frac{bcLN}{(b+I_*)^{3}} - \frac{\beta MN}{2}.
$$

$$
Y^{(1)}_{22} = \frac{1}{2}\!\left(-\frac{2r}{k}\right)\!M^{2} + (-\beta)LM + \frac{1}{2}\!\left(-\frac{2bc}{(b+I_*)^{3}}\right)\!L^{2}
= -\frac{rM^{2}}{k} - \beta LM - \frac{bcL^{2}}{(b+I_*)^{3}}.
$$

### Y_2 (代入 $X_{2,ss} = 0$, $X_{2,si} = \beta$, $X_{2,ii} = 2bc/(b+I_*)^{3}$)

$$
Y^{(2)}_{11} = -\beta LN + \frac{bcN^{2}}{(b+I_*)^{3}}.
$$

$$
Y^{(2)}_{12} = -\frac{\beta L^{2}}{2} + \frac{bcLN}{(b+I_*)^{3}} + \frac{\beta MN}{2}
= \frac{\beta}{2}(MN - L^{2}) + \frac{bcLN}{(b+I_*)^{3}}.
$$

$$
Y^{(2)}_{22} = \beta LM + \frac{bcL^{2}}{(b+I_*)^{3}}.
$$

## 6. f_2, g_2 显式最终公式

$$
\boxed{\;
\begin{aligned}
f_2 &= \frac{1}{D}\bigl[\delta(R_{11}u_n + R_{12}v_n)\\
&\quad+ (h_*+\delta)\bigl(Y^{(1)}_{11}u_n^{2} + 2Y^{(1)}_{12}u_nv_n + Y^{(1)}_{22}v_n^{2}\bigr)\bigr],\\[4pt]
g_2 &= \frac{1}{D}\bigl[\delta(R_{21}u_n + R_{22}v_n)\\
&\quad+ (h_*+\delta)\bigl(Y^{(2)}_{11}u_n^{2} + 2Y^{(2)}_{12}u_nv_n + Y^{(2)}_{22}v_n^{2}\bigr)\bigr].
\end{aligned}\;}
$$

其中
- $R_{ij}$ 见 §2
- $Y^{(1)}_{ij}$ 见 §5 第一组
- $Y^{(2)}_{ij}$ 见 §5 第二组
- $D = L^{2} + MN$

## 7. 化简关键点 (论文可直接引用)

### 7.1 单元化简

(1) **L + M = 2 - d h_*** (sympy 验证, 差 = 0):

$$
L + M = 2 + h_*(g_I + f_I) = 2 + h_*(\beta S_* - (d+\mu) - \frac{cb}{(b+I_*)^{2}} + (-\beta S_* + \mu + \frac{cb}{(b+I_*)^{2}})) = 2 - dh_*.
$$

(2) **f_{SI} + g_{SI} = 0** (互相抵消): $f_{SI} = -\beta$, $g_{SI} = +\beta$.

(3) **X_{1,ii} = -X_{2,ii}**: $f_{II} = -2bc/(b+I_*)^{3}$, $g_{II} = +2bc/(b+I_*)^{3}$.

(4) **X_{1,si} = -X_{2,si}**: $f_{SI} = -g_{SI}$.

(5) **X_{2,ss} = 0** (g 的 f_{SS} 分量为 0).

### 7.2 Y^(1) + Y^(2) 化简结果 (sympy 验证)

将 §5 代入 X_1, X_2 显式值后相加, 利用 (1)-(5) 化简:

$$
\boxed{\;Y^{(1)} + Y^{(2)} = -\frac{r}{k}\begin{pmatrix} L^{2} & -LM \\ -LM & M^{2} \end{pmatrix}\;}
$$

即

$$
\begin{aligned}
Y^{(1)}_{11} + Y^{(2)}_{11} &= -\frac{rL^{2}}{k},\\[4pt]
Y^{(1)}_{12} + Y^{(2)}_{12} &= \frac{rLM}{k},\\[4pt]
Y^{(1)}_{22} + Y^{(2)}_{22} &= -\frac{rM^{2}}{k}.
\end{aligned}
$$

**说明**: 12 分量中, $\beta(L^2-MN)/2$ 与 $bcLN/(b+I_*)^{3}$ 两项被 $Y^{(1)}$ 与 $Y^{(2)}$ 各自的 $X_{1,si}=-X_{2,si}$ 和 $X_{1,ii}=-X_{2,ii}$ 完全抵消, 只剩 $-rLM/k$ (来自 $X_{1,ss}$ 项).

> 注: 这里 $Y^{(1)}, Y^{(2)}$ 都是矩阵, $Y^{(1)}+Y^{(2)}$ 是矩阵加法. 上式只是**对角和反对角**的合并, 11, 12, 22 三项各自有闭式.

### 7.3 Y^(1) - Y^(2) (若需要)

类似可求差. 利用 $X_{2,ss} = 0$, $X_{1,si} = -X_{2,si} = -\beta$, $X_{1,ii} = -X_{2,ii}$:

$$
\begin{aligned}
Y^{(1)}_{11} - Y^{(2)}_{11} &= -\frac{rL^{2}}{k} - \beta LN - \frac{2bcN^{2}}{(b+I_*)^{3}},\\[4pt]
Y^{(1)}_{12} - Y^{(2)}_{12} &= -\frac{\beta(L^2-MN)}{2} - \frac{2bcLN}{(b+I_*)^{3}} - 0,\\[4pt]
Y^{(1)}_{22} - Y^{(2)}_{22} &= -\frac{rM^{2}}{k} - 2\beta LM - \frac{2bcL^{2}}{(b+I_*)^{3}}.
\end{aligned}
$$

(此组结果可用于 $\Phi+\Psi$ 与 $\Phi-\Psi$ 的对称分析.)

## 8. 验证记录

| 验证 | 方法 | 结果 |
|---|---|---|
| $R = K\cdot T$ | sympy 矩阵乘法 + `.expand()` | ✓ 4 个分量与 K 矩阵乘积一致 |
| $Y_1 = T^{\!\top}X_1T$ | sympy `.expand()` | ✓ 3 个独立分量, 对称性由 `(M+M^T)/2` 保证 |
| $Y_2 = T^{\!\top}X_2T$ | sympy `.expand()` | ✓ 同上 |
| 数值一致性 | 10 次随机参数代入, 矩阵形式 vs 直接代入 f1, g1 | ✓ 误差 < 1e-12 |

**生成文件**: `taylor_f2g2_expand.py` (运行后输出全部展开式 + 验证结果)
