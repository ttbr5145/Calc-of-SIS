%% taylor_phi_psi.m
% 泰勒展开 —— 计算 phi(S_n, I_n) 和 psi(S_n, I_n)
% 依据：原问题.md（同目录下）
% =============================================
% 模型（含常数死亡率 d，仅出现在 g 方程）：
%   s_{n+1} = s_n + h * f(S_n, I_n)
%   i_{n+1} = i_n + h * g(S_n, I_n)
%   f(S_n, I_n) = r*S_n*(1 - S_n/k) - beta*S_n*I_n + mu*I_n + c*I_n/(b + I_n)
%   g(S_n, I_n) = beta*S_n*I_n - (d+mu)*I_n - c*I_n/(b + I_n)
%
% 约定：所有 S, I, s, i 必须带下标 n 或 *，无独立变量。
% 平衡点记号：S_star / I_star（即 md 中的 S_*, I_*）
%
% 输出：
%   - 一阶、二阶偏导（在 E_* = (S_*, I_*) 处）
%   - J(E_*) 矩阵（含 "1+" 在对角线）
%   - phi(S_n, I_n), psi(S_n, I_n) 的二阶展开（系数在 E_* 取值，大写自变量）
%   - Phi(s_n, i_n), Psi(s_n, i_n)：把 (S_n-S_*), (I_n-I_*) 直接代为 s_n, i_n
%   - 完整离散方程 (s_{n+1}, i_{n+1})^T = J (s_n, i_n)^T + h (Phi, Psi)^T
%   - LaTeX 形式（方便直接复制到 markdown）
%
% 依赖：Symbolic Math Toolbox
%
% 用法：
%   - 直接运行此脚本
%   - 或在 Live Editor 中打开后 "另存为 .mlx"

clear; clc;

%% 1. 定义符号变量（全部带下标 n 或 *，无独立变量）
syms S_n I_n S_star I_star h r k beta mu c b d
assume([h r k beta mu c b d], 'positive');
assume([S_n I_n S_star I_star], 'real');

%% 2. 模型 f, g（与 md 第 2 节一致）
f = r*S_n*(1 - S_n/k) - beta*S_n*I_n + mu*I_n + c*I_n/(b + I_n);
g = beta*S_n*I_n - (d + mu)*I_n - c*I_n/(b + I_n);

%% 3. 一阶偏导
f_S = diff(f, S_n);
f_I = diff(f, I_n);
g_S = diff(g, S_n);
g_I = diff(g, I_n);

%% 4. 二阶偏导
f_SS = diff(f, S_n, 2);
f_SI = diff(f, S_n, I_n);
f_II = diff(f, I_n, 2);
g_SS = diff(g, S_n, 2);
g_SI = diff(g, S_n, I_n);
g_II = diff(g, I_n, 2);

%% 5. 代入 E_* = (S_*, I_*)
vars = [S_n, I_n];
vals = [S_star, I_star];

f_S_e  = simplify(subs(f_S,  vars, vals));
f_I_e  = simplify(subs(f_I,  vars, vals));
f_SS_e = simplify(subs(f_SS, vars, vals));
f_SI_e = simplify(subs(f_SI, vars, vals));
f_II_e = simplify(subs(f_II, vars, vals));
g_S_e  = simplify(subs(g_S,  vars, vals));
g_I_e  = simplify(subs(g_I,  vars, vals));
g_SS_e = simplify(subs(g_SS, vars, vals));
g_SI_e = simplify(subs(g_SI, vars, vals));
g_II_e = simplify(subs(g_II, vars, vals));

%% 6. 输出
disp('================== 一阶导 在 E_* ==================');
fprintf('  f_{S_n}(E_*) = %s\n', char(f_S_e));
fprintf('  f_{I_n}(E_*) = %s\n', char(f_I_e));
fprintf('  g_{S_n}(E_*) = %s\n', char(g_S_e));
fprintf('  g_{I_n}(E_*) = %s\n', char(g_I_e));

disp(' ');
disp('================== 二阶导 在 E_* ==================');
fprintf('  f_{S_n S_n}(E_*) = %s\n', char(f_SS_e));
fprintf('  f_{S_n I_n}(E_*) = %s\n', char(f_SI_e));
fprintf('  f_{I_n I_n}(E_*) = %s\n', char(f_II_e));
fprintf('  g_{S_n S_n}(E_*) = %s\n', char(g_SS_e));
fprintf('  g_{S_n I_n}(E_*) = %s\n', char(g_SI_e));
fprintf('  g_{I_n I_n}(E_*) = %s\n', char(g_II_e));

%% 7. 偏差
s_n = S_n - S_star;
i_n = I_n - I_star;

%% 8. phi, psi（二阶，系数在 E_* 取值）
phi = sym(1)/2 * f_SS_e * s_n^2 + f_SI_e * s_n * i_n + sym(1)/2 * f_II_e * i_n^2;
psi = sym(1)/2 * g_SS_e * s_n^2 + g_SI_e * s_n * i_n + sym(1)/2 * g_II_e * i_n^2;

disp(phi)

disp(psi)

disp(' ');
disp('================== phi(S_n, I_n) 紧凑形式 ==================');
fprintf('  phi = ½·f_{S_n S_n}·(S_n - S_*)^2 + f_{S_n I_n}·(S_n - S_*)(I_n - I_*) + ½·f_{I_n I_n}·(I_n - I_*)^2\n');
fprintf('      = ½·(%s)·(S_n - S_*)^2 + (%s)·(S_n - S_*)(I_n - I_*) + ½·(%s)·(I_n - I_*)^2\n', ...
        char(f_SS_e), char(f_SI_e), char(f_II_e));
fprintf('      = %s\n', char(simplify(phi)));

disp(' ');
disp('================== psi(S_n, I_n) 紧凑形式 ==================');
fprintf('  psi = ½·g_{S_n S_n}·(S_n - S_*)^2 + g_{S_n I_n}·(S_n - S_*)(I_n - I_*) + ½·g_{I_n I_n}·(I_n - I_*)^2\n');
fprintf('      = ½·(%s)·(S_n - S_*)^2 + (%s)·(S_n - S_*)(I_n - I_*) + ½·(%s)·(I_n - I_*)^2\n', ...
        char(g_SS_e), char(g_SI_e), char(g_II_e));
fprintf('      = %s\n', char(simplify(psi)));

%% 9. Phi, Psi（小写自变量 s_n, i_n）
%    由于 s_n ≡ S_n - S_*, i_n ≡ I_n - I_*，把 phi,psi 中
%    (S_n - S_*) 直接代为 s_n, (I_n - I_*) 直接代为 i_n
%    二阶系数在 E_* 取值后是常数，可直接用 s_n, i_n 重建
Phi = sym(1)/2 * f_SS_e * s_n^2 + f_SI_e * s_n * i_n + sym(1)/2 * f_II_e * i_n^2;
Psi = sym(1)/2 * g_SS_e * s_n^2 + g_SI_e * s_n * i_n + sym(1)/2 * g_II_e * i_n^2;

disp(' ');
disp('================== Phi(s_n, i_n) 紧凑形式 ==================');
fprintf('  Phi = ½·f_{S_n S_n}·s_n^2 + f_{S_n I_n}·s_n·i_n + ½·f_{I_n I_n}·i_n^2\n');
fprintf('      = ½·(%s)·s_n^2 + (%s)·s_n·i_n + ½·(%s)·i_n^2\n', ...
        char(f_SS_e), char(f_SI_e), char(f_II_e));
fprintf('      = %s\n', char(Phi));

disp(' ');
disp('================== Psi(s_n, i_n) 紧凑形式 ==================');
fprintf('  Psi = ½·g_{S_n S_n}·s_n^2 + g_{S_n I_n}·s_n·i_n + ½·g_{I_n I_n}·i_n^2\n');
fprintf('      = ½·(%s)·s_n^2 + (%s)·s_n·i_n + ½·(%s)·i_n^2\n', ...
        char(g_SS_e), char(g_SI_e), char(g_II_e));
fprintf('      = %s\n', char(Psi));

%% 10. J(E_*)  1 + h·∂ 形式
J11 = simplify(1 + h*f_S_e);
J12 = simplify(h*f_I_e);
J21 = simplify(h*g_S_e);
J22 = simplify(1 + h*g_I_e);

J = [J11, J12; J21, J22];

disp(' ');
disp('================== J(E_*) ==================');
fprintf('  J11 = %s\n', char(J11));
fprintf('  J12 = %s\n', char(J12));
fprintf('  J21 = %s\n', char(J21));
fprintf('  J22 = %s\n', char(J22));

disp(' ');
disp('J matrix:');
disp(J);

%% 10. LaTeX（直接复制到 .md）
disp(' ');
disp('================== LaTeX 形式（直接复制到 .md） ==================');
fprintf('  \\varphi  = %s\n', latex(simplify(phi)));
disp(' ');
fprintf('  \\psi  = %s\n', latex(simplify(psi)));
disp(' ');

% Phi, Psi 的 LaTeX 手动构造（用 s_n, i_n 表达，与 sym 输出数学等价）
Phi_latex = ['-\frac{r}{k}s_{n}^{2} - \beta\, s_{n} i_{n}' ...
             ' - \frac{c\,b}{(b+I_{*})^{3}}\, i_{n}^{2}'];
Psi_latex = ['\beta\, s_{n} i_{n}' ...
             ' + \frac{c\,b}{(b+I_{*})^{3}}\, i_{n}^{2}'];
fprintf('  \\Phi  = %s\n', Phi_latex);
disp(' ');
fprintf('  \\Psi  = %s\n', Psi_latex);
disp(' ');
fprintf('  J(E_*) = %s\n', latex(J));

%% 11. 验证：完整离散方程
disp(' ');
disp('================== 完整离散方程 (s_{n+1}, i_{n+1})^T = J (s_n, i_n)^T + h (Phi, Psi)^T ==================');
S_next = expand(J11*s_n + J12*i_n + h*Phi);
I_next = expand(J21*s_n + J22*i_n + h*Psi);
fprintf('  s_{n+1} = %s\n', char(S_next));
fprintf('  i_{n+1} = %s\n', char(I_next));
