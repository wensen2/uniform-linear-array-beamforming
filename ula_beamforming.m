%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ula_beamforming.m
% 均匀线性阵列(ULA)频率-波束响应分析与绘制
% N=11, d=0.05m, c=340m/s, fc=1700Hz, 均匀加权 wi=1/N
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; close all; clc;

%% ===== 参数设置 =====
N  = 11;        % 阵元个数
d  = 0.05;      % 阵元间距 (m)
c  = 340;       % 声速 (m/s)
fc = 1700;      % 频率 (Hz)

lambda = c / fc;           % 波长
fprintf('波长 lambda = %.3f m\n', lambda);
fprintf('阵元间距 d = %.3f m = %.3f lambda\n', d, d/lambda);
fprintf('阵列孔径 = %.3f m = %.3f lambda\n\n', (N-1)*d, (N-1)*d/lambda);

% 角度扫描范围 (度)
theta_deg = linspace(0.1, 179.9, 3600);  % 避免端点奇异
theta_rad = deg2rad(theta_deg);

%% ===== 波束响应计算函数 =====
% B(theta) = |sum_{i=0}^{N-1} w_i * exp(-j*2*pi*fc*d*i*cos(theta)/c)|
% 权重: w_i = (1/N) * exp(j*2*pi*fc*d*i*cos(theta0)/c), 实现主波束调向

calc_beam = @(theta0_deg) deal(...
    abs(arrayfun(@(th) ...
        abs(sum((1/N) * exp(1j*2*pi*fc*d*(0:N-1)'*(cosd(theta0_deg)-cos(th))/c))), ...
        theta_rad)) );

%% ==================== 第一部分 ====================
% 主波束方向 theta0 = 90° (正横方向/broadside)
fprintf('========== Part (1): theta0 = 90 deg ==========\n');
theta0_1 = 90;
B1 = calc_beam(theta0_1);
B1_dB = 20*log10(max(B1, 1e-10));  % dB, 截断极小值避免 -Inf

% --- 直角坐标图 ---
figure('Name', '(1) Beam Pattern, theta0=90 deg', 'Position', [100 100 1400 500]);

subplot(1,2,1);
plot(theta_deg, B1_dB, 'b-', 'LineWidth', 1.5);
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title(sprintf('频率-波束响应 (直角坐标)  \\theta_0 = %d^\\circ', theta0_1));
xlim([0 180]); ylim([-60 0]);
grid on;
% 标注主波束和第一旁瓣
[~, idx_max] = max(B1_dB);
hold on; plot(theta_deg(idx_max), B1_dB(idx_max), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(theta_deg(idx_max)+3, B1_dB(idx_max), sprintf('主瓣: %.1f^\\circ, %.1f dB', ...
    theta_deg(idx_max), B1_dB(idx_max)), 'FontSize', 9);

% 查找第一旁瓣
[pks, locs] = findpeaks(B1_dB(idx_max:end), 'NPeaks', 1);
if ~isempty(locs)
    locs = locs + idx_max - 1;
    plot(theta_deg(locs), pks, 'ms', 'MarkerSize', 8, 'LineWidth', 1.5);
    text(theta_deg(locs)+3, pks, sprintf('旁瓣: %.1f^\\circ, %.1f dB', ...
        theta_deg(locs), pks), 'FontSize', 9);
end

% --- 极坐标图 ---
theta_polar = deg2rad(90 - theta_deg);  % 行向量: 将90°(broadside)映射到极坐标顶部

subplot(1,2,2);
polardb(theta_polar, B1_dB, -60, '-b');
title(sprintf('频率-波束响应 (极坐标)  \\theta_0 = %d^\\circ', theta0_1));

%% ==================== 第二部分 ====================
% 主波束调向至 theta0 = 120°
fprintf('========== Part (2): theta0 = 120 deg ==========\n');
theta0_2 = 120;
B2 = calc_beam(theta0_2);
B2_dB = 20*log10(max(B2, 1e-10));

figure('Name', '(2) Beam Pattern, theta0=120 deg', 'Position', [120 120 1400 500]);

subplot(1,2,1);
plot(theta_deg, B2_dB, 'b-', 'LineWidth', 1.5);
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title(sprintf('频率-波束响应 (直角坐标)  \\theta_0 = %d^\\circ', theta0_2));
xlim([0 180]); ylim([-60 0]);
grid on;
[~, idx_max] = max(B2_dB);
hold on; plot(theta_deg(idx_max), B2_dB(idx_max), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(theta_deg(idx_max)+3, B2_dB(idx_max), sprintf('主瓣: %.1f^\\circ', theta_deg(idx_max)), 'FontSize', 9);

theta_polar = deg2rad(90 - theta_deg);

subplot(1,2,2);
polardb(theta_polar, B2_dB, -60, '-b');
title(sprintf('频率-波束响应 (极坐标)  \\theta_0 = %d^\\circ', theta0_2));

%% ==================== 第三部分 ====================
% 主波束调向至 theta0 = 180°
fprintf('========== Part (3): theta0 = 180 deg ==========\n');
theta0_3 = 180;
B3 = calc_beam(theta0_3);
B3_dB = 20*log10(max(B3, 1e-10));

figure('Name', '(3) Beam Pattern, theta0=180 deg', 'Position', [140 140 1400 500]);

subplot(1,2,1);
plot(theta_deg, B3_dB, 'b-', 'LineWidth', 1.5);
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title(sprintf('频率-波束响应 (直角坐标)  \\theta_0 = %d^\\circ', theta0_3));
xlim([0 180]); ylim([-60 0]);
grid on;
[~, idx_max] = max(B3_dB);
hold on; plot(theta_deg(idx_max), B3_dB(idx_max), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(theta_deg(idx_max)+3, B3_dB(idx_max), sprintf('主瓣: %.1f^\\circ', theta_deg(idx_max)), 'FontSize', 9);

theta_polar = deg2rad(90 - theta_deg);

subplot(1,2,2);
polardb(theta_polar, B3_dB, -60, '-b');
title(sprintf('频率-波束响应 (极坐标)  \\theta_0 = %d^\\circ', theta0_3));

% 观察总结
fprintf('\n===== 第三部分观察总结 =====\n');
fprintf('1. 当主波束调向至 180°(端射方向/endfire)时, 波束图明显展宽。\n');
fprintf('2. 端射方向的波束宽度远大于正横方向(broadside)的波束宽度。\n');
fprintf('   这是因为ULA的有效孔径在端射方向投影为 d*cos(180°)=-d,\n');
fprintf('   有效孔径减小导致角度分辨率降低。\n');
fprintf('3. 波束在 0°(另一端射方向)也出现了一个对称的主瓣,\n');
fprintf('   这是因为线性阵列具有前后模糊性(左右模糊)。\n');
fprintf('4. 旁瓣电平与正横方向相比有所变化,整体方向性变差。\n');

%% ==================== 第四部分 ====================
% 主波束 theta0=90°, 在 theta=155° 处形成零点
fprintf('\n========== Part (4): theta0=90 deg, null at 155 deg ==========\n');
theta0_4 = 90;
theta_null = 155;

% 使用零点导向 (null-steering) 方法:
% w_s = (1/N) * a(theta0)  (均匀加权波束导向向量)
% w_null = w_s - (a^H(theta_null) * w_s / a^H(theta_null) * a(theta_null)) * a(theta_null)
% 即: 将 w_s 投影到与 a(theta_null) 正交的子空间

a0   = exp(1j*2*pi*fc*d*(0:N-1)'*cosd(theta0_4)/c);     % a(theta0)
a_null = exp(1j*2*pi*fc*d*(0:N-1)'*cosd(theta_null)/c);  % a(theta_null)
w_s  = (1/N) * a0;                                        % 均匀加权
alpha = (a_null' * w_s) / (a_null' * a_null);              % 投影系数
w_null = w_s - alpha * a_null;                             % 零点导向权重

% 验证零点位置
resp_null_dir = abs(w_null' * a_null);
fprintf('零点方向响应幅度 = %.2e (应接近0)\n', resp_null_dir);
fprintf('主波束方向响应幅度 = %.4f\n', abs(w_null' * a0));

% 计算波束响应
B4 = abs(arrayfun(@(th) abs(w_null' * exp(1j*2*pi*fc*d*(0:N-1)'*cosd(th)/c)), theta_rad));
B4_dB = 20*log10(max(B4, 1e-10));

figure('Name', '(4) Beam Pattern with Null at 155 deg', 'Position', [160 160 1400 500]);

subplot(1,2,1);
plot(theta_deg, B4_dB, 'b-', 'LineWidth', 1.5);
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title(sprintf('频率-波束响应 (直角坐标)  \\theta_0=%d^\\circ, 零点@%d^\\circ', theta0_4, theta_null));
xlim([0 180]); ylim([-60 0]);
grid on;
% 标注主瓣和零点
[~, idx_max] = max(B4_dB);
hold on; plot(theta_deg(idx_max), B4_dB(idx_max), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(theta_deg(idx_max)+3, B4_dB(idx_max), sprintf('主瓣: %.1f^\\circ', theta_deg(idx_max)), 'FontSize', 9);

% 标注零点
[~, idx_null] = min(abs(theta_deg - theta_null));
plot(theta_deg(idx_null), B4_dB(idx_null), 'rv', 'MarkerSize', 10, 'LineWidth', 1.5);
text(theta_deg(idx_null)-15, B4_dB(idx_null)+3, ...
    sprintf('零点@%d^\\circ (%.1f dB)', theta_null, B4_dB(idx_null)), 'FontSize', 9);

theta_polar = deg2rad(90 - theta_deg);

subplot(1,2,2);
polardb(theta_polar, B4_dB, -60, '-b');
title(sprintf('频率-波束响应 (极坐标)  \\theta_0=%d^\\circ, 零点@%d^\\circ', theta0_4, theta_null));

fprintf('零点导向完成: 在 theta=%.0f° 处形成深度零点。\n', theta_null);
fprintf('代价: 主瓣略有展宽, 旁瓣电平有所升高。\n');

%% ==================== 第五部分 (附加题) ====================
% 参数调节与不同加权方式的影响分析
fprintf('\n========== Part (5): 参数调节与加权方式对比 ==========\n');

% ----- 5.1 阵元个数 N 的影响 -----
fprintf('--- 5.1 阵元个数 N 的影响 ---\n');
figure('Name', '(5.1) Effect of N', 'Position', [200 200 1400 500]);

theta0_5 = 90;
N_values = [5, 11, 21];
colors = {'r', 'g', 'b'};
styles = {'--', '-', '-.'};

subplot(1,2,1); hold on;
for k = 1:length(N_values)
    N_k = N_values(k);
    B5a = abs(arrayfun(@(th) ...
        abs(sum((1/N_k) * exp(1j*2*pi*fc*d*(0:N_k-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5a_dB = 20*log10(max(B5a, 1e-10));
    plot(theta_deg, B5a_dB, [styles{k} colors{k}], 'LineWidth', 1.5, ...
        'DisplayName', sprintf('N=%d', N_k));
end
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title('阵元个数 N 对波束图的影响');
xlim([0 180]); ylim([-60 0]);
legend('Location', 'best'); grid on;

subplot(1,2,2); hold on;
% 极坐标对比 - 仅绘制 N=11 和 N=21
for k = 2:3
    N_k = N_values(k);
    B5a = abs(arrayfun(@(th) ...
        abs(sum((1/N_k) * exp(1j*2*pi*fc*d*(0:N_k-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5a_dB = 20*log10(max(B5a, 1e-10));
    theta_p = deg2rad(90 - theta_deg);
    rho_p = B5a_dB;
    if k == 2
        polardb(theta_p, rho_p, -60, '-b');
        title('N=11 vs N=21 (极坐标)');
    else
        hold on;
        yy = 0.7*rho_p.*cos(theta_p);
        xx = 0.7*rho_p.*sin(theta_p);
        plot(xx, yy, 'r-', 'LineWidth', 1.5);
        legend('N=11', 'N=21', 'Location', 'best');
    end
end

fprintf('观察: N 增大 → 主瓣变窄, 旁瓣降低, 方向性增强, 分辨率提高。\n\n');

% ----- 5.2 阵元间距 d 的影响 -----
fprintf('--- 5.2 阵元间距 d 的影响 ---\n');
figure('Name', '(5.2) Effect of d', 'Position', [220 220 1400 500]);

d_values = [0.025, 0.05, 0.10];  % lambda/8, lambda/4, lambda/2
d_labels = {'d=0.025m (\lambda/8)', 'd=0.05m (\lambda/4)', 'd=0.10m (\lambda/2)'};

subplot(1,2,1); hold on;
for k = 1:length(d_values)
    d_k = d_values(k);
    B5b = abs(arrayfun(@(th) ...
        abs(sum((1/N) * exp(1j*2*pi*fc*d_k*(0:N-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5b_dB = 20*log10(max(B5b, 1e-10));
    plot(theta_deg, B5b_dB, [styles{k} colors{k}], 'LineWidth', 1.5, ...
        'DisplayName', d_labels{k});
end
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title('阵元间距 d 对波束图的影响');
xlim([0 180]); ylim([-60 0]);
legend('Location', 'best'); grid on;

subplot(1,2,2); hold on;
for k = 1:length(d_values)
    d_k = d_values(k);
    B5b = abs(arrayfun(@(th) ...
        abs(sum((1/N) * exp(1j*2*pi*fc*d_k*(0:N-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5b_dB = 20*log10(max(B5b, 1e-10));
    theta_p = deg2rad(90 - theta_deg);
    rho_p = B5b_dB;
    yy = 0.7*rho_p.*cos(theta_p');
    xx = 0.7*rho_p.*sin(theta_p');
    plot(xx, yy, colors{k}, 'LineWidth', 1.5, 'DisplayName', d_labels{k});
end
legend('Location', 'best');
title('阵元间距 d 的影响 (极坐标)');
axis equal; axis off;

fprintf('观察: d 增大 → 主瓣变窄, 方向性增强;\n');
fprintf('      但当 d > lambda/2 时可能出现栅瓣(grating lobe)。\n\n');

% ----- 5.3 频率 fc 的影响 -----
fprintf('--- 5.3 频率 fc 的影响 ---\n');
figure('Name', '(5.3) Effect of fc', 'Position', [240 240 1400 500]);

fc_values = [850, 1700, 3400];
fc_labels = {'fc=850Hz', 'fc=1700Hz', 'fc=3400Hz'};

subplot(1,2,1); hold on;
for k = 1:length(fc_values)
    fc_k = fc_values(k);
    B5c = abs(arrayfun(@(th) ...
        abs(sum((1/N) * exp(1j*2*pi*fc_k*d*(0:N-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5c_dB = 20*log10(max(B5c, 1e-10));
    plot(theta_deg, B5c_dB, [styles{k} colors{k}], 'LineWidth', 1.5, ...
        'DisplayName', fc_labels{k});
end
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title('频率 fc 对波束图的影响');
xlim([0 180]); ylim([-60 0]);
legend('Location', 'best'); grid on;

subplot(1,2,2); hold on;
for k = 1:length(fc_values)
    fc_k = fc_values(k);
    B5c = abs(arrayfun(@(th) ...
        abs(sum((1/N) * exp(1j*2*pi*fc_k*d*(0:N-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5c_dB = 20*log10(max(B5c, 1e-10));
    theta_p = deg2rad(90 - theta_deg);
    rho_p = B5c_dB;
    yy = 0.7*rho_p.*cos(theta_p');
    xx = 0.7*rho_p.*sin(theta_p');
    plot(xx, yy, colors{k}, 'LineWidth', 1.5, 'DisplayName', fc_labels{k});
end
legend('Location', 'best');
title('频率 fc 的影响 (极坐标)');
axis equal; axis off;

fprintf('观察: fc 增大(波长减小) → 等效 d/lambda 增大 → 主瓣变窄;\n');
fprintf('      高频下容易出现栅瓣, 低频下主瓣较宽。\n\n');

% ----- 5.4 不同加权方式的影响 -----
fprintf('--- 5.4 不同加权方式的影响 ---\n');
figure('Name', '(5.4) Effect of Weighting', 'Position', [260 260 1400 500]);

% 统一调向至 90°
w_uniform = (1/N) * ones(N, 1);         % 均匀加权
w_hamming = hamming(N);                  % Hamming 加权
w_hamming = w_hamming / sum(w_hamming);  % 归一化
w_hann    = hann(N);                     % Hann 加权
w_hann    = w_hann / sum(w_hann);        % 归一化
w_cheb    = chebwin(N, 30);              % Chebyshev 加权 (-30dB 旁瓣)
w_cheb    = w_cheb / sum(w_cheb);

weight_methods = {w_uniform, w_hamming, w_hann, w_cheb};
method_names = {'Uniform', 'Hamming', 'Hann', 'Chebyshev(-30dB)'};
method_styles = {'b-', 'r--', 'g-.', 'm:'};

subplot(1,2,1); hold on;
for k = 1:4
    wk = weight_methods{k};
    % 注意: 仅使用幅度加权(不含相位), 相位通过调向实现
    B5d = abs(arrayfun(@(th) ...
        abs(sum(wk .* exp(1j*2*pi*fc*d*(0:N-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5d_dB = 20*log10(max(B5d, 1e-10));
    plot(theta_deg, B5d_dB, method_styles{k}, 'LineWidth', 1.5, ...
        'DisplayName', method_names{k});
end
xlabel('\theta (deg)'); ylabel('B_\theta(\theta) (dB)');
title('不同加权方式对波束图的影响');
xlim([0 180]); ylim([-60 0]);
legend('Location', 'best'); grid on;

subplot(1,2,2); hold on;
for k = 1:4
    wk = weight_methods{k};
    B5d = abs(arrayfun(@(th) ...
        abs(sum(wk .* exp(1j*2*pi*fc*d*(0:N-1)'*(cosd(theta0_5)-cos(th))/c))), ...
        theta_rad));
    B5d_dB = 20*log10(max(B5d, 1e-10));
    theta_p = deg2rad(90 - theta_deg);
    rho_p = B5d_dB;
    yy = 0.7*rho_p.*cos(theta_p');
    xx = 0.7*rho_p.*sin(theta_p');
    plot(xx, yy, method_styles{k}(1), 'LineWidth', 1.5, 'DisplayName', method_names{k});
end
legend('Location', 'best');
title('不同加权方式 (极坐标)');
axis equal; axis off;

fprintf('观察:\n');
fprintf('  Uniform:   最窄主瓣, 最高旁瓣 (~-13dB)\n');
fprintf('  Hamming:   主瓣略宽, 旁瓣降低 (~-43dB)\n');
fprintf('  Hann:      主瓣较宽, 旁瓣更低\n');
fprintf('  Chebyshev: 可设计旁瓣电平, 等旁瓣特性\n');
fprintf('  结论: 主瓣宽度与旁瓣电平之间存在折中关系。\n');

fprintf('\n========== 全部任务完成 ==========\n');
