function plot_all_results(t, ecg_clean, demo, snr_demo, perf, wavelet, level)
% plot_all_results - 生成全部实验结果可视化图形（共5张图）
%
% 图形列表：
%   图1 (fig1_timedomain.png)  - 时域去噪对比（4子图，5秒窗口）
%   图2 (fig2_spectrum.png)    - 频谱对比（5子图，0~100Hz）
%   图3 (fig3_snr_curve.png)   - 输出SNR随输入SNR变化曲线
%   图4 (fig4_prd_bar.png)     - 各SNR水平下PRD对比柱状图
%   图5 (fig5_wavelet_coef.png)- 含噪/去噪后小波系数逐层对比
%
% 输入参数：
%   t        - 时间轴（秒）
%   ecg_clean- 干净参考ECG信号
%   demo     - 演示数据结构体（含各方法去噪结果和指标）
%   snr_demo - 演示用输入SNR（dB）
%   perf     - 多SNR性能数据结构体（.snr_input,.snr_out,.prd_out,.rmse_out）
%   wavelet  - 小波基名称（用于小波系数图标题）
%   level    - 分解层数

% 公共绘图参数
WIN_SEC  = 5;                          % 时域图显示窗口（秒）
WIN_PTS  = min(round(WIN_SEC*(t(2)-t(1))^-1), length(t)); % 窗口点数
t_win    = t(1:WIN_PTS);               % 截短时间轴
fs_est   = 1/(t(2)-t(1));             % 从时间轴估算采样率

method_colors  = {'b', 'g', 'm'};  % 巴特沃斯(蓝)/VisuShrink(绿)/提出方法(品红)
method_names   = {'巴特沃斯带通滤波', 'VisuShrink软阈值', '提出方法(BayesShrink+Firm)'};

% ================================================================
% 图1：时域去噪效果对比（4子图）
% ================================================================
fig1 = figure('Name', '时域去噪对比', ...
    'Position', [50, 50, 1400, 900], 'Color', 'w');

% --- 子图1：含噪信号 vs 干净参考 ---
subplot(4,1,1);
plot(t_win, demo.noisy(1:WIN_PTS),  'r', 'LineWidth', 0.8); hold on;
plot(t_win, ecg_clean(1:WIN_PTS), 'k--', 'LineWidth', 1.5);
set_subplot_style(sprintf('含噪ECG信号（输入SNR = %d dB）', snr_demo));
legend('含噪信号', '干净参考', 'Location', 'northeast', 'FontSize', 9);

% --- 子图2：巴特沃斯结果 ---
subplot(4,1,2);
plot(t_win, demo.butterworth(1:WIN_PTS), 'Color', method_colors{1}, 'LineWidth', 1.2); hold on;
plot(t_win, ecg_clean(1:WIN_PTS), 'k--', 'LineWidth', 1.5);
set_subplot_style(sprintf('巴特沃斯带通滤波 | 输出SNR=%.2f dB | PRD=%.2f%%', ...
    demo.metrics_butter.SNR, demo.metrics_butter.PRD));
legend('巴特沃斯', '干净参考', 'Location', 'northeast', 'FontSize', 9);

% --- 子图3：VisuShrink结果 ---
subplot(4,1,3);
plot(t_win, demo.visushrink(1:WIN_PTS), 'Color', method_colors{2}, 'LineWidth', 1.2); hold on;
plot(t_win, ecg_clean(1:WIN_PTS), 'k--', 'LineWidth', 1.5);
set_subplot_style(sprintf('VisuShrink软阈值 | 输出SNR=%.2f dB | PRD=%.2f%%', ...
    demo.metrics_visu.SNR, demo.metrics_visu.PRD));
legend('VisuShrink', '干净参考', 'Location', 'northeast', 'FontSize', 9);

% --- 子图4：提出方法结果 ---
subplot(4,1,4);
plot(t_win, demo.proposed(1:WIN_PTS), 'Color', method_colors{3}, 'LineWidth', 1.2); hold on;
plot(t_win, ecg_clean(1:WIN_PTS), 'k--', 'LineWidth', 1.5);
set_subplot_style(sprintf('提出方法（BayesShrink+Firm阈值）| 输出SNR=%.2f dB | PRD=%.2f%%', ...
    demo.metrics_prop.SNR, demo.metrics_prop.PRD));
legend('提出方法', '干净参考', 'Location', 'northeast', 'FontSize', 9);

sgtitle(sprintf('ECG信号去噪时域对比（输入SNR=%ddB，混合噪声，前%d秒）', ...
    snr_demo, WIN_SEC), 'FontSize', 14, 'FontWeight', 'bold');
saveas(fig1, fullfile('results', 'fig1_timedomain.png'));
fprintf('   [保存] fig1_timedomain.png\n');

% ================================================================
% 图2：频谱对比（5子图，对数幅度谱）
% ================================================================
fig2 = figure('Name', '频谱对比', ...
    'Position', [50, 50, 1200, 950], 'Color', 'w');

N_full     = length(ecg_clean);
freqs_full = (0:N_full/2-1) * fs_est / N_full;   % 频率轴（Hz）
f_max_disp = 100;                                  % 显示最高频率（Hz）
f_idx      = freqs_full <= f_max_disp;

all_sigs   = {ecg_clean, demo.noisy, demo.butterworth, demo.visushrink, demo.proposed};
sig_labels = {'原始干净ECG', ...
              sprintf('含噪ECG（输入SNR=%ddB）', snr_demo), ...
              sprintf('巴特沃斯  |SNR=%.1fdB', demo.metrics_butter.SNR), ...
              sprintf('VisuShrink|SNR=%.1fdB', demo.metrics_visu.SNR), ...
              sprintf('提出方法  |SNR=%.1fdB', demo.metrics_prop.SNR)};
sig_colors = {'k', 'r', 'b', 'g', 'm'};  % 干净/含噪/巴特沃斯/VisuShrink/提出方法

for i = 1:5
    subplot(5,1,i);
    spec     = abs(fft(all_sigs{i}(1:N_full)));
    spec_pos = spec(1:N_full/2);                  % 取单边频谱
    spec_dB  = 20*log10(spec_pos + eps);           % 转换为dB
    plot(freqs_full(f_idx), spec_dB(f_idx), 'Color', sig_colors{i}, 'LineWidth', 1.0);
    ylabel('幅度 (dB)', 'FontSize', 9);
    title(sig_labels{i}, 'FontSize', 10, 'FontWeight', 'bold');
    xlim([0, f_max_disp]); grid on; box on;
    if i == 5
        xlabel('频率 (Hz)', 'FontSize', 10);
    end
end
sgtitle('ECG信号去噪前后单边幅度频谱对比（0~100 Hz）', ...
    'FontSize', 14, 'FontWeight', 'bold');
saveas(fig2, fullfile('results', 'fig2_spectrum.png'));
fprintf('   [保存] fig2_spectrum.png\n');

% ================================================================
% 图3：输出SNR随输入SNR变化曲线（性能对比）
% ================================================================
fig3 = figure('Name', 'SNR性能曲线', ...
    'Position', [50, 50, 900, 600], 'Color', 'w');

markers = {'o-', 's-', 'd-'};
for m = 1:3
    plot(perf.snr_input, perf.snr_out(:,m), markers{m}, ...
        'Color', method_colors{m}, 'LineWidth', 2, 'MarkerSize', 8, ...
        'MarkerFaceColor', method_colors{m}); hold on;
end

% 绘制理想参考线（输出SNR=输入SNR，即无任何改善）
plot(perf.snr_input, perf.snr_input, 'k:', 'LineWidth', 1.5, 'DisplayName', '参考线（无改善）');

xlabel('输入SNR (dB)', 'FontSize', 12);
ylabel('输出SNR (dB)', 'FontSize', 12);
title('去噪输出信噪比随输入信噪比变化曲线（混合噪声）', 'FontSize', 13, 'FontWeight', 'bold');
legend([method_names, {'参考线（输出=输入）'}], ...
    'Location', 'northwest', 'FontSize', 10);
xticks(perf.snr_input);
xticklabels(arrayfun(@(x)sprintf('%d dB',x), perf.snr_input, 'UniformOutput', false));
grid on; box on; set(gca, 'FontSize', 11);
saveas(fig3, fullfile('results', 'fig3_snr_curve.png'));
fprintf('   [保存] fig3_snr_curve.png\n');

% ================================================================
% 图4：各SNR水平下PRD对比柱状图
% ================================================================
fig4 = figure('Name', 'PRD柱状图', ...
    'Position', [50, 50, 1000, 600], 'Color', 'w');

bar_data = perf.prd_out;    % 行=SNR水平，列=3种方法
b = bar(1:length(perf.snr_input), bar_data, 'grouped');
for m = 1:3
    b(m).FaceColor = method_colors{m};
    b(m).EdgeColor = 'none';
    b(m).FaceAlpha = 0.85;
end

% 在每个柱顶标注数值
for m = 1:3
    for i = 1:length(perf.snr_input)
        x_pos = b(m).XEndPoints(i);
        y_pos = b(m).YEndPoints(i);
        text(x_pos, y_pos + 0.1, sprintf('%.1f', bar_data(i,m)), ...
            'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold');
    end
end

xticks(1:length(perf.snr_input));
xticklabels(arrayfun(@(x)sprintf('%d dB',x), perf.snr_input, 'UniformOutput', false));
xlabel('输入SNR (dB)', 'FontSize', 12);
ylabel('PRD (%)', 'FontSize', 12);
title('各输入SNR水平下三种方法PRD对比（混合噪声，越低越好）', ...
    'FontSize', 13, 'FontWeight', 'bold');
legend(method_names, 'Location', 'northeast', 'FontSize', 10);
grid on; box on; set(gca, 'FontSize', 11);
saveas(fig4, fullfile('results', 'fig4_prd_bar.png'));
fprintf('   [保存] fig4_prd_bar.png\n');

% ================================================================
% 图5：小波系数逐层对比（含噪 vs 提出方法去噪后）
% ================================================================
fig5 = figure('Name', '小波系数对比', ...
    'Position', [50, 50, 1400, 1100], 'Color', 'w');

% 对含噪和去噪信号做小波分解
[C_noisy,   L_noisy  ] = wavedec(demo.noisy,    level, wavelet);
[C_denoised,L_denoised] = wavedec(demo.proposed, level, wavelet);

num_rows = level + 1;   % level层细节 + 1层近似，共level+1行

for j = 1:level
    % 提取第j层细节系数（j=1最细尺度/最高频，j=level最粗尺度/最低频）
    d_noisy = detcoef(C_noisy,    L_noisy,    j);
    d_den   = detcoef(C_denoised, L_denoised, j);
    t_coef  = linspace(0, t(end), length(d_noisy));

    % ---- 关键修复：以含噪系数幅值范围为基准，左右列统一ylim ----
    % 目的：让去噪后的幅值压制效果可以与含噪直接比较，避免右列自动缩放
    % 使用含噪系数的最大绝对值加5%余量作为统一y轴上下界
    y_max  = max(abs(d_noisy)) * 1.05;
    y_max  = max(y_max, 1e-6);          % 防止全零时ylim崩溃
    y_lim  = [-y_max, y_max];

    subplot(num_rows, 2, 2*j-1);        % 左列：含噪系数
    plot(t_coef, d_noisy, 'r', 'LineWidth', 0.7);
    title(sprintf('含噪 - cD%d（第%d层）', j, j), 'FontSize', 9, 'FontWeight', 'bold');
    ylabel('系数值', 'FontSize', 8);
    grid on; xlim([0, t(end)]); ylim(y_lim);   % 统一y轴范围
    set(gca, 'FontSize', 8);

    subplot(num_rows, 2, 2*j);          % 右列：去噪后系数
    plot(t_coef, d_den, 'Color', method_colors{3}, 'LineWidth', 0.7);
    % 标题加注去噪后能量保留比例（直观展示各层系数被压制的程度）
    energy_ratio = norm(d_den) / (norm(d_noisy) + eps) * 100;
    title(sprintf('去噪后 - cD%d | 能量保留=%.1f%%', j, energy_ratio), ...
          'FontSize', 9, 'FontWeight', 'bold');
    ylabel('系数值', 'FontSize', 8);
    grid on; xlim([0, t(end)]); ylim(y_lim);   % 与左列完全相同的y轴范围
    set(gca, 'FontSize', 8);
end

% ---- 最底行：近似系数（cA_level，低频包络，左右同样统一ylim）----
app_noisy = appcoef(C_noisy,    L_noisy,    wavelet, level);
app_den   = appcoef(C_denoised, L_denoised, wavelet, level);
t_app     = linspace(0, t(end), length(app_noisy));

y_max_app = max(abs(app_noisy)) * 1.05;
y_lim_app = [-y_max_app, y_max_app];

subplot(num_rows, 2, 2*level+1);
plot(t_app, app_noisy, 'r', 'LineWidth', 0.9);
title(sprintf('含噪 - cA%d（近似系数）', level), 'FontSize', 9, 'FontWeight', 'bold');
xlabel('时间 (s)', 'FontSize', 8); ylabel('系数值', 'FontSize', 8);
grid on; xlim([0, t(end)]); ylim(y_lim_app);
set(gca, 'FontSize', 8);

subplot(num_rows, 2, 2*level+2);
plot(t_app, app_den, 'Color', method_colors{3}, 'LineWidth', 0.9);
title(sprintf('去噪后 - cA%d（近似系数，未阈值处理）', level), 'FontSize', 9, 'FontWeight', 'bold');
xlabel('时间 (s)', 'FontSize', 8); ylabel('系数值', 'FontSize', 8);
grid on; xlim([0, t(end)]); ylim(y_lim_app);
set(gca, 'FontSize', 8);

sgtitle(sprintf('%s小波%d层分解：系数去噪前后对比（左含噪，右去噪）', ...
    upper(wavelet), level), 'FontSize', 13, 'FontWeight', 'bold');
saveas(fig5, fullfile('results', 'fig5_wavelet_coef.png'));
fprintf('   [保存] fig5_wavelet_coef.png\n');

% ================================================================
% 图6（附加）：三种方法的RMSE对比折线图
% ================================================================
fig6 = figure('Name', 'RMSE曲线', ...
    'Position', [50, 50, 900, 500], 'Color', 'w');
for m = 1:3
    semilogy(perf.snr_input, perf.rmse_out(:,m), markers{m}, ...
        'Color', method_colors{m}, 'LineWidth', 2, 'MarkerSize', 8, ...
        'MarkerFaceColor', method_colors{m}); hold on;
end
xlabel('输入SNR (dB)', 'FontSize', 12);
ylabel('RMSE（对数坐标）', 'FontSize', 12);
title('RMSE随输入SNR变化（对数坐标，越低越好）', 'FontSize', 13, 'FontWeight', 'bold');
legend(method_names, 'Location', 'northeast', 'FontSize', 10);
xticks(perf.snr_input); grid on; box on; set(gca, 'FontSize', 11);
saveas(fig6, fullfile('results', 'fig6_rmse_curve.png'));
fprintf('   [保存] fig6_rmse_curve.png\n');

fprintf('\n   [完成] 全部%d张图形已保存至 results/ 目录\n', 6);

end  % end of main function


% ================================================================
%                     局部辅助函数
% ================================================================

function set_subplot_style(title_str)
% 统一设置子图样式（标题、坐标轴标签、网格、显示范围）
xlabel('时间 (s)', 'FontSize', 9);
ylabel('幅值 (归一化)', 'FontSize', 9);
title(title_str, 'FontSize', 10, 'FontWeight', 'bold');
grid on; box on;
set(gca, 'FontSize', 9);
end
