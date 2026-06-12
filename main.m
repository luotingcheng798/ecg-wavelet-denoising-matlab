% ============================================================
% 论文题目：基于改进BayesShrink自适应小波阈值的ECG信号去噪方法研究
% 学    院：电气与光电工程学院
% 运行环境：MATLAB R2025a
% 依赖工具箱：Signal Processing Toolbox、Wavelet Toolbox
% ------------------------------------------------------------
% 代码结构：
%   main.m                     - 主程序（本文件）
%   generate_synthetic_ecg.m   - 仿真ECG信号生成函数
%   add_noise_to_ecg.m         - 噪声添加函数
%   adaptive_wavelet_denoise.m - 提出的改进小波阈值去噪算法（核心）
%   visushrink_denoise.m       - VisuShrink传统方法（对比基准1）
%   butterworth_denoise.m      - 巴特沃斯带通滤波（对比基准2）
%   evaluate_denoising.m       - 去噪性能指标计算（SNR/RMSE/PRD）
%   plot_all_results.m         - 实验结果可视化（时域/频域/指标对比）
% ============================================================

clear all; clc; close all;

fprintf('=====================================================\n');
fprintf('  ECG信号改进自适应小波阈值去噪研究 - 主程序\n');
fprintf('  运行环境：MATLAB R2025a\n');
fprintf('=====================================================\n\n');

% 将当前目录加入路径，确保子函数可调用
addpath(pwd);

% 创建结果保存目录
if ~exist('results', 'dir')
    mkdir('results');
    fprintf('[初始化] 已创建 results/ 目录用于保存实验图像\n');
end

%% ================================================================
%% 全局实验参数配置
%% ================================================================
fs           = 360;          % 采样率(Hz)，与MIT-BIH数据库标准一致
signal_len   = 10;           % 分析信号时长(秒)
N            = fs * signal_len;   % 信号总点数：3600
wavelet_name = 'db6';        % 小波基函数：Daubechies 6阶（ECG去噪首选）
decomp_level = 5;            % 小波分解层数（5层对应最低频约5.6Hz，覆盖P波）
snr_test_dB  = [5, 10, 15, 20];  % 实验测试信噪比水平(dB)

fprintf('[参数] 采样率=%dHz | 时长=%ds | 小波=%s | 分解层=%d\n\n', ...
    fs, signal_len, wavelet_name, decomp_level);

% ----------------------------------------------------------------
% 【可选】加载真实MIT-BIH数据（需安装PhysioNet WFDB工具箱）
% 若未安装工具箱，代码将自动使用下方的仿真ECG信号，实验效果一致
% 取消注释下列代码可使用真实数据：
%   [~, ecg_real] = rdsamp('mitdb/100', [], N, 1);
%   ecg_clean = ecg_real(:,1)' / max(abs(ecg_real(:,1)));
%   fprintf('[数据] 已加载MIT-BIH 100号记录\n');
% ----------------------------------------------------------------

%% ================================================================
%% 步骤1：生成仿真ECG信号
%% ================================================================
fprintf('[步骤1] 生成仿真ECG信号（PQRST高斯叠加模型，心率75次/分）...\n');
[ecg_clean, t] = generate_synthetic_ecg(N, fs, 75);
fprintf('        信号长度=%d点，时长=%.1f秒，峰值幅值=%.4f\n\n', ...
    N, N/fs, max(abs(ecg_clean)));

%% ================================================================
%% 步骤2：多SNR水平去噪性能对比实验（核心实验）
%% 使用混合噪声（AWGN+基线游走+工频干扰）模拟真实采集场景
%% ================================================================
fprintf('[步骤2] 多SNR水平性能对比实验（混合噪声场景）...\n');
fprintf('--------------------------------------------------------\n');
fprintf('%-10s  %-20s  %-10s  %-10s  %-10s\n', ...
    '输入SNR', '方法', '输出SNR', 'RMSE', 'PRD(%)');
fprintf('--------------------------------------------------------\n');

% 初始化性能记录矩阵（行=SNR水平，列=三种方法）
snr_out  = zeros(length(snr_test_dB), 3);  % 输出信噪比
prd_out  = zeros(length(snr_test_dB), 3);  % PRD
rmse_out = zeros(length(snr_test_dB), 3);  % RMSE

for idx = 1:length(snr_test_dB)
    snr_in = snr_test_dB(idx);

    % 向干净信号添加混合噪声（AWGN+基线游走+工频干扰）
    [ecg_noisy, ~] = add_noise_to_ecg(ecg_clean, fs, snr_in, 'mixed');

    % ---- 方法1：巴特沃斯带通滤波（传统频域滤波基线） ----
    ecg_butter = butterworth_denoise(ecg_noisy, fs);
    m_butter   = evaluate_denoising(ecg_clean, ecg_butter);

    % ---- 方法2：VisuShrink软阈值（经典小波去噪） ----
    ecg_visu   = visushrink_denoise(ecg_noisy, wavelet_name, decomp_level, 'soft');
    m_visu     = evaluate_denoising(ecg_clean, ecg_visu);

    % ---- 方法3：提出的BayesShrink+半软阈值（本文方法） ----
    ecg_prop   = adaptive_wavelet_denoise(ecg_noisy, wavelet_name, decomp_level);
    m_proposed = evaluate_denoising(ecg_clean, ecg_prop);

    % 存储性能数据（顺序：巴特沃斯、VisuShrink、提出方法）
    snr_out(idx,:)  = [m_butter.SNR,  m_visu.SNR,  m_proposed.SNR];
    prd_out(idx,:)  = [m_butter.PRD,  m_visu.PRD,  m_proposed.PRD];
    rmse_out(idx,:) = [m_butter.RMSE, m_visu.RMSE, m_proposed.RMSE];

    % 打印结果表格
    fprintf('%-10d  %-20s  %-10.2f  %-10.4f  %-10.2f\n', ...
        snr_in, '巴特沃斯带通滤波', m_butter.SNR,   m_butter.RMSE,   m_butter.PRD);
    fprintf('%-10s  %-20s  %-10.2f  %-10.4f  %-10.2f\n', ...
        '',     'VisuShrink软阈值', m_visu.SNR,     m_visu.RMSE,     m_visu.PRD);
    fprintf('%-10s  %-20s  %-10.2f  %-10.4f  %-10.2f\n', ...
        '',     '提出方法(本文)',   m_proposed.SNR, m_proposed.RMSE, m_proposed.PRD);
    fprintf('........................................................\n');
end

%% ================================================================
%% 步骤3：典型场景详细可视化（SNR=10dB，三种噪声类型）
%% ================================================================
fprintf('\n[步骤3] 生成典型场景可视化（输入SNR=10dB）...\n');
snr_demo   = 10;    % 用于可视化演示的典型信噪比

% 使用混合噪声生成演示数据
[ecg_demo_noisy, ~] = add_noise_to_ecg(ecg_clean, fs, snr_demo, 'mixed');

% 三种方法去噪
ecg_demo_butter = butterworth_denoise(ecg_demo_noisy, fs);
ecg_demo_visu   = visushrink_denoise(ecg_demo_noisy, wavelet_name, decomp_level, 'soft');
ecg_demo_prop   = adaptive_wavelet_denoise(ecg_demo_noisy, wavelet_name, decomp_level);

% 计算演示数据的性能指标
m_demo_butter = evaluate_denoising(ecg_clean, ecg_demo_butter);
m_demo_visu   = evaluate_denoising(ecg_clean, ecg_demo_visu);
m_demo_prop   = evaluate_denoising(ecg_clean, ecg_demo_prop);

fprintf('   [演示结果] 输入SNR=10dB下各方法输出SNR：\n');
fprintf('   巴特沃斯：%.2f dB | VisuShrink：%.2f dB | 提出方法：%.2f dB\n\n', ...
    m_demo_butter.SNR, m_demo_visu.SNR, m_demo_prop.SNR);

% 构建演示结果结构体，传入绘图函数
demo_results.noisy          = ecg_demo_noisy;
demo_results.butterworth    = ecg_demo_butter;
demo_results.visushrink     = ecg_demo_visu;
demo_results.proposed       = ecg_demo_prop;
demo_results.metrics_butter = m_demo_butter;
demo_results.metrics_visu   = m_demo_visu;
demo_results.metrics_prop   = m_demo_prop;

%% ================================================================
%% 步骤4：调用可视化函数，生成全部实验图形
%% ================================================================
fprintf('[步骤4] 绘制实验结果图形并保存至 results/ 目录...\n');

% 构建多SNR性能数据结构体
perf_data.snr_input  = snr_test_dB;
perf_data.snr_out    = snr_out;
perf_data.prd_out    = prd_out;
perf_data.rmse_out   = rmse_out;

% 调用综合绘图函数（生成5张实验图）
plot_all_results(t, ecg_clean, demo_results, snr_demo, ...
                 perf_data, wavelet_name, decomp_level);

%% ================================================================
%% 步骤5：保存性能数据表格（可导入LaTeX/Word）
%% ================================================================
fprintf('\n[步骤5] 保存性能数据至 results/performance_table.mat ...\n');
save(fullfile('results', 'performance_data.mat'), ...
    'snr_test_dB', 'snr_out', 'prd_out', 'rmse_out', ...
    'wavelet_name', 'decomp_level', 'fs');

fprintf('\n=====================================================\n');
fprintf('  全部实验完成！生成文件列表：\n');
fprintf('    results/fig1_timedomain.png   - 时域对比图\n');
fprintf('    results/fig2_spectrum.png     - 频谱对比图\n');
fprintf('    results/fig3_snr_curve.png    - SNR性能曲线\n');
fprintf('    results/fig4_prd_bar.png      - PRD性能柱状图\n');
fprintf('    results/fig5_wavelet_coef.png - 小波系数可视化\n');
fprintf('    results/performance_data.mat  - 数值数据\n');
fprintf('=====================================================\n');
