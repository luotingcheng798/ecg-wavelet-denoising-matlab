function metrics = evaluate_denoising(ecg_clean, ecg_denoised)
% evaluate_denoising - 计算ECG信号去噪性能客观评估指标
%
% ===================== 评估指标说明 ======================
%
% 1. SNR（Signal-to-Noise Ratio，信噪比）单位：dB
%    SNR = 10·log₁₀( ||x_clean||² / ||x_clean - x_denoised||² )
%    物理意义：去噪后信号中有效信号功率与残余噪声功率之比
%    判断标准：越大越好；改善量ΔSNR = SNR_out - SNR_in
%
% 2. RMSE（Root Mean Square Error，均方根误差）单位：mV（归一化后无量纲）
%    RMSE = √( (1/N)·Σ(x_clean - x_denoised)² )
%    物理意义：重构信号与参考信号的平均偏差幅度
%    判断标准：越小越好
%
% 3. PRD（Percent Root-mean-square Difference，百分比均方根差）单位：%
%    PRD = ||x_clean - x_denoised||₂ / ||x_clean||₂ × 100%
%    物理意义：误差占原始信号能量的百分比，消除了信号幅值的影响
%    判断标准：越小越好；PRD<1%为优秀，1~5%为良好，>10%为较差
%    标准来源：Zigel et al., IEEE Trans Biomed Eng, 2000
%
% =========================================================
%
% 输入参数：
%   ecg_clean    - 原始干净ECG信号（参考/基准信号）
%   ecg_denoised - 去噪后ECG信号（与ecg_clean等长或略长）
%
% 输出参数：
%   metrics - 结构体，包含以下字段：
%     .SNR   - 信噪比（dB）
%     .RMSE  - 均方根误差
%     .PRD   - 百分比均方根差（%）

N = length(ecg_clean);   % 以参考信号长度为准

% 确保去噪信号与参考信号等长（waverec可能引入边界点）
ecg_den = ecg_denoised(1:N);

% 误差信号
err = ecg_clean - ecg_den;

% ---- 计算SNR ----
% 分母加eps防止除零（理论上ecg_clean不会全为零）
signal_energy = sum(ecg_clean .^ 2);
error_energy  = sum(err .^ 2);
metrics.SNR   = 10 * log10(signal_energy / (error_energy + eps));

% ---- 计算RMSE ----
metrics.RMSE = sqrt(mean(err .^ 2));

% ---- 计算PRD ----
metrics.PRD  = sqrt(error_energy / (signal_energy + eps)) * 100;

% 字符串格式（方便直接打印到图标题）
metrics.SNR_str  = sprintf('%.2f dB', metrics.SNR);
metrics.RMSE_str = sprintf('%.5f',    metrics.RMSE);
metrics.PRD_str  = sprintf('%.2f%%',  metrics.PRD);

end
