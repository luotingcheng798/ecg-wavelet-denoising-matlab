function [ecg_noisy, noise] = add_noise_to_ecg(ecg_clean, fs, snr_db, noise_type)
% add_noise_to_ecg - 向干净ECG信号添加指定类型的噪声
%
% ECG信号在实际采集中常见噪声类型：
%   1. AWGN（加性高斯白噪声）：仪器热噪声、量化噪声
%   2. baseline（基线游走）：电极-皮肤阻抗变化、呼吸运动
%   3. pli（工频干扰）：50/60Hz交流电磁场干扰
%   4. ma（肌电伪影）：骨骼肌收缩产生的宽带高频噪声
%   5. mixed（混合噪声）：以上噪声的实际组合，最接近临床场景
%
% 噪声功率按目标SNR精确缩放：
%   SNR(dB) = 10·log₁₀(P_signal / P_noise)
%   P_noise = P_signal / 10^(SNR/10)
%
% 输入参数：
%   ecg_clean  - 干净ECG信号（行向量）
%   fs         - 采样率（Hz）
%   snr_db     - 目标输入信噪比（dB）
%   noise_type - 噪声类型字符串（见上方说明）
%
% 输出参数：
%   ecg_noisy  - 含噪ECG信号
%   noise      - 单独的噪声信号（用于分析）

N              = length(ecg_clean);   % 信号长度
t              = (0:N-1) / fs;        % 时间轴

% 计算干净信号功率，用于噪声功率缩放
signal_power       = mean(ecg_clean .^ 2);
noise_power_target = signal_power / (10^(snr_db/10));  % 目标噪声功率

switch lower(noise_type)

    case 'awgn'
        % ---- 加性高斯白噪声（AWGN）----
        % 模拟仪器电气噪声，功率谱密度均匀分布在全频段
        noise = randn(1, N);

    case 'baseline'
        % ---- 基线游走噪声 ----
        % 由呼吸（0.15-0.4Hz）和电极运动引起，叠加低频正弦
        noise = 0.60 * sin(2*pi*0.15*t) ...           % 呼吸基频（~9次/分）
              + 0.30 * sin(2*pi*0.30*t + pi/4) ...    % 二谐波
              + 0.10 * randn(1, N);                    % 叠加少量随机波动

    case 'pli'
        % ---- 工频干扰（Power Line Interference）----
        % 50Hz基频及其谐波（中国电网标准频率）
        noise = 0.80 * sin(2*pi*50*t) ...             % 50Hz基频
              + 0.20 * sin(2*pi*100*t + pi/6);        % 100Hz二次谐波

    case 'ma'
        % ---- 肌电伪影（Muscle Artifact）----
        % 骨骼肌收缩产生的宽带高频噪声（主要能量分布在20-500Hz）
        noise_raw = randn(1, N);
        [b_ma, a_ma] = butter(4, [20, min(150, fs/2-1)]/(fs/2), 'bandpass');
        noise = filtfilt(b_ma, a_ma, noise_raw);  % 带通白噪声模拟肌电

    case 'mixed'
        % ---- 混合噪声（最接近实际临床采集场景）----
        % 按比例混合：AWGN(50%) + 基线游走(30%) + 工频干扰(20%)
        noise_awgn  = randn(1, N);
        noise_bw    = sin(2*pi*0.15*t) + 0.5*sin(2*pi*0.3*t + pi/4);
        noise_pli   = 0.5 * sin(2*pi*50*t);
        % 将各分量归一化后加权叠加
        noise_awgn  = noise_awgn / std(noise_awgn);
        noise_bw    = noise_bw   / std(noise_bw);
        noise_pli   = noise_pli  / std(noise_pli);
        noise = 0.50*noise_awgn + 0.30*noise_bw + 0.20*noise_pli;

    otherwise
        error('add_noise_to_ecg: 未知噪声类型"%s"，请选择awgn/baseline/pli/ma/mixed', ...
            noise_type);
end

% ---- 将噪声功率缩放至目标SNR ----
noise_power_actual = mean(noise .^ 2);
if noise_power_actual < eps
    error('add_noise_to_ecg: 噪声功率接近零，请检查参数');
end
scale_factor = sqrt(noise_power_target / noise_power_actual);
noise        = noise * scale_factor;  % 缩放后噪声功率 = noise_power_target

% 叠加噪声生成含噪信号
ecg_noisy = ecg_clean + noise;

end
