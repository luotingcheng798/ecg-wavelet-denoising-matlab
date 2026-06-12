function ecg_denoised = butterworth_denoise(ecg_noisy, fs)
% butterworth_denoise - 巴特沃斯带通+陷波滤波器ECG去噪（传统基线方法）
%
% ===================== 滤波器设计原理 ======================
%
% ECG信号频率成分分析：
%   P波/T波    ：0.5~10 Hz（低频，形态信息）
%   QRS波群    ：5~40  Hz（中高频，诊断关键）
%   基线游走   ：0~0.5 Hz（极低频，需高通截止）
%   肌电伪影   ：>40   Hz（高频，需低通截止）
%   工频干扰   ：50    Hz（单频，需陷波）
%
% 滤波器设计：
%   ① 4阶巴特沃斯带通滤波器：通带 [0.5, 40] Hz
%      巴特沃斯特点：通带最大平坦响应，过渡带单调衰减
%      4阶：衰减斜率 24dB/倍频程，足够抑制带外干扰
%
%   ② IIR陷波滤波器：中心频率50Hz，品质因数Q=35
%      陷波带宽 BW = f₀/Q = 50/35 ≈ 1.43 Hz（窄陷波，保留邻近频率）
%
%   采用 filtfilt（零相位双向滤波）：
%      正向滤波后反向再滤一次，相位响应相互抵消→零相位失真
%      代价：等效阶数加倍（4阶→8阶），过渡带更陡
%
% ============================================================
%
% 输入参数：
%   ecg_noisy - 含噪ECG信号（行向量）
%   fs        - 采样率（Hz，默认360）
%
% 输出参数：
%   ecg_denoised - 滤波后ECG信号

if nargin < 2, fs = 360; end  % 默认MIT-BIH采样率

% ---- 第一步：设计4阶巴特沃斯带通滤波器 ----
order_bp = 4;                              % 滤波器阶数
f_low    = 0.5;                            % 下截止频率（Hz）：去除基线游走
f_high   = 40.0;                           % 上截止频率（Hz）：去除高频肌电噪声
Wn_bp    = [f_low, f_high] / (fs/2);      % 归一化截止频率（Nyquist频率=fs/2）

% 确保截止频率在有效范围内（0 < Wn < 1）
if Wn_bp(1) <= 0 || Wn_bp(2) >= 1
    error('butterworth_denoise: 截止频率超出范围，请检查fs参数');
end

[b_bp, a_bp] = butter(order_bp, Wn_bp, 'bandpass');  % 计算滤波器系数

% 零相位带通滤波（消除基线游走和高频噪声）
ecg_filtered = filtfilt(b_bp, a_bp, ecg_noisy);

% ---- 第二步：设计50Hz IIR陷波滤波器 ----
f_notch  = 50.0;                           % 陷波中心频率（Hz），中国电网标准50Hz
Q_factor = 35.0;                           % 品质因数：越大陷波越窄，对邻频影响越小
bw_notch = f_notch / Q_factor;            % 陷波带宽（Hz）
w0       = f_notch / (fs/2);              % 归一化中心频率
bw_norm  = bw_notch / (fs/2);             % 归一化带宽

% 仅当采样率支持50Hz陷波时才执行（fs > 100Hz即可）
if f_notch < fs/2
    [b_notch, a_notch] = iirnotch(w0, bw_norm);    % IIR陷波滤波器系数
    ecg_denoised = filtfilt(b_notch, a_notch, ecg_filtered);  % 零相位陷波
else
    % 采样率不足以表示50Hz时跳过陷波（理论上不会发生，fs=360时fs/2=180）
    ecg_denoised = ecg_filtered;
    warning('butterworth_denoise: 采样率过低，跳过50Hz陷波滤波');
end

end
