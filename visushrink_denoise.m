function ecg_denoised = visushrink_denoise(ecg_noisy, wavelet, level, threshold_type)
% visushrink_denoise - VisuShrink经典小波阈值去噪方法（对比基准）
%
% ===================== 算法原理 ======================
% VisuShrink（Donoho & Johnstone, 1994）是最广泛使用的小波去噪方法：
%
%   全局统一阈值（Universal Threshold）：
%     T = σ_n · √(2·ln(N))
%   其中 N 为信号长度，σ_n 为噪声标准差估计
%
%   阈值函数选择：
%     软阈值（soft）：y = sign(x)·max(|x|-T, 0)
%       优点：平滑连续；缺点：大系数被过度削减，波形幅值偏低
%     硬阈值（hard）：y = x·(|x|≥T)
%       优点：保持大系数幅值；缺点：T处不连续，引入振铃效应
%
%   局限性（本文改进动机）：
%     ① 全局统一阈值忽略各层噪声分布差异
%     ② ln(N)项导致阈值偏大→高频细节过度平滑
%     ③ 不区分信号系数与噪声系数的统计特征
%
% =====================================================
%
% 输入参数：
%   ecg_noisy      - 含噪ECG信号（行向量）
%   wavelet        - 小波基函数名（默认'db6'）
%   level          - 分解层数（默认5）
%   threshold_type - 阈值类型：'soft'（默认）或'hard'
%
% 输出参数：
%   ecg_denoised - 去噪后ECG信号

% 参数默认值
if nargin < 4, threshold_type = 'soft'; end
if nargin < 3, level          = 5;      end
if nargin < 2, wavelet        = 'db6';  end

N = length(ecg_noisy);  % 信号长度，用于计算VisuShrink全局阈值

% ---- 第一步：多层小波分解 ----
[C, L] = wavedec(ecg_noisy, level, wavelet);

% ---- 第二步：噪声标准差估计（MAD方法，与本文方法保持一致） ----
d1      = detcoef(C, L, 1);              % 最细尺度细节系数
sigma_n = median(abs(d1)) / 0.6745;     % MAD鲁棒估计

% ---- 第三步：计算VisuShrink全局统一阈值 ----
% T = σ·√(2·ln(N))
% 理论依据：当信号长度N→∞时，纯噪声系数的最大值约为σ·√(2·ln(N))
T_global = sigma_n * sqrt(2 * log(N));

% ---- 第四步：对所有层细节系数应用同一阈值 ----
C_denoised = C;  % 复制系数向量

for j = 1:level
    d_j = detcoef(C, L, j);  % 提取第j层细节系数

    switch lower(threshold_type)
        case 'soft'
            % 软阈值：向零方向收缩，|x|<T置零，|x|≥T缩减T
            d_j_thresh = sign(d_j) .* max(abs(d_j) - T_global, 0);

        case 'hard'
            % 硬阈值：|x|<T置零，|x|≥T完整保留
            d_j_thresh = d_j .* (abs(d_j) >= T_global);

        otherwise
            error('visushrink_denoise: threshold_type须为"soft"或"hard"');
    end

    % 写回系数向量
    [idx_s, idx_e] = get_detail_indices(L, level, j);
    C_denoised(idx_s:idx_e) = d_j_thresh;
end

% ---- 第五步：小波逆变换重构 ----
ecg_denoised = waverec(C_denoised, L, wavelet);
ecg_denoised = ecg_denoised(1:N);  % 截断至原始长度

end  % end of main function


% ---- 局部子函数：计算第j层细节系数在C向量中的索引 ----
function [idx_start, idx_end] = get_detail_indices(L, level, j)
% 参见 adaptive_wavelet_denoise.m 中的同名函数注释
pos_in_L  = level - j + 2;
idx_end   = sum(L(1:pos_in_L));
idx_start = idx_end - L(pos_in_L) + 1;
end
