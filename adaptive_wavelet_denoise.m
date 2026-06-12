function ecg_denoised = adaptive_wavelet_denoise(ecg_noisy, wavelet, level)
% adaptive_wavelet_denoise - 改进BayesShrink自适应小波阈值去噪算法（本文方法）
%
% ===================== 算法原理与创新点 ======================
%
% 【背景】传统VisuShrink方法对所有分解层使用同一全局阈值
%   T_global = σ·√(2·ln(N))
%   缺点：高分辨率层（低频）阈值过大→过度平滑ECG形态
%         低分辨率层（高频）阈值过小→噪声残留
%
% 【创新1】逐层BayesShrink自适应阈值
%   原理（贝叶斯收缩准则，Donoho & Johnstone 1995）：
%     在各层最小化贝叶斯风险，最优阈值为：
%     T_j = σ_n² / σ_s,j
%   其中 σ_n 为噪声标准差，σ_s,j 为第j层信号标准差估计
%   若第j层几乎全为噪声（σ_s,j→0），T_j→∞，系数全归零
%   若第j层信号能量大，T_j较小，保留更多细节
%
% 【创新2】半软（Firm/Semi-soft）阈值函数
%   传统阈值对比：
%     硬阈值：不连续→Gibbs振铃伪迹
%     软阈值：持续收缩→波形幅值低估，QRS波变形
%   本文Firm阈值（Gao & Bruce 1997，T1<T2）：
%              { 0,                               |x| < T1
%     y(x) =  { sign(x)·T2·(|x|-T1)/(T2-T1),   T1≤|x|≤T2
%              { x,                               |x| > T2
%   优点：连续光滑，在T1处为零（噪声压制），T2以上保持幅值（大系数不衰减）
%
% 【创新3】MAD鲁棒噪声估计
%   原理：利用最细尺度（j=1）细节系数估计噪声σ_n
%     σ_n = median(|d_1|) / 0.6745
%   0.6745来自正态分布：若X~N(0,σ²)，则E[median(|X|)] = 0.6745σ
%   优点：对非高斯噪声（如肌电伪影）有鲁棒性，优于直接用信号标准差
%
% ============================================================
%
% 输入参数：
%   ecg_noisy - 含噪ECG信号（行向量）
%   wavelet   - 小波基函数名（默认'db6'：Daubechies 6阶，
%               较高消失矩适合近似平滑的ECG波形）
%   level     - 分解层数（默认5层，最低频约360/2^5=11Hz，覆盖T波）
%
% 输出参数：
%   ecg_denoised - 去噪后ECG信号（与输入等长）

% 参数默认值
if nargin < 3, level   = 5;    end
if nargin < 2, wavelet = 'db6'; end

N = length(ecg_noisy);   % 信号长度

% ---- 第一步：多层小波分解 ----
% wavedec返回[C, L]：
%   C = [cA_level | cD_level | cD_{level-1} | ... | cD_1]（系数向量）
%   L = [len(cA_level), len(cD_level), ..., len(cD_1), len(ecg_noisy)]
[C, L] = wavedec(ecg_noisy, level, wavelet);

% ---- 第二步：MAD方法估计噪声标准差 ----
% 仅使用最细尺度（j=1）的细节系数，该层主要含高频噪声
d1     = detcoef(C, L, 1);                      % 提取第1层（最细）细节系数
sigma_n = median(abs(d1)) / 0.6745;             % MAD估计：σ_n = median(|d1|)/0.6745

% ---- 第三步：逐层BayesShrink阈值处理 ----
C_denoised = C;   % 复制系数向量，后续修改各层细节系数

for j = 1:level
    % 提取第j层细节系数（j=1最细/高频，j=level最粗/低频）
    d_j = detcoef(C, L, j);

    % BayesShrink：估计第j层信号标准差
    sigma_y2  = mean(d_j .^ 2);                 % 第j层细节均方值（信号+噪声混合方差）
    sigma_s2  = max(sigma_y2 - sigma_n^2, 0);   % 减去噪声方差，截断为非负
    sigma_s   = sqrt(sigma_s2);                  % 第j层信号标准差估计

    if sigma_s < 1e-10
        % 信号方差极小→该层几乎全为噪声→系数全归零
        d_j_thresh = zeros(size(d_j));
    else
        % 计算BayesShrink自适应阈值（下界T1）
        T1 = sigma_n^2 / sigma_s;    % BayesShrink阈值
        T2 = 2.0 * T1;               % Firm阈值上界（经验取T2=2T1）

        % 应用半软（Firm）阈值函数
        d_j_thresh = firm_threshold(d_j, T1, T2);
    end

    % 将处理后的细节系数写回系数向量C
    [idx_s, idx_e] = get_detail_indices(L, level, j);
    C_denoised(idx_s:idx_e) = d_j_thresh;
end

% ---- 第四步：小波逆变换重构信号 ----
ecg_denoised = waverec(C_denoised, L, wavelet);

% 截断至原始长度（边界延拓可能使重构信号略长）
ecg_denoised = ecg_denoised(1:N);

end  % end of main function


% ============================================================
%                       局部子函数
% ============================================================

function y = firm_threshold(x, T1, T2)
% firm_threshold - 半软（Firm/Semi-soft）阈值函数
%
%          { 0,                                  |x| < T1    （置零区）
% y(x) =  { sign(x)·T2·(|x|-T1)/(T2-T1),       T1≤|x|≤T2  （过渡区）
%          { x,                                  |x| > T2    （保留区）
%
% 性质：在T1处连续为零；在T2处连续过渡到硬阈值；全局连续无跳变

y = zeros(size(x));

% 过渡区：线性插值，由0平滑增长至T2
mask_mid  = (abs(x) >= T1) & (abs(x) <= T2);
y(mask_mid) = sign(x(mask_mid)) .* ...
              T2 .* (abs(x(mask_mid)) - T1) ./ (T2 - T1);

% 保留区：幅值超过T2的系数直接保留（近似硬阈值行为）
mask_keep = abs(x) > T2;
y(mask_keep) = x(mask_keep);

end


function [idx_start, idx_end] = get_detail_indices(L, level, j)
% get_detail_indices - 计算第j层细节系数在系数向量C中的起止索引
%
% wavedec的系数结构：
%   C = [cA_N | cD_N | cD_{N-1} | ... | cD_1]
%   L = [len(cA_N), len(cD_N), ..., len(cD_1), len(x)]  （长度N+2）
%
% 第j层细节（j=1最细→对应L末端）在L中的位置：
%   pos_in_L = level - j + 2
%   对应C中起始：sum(L(1:pos_in_L-1)) + 1
%   对应C中结束：sum(L(1:pos_in_L))

pos_in_L  = level - j + 2;            % 第j层在L数组中的位置
idx_end   = sum(L(1:pos_in_L));       % 结束索引（累积长度）
idx_start = idx_end - L(pos_in_L) + 1; % 起始索引

end
