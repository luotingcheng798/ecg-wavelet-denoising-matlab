function [ecg_signal, t] = generate_synthetic_ecg(N, fs, hr)
% generate_synthetic_ecg - 生成仿真ECG信号
%
% 算法原理：采用高斯函数叠加法模拟PQRST各波形
%   每个波形由三个参数确定：幅值、中心位置（RR间期百分比）、高斯宽度σ
%   P波→Q波→R波→S波→T波依次叠加构成单个心拍，重复拼接生成完整信号
%
% 参数来源：参考标准12导联ECG波形参数
%   P波：幅值0.12mV，时长约80ms
%   QRS波群：R波幅值1.0mV，QRS时限<120ms
%   T波：幅值0.25mV，时长约160ms
%
% 输入参数：
%   N  - 信号总点数（整数）
%   fs - 采样率，单位Hz（默认360）
%   hr - 心率，单位次/分（默认75）
%
% 输出参数：
%   ecg_signal - 仿真ECG信号行向量，幅值归一化至[-1,1]
%   t          - 对应时间轴，单位秒

% 参数默认值设置
if nargin < 3, hr = 75;  end
if nargin < 2, fs = 360; end
if nargin < 1, N  = 3600; end

t            = (0:N-1) / fs;         % 时间轴（秒）
rr_interval  = 60.0 / hr;            % RR间期（秒）；心率75bpm→RR=0.8s
beat_len     = round(rr_interval * fs); % 单心拍长度（点数）

% ---- PQRST各波参数矩阵 ----
% 列1：幅值(mV)，列2：波峰位置(RR间期比例)，列3：高斯σ(秒)
% 参数取值参考：Clifford GD, ECG Statistics, Noise, Artifacts, and Missing Data
wave_params = [
     0.12,  0.14,  0.020;   % P波：正向，位于RR间期14%处
    -0.06,  0.28,  0.008;   % Q波：小负向，28%处
     1.00,  0.32,  0.010;   % R波：主峰（最大正向），32%处
    -0.18,  0.37,  0.008;   % S波：负向，37%处
     0.24,  0.60,  0.040;   % T波：宽正向，60%处
];

% 生成单个标准心拍模板（时间轴从0到rr_interval）
t_beat        = (0:beat_len-1) / fs;
beat_template = zeros(1, beat_len);
for k = 1:size(wave_params, 1)
    amp    = wave_params(k, 1);
    center = wave_params(k, 2) * rr_interval;  % 绝对位置（秒）
    sigma  = wave_params(k, 3);
    % 高斯函数：A·exp(-(t-center)²/(2σ²))
    beat_template = beat_template + amp * exp(-((t_beat - center).^2) / (2*sigma^2));
end

% 重复拼接心拍模板，生成N点连续信号
num_beats  = ceil(N / beat_len) + 2;  % 多生成2个心拍，防止截断后长度不足
ecg_long   = repmat(beat_template, 1, num_beats);
ecg_signal = ecg_long(1:N);           % 截取所需长度

% ---- 添加生理性基线游走（模拟呼吸运动引起的电极基线漂移）----
% 呼吸频率约0.15-0.4Hz，使用两谐波叠加模拟不规则游走
bw_freq    = 0.25;                    % 基线游走主频（约15次/分钟，正常呼吸）
baseline   = 0.04 * sin(2*pi*bw_freq*t) ...          % 基频成分
           + 0.02 * sin(2*pi*2*bw_freq*t + pi/6);    % 二次谐波（增加不规则性）
ecg_signal = ecg_signal + baseline;

% 幅值归一化至[-1, 1]（方便后续SNR计算统一尺度）
ecg_signal = ecg_signal / max(abs(ecg_signal));

end
