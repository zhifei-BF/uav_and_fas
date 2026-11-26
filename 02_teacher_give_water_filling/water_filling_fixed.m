clear;
clc;
close all;

P = [50,100,150,200,250,300];   % 发射功率总值
num_channel = 6;                % 信道数量
capacity = zeros(1,num_channel);
WF = zeros(1,length(P));        % 注水法总容量
Opt = zeros(1,length(P));       % CVX 总容量
N0 = 0.5;                       % 噪声功率

% 使用 base MATLAB 生成 Rayleigh 衰落信道
rng('default');
h1 = abs(randn(1,num_channel) + 1i*randn(1,num_channel));
h2 = abs(h1).^2;                % Rayleigh 信道功率增益
h = sort(h2/N0, 'descend');     % 归一化信道增益

% 二分法求解水位：
% sum(max(mu - 1/h, 0)) = P(m)
for m = 1:length(P)
    lower_mu = min(1./h);
    upper_mu = max(1./h) + P(m);

    for iter = 1:100
        mu = (lower_mu + upper_mu)/2;
        p = max(mu - 1./h, 0);

        if sum(p) < P(m)
            lower_mu = mu;
        else
            upper_mu = mu;
        end
    end

    mu = (lower_mu + upper_mu)/2;
    p = max(mu - 1./h, 0);
    capacity = log(1 + p.*h);
    WF(m) = sum(capacity);
end

% 使用 CVX 求同一个注水问题
has_cvx = exist('cvx_begin', 'file') == 2;
if has_cvx
    % MATLAB R2025b 会优先找到同名 vec，导致旧版 CVX 内部调用失败。
    % 将 CVX 自带的兼容函数放到路径最前面。
    cvx_root = cvx_where;
    addpath(fullfile(cvx_root,'functions','vec_'), '-begin');
    addpath(fullfile(cvx_root,'functions','square_'), '-begin');
    addpath(fullfile(cvx_root,'lib','narginchk_'), '-begin');
    rehash;

    for m = 1:length(P)
        cvx_begin quiet
            variable ps(1,num_channel)
            maximize( sum(log(1 + ps.*h)) )
            subject to
                ps >= 0;
                sum(ps) == P(m);
        cvx_end

        Opt(m) = sum(log(1 + ps.*h));
    end
else
    warning('未找到 CVX，跳过 CVX 对比。');
    Opt = WF;
end

disp(table(P(:), WF(:), Opt(:), ...
    'VariableNames', {'TotalPower','WaterFilling','CVX'}));

semilogy(P, WF, 'k-', P, Opt, 'k*');
legend({'\fontname{宋体}注水法闭式解', ...
    '\fontname{Times New Roman}CVX\fontname{宋体}解'}, ...
    'Location', 'SouthWest');
xlabel('\fontname{宋体}发射功率');
ylabel('\fontname{宋体}总信道容量');
grid on;
