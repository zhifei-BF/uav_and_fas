function cvx_install_test()
%CVX_INSTALL_TEST  CVX 安装是否成功的自检脚本
%
%   用法：在 MATLAB 命令窗口执行
%       cd('C:\Users\Administrator\Doubao\chats\2026-11-21\new-chat')
%       cvx_install_test
%
%   全部通过时，最后一行会打印 "CVX 安装测试：全部通过 (PASS)"。
%   每一项测试独立捕获错误，某一项失败不影响后续项继续执行。
clear;
clc;

fprintf('\n============ CVX 安装自检 ============\n');
nPass = 0;
nFail = 0;

%% ---------- 测试 1：搜索路径 / 版本信息 ----------
fprintf('[1] 检查 CVX 是否在搜索路径中 ... ');
try
    cvxDir = fileparts(which('cvx_setup'));
    assert(~isempty(cvxDir), '未找到 cvx_setup.m');
    fprintf('通过\n');
    fprintf('    CVX 目录 : %s\n', cvxDir);
    fprintf('    MATLAB   : %s\n', version);
    nPass = nPass + 1;
catch err
    fprintf('失败\n    原因：%s\n', err.message);
    nFail = nFail + 1;
    fprintf('\n找不到 CVX，请先在 CVX 目录下运行一次 cvx_setup。\n');
    fprintf('CVX 安装测试：存在失败项 (FAIL)\n\n');
    return
end

%% ---------- 测试 2：求解器文件是否齐全 ----------
fprintf('[2] 检查内置求解器目录 ... ');
try
    okSdpt3  = exist(fullfile(cvxDir, 'sdpt3'),  'dir') == 7;
    okSedumi = exist(fullfile(cvxDir, 'sedumi'), 'dir') == 7;
    assert(okSdpt3 || okSedumi, 'SDPT3 与 SeDuMi 目录都缺失');
    fprintf('通过（SDPT3: %s，SeDuMi: %s）\n', ...
        string(okSdpt3), string(okSedumi));
    nPass = nPass + 1;
catch err
    fprintf('失败\n    原因：%s\n', err.message);
    nFail = nFail + 1;
end

%% ---------- 测试 3：线性规划 ----------
% min sum(x)  s.t. 1 <= x <= 2  (n = 3)  =>  最优值 3，最优解 x = [1;1;1]
fprintf('[3] 线性规划（LP）... ');
try
    n = 3;
    cvx_begin quiet
        variable x1(n)
        minimize( sum(x1) )
        subject to
            x1 >= 1;
            x1 <= 2;
    cvx_end
    assert(strcmp(cvx_status, 'Solved'), ['求解状态异常：' cvx_status]);
    assert(abs(cvx_optval - 3) < 1e-6, ['最优值不对，得到 ' num2str(cvx_optval)]);
    assert(max(abs(x1 - 1)) < 1e-4, '最优解不对');
    fprintf('通过（optval = %.6f，status = %s）\n', cvx_optval, cvx_status);
    nPass = nPass + 1;
catch err
    fprintf('失败\n    原因：%s\n', err.message);
    nFail = nFail + 1;
end

%% ---------- 测试 4：有约束的二次规划 ----------
% min sum_square(x - t)  s.t. 0 <= x <= 2, t = 5  =>  最优值 27，最优解 x = [2;2;2]
fprintf('[4] 二次规划（QP，带上下界）... ');
try
    n = 3;
    t = 5;
    cvx_begin quiet
        variable x2(n)
        minimize( sum_square(x2 - t) )
        subject to
            0 <= x2 <= 2;
    cvx_end
    assert(strcmp(cvx_status, 'Solved'), ['求解状态异常：' cvx_status]);
    assert(abs(cvx_optval - 27) < 1e-6, ['最优值不对，得到 ' num2str(cvx_optval)]);
    assert(max(abs(x2 - 2)) < 1e-4, '最优解不对');
    fprintf('通过（optval = %.6f）\n', cvx_optval);
    nPass = nPass + 1;
catch err
    fprintf('失败\n    原因：%s\n', err.message);
    nFail = nFail + 1;
end

%% ---------- 测试 5：L1 最小化（基追踪 / 稀疏恢复） ----------
% min ||x||_1  s.t. A*x = b，A 为 20x40 高斯矩阵，
% b 由 3 个非零元的稀疏向量生成，应能精确恢复该稀疏向量。
fprintf('[5] L1 最小化（基追踪稀疏恢复，最考验内点法）... ');
try
    rng(2026);                       % 固定随机种子，结果可复现
    m = 20; nv = 40; k = 3;
    A = randn(m, nv);
    xt = zeros(nv, 1);
    idx = randperm(nv, k);
    xt(idx) = (2 + rand(k, 1)) .* sign(randn(k, 1));   % 非零元幅度不小于 2
    b = A * xt;
    cvx_begin quiet
        variable x3(nv)
        minimize( norm(x3, 1) )
        subject to
            A * x3 == b;
    cvx_end
    assert(strcmp(cvx_status, 'Solved'), ['求解状态异常：' cvx_status]);
    err = max(abs(x3 - xt));
    assert(err < 1e-5, ['稀疏恢复误差过大：' num2str(err)]);
    fprintf('通过（恢复误差 = %.2e）\n', err);
    nPass = nPass + 1;
catch err
    fprintf('失败\n    原因：%s\n', err.message);
    nFail = nFail + 1;
end

%% ---------- 测试 6：矩阵变量 / 半定规划接口 ----------
% min ||X||_F  s.t. X 为 2x2 对称矩阵且 X >= I（半定约束）
% 取 X = I 即为最优，目标值 = sqrt(2)
fprintf('[6] 半定约束（SDP 接口）... ');
try
    cvx_begin quiet
        variable X(2, 2) symmetric
        minimize( norm(X, 'fro') )
        subject to
            X - eye(2) == semidefinite(2);
    cvx_end
    assert(strcmp(cvx_status, 'Solved'), ['求解状态异常：' cvx_status]);
    assert(abs(cvx_optval - sqrt(2)) < 1e-5, ['最优值不对，得到 ' num2str(cvx_optval)]);
    fprintf('通过（optval = %.6f）\n', cvx_optval);
    nPass = nPass + 1;
catch err
    fprintf('失败\n    原因：%s\n', err.message);
    nFail = nFail + 1;
end

%% ---------- 汇总 ----------
fprintf('--------------------------------------\n');
fprintf('通过 %d 项，失败 %d 项\n', nPass, nFail);
if nFail == 0
    fprintf('CVX 安装测试：全部通过 (PASS)\n\n');
else
    fprintf('CVX 安装测试：存在失败项 (FAIL)\n\n');
end

end
