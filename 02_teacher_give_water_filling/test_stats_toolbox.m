clear;       % 清除工作区所有变量
clc;         % 清空命令行窗口
close all;   % 关闭所有打开的图窗（figure）

% 检测是否拥有统计与机器学习工具箱许可证
% 返回 1 = 有许可；返回 0 = 无许可，random / normrnd 等函数不可用
license('test','stats_toolbox')

% 查看当前MATLAB已经安装的所有工具箱、版本信息
ver
