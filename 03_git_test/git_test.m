clear;        % 清除工作区所有变量
clc;          % 清空命令行窗口
close all;    % 关闭所有打开的图窗（figure）

system('where git')                % Windows：查找git程序路径
system('git --version')            % 查看git版本
system('git credential-manager --version') % 查看Git凭据管理器版本
