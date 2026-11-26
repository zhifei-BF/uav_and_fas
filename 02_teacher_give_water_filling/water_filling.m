clear;
clc;
P=[50,100,150,200,250,300];     % 发射功率总值
num_channel=6;                  % 信道数量
capacity=zeros(1,num_channel);  % 6条信道的容量初始化
WF=zeros(1,length(P));          % 注水法--总容量初始化
Opt=zeros(1,length(P));         % CVX法--总容量初始化
N0=0.5;                         % 噪声功率
h1=random('rayleigh',1,1,num_channel); % 生成瑞利信道
h2=abs(h1).^2;                         % 生成瑞利信道增益
h2sorted=sort(h2);
h=h2sorted/N0;
syms lamda;
for m=1:length(P)
for k=1:num_channel
    p=zeros(1,num_channel);
    sum1=0;
    for i=1:num_channel
        sum1=sum1+(1/lamda-1/h(i));
    end
    f=sum1-P(m);
    x=solve(f,lamda);
    x=eval(x);
    if x<h(k)&&x>0
        p(k)=1/x-1/h(k);
        capacity(k)=log(1+p(k)*h(k));
    end
    if x>h(k)
        p(k)=0;
        capacity(k)=0;
    end
end
WF(m)=0;
for i=1:num_channel
    WF(m)=WF(m)+capacity(i);
end
end


% for m=1:length(P)
%     Lambda=channel_n/(P(m)+sum(N0./h2sorted));
%     for k=1:channel_n
%         a=0;
%         b=P(m);
%         x0=(a+b)/2;
%         while (abs(1/Lambda-1/h(k)-x0)>10^(-4))
%             if x0>1/Lambda-1/h(k) %f'(x0)>0
%                 a=a;
%                 b=x0;           
%             end
%             if x0<1/Lambda-1/h(k) %f'(x0)<0
%             	a=x0;
%             	b=b;
%             end
%             x0=(a+b)/2;
%         end
%         capacity1(k)=log(1+x0*h(k));
%     end
%     Bia(m)=0;
%     for i=1:channel_n
%         Bia(m)=Bia(m)+capacity1(i);
%     end
% end

for m=1:length(P)
cvx_begin
variable ps(1,num_channel)
maximize sum(log(1+ps.*h))
subject to
ps>=0;
s1=0;
for i=1:num_channel
    s1=s1+ps(i);
end
s1==P(m);
cvx_end
Opt(m)=0;
for i=1:num_channel
    Opt(m)=Opt(m)+log(1+ps(i)*h(i));
end
end


semilogy(P,WF,'k-',P,Opt,'k*');
legend({'\fontname{宋体}注水法闭式解','\fontname{Times New Roman}CVX\fontname{宋体}解'},'Location','SouthWest');
xlabel('\fontname{宋体}发射功率 \fontname{Times New Roman}[dB]');ylabel('\fontname{宋体}总信道容量');