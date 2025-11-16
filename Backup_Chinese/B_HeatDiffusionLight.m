function [u_time,u_space,t,r,depth, uRAW]=B_HeatDiffusionLight(frac_abs,u_step,t_on,t_off,t_max,Power,t_save,r_avg)
% 基于Pennes生物热方程计算脑组织温升（圆柱坐标有限差分）
% 改自Kaspar Podgorski版本（Podgorski & Ranganathan, 2016），主要改动：
% 1. 统一用全局结构体params管理参数
% 2. 支持盖玻片+浸水层+颅骨多层结构
% 3. 表面固定温度（模拟物镜散热），无对流蒸发
%
% 执行此函数所需的参数：
% 光模型离散化步长：params.geo.dstep (单位:mm)
% 仿真起始深度：zmin=params.geo.zrange(1) (单位:mm)
% 仿真结束深度：zmax=params.geo.zrange(3) (单位:mm)
% xy平面计算热扩散的半径：params.geo.rmax (单位:mm)
% 盖玻片厚度：params.geo.d_glass (单位:mm)
% 浸水层厚度：params.geo.d_water (单位:mm)
% 颅骨厚度：params.geo.d_skull (单位:mm)
% 脑组织密度：params.mech.pTissue (单位:kg/mm^3)
% 脑组织比热：params.therm.cTissue (单位:mJ/kg/°C)
% 脑组织导热率：params.therm.kTissue (单位:mW/mm/°C)
% 盖玻片导热率：params.therm.kGlass (单位:mW/mm/°C)
% 水导热率：params.therm.kWater (单位:mW/mm/°C)
% 脑血流灌注率：params.mech.wBlood (单位:/s)
% 血液比热：params.therm.cBlood (单位:mJ/kg/°C)
% 血液密度：params.mech.pBlood (单位:kg/mm^3) 

% 基于以下版本的修改：
% Kaspar Podgorski 2015版本（基于Stujenske代码的轻微修改）
% 在早期代码模拟的脑体积上方添加了颅窗和浸润液
% 水在表面保持固定温度，模拟物镜的效果。不模拟对流和蒸发。
%
% 函数调用格式：
% [u_time,u_space,t,r,depth]=B_HeatDiffusionLight(frac_abs,u_step,t_on,t_off,t_max,Power,t_save,r_avg)
%
% 此函数基于Pennes生物热方程（Pennes, 1948）建模光纤在脑组织块中
% 引起的温度变化（摄氏度）。必须在MonteCarloLight之后运行。
%
% 输入参数：
% 1. FRAC_ABS - 吸收分数（MonteCarloLight输出）
% 2. U_STEP - 模型离散化步长（mm）（不需要与光模型匹配，实际上光模型
%    使用更小的离散化因子更好。此步长应该更大，因为热方程求解计算量更大）
%    默认值：0.03 mm
% 3. T_ON - 激光开启时间（例如[0, 1, 2]）单位：s。默认值：0
% 4. T_OFF - 激光关闭时间（例如[0.05 1.05 2.05]）单位：s。默认值：t_max
% 5. T_MAX - 仿真结束时间，默认值：120或t_on/t_off的最大值（取较大者）
% 6. POWER - 激光功率，单位：mW。默认值：1 mW
% 7. T_SAVE - 保存u_space中热分布的时间点，单位：s。默认值：t_max
% 8. R_AVG - u_time平均的径向距离，单位：mm。默认值：0.25 mm
%
% 输出参数：
% 1. U_TIME - 各深度随时间的温度变化矩阵（深度×时间），相对于基线。0表示无变化
% 2. U_SPACE - 光纤平面内的温度值矩阵[深度×径向距离×length(t_save)]
% 3. T - 对应u_time第二维的时间（s）
% 4. R - 对应u_space第二维的径向距离（mm）
% 5. DEPTH - 对应u_time和u_space第一维的深度（mm）
%
% 原作者：Joseph M. Stujenske
% 参考文献：Stujenske et al., Cell Reports
%
% 示例调用：
% [u_time,u_space,t,r,depth]=B_HeatDiffusionLight(frac_abs,.03,0,20,20,200,20,.2);

global params;

%% 1. 输入参数检查与默认值设置
if nargin<2
    error('必须指定吸收分数和参数结构体。');
end
if ~exist('u_step','var') || isempty(u_step)
    u_step=.03;                         % 离散化步长（mm）
end
if ~exist('Power','var') || isempty(Power)
    Power=1;                            % 输出功率（mW）
end
if ~exist('t_on','var') || isempty(t_on)
    t_on=0;                             % 激光开启时间
end
if ~exist('t_max','var') || isempty(t_max)
    t_max=max([120 max(t_on) max(t_off)]); % 仿真结束时间
end
if ~exist('t_off','var') || isempty(t_off)
    t_off=t_max;                        % 激光关闭时间；默认开启后关闭
end
if ~exist('t_save','var') || isempty(t_save)
    t_save=t_max;                       % 保存时间点
end
if ~exist('r_avg','var') || isempty(r_avg)
    r_avg=.25;                          % 径向平均距离（mm）
end
if r_avg<u_step/2
    r_avg=u_step/2;
    disp('警告：将r_avg值更改为包含中心两个体素（最小r）')
end

%% 2. 初始化变量
dr = params.geo.dstep;                  % 光模型离散化步长
zmin = params.geo.zrange(1);            % 起始深度
zmax = params.geo.zrange(3);            % 终止深度
rmax = params.geo.rmax;                 % xy平面计算热扩散的范围（mm）
corrector = rem(rmax,u_step);
rmax = rmax + corrector;                % 对齐到u_step整数倍

glass_pixels = floor(params.geo.d_glass/u_step); % 表面盖玻片像素数
water_pixels = floor(params.geo.d_water/u_step); % 表面水层像素数
skull_pixels = floor(params.geo.d_skull/u_step); % 颅骨像素数
crust_pixels = floor(params.geo.d_boneCortical/u_step); % 皮质骨像素数

%% 3. 文献物性常数（Elwassif et al., 2006; Janssen et al., 2005）
density = params.mech.pTissue;          % 脑密度
spheat = params.therm.cTissue;          % 脑比热
kbrain = params.therm.kTissue;          % 脑导热率

kglass = params.therm.kGlass;           % 盖玻片导热率
kwater = params.therm.kWater;           % 水导热率；不模拟对流

wb = params.mech.wBlood;                % 脑血流灌注率（单位已转换）
pblood = params.therm.cBlood;           % 血液比热（单位已转换）
densblood = params.mech.pBlood;         % 血液密度（单位已转换）

Tinit = 37;                             % 脑静息温度
Ta = 36.7;                              % 动脉血温度
Tsurface = 25;                          % 水表面固定温度；不模拟对流
qm = (Tinit-Ta)*wb*pblood*densblood;    % 代谢产热，平衡方程

%% 4. 时间步长
% 数值稳定性所需的最小值
deltat = 0.15 * (u_step^2)/(6*(kbrain/(spheat*density))); % s

%% 5. 初始化向量和矩阵
depth = (zmin:u_step:zmax)';
r = 0:u_step:rmax;
I = zeros(length(r),length(depth));

%% 6. 计算每个X和Z位置的光强度：
lightmodelrs=0:dr:rmax;
for rep=1:length(r)
    [~,in]=min(abs(r(rep)-lightmodelrs));
    I(rep,:)=frac_abs(1:u_step/dr:end,in)*Power;
end

%Initialize constants for later calculations:
uchange=(I/(density*spheat))*deltat; %change in temperature due to light
u=ones(length(r),length(depth))*Tinit; %temperature at t = 0
rg = params.geo.r_glass; % Radius of cover glass: mm

%u has dimensions radius, depth
if isfield(params, 'u_start')
    u = params.u_start;
else
    u(:,1:water_pixels) = 30; %water temperature is roughly 30c
%     u(:,1) = Tsurface;
    center = ones(ceil(rg/u_step),1)*Tsurface; %area under glass
    outside = ones(ceil(rg/u_step),1)*Tinit; %boundary zone
    edge = linspace(Tinit,Tsurface,(size(u,1)-length(center)-length(outside)))'; %remaining area
    u(:,1) = [center ; flipud(edge); outside]; %Tsurface; %IMMERSION FLUID CLAMPS SURFACE TEMP OF GLASS
end

u_init = u;

pc=1/(spheat*density); %constant for later calculations
pc_glass = 1/(params.therm.cGlass*params.mech.pGlass);
pc_boneCortical = 1/(params.therm.cBoneCortical*params.mech.pBoneCortical);
pc_boneCancellous = 1/(params.therm.cBoneCancellous*params.mech.pBoneCancellous);

pc_matrix= ones(length(r),length(depth))*pc;
pc_matrix(1:ceil(rg/u_step),water_pixels+(1:glass_pixels)) = pc_glass; 
pc_matrix((ceil(rg/u_step)+1):length(r),water_pixels+glass_pixels-(0:(skull_pixels-1))) = pc_boneCancellous;
%pc_matrix((ceil(rg/u_step)+1):length(r),[water_pixels+glass_pixels-(0:(crust_pixels-1)),water_pixels+glass_pixels-skull_pixels+(1:crust_pixels)]) = pc_boneCortical;


k=ones(length(r),length(depth))*kbrain; %This matrix can be made non-homogenous
k(1:ceil(rg/u_step),water_pixels+(1:glass_pixels)) = kglass; % Heat conductivity beyond the edge of the glass is assumed to be the same as brain.
k((ceil(rg/u_step)+1):length(r),water_pixels+glass_pixels-(0:(skull_pixels-1))) = params.therm.kBoneCancellous;
%k((ceil(rg/u_step)+1):length(r),[water_pixels+glass_pixels-(0:(crust_pixels-1)),water_pixels+glass_pixels-skull_pixels+(1:crust_pixels)]) = params.therm.kBoneCortical;


%for your applications, but numerical stability will not be assured. For
%this reason, this functionality is not built-in.

%Initalize Variable to Save Data
u_time=zeros(length(depth),length(0:deltat:t_max));
u_time(1,:)=Tinit;
t=0:deltat:t_max;
stepper=1;
ri=repmat(r',1,length(depth))+u_step/2;

%Initialize Progress Output
u_space=zeros(length(depth),length(r),length(t_save));
%% 7. 初始化进度显示
fprintf('\n热扩散仿真进度:\n')
total_steps = round(t_max/deltat);
stringout=['t=',num2str(0),' / ',num2str(t_max),' s (0%%)'];
fprintf(stringout)
tplot=0;
tsavecount=1;
progress_update_interval = max(1, round(total_steps/100)); % 每1%更新一次

%% 8. 主仿真循环
for t_loop=deltat:deltat:t_max;
    stepper=stepper+1;
    [m,n] = size(u);
    
    % 热方程的有限差分法
    vrr = ((k(1:m,1:n).*(ri+u_step/2)).*u([2:m m],1:n) -(k(1:m,1:n).*(ri+u_step/2)+k([1 1:m-1],1:n).*(ri-u_step/2)).*u(1:m,1:n) +...
        (k([1 1:m-1],1:n).*(ri-u_step/2)).*u([1 1:m-1],1:n))./(u_step.^2*ri);
    vzz = ((k(1:m,1:n)).*u(1:m,[2:n n]) -(k(1:m,1:n)+k(1:m,[1 1:n-1])).*u(1:m,1:n) +...
        (k(1:m,[1 1:n-1])).*u(1:m,[1 1:n-1]))./(u_step.^2);
    
    % 拉普拉斯算子的离散化：Deltav = v_xx + v_yy + v_zz
    deltau = (vrr+vzz)*deltat.*pc_matrix;
    
    % 血液灌注和代谢产热引起的温度变化
    deltaperfusion=((Ta-u)*pblood*densblood*wb+qm)*pc*deltat;
    
    % 水和玻璃中无血液灌注
    deltaperfusion(:,1:water_pixels) = 0;
    deltaperfusion(1:ceil(rg/u_step),water_pixels+(1:glass_pixels)) = 0;
    
    % 检查激光开关状态
    % 总热变化
    
    t_ondiff=t_on-t_loop;
    t_offdiff=t_off-t_loop;
    if (isempty(t_offdiff(t_offdiff<=0)) && ~isempty(max(t_ondiff(t_ondiff<=0)))) || (~isempty(max(t_ondiff(t_ondiff<=0))) && max(t_ondiff(t_ondiff<=0))>max(t_offdiff(t_offdiff<=0)))
        uchange1=(deltau+uchange+deltaperfusion);  % 激光开启时
    else
        uchange1=(deltau+deltaperfusion);          % 激光关闭时
    end
    
    % 边界条件
    % uchange1(end,:)=0; % 注释掉以实现绝热侧边界
    uchange1(:,1)=0;    % 表面温度固定
    uchange1(:,end)=0;  % 深部温度固定
    
    % 更新温度
    u=u+uchange1;
    
    % 保存数据
    u_time(:,stepper)=(nansum(u((r+u_step/2)<=r_avg,:).*repmat(r(r+u_step/2<=r_avg)',1,size(u,2)))./(nansum(r(r+u_step/2<=r_avg),2)));
    if tsavecount<=length(t_save) && t_save(tsavecount)-t_loop<=deltat && t_save(tsavecount)-t_loop>0
        u_space(:,:,tsavecount)= u';
        uRAW = u;
        tsavecount=tsavecount+1;
    end
    
    % 进度更新（带百分比和进度条）
    if mod(stepper, progress_update_interval) == 0 || stepper == total_steps
        removeout = repmat('\b', 1, length(stringout));
        progress_percent = round(100 * stepper / total_steps);
        
        % 创建进度条
        bar_length = 30;
        filled_length = round(bar_length * stepper / total_steps);
        progress_bar = ['[', repmat('=', 1, filled_length), ...
                       repmat(' ', 1, bar_length - filled_length), ']'];
        
        stringout = sprintf('t=%.1f / %.1f s (%d%%) %s', ...
                           t_loop, t_max, progress_percent, progress_bar);
        fprintf([removeout, stringout]);
    end
    
end