function [cors,dirs] = B_GaussInit(num,r,zcenter,fl)
% 在脑表面按高斯光束强度分布初始化每个光子的位置与传播方向
% 适用于无限远共轭系统，依据物镜后孔径处 1/e² 半径的高斯轮廓采样。

% num   : 光子数量（例如每次调用 10000）
% r     : 物镜后孔径处高斯束腰 1/e² 半径（mm）
% zcenter: 光线起始 z 位置（脑表面）
% fl     : 焦点到 zcenter 的距离（mm）

global params;

%% 1) 按 2D 高斯采样径向位置（1/e² 半径为 r）
% 先生成 3 倍数量，后面会被裁剪
rinit = sqrt(-0.5*log(rand(1,3*num)))*r; 

%% 2) 用后孔径 NA 做硬裁剪，保留足够光子
rinit = rinit(rinit <= params.geo.f*params.geo.NA); 
rinit = rinit(1:num); 

%% 3) 根据正弦条件计算每条光线的发散角 θ（单位：度）
thinit = asind(rinit/params.geo.f/params.opt.nWater);

%% 4) 随机方位角（0-360°）
thinitpos = -180 + 2*rand(1,num)*180; 

%% 5) 由球坐标生成单位方向向量
zdir = cosd(thinit);                 % cosθ
temp = sqrt(1-zdir.^2);              % sinθ
xdir = -temp.*cosd(thinitpos);       % -sinθ·cosφ
ydir = -temp.*sind(thinitpos);       % -sinθ·sinφ
% 注：负号使光线向下传播（朝向脑内）

%% 6) 扫描模式：在 xy 平面内随机平移（非角度扫描）
FOV = params.geo.FOV;                % 当前扫描视野直径
dx  = (FOV*rand(1,num)-0.5*FOV);     % [-FOV/2, FOV/2]
dy  = (FOV*rand(1,num)-0.5*FOV);

%% 7) 计算每条光线在脑表面的起始坐标
% 光线从焦点反向延长到 zcenter 平面
xcor = fl*tand(thinit).*cosd(thinitpos);
ycor = fl*tand(thinit).*sind(thinitpos);
zcor = ones(1,num)*zcenter;

%% 8) 返回起始坐标与方向
cors = [xcor+dx; ycor+dy; zcor];     % 三维起始位置（已含扫描平移）
dirs = [xdir; ydir; zdir];           % 单位方向向量

end