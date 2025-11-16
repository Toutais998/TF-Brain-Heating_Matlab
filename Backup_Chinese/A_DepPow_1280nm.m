% 1280 nm 三光子成像：不同成像深度与功率下小鼠大脑温度分布
% 用于生成论文图 3 补充图 3（1280 nm 部分）


% 清空环境，建立全局参数结构体
clear all; global params;

%% 一、光学参数
params.opt.wavelength      = 1280;          % 激光波长 nm
params.opt.plotWavelength  = [];            % 绘图用波长（可视需求设定）
params.opt.tissueModelType = 3;             % 选用组织光学模型 3（自定义系数）
params.opt.absTissue       = 0.078;         % 脑组织吸收系数 1/mm
params.opt.scatterTissue   = 3.255;         % 脑组织散射系数 1/mm
params.opt.gTissue         = 0.9;           % 散射各向异性因子
params.opt.nTissue         = 1.36;          % 脑组织折射率
params.opt.absGlass        = [];            % 玻璃吸收（不填）
params.opt.nGlass          = [];            % 玻璃折射率（不填）
params.opt.absWater        = [];            % 水吸收（不填）
params.opt.nWater          = 1.3225;        % 水折射率
% 以下两行给出皮层散射随波长经验公式（Bevilacqua 2000 人脑数据）
params.opt.scatterFrontCort = @(x) 10.9*((x/500).^(-0.334));
params.opt.scatterTempCort  = @(x) 11.6*((x/500).^(-0.601));

%% 二、机械参数（密度）
params.mech.pTissue        = 1.04E-6;  % 脑组织密度 kg/mm³
params.mech.pBlood         = 1.06E-6;  % 血液密度 kg/mm³
params.mech.wBlood         = 8.5E-3;   % 脑血流灌注率 /s
params.mech.pGlass         = 2.23E-6;  % 盖玻片密度 kg/mm³
params.mech.pWater         = 1E-6;     % 水密度 kg/mm³
params.mech.pBoneCancellous= 1.178E-6; % 松质骨密度 kg/mm³
params.mech.pBoneCortical  = 1.908E-6; % 皮质骨密度 kg/mm³

%% 三、热力学参数
params.therm.cTissue       = 3.65E6;  % 脑组织比热 mJ/kg/°C
params.therm.kTissue       = 0.527;   % 脑组织导热率 mW/mm/°C
params.therm.cBlood        = 3.6E6;   % 血液比热 mJ/kg/°C
params.therm.qBrain        = 9.7E-3;  % 脑代谢产热 mW/mm³
params.therm.cGlass        = 0.647E6; % 玻璃比热 mJ/kg/°C
params.therm.kGlass        = 0.8;     % 玻璃导热率 mW/mm/°C
params.therm.cWater        = 4.184E6; % 水比热 mJ/kg/°C
params.therm.kWater        = 0.6;     % 水导热率 mW/mm/°C
params.therm.cBoneCancellous= 2.274E6;% 松质骨比热
params.therm.kBoneCancellous= 0.31;   % 松质骨导热
params.therm.cBoneCortical = 1.313E6; % 皮质骨比热
params.therm.kBoneCortical = 0.32;    % 皮质骨导热
params.therm.uStep         = 0.03;    % 热模拟最小步长 mm

%% 四、样品几何参数
params.geo.dstep      = [];   % 光模拟步长（后面动态赋值）
params.geo.zrange     = [];   % 深度范围（后面动态赋值）
params.geo.rmax       = [];   % 径向最大范围（后面动态赋值）
params.geo.d_glass    = 0.16; % 盖玻片厚度 mm
params.geo.r_glass    = 2;    % 盖玻片半径 mm
params.geo.d_water    = [];   % 浸水厚度（后面计算）
params.geo.d_skull    = 0.14; % 颅骨厚度 mm
params.geo.d_boneCortical = 0.01; % 颅骨皮质层厚度 mm

%% 五、聚焦与扫描参数
params.geo.NA         = 1.05; % 物镜数值孔径
params.geo.f          = 7.2;  % 物镜焦距 mm
params.geo.wd          = 2;    % 物镜工作距离 mm
params.geo.w0          = 5.3;  % 入射高斯束腰（1/e²）mm
params.geo.FOV         = 0.3;  % 扫描视野直径 mm（运行中可改）
params.geo.focalDepthTissue = 0; % 成像深度（后面循环赋值）
params.geo.surfIllumRadius = []; % 光锥与脑表面交界半径（不填）

%% 六、深度与功率列表
utot        = params.opt.scatterTissue + params.opt.absTissue; % 总衰减系数
depthArray  = [5:6]/utot;           % 5-6 倍衰减长度（约 1.5-1.8 mm）
depthArray  = [depthArray];         % 保证为行向量
% 下面为每个深度段准备的功率数组（单位 mW，已按水层衰减估算）
powerWin{1} = [20 60 65 70 75 80];                           % 0 倍衰减长度
powerWin{2} = [40 60 70 80 90 100 110];                      % 1 倍
powerWin{3} = [40 60 80 90 100 120 160 200];                 % 2 倍
powerWin{4} = [40 70 80 90 100 110 120 160 200 240];         % 3 倍
powerWin{5} = [40 80 90 100 110 120 160 200 240 270];        % 4 倍
powerWin{1} = [40 80 100:20:160 200 240 260 300];            % 5 倍（作者后来把 5 衰减长度拆成两行）
powerWin{2} = [40 100:20:200 250 300];                       % 5 倍（第二段）

%% 七、初始化结果容器
maxTemp      = cell(size(powerWin)); % 每个深度段的最大温升
absPortion   = zeros(size(depthArray)); % 吸收光子比例
lostPortions = zeros(4,length(depthArray)); % 丢失光子统计

%% 八、输出目录
rootDir = './1280GaussDepthScan';
mkdir(rootDir);
mkdir([rootDir,'/TempMaps']);
mkdir([rootDir,'/DeltaTempMaps']);

%% 九、主循环（光传输 → 热扩散 → 绘图）
for i = 1:length(depthArray)
    %% 9.1 构造当前条件字符串
    cond = [num2str(params.opt.wavelength),'nm_',num2str(round(depthArray(i)*1000)),'um'];
    params.geo.focalDepthTissue = depthArray(i); % 设置当前成像深度
    
    %% 9.2 蒙特卡洛光传输
    [frac_abs,frac_trans,r1,d1,catcher, nlaunched, lostphotons] = B_MonteCarloLight;
    params.opt.plotWavelength = []; % 不额外指定绘图波长
    fig = figure;
    B_LightHeatPlotter(r1,d1,frac_trans./max(frac_trans(:)),[0.01 0.1 0.5]); % 画光场
    drawnow
    disp([num2str(i),' 散射长度=', num2str(1000*i/utot),'um; 吸收比例=',num2str(sum(sum(catcher))/5000000)]);
    absPortion(i)     = sum(sum(catcher))/nlaunched;
    lostPortions(:,i) = lostphotons'/nlaunched;
    saveas(fig,[rootDir,'/light_',cond,'.fig']);
    close(fig);
    save([rootDir,'/light_',cond,'.mat'],'frac_abs','frac_trans','r1','d1','catcher');
    
    %% 9.3 为热模拟准备扩展网格（把水层和玻璃层也加进去）
    params.geo.d_water = ceil((params.geo.wd - params.geo.d_glass - depthArray(i))/params.geo.dstep)*params.geo.dstep;
    added_Z            = params.geo.d_water + params.geo.d_glass;
    params.geo.zrange(1) = -added_Z; % 向上延伸
    times                = 60; % 总模拟时长 s
    powers               = powerWin{i}; % 当前功率列表
    
    % 在上方补零，代表水和玻璃区域无吸收
    frac_abs_padded = [zeros(ceil(added_Z/params.geo.dstep), size(frac_abs,2)) ; frac_abs];
    
    % 初始化结果元胞
    u_time = cell(1,length(powers));
    u_space= cell(1,length(powers));
    t      = cell(1,length(powers));
    r2     = cell(1,length(powers));
    depth  = cell(1,length(powers));
    
    %% 9.4 先跑 0 功率稳态，作为初始温度场
    if isfield(params,'u_start')
        params = rmfield(params,'u_start');
    end
    [O1,O2,O3,O4,O5, u_start] = B_HeatDiffusionLight(frac_abs_padded,.03,0,60,60,0,60,.1);
    params.u_start = u_start;
    
    %% 9.5 正式跑各功率
    temp_fixed_depth = zeros(size(powerWin{i}));
    for power = 1:length(powers)
        if powers(power) > 500
            continue; % 跳过过高功率
        end
        [u_time{power},u_space{power},t{power},r2{power},depth{power}] = ...
            B_HeatDiffusionLight(frac_abs_padded,.03,0,max(times),max(times),powers(power),times,.1);
        % 精简时间维度，减少文件体积
        u_time{power} = u_time{power}(:,2:((size(u_time{power},2)-1)/2000):end);
        % 取 99.9% 位温度作为"最大温升"
        temp_fixed_depth(power) = prctile(reshape(u_space{power}(:,:,1),1,numel(u_space{power})),99.9);
    end
    maxTemp{i} = temp_fixed_depth;
    
    %% 9.6 保存本轮结果
    save([rootDir, '/heat_', cond, '.mat'],'u_time','u_space','t','r2','depth');
    save([rootDir, '/params_1280nm_DepthPowerScan.mat'],'params','powerWin', 'maxTemp','absPortion','lostPortions');
    
    %% 9.7 绘图：温度分布 & ΔT
    params.opt.plotWavelength = 'hot'; % 指定热图 colormap
    for power = 1:length(powers)
        if powers(power) > 500
            continue;
        end
        for time = 1:length(times)
            % 9.7.1 绝对温度图
            figName = [cond,'_', int2str(round(powers(power))) 'mW_' int2str(times(time)) 's'];
            fig = figure('Name', figName);
            [ax1,ax2,h1,h2,h3,h4] = B_LightHeatPlotter(r2{power}(1:73),depth{power}(1:ceil((added_Z+4)/params.therm.uStep)), ...
                                                        u_space{power}(1:ceil((added_Z+4)/params.therm.uStep),1:73),[25:1:100]);
            caxis([30 42]);
            set(ax1,'FontSize',20,'FontName','Arial','XGrid','off','YGrid','off','ZGrid','off','TickDir','out','LineWidth',2);
            saveas(fig,[rootDir, '/TempMaps/',figName]); close(fig);
            
            % 9.7.2 ΔT 图（相对于 0 功率）
            figName = ['deltaT_', cond,'_', int2str(round(powers(power))) 'mW_' int2str(times(time)) 's'];
            fig = figure('Name', figName);
            B_LightHeatPlotter(r2{power},depth{power},u_space{power}(:,:,time) - u_start',[0:1:70]);
            set(gca, 'ylim', [-added_Z 6], 'xlim', [-6 6]);
            saveas(fig,[rootDir, '/DeltaTempMaps/',figName]); close(fig);
        end
    end
end

%% 十、全部跑完后再次保存总参数
save([rootDir, '/params_1280nm_DepthPowerScan.mat'],'params','powerWin', 'maxTemp','absPortion','lostPortions');