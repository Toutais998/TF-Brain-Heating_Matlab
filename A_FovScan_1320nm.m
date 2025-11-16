% 1320 nm 三光子成像：不同扫描视场（FOV）下的温度分布 
% 对应论文图 3B-C 及补充图 4
% "params.geo.focalDepthTissue"的值表示扫描深度；
% "powerObj"表示物镜后的焦度阵列。

% 清空环境，建立全局参数结构体
clear all; global params;

%% 一、光学参数
params.opt.wavelength    = 1320;
params.opt.absTissue     = 0.12;
params.opt.scatterTissue = 3.21;
params.opt.gTissue       = 0.9;
params.opt.nTissue       = 1.36;
params.opt.nWater        = 1.3225;

%% 二、热力学参数
params.therm.cTissue     = 3.65E6;   % 脑比热
params.therm.kTissue     = 0.527;    % 脑导热
params.mech.wBlood       = 8.5E-3;   % 血流灌注

%% 三、几何参数
params.geo.dstep         = 0.01;
params.geo.zrange        = [0 0 6];
params.geo.rmax          = 6;
params.geo.d_glass       = 0.16;
params.geo.NA            = 1.05;
params.geo.f             = 7.2;
params.geo.w0            = 5.3;
params.geo.focalDepthTissue = 0.8;   % 固定成像深度 0.8 mm

%% 四、FOV 与功率列表
FOVarray  = [2];                     % 当前仅跑 2 mm 视场（如需更多，取消注释即可）
powerObj  = [50 100 120 150];        % 物镜后功率 mW
utot      = params.opt.scatterTissue + params.opt.absTissue;

%% 五、输出目录
rootDir = './1320nm_FOVStudy';
mkdir(rootDir);
mkdir([rootDir,'/TempMaps']);
mkdir([rootDir,'/DeltaTempMaps']);

%% 六、主循环
for i = 1:length(FOVarray)
    params.geo.FOV = FOVarray(i);
    cond = [num2str(params.opt.wavelength),'nm_',...
            num2str(params.geo.focalDepthTissue*1000),'um_',...
            num2str(params.geo.FOV*1000),'umFOV'];
    
    %% 1) 光传输
    [frac_abs,frac_trans,r1,d1,catcher,~,lostphotons] = B_MonteCarloLight;
    
    %% 2) 保存光场
    save([rootDir,'/light_',cond,'.mat'],'frac_abs','frac_trans','r1','d1','catcher');
    
    %% 3) 热仿真
    params.geo.d_water = ceil((params.geo.wd-params.geo.d_glass-params.geo.focalDepthTissue)/params.geo.dstep)*params.geo.dstep;
    added_Z = params.geo.d_water + params.geo.d_glass;
    params.geo.zrange(1) = -added_Z;
    times = 60;
    powers = powerObj * exp(-0.1911*(2-0.17-params.geo.focalDepthTissue));   % 水层衰减修正
    
    % 初始稳态
    if i==1
        if isfield(params,'u_start'), params = rmfield(params,'u_start'); end
        [~,~,~,~,~,u_start] = B_HeatDiffusionLight([zeros(ceil(added_Z/params.geo.dstep),size(frac_abs,2)); frac_abs],.03,0,60,60,0,60,.1);
        params.u_start = u_start;
    end
    
    for p = 1:length(powers)
        [u_time{p},u_space{p},t{p},r2{p},depth{p}] = ...
            B_HeatDiffusionLight([zeros(ceil(added_Z/params.geo.dstep),size(frac_abs,2)); frac_abs], ...
            .03,0,max(times),max(times),powers(p),times,.1);
        maxTemp(p,i) = prctile(reshape(u_space{p}(:,:,1),1,numel(u_space{p})),99.9);
    end
    
    %% 4) 保存 & 绘图
    save([rootDir,'/heat_',cond,'.mat'],'u_time','u_space','t','r2','depth');
    params.opt.plotWavelength = 'hot';
    for p = 1:length(powers)
        for tt = 1:length(times)
            figName = [cond,'_',int2str(round(powers(p))),'mW_',int2str(times(tt)),'s'];
            fig = figure('Name',figName);
            B_LightHeatPlotter(r2{p}(1:73),depth{p}(1:ceil((added_Z+4)/params.therm.uStep)), ...
                                u_space{p}(1:ceil((added_Z+4)/params.therm.uStep),1:73),[25:1:100]);
            caxis([30 42]);
            saveas(fig,[rootDir,'/TempMaps/',figName]); close(fig);
            
            figName = ['deltaT_',cond,'_',int2str(round(powers(p))),'mW_',int2str(times(tt)),'s'];
            fig = figure('Name',figName);
            B_LightHeatPlotter(r2{p},depth{p},u_space{p}(:,:,tt)-u_start',[0:1:70]);
            set(gca,'ylim',[-added_Z 6],'xlim',[-6 6]);
            saveas(fig,[rootDir,'/DeltaTempMaps/',figName]); close(fig);
            pause(3);   % 防止 figure 闪退
        end
    end
end

%% 保存全局参数
save([rootDir,'/params_',num2str(params.opt.wavelength),'nm_',...
     num2str(params.geo.focalDepthTissue*1000),'um_varFOV.mat'],...
     'params','maxTemp','absPortion','lostPortions');