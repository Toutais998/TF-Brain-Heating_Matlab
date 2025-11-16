% 计算小鼠大脑皮层在颅窗和浸水下920nm双光子成像时
% 不同扫描深度和功率下的温度分布
% 此代码用于生成图3补充图3的部分内容
% 'depthArray'值表示扫描深度数组；
% 'powerPercent'表示物镜后功率数组。物镜后的实际功率计算为
% (12mW)*exp(depthArray(i)*utot)。utot是衰减系数，单位为mm。


% 在全局结构体中设置所有模型参数
clear all;
global params;

% 光学参数和介质属性
params.opt.wavelength = 920;           % 波长 nm
params.opt.plotWavelength = [];        % 绘图波长 nm，如果不可见，可能与实际波长不同
params.opt.tissueModelType = 3;        % 组织模型：Johansson 2010（模型1）和Yaroslavsky 2002（模型2）数据
params.opt.absTissue = 0.039;          % 吸收系数 1/mm。如果为'nan'，将在B_MonteCarloLight中用模型计算并赋值
params.opt.scatterTissue = 6.66;       % 散射系数 1/mm，我们自己的测量值
params.opt.gTissue = 0.9;              % 各向异性因子
params.opt.nTissue = 1.36;             % 脑组织折射率
params.opt.absGlass = [];              % 玻璃吸收系数
params.opt.nGlass = [];                % 玻璃折射率
params.opt.absWater = [];              % 水吸收系数
params.opt.nWater = 1.328;             % 水折射率
params.opt.scatterFrontCort = @(x) 10.9*((x/500).^(-0.334)); % 人类数据，x归一化到500nm，Bevilacqua et al 2000
params.opt.scatterTempCort = @(x) 11.6*((x/500).^(-0.601));  % 人类数据，x归一化到500nm，Bevilacqua et al 2000

% 介质机械属性
params.mech.pTissue = 1.04E-6;         % 脑组织密度：kg/mm³
params.mech.pBlood = 1.06E-6;          % 血液密度：kg/mm³
params.mech.wBlood = 8.5E-3;           % 血液灌注率：/s
params.mech.pGlass = 2.23E-6;          % 玻璃密度：kg/mm³
params.mech.pWater = 1E-6;             % 水密度：kg/mm³
params.mech.pBoneCancellous = 1.178E-6; % 松质骨密度：kg/mm³
params.mech.pBoneCortical = 1.908E-6;  % 皮质骨密度：kg/mm³

% 介质热学属性
params.therm.cTissue = 3.65E6;         % 脑组织比热：mJ/kg/°C
params.therm.kTissue = 0.527;          % 脑组织导热率：mW/mm/°C
params.therm.cBlood = 3.6E6;           % 血液比热：mJ/kg/°C
params.therm.qBrain = 9.7E-3;          % 脑代谢产热：mW/mm³
params.therm.cGlass = 0.647E6;         % 玻璃比热：mJ/kg/°C
params.therm.kGlass = 0.8;             % 玻璃导热率：mW/mm/°C
params.therm.cWater = 4.184E6;         % 水比热：mJ/kg/°C
params.therm.kWater = 0.6;             % 水导热率：mW/mm/°C
params.therm.cBoneCancellous = 2.274E6; % 松质骨比热：mJ/kg/°C
params.therm.kBoneCancellous = 0.31;   % 松质骨导热率：mW/mm/°C
params.therm.cBoneCortical = 1.313E6;  % 皮质骨比热：mJ/kg/°C
params.therm.kBoneCortical = 0.32;     % 皮质骨导热率：mW/mm/°C
params.therm.uStep = 0.03;             % 热传导仿真最小长度单位：mm

% 样品几何参数
params.geo.dstep = [];                 % 离散化步长
params.geo.zrange = [];                % 深度范围
params.geo.rmax = [];                  % 最大径向范围
params.geo.d_glass = 0.16;             % 盖玻片厚度：mm
params.geo.r_glass = 2;                % 盖玻片半径：mm
params.geo.d_water = [];               % 浸水层厚度：mm
params.geo.d_skull = 0.14;             % 颅骨厚度：mm
params.geo.d_boneCortical = 0.01;      % 颅骨皮质层厚度：mm

% 聚焦和扫描几何参数
params.geo.NA = 1.05;                  % 物镜数值孔径
params.geo.f = 7.2;                    % 物镜焦距：mm
params.geo.wd = 2;                     % 物镜工作距离：mm
params.geo.w0 = 5.3;                   % 物镜后孔径处光束1/e²半径，通常匹配后孔径直径的70%用于深度成像：mm
params.geo.FOV = 0.3;                  % 焦点扫描线性视场：mm
params.geo.focalDepthTissue = 0;       % 组织内焦点深度：mm
params.geo.surfIllumRadius = [];       % 光锥与脑组织交线圆的半径

% 模拟不同焦点深度的光传播
utot = params.opt.scatterTissue + params.opt.absTissue;
depthArray = [0:7]./utot;
depthArray(1) = 0.01;                  % 避免零深度时的计算错误
powerPercent = [0.02 0.04 0.06 0.08 0.1 0.15 0.2 0.25 0.3 0.4 0.6 0.8 1 1.2 1.4 1.6 1.8 2.0];
maxTemp = zeros(length(powerPercent),length(depthArray));
absPortion = zeros(size(depthArray));  % 吸收比例
lostPortions = zeros(4,length(depthArray)); % 丢失光子比例

mkdir ./920GaussDepthScan;
mkdir ./920GaussDepthScan/TempMaps;
mkdir ./920GaussDepthScan/DeltaTempMaps;

for i = 1:length(depthArray)    
    params.geo.focalDepthTissue = depthArray(i);
    [frac_abs,frac_trans,r1,d1,catcher, nlaunched, lostphotons] = B_MonteCarloLight; 
    params.opt.plotWavelength = [];
    fig = figure; 
    B_LightHeatPlotter(r1,d1,frac_trans./max(frac_trans(:)),[0.01 0.1 0.5]); % 绘图波长设置为630使其看起来是红色，与仿真无关
    drawnow
    disp([num2str(i),' 散射长度=', num2str(1000*i/utot),'um; 吸收分数=',num2str(sum(sum(catcher))/5000000)]);
    absPortion(i) = sum(sum(catcher))/nlaunched;
    lostPortions(:,i) = lostphotons'/nlaunched;
    saveas(fig,['./920GaussDepthScan/light_920nm_',num2str(i-1),'attleng.fig']);
    close(fig);
    save(['./920GaussDepthScan/light_920nm_',num2str(i-1),'attleng.mat'],'frac_abs','frac_trans','r1','d1','catcher');
    
    % B_HeatDiffusionLight的仿真参数
    params.geo.d_water = ceil((params.geo.wd - params.geo.d_glass - depthArray(i))/params.geo.dstep)*params.geo.dstep;
    added_Z = (params.geo.d_water+params.geo.d_glass);
    params.geo.zrange(1) = -added_Z;
    times = 60;                        % 时间 s
    maxPower = 12*exp(depthArray(i)*utot); % 12表示焦点处12mW，在80MHz重复频率下为0.15nJ
    powers = powerPercent*maxPower;    % 功率 mW

    % 将仿真体积扩展到脑上方的玻璃和水（上面对B_MonteCarloLight的调用中不包括此体积，将它们建模为透明）
    frac_abs_padded = [zeros(ceil(added_Z/params.geo.dstep), size(frac_abs,2)) ; frac_abs];

    % 初始化输出变量
    u_time = cell(1,length(powers));
    u_space = cell(1,length(powers));
    t = cell(1,length(powers));
    r2 = cell(1,length(powers));
    depth = cell(1,length(powers));

    % 初始化：运行模型足够长时间，使其在固定初始条件下达到稳态
    if isfield(params,'u_start')
        params = rmfield(params,'u_start');
    end
    [O1,O2,O3,O4,O5, u_start] = B_HeatDiffusionLight(frac_abs_padded,.03,0,60,60,0,60,.1); 
    params.u_start = u_start;

    % 模拟各种功率水平下的加热
    for power = 1:length(powers) 
        if powers(power) > 500
            continue;
        end
        [u_time{power},u_space{power},t{power},r2{power},depth{power}]=B_HeatDiffusionLight(frac_abs_padded,.03,0,max(times),max(times),powers(power),times,.1);
        u_time{power} = u_time{power}(:,2:((size(u_time{power},2)-1)/2000):end); % 缩减这个巨大的矩阵
        maxTemp(power,i) = prctile(reshape(u_space{power}(:,:,1),1,numel(u_space{power})),99); % 99百分位数作为最大温度
    end
    
    save(['./920GaussDepthScan/heat_920nm_',num2str(i-1),'attleng.mat'],'u_time','u_space','t','r2','depth');
     
    % 绘制不同功率和时间下的温度分布
    params.opt.plotWavelength = 'hot';
    for power = 1:length(powers)
        if powers(power) > 500
            continue;
        end
        for time = 1:length(times)
            figName = ['920nm_',num2str(i-1),'le_',int2str(powers(power)) 'mW_' int2str(times(time)) 's'];
            fig = figure('Name', figName);
            B_LightHeatPlotter(r2{power},depth{power},u_space{power}(:,:,time),[25:1:100]); caxis([30 42]);
            set(gca, 'ylim', [-added_Z 6], 'xlim', [-6 6])
            saveas(fig,['./920GaussDepthScan/TempMaps/',figName]);
            close(fig);
        end
    end

    % 绘制温度差ΔT；即0功率和指定功率之间的温度差
    for power = 1:length(powers)
        if powers(power) > 500
            continue;
        end
        for time = 1:length(times)
            figName = ['deltaT_920nm_',num2str(i-1),'le_',int2str(powers(power)) 'mW_' int2str(times(time)) 's'];
            fig = figure('Name', figName);
            B_LightHeatPlotter(r2{power},depth{power},u_space{power}(:,:,time) - u_start',[0:1:70]);
            set(gca, 'ylim', [-added_Z 6], 'xlim', [-6 6])
            saveas(fig,['./920GaussDepthScan/DeltaTempMaps/',figName]);
            close(fig);
        end
    end
end

save('./920GaussDepthScan/params_920nm.mat','params','maxTemp','absPortion','lostPortions');