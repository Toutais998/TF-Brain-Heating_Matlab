function [frac_abs,frac_trans,r,depth,catcher,nlaunched, lostphotons] = B_MonteCarloLight(varargin)
% =========================================================================
% 蒙特卡洛光传输模拟主函数
% 输入：通过全局结构体 params 提供光学/几何参数；可变参数可覆盖默认模拟设置
% 输出：
%   frac_abs  – 单位体积吸收光子比例  [1/mm^3]  （径向×深度）
%   frac_trans– 单位面积透射光子比例  [1/mm^2]
%   r         – 径向坐标向量 [mm]
%   depth     – 深度坐标向量 [mm]
%   catcher   – 记录每个体素吸收能量的二维矩阵
%   nlaunched – 实际发射的光子包总数
%   lostphotons– 4 类丢失光子计数：[径向溢出, 过深, 盖玻片反射, 颅骨反射]

% 执行此函数所需的参数： 
%1。模拟波长：params.opt.波长（单位：nm） 
%2。组织吸收系数：params.opt.abs组织（单位：1/mm） 
%3。组织散射系数：params.opt.scatter组织（单位：1/mm） 
%4。组织散射各向异性系数：params.opt.g组织（单位：无量纲） 
%5。组织折射率：params.opt.n问题（单位：无量纲） 
%6。物镜后孔径处1/e^2光束半径：params.geo.w0（单位：mm） 
%7。组织焦深：params.geo.focaldDepth问题（单位：mm） 
%8。物镜数值孔径：params.geo。NA（单位：无单位） 
%9。物镜焦距：params.geo.f（单位：mm） 
%10。物镜工作距离：params.geo.wd（单位：mm） %11。扫描视场直径：params.geo。视场（单位：毫米）  

%输出： 
%1。frac_abs-吸收分数，A[1/mm^3]（深度x径向距离） 
%2。frac_trans分数输运，T[1/mm^2]（深度x径向距离） 
%3。r-对应于%frac_abs和frac-trans 
%4。第一维度的径向距离，单位为毫米。depth-深度，单位为毫米，对应于这些%矩阵的第二维。
%5。捕捉器-记录模拟体积百分比中每个点吸收光子的矩阵。
%6。nlaunched-用于模拟的光子总数 %7。lostphotons-记录撞击模拟体积边界或反向散射到窗口的光子数量。
% =========================================================================

tic          % 计时开始

% ---------- 读取/检查输入 -------------------------------------------------
global params;                 % 全局参数结构体
wavelength = params.opt.wavelength;          % 模拟波长 [nm]
modelnumber = params.opt.tissueModelType;    % 组织模型编号 1/2/3

% --- 解析可变输入：光子包数、z 范围、径向最大范围、网格步长 --------------
if length(varargin)>=1
    nphotonpackets=varargin{1};
    if nphotonpackets<1
        nphotonpackets=1;
        disp('Warning: 光子包数已自动调整为 1×10 000（最小值）')
    end
end
if length(varargin)>=2, zrange=varargin{2};      end
if length(varargin)>=3, rmax=varargin{3};        end
if length(varargin)>=4, dstep=varargin{4};       end

% --- 若未提供则赋默认值 ---------------------------------------------------
if ~exist('nphotonpackets','var') || isempty(nphotonpackets), nphotonpackets=500;   end
if ~exist('zrange','var')       || isempty(zrange),           zrange=[0 0 6];       end
if ~exist('rmax','var')         || isempty(rmax),             rmax=6;               end
if ~exist('dstep','var')        || isempty(dstep),  dr=0.01; else dr=dstep;        end

% ---------- 获取光学参数 --------------------------------------------------
if modelnumber==3
    % 用户自定义
    absorption = params.opt.absTissue;
    scattering = params.opt.scatterTissue;
    g          = params.opt.gTissue;
else
    % 内置模型插值
    if ((wavelength<480 || wavelength>900) && modelnumber==1) || ...
       ((wavelength<450 || wavelength>1064) && modelnumber==2)
        disp('Warning: 波长超出实验数据范围，正在外推')
    end
    % 以下三组数据分别为 Johansson 2010（模型1）与 Yaroslavsky 2002（模型2）
    absorptionmat{1}=[480 0.37; 560 0.26; 580 0.19; 640 0.05; 780 0.02; 900 0.02];   % 体内人脑皮层
    absorptionmat{2}=[450 0.07; 510 0.04; 630 0.02; 670 0.02; 1064 0.05];            % 离体无血人脑
    scatteringmat{1}=[480 11; 580 9.7; 640 9.0; 700 8.2; 780 7.8; 900 6.6];
    scatteringmat{2}=[450 11.7; 510 10.6; 630 9.0; 670 8.4; 1064 5.7];
    gmat{1}=[480 .89; 580 .89; 640 .89; 700 .90; 780 .90; 900 .90];
    gmat{2}=[450 .88; 510 .88; 630 .89; 670 .91; 1064 .9];

    absorption = interp1(absorptionmat{modelnumber}(:,1),absorptionmat{modelnumber}(:,2),wavelength,'linear','extrap');
    scattering = interp1(scatteringmat{modelnumber}(:,1),scatteringmat{modelnumber}(:,2),wavelength,'linear','extrap');
    g          = interp1(gmat{modelnumber}(:,1),gmat{modelnumber}(:,2),wavelength,'linear','extrap');
    g(g<0)=0; g(g>1)=1;   % 限制各向异性因子在 [0,1]
end

% ---------- 初始化模拟变量 -------------------------------------------------
nphotonstotal_touse = 10000*nphotonpackets;   % 总发射光子包上限
nphotons            = 10000;                  % 每次同时追踪的光子包数
lostphotons         = [0 0 0 0];              % 4 类丢失计数器
nlaunched           = nphotons;               % 已发射光子包计数
dz                  = dr;                     % z 方向步长
n                   = params.opt.nTissue;     % 组织折射率
zmin                = zrange(1); zcenter=zrange(2); zmax=zrange(3);

% --- 用于接收能量的二维矩阵：径向×深度 ------------------------------------
catcher = zeros(length(0:dr:rmax), length(zmin:dz:zmax));

newplotthreshold = nphotons;   % 命令行刷新阈值

fprintf('\nProgress:\n')
stringout=[num2str(nphotons/nphotonstotal_touse*100),'%% 光子已发射\n预计剩余时间：计算中...'];
fprintf(stringout)

% ---------- 发射第一批光子包（高斯光束） ----------------------------------
fll = params.geo.focalDepthTissue;   % 组织内焦点深度
[cors,dirs] = B_GaussInit(nphotons, params.geo.w0, zcenter, fll);
w = ones(1,nphotons);                % 权重：每包剩余能量比例

% ========================  主 循 环  =====================================
while 1
    % --- 1. 随机步长：服从指数分布（平均自由程） -------------------------
    s = -log(rand(1,nphotons))/(absorption+scattering);

    % --- 2. 移动光子包 ---------------------------------------------------
    cors = cors + repmat(s,3,1).*dirs;

    % --- 3. 统计越界光子 -------------------------------------------------
    lostphotons(1) = lostphotons(1)+sum(w(sqrt(sum(cors(1:2,:).^2))>=rmax+dr));      % 径向溢出
    lostphotons(2) = lostphotons(2)+sum(w(cors(3,:)>=zmax+dz));                       % 过深
    lostphotons(3) = lostphotons(3)+sum(w(cors(3,:)<zmin & sqrt(sum(cors(1:2,:).^2))<params.geo.r_glass)); % 盖玻片反射
    lostphotons(4) = lostphotons(4)+sum(w(cors(3,:)<zmin & sqrt(sum(cors(1:2,:).^2))>=params.geo.r_glass));% 颅骨反射

    % --- 4. 杀掉越界光子包（权重置 0）并回收坐标 --------------------------
    outofbounds = sqrt(sum(cors(1:2,:).^2))>=rmax+dr | cors(3,:)>=zmax+dz | cors(3,:)<zmin;
    w(outofbounds)=0;
    cors(:,w==0) = [zeros(2,sum(w==0)); ones(1,sum(w==0))*zcenter]; % 放回中心，权重仍 0
    rcors = sqrt(sum(cors(1:2,:).^2));

    % --- 5. 将吸收能量记录到 catcher 矩阵 -------------------------------
    zs  = floor((cors(3,:)-zmin)/dz)+1;
    rs  = floor(rcors/dr)+1;
    ins = sub2ind(size(catcher),rs,zs);            % 线性索引
    wacumm = accumarray(ins',w);                   % 同一位置权重求和
    ns     = (wacumm~=0);
    catcher(ns) = catcher(ns) + wacumm(ns)*(absorption/(absorption+scattering)); % 仅吸收部分

    % --- 6. 光子包权重按吸收衰减 ----------------------------------------
    w = w*(scattering/(absorption+scattering));

    % --- 7. 再次杀掉刚刚越界的光子 --------------------------------------
    outofbounds2 = rcors>=rmax | cors(3,:)>=zmax;
    w(outofbounds2)=0;

    % --- 8. 抽样散射方向（Heyney-Greenstein 或各向同性） ----------------
    if g>0 && g<=1
        costh = ((1+g.^2-((1-g.^2)./(1-g+2*g.*rand(1,nphotons))).^2)./(2.*g)); % HG 相位函数
    elseif g==0
        costh = 2*rand(1,nphotons)-1;   % 各向同性
    else
        error('g 必须在 [0,1] 之间');
    end
    phi  = 2*pi*rand(1,nphotons);
    sinth = sqrt(1-costh.^2);
    temp  = sqrt(1-dirs(3,:).^2);

    % --- 9. 旋转坐标系得到新方向向量 ------------------------------------
    uxyz = repmat(sinth,3,1) .* ...
           [(dirs(1:2,:).*repmat(dirs(3,:).*cos(phi),2,1) + ...
            [-dirs(2,:);dirs(1,:)].*repmat(sin(phi),2,1))./repmat(temp,2,1); ...
            -cos(phi).*temp] + ...
            dirs.*repmat(costh,3,1);

    % --- 10. 处理接近垂直方向的数值稳定性 -------------------------------
    tofix = abs(dirs(1,:))<.0001 & abs(dirs(2,:))<.0001;
    if any(tofix)
        uxyz(:,tofix) = [repmat(sinth(tofix),2,1).* [cos(phi(tofix)); sin(phi(tofix))]; ...
                          costh(tofix).*sign(dirs(3,tofix))];
    end
    dirs = uxyz;

    % --- 11. 归一化方向向量 ---------------------------------------------
    mag  = sqrt(sum(dirs.^2));
    dirs = dirs./repmat(mag,3,1);

    % --- 12. 俄罗斯轮盘赌：低权重光子包 10% 存活并放大权重 -----------
    chance = rand(1,nphotons);
    w(w<1e-4 & chance<=.1 & w>0) = w(w<1e-4 & chance<=.1 & w>0)/.1;
    todestroy = (w<1e-4 & chance>=.1 & w>0) | outofbounds | outofbounds2;
    ntodestroy = sum(todestroy);

    % --- 13. 补充新光子包，直到达到总上限 -------------------------------
    if ntodestroy>0
        if ntodestroy+nlaunched <= nphotonstotal_touse
            [cors(:,todestroy),dirs(:,todestroy)] = B_GaussInit(ntodestroy,params.geo.w0,zcenter,fll);
            w(todestroy) = 1;
            nlaunched    = nlaunched+ntodestroy;
        elseif nlaunched<nphotonstotal_touse
            which = find(todestroy);
            replaceins = which(1:nphotonstotal_touse-nlaunched);
            [cors(:,replaceins),dirs(:,replaceins)] = B_GaussInit(length(replaceins),params.geo.w0,zcenter,fll);
            w(replaceins) = 1;
            nlaunched     = nlaunched+length(replaceins);
            w(which(nphotonstotal_touse-nlaunched+1:end)) = 0;
        else
            w(w<1e-4 & chance>=.1 & w>0) = 0;
        end
    end

    % --- 14. 若所有光子包权重为 0，结束模拟 ----------------------------
    if all(w==0), break, end

    % --- 15. 命令行进度更新 ---------------------------------------------
    if nlaunched>=newplotthreshold
        tout = toc;
        timeremaining = tout*((nphotonstotal_touse/(nlaunched-nphotons))-1);
        newplotthreshold = newplotthreshold+nphotons;
        removeout = repmat('\b',1,length(stringout)-2);
        stringout = [num2str(nlaunched/nphotonstotal_touse*100),...
                     '%% 光子已发射\n预计剩余时间：',num2str(timeremaining),' s'];
        fprintf([removeout stringout])
    end
end   % ========================  end while  =============================

% ---------- 后处理：生成输出变量 ------------------------------------------
totaltime = toc;
fprintf(['\n模拟耗时：',num2str(totaltime),' s','\n'])

% --- 将 catcher 转为单位体积吸收分数 & 透射分数 -------------------------
frac_abs = (catcher./repmat(2*pi*((1:size(catcher,1))-.5)',1,size(catcher,2)))';
frac_abs = frac_abs./(dr^2*dz)./nphotonstotal_touse;   % 归一化：圆柱体积+总光子
frac_trans = frac_abs/absorption;                      % 透射 ≈ 吸收/吸收系数

% --- 保存实际使用的参数 --------------------------------------------------
params.geo.dstep = dr;
params.geo.zrange = zrange;
params.geo.rmax   = rmax;
params.opt.absTissue    = absorption;
params.opt.scatterTissue= scattering;
params.opt.gTissue      = g;

% --- 输出坐标向量 --------------------------------------------------------
r     = 0:dr:rmax;
depth = zmin:dz:zmax;

% =========================================================================
% =================  子函数：过填充光束光子初始化  =========================
% =========================================================================
function [cors,dirs]=photoninit(num,th_out,r,zcenter)
% 注：该子函数仅用于"过填充"情况；本文件主流程已改用 B_GaussInit
% 输入：
%   num    – 光子包数
%   th_out – 最大会聚角（NA/n 对应的半角）
%   r      – 在 zcenter 处的光束半径
%   zcenter– 起始 z 坐标
% 输出：
%   cors   – 3×num 初始坐标
%   dirs   – 3×num 初始单位方向向量

fl = r/tand(th_out);               % 等效焦距
rinit     = sqrt(rand(1,num))*r;   % 径向均匀分布（sqrt 保证面积均匀）
thinitpos = -180+2*rand(1,num)*180;% 随机方位角
thinit    = fl./sqrt(fl^2+rinit.^2);% 对应锥角
phiinit   = -thinitpos;

% --- 方向向量 -----------------------------------------------------------
xdir = sqrt(1-thinit.^2).*cosd(phiinit);
ydir = sqrt(1-thinit.^2).*sind(phiinit);
zdir = thinit;

% --- 模拟 XY 平移扫描（非角扫描） ---------------------------------------
FOV = params.geo.FOV;
dx  = FOV*rand(1,num)-0.5*FOV;
dy  = FOV*rand(1,num)-0.5*FOV;

% --- 初始坐标 -----------------------------------------------------------
xcor = rinit.*cosd(thinitpos);
ycor = rinit.*sind(thinitpos);
zcor = ones(1,num)*zcenter;
cors = [xcor+dx; ycor+dy; zcor];
dirs = [xdir;    ydir;    zdir];
end
end