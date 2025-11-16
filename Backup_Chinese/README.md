尝试写一个Brain heating 的蒙特卡洛模拟

基于蒙特卡洛光传输 + Pennes 生物热方程，模拟小鼠大脑在三光子（920 nm、1280 nm、1320 nm）成像过程中的光吸收与温升分布。可直接复现论文图 3A-C 及所有补充图。

文件层级（已按调用顺序排好）
    A_***.m          顶层驱动脚本，用户直接运行即可出图
    B_MonteLight.m   蒙特卡洛光传播（被 A_ 调用）
    B_HeatDiff.m     热扩散有限差分求解（被 A_ 调用）
    B_LightHeatPlotter.m      统一绘图（光/热二维分布 + 等高线）
    B_GaussInit.m    高斯光束光子初始化（被 B_MonteLight 调用）

想复现哪张图，直接运行对应 A_ 脚本即可：
A_1320nm_Fig3.m              → 图 3A-B（1 mm 深度，230 µm FOV）
A_FovScan_1320nm.m      → 图 3B-C（变 FOV）
A_DepPow_1320nm.m      → 补充图 3（1320 nm 深度-功率矩阵）
A_DepPow_1280nm.m      → 补充图 3（1280 nm）
A_DepPow_920nm.m        → 补充图 3（920 nm）



运行结束后：

- 结果图片自动保存在 ./1320Fig3B/ 、./1320nm_FOVStudy/ 等目录

- 关键变量（maxTemp、u_space、params）保存在同级 .mat 文件，供二次分析。

  

可调关键参数（在 A_ 脚本头部）
    params.geo.FOV        扫描视野直径（mm）
    params.geo.focalDepthTissue  成像深度（mm）
    powerWin              功率数组（mW，在脑表面的值）
    depthArray            深度数组（mm）



顶层驱动脚本（用户直接运行）
├─ A_Fig3_1320nm.m            // 生成论文图 3A-B（1320 nm，1 mm 深度，230 µm FOV）
├─ A_FovScan_1320nm.m     // 生成论文图 3B-C 与补充图 4（1320 nm，变 FOV）
├─ A_DepPow_1320nm.m     // 生成补充图 3（1320 nm，变深度 + 功率矩阵）
├─A_DepPow_1280nm.m      // 补充图 3（1280 nm）
├─ A_DepPow_920nm.m       // 补充图 3（920 nm）

底层通用函数（被驱动脚本自动调用）
├─ B_MonteLight.m               // 蒙特卡洛光传播（返回吸收/传输分数）
├─ B_HeatDiff.m                     // Pennes 生物热方程有限差分求解
├─ B_LightHeatPlotter.m                       // 统一绘图（光场/温度场 + 轮廓线）
├─ B_GaussInit.m                  // 高斯光束光子初始位置/方向（被B_MonteLight调用）