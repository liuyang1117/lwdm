function plot_Ip_vs_Vp

clc;
close all;

%% ============================================================
%  0. 标幺基准值
% ============================================================

Sbase_MVA = 100;      % 三相容量基准，MVA
Vbase_kV  = 10.5;     % 网络线电压RMS基准，10.5kV

% 光伏控制器里RMS额定值为10 kV
% 控制逻辑电压使用：
%     v_ctrl = V_RMS / 10
Vctrl_base_kV = 10.0;

% 电流限幅基准换算：
% EMT中 Idmax = 1 是按10 kV额定电压电流基准；
% MATLAB网络电流基准按10.5 kV；
% 所以电流限幅换到MATLAB网络标幺基准下需要乘 10.5/10。
Ilimit_base_ratio = Vbase_kV / Vctrl_base_kV;

Ibase_kA = Sbase_MVA / (sqrt(3) * Vbase_kV);
Ibase_A  = Ibase_kA * 1000;

disp('================ 标幺基准 ================');
fprintf('Sbase = %.4f MVA\n', Sbase_MVA);
fprintf('Vbase = %.4f kV\n', Vbase_kV);
fprintf('Vctrl_base(RMS) = %.4f kV\n', Vctrl_base_kV);
fprintf('Ilimit_base_ratio = Vbase/Vctrl_base = %.6f\n', Ilimit_base_ratio);
fprintf('Ibase(line RMS) = %.6f kA\n', Ibase_kA);
fprintf('Ibase(line RMS) = %.2f A\n', Ibase_A);

%% ============================================================
%  1. 构造系统导纳矩阵 Y
% ============================================================
% 物理节点：
%   节点0：并网点
%   节点1：无源中间节点
%   节点2~7：光伏节点
%
% MATLAB下标：
%   节点0 -> 1
%   节点1 -> 2
%   节点2 -> 3
%   ...
%   节点7 -> 8

lineScale = 1;
Y = build_Y_7bus(lineScale);

nTotal = size(Y,1);       % 节点0 + 节点1 + 光伏节点
nPV = nTotal - 2;         % 光伏节点数，节点2~7
nInternal = nTotal - 1;   % 内部未知节点数，节点1~7

%% ============================================================
%  2. 光伏实际容量向量
% ============================================================

% s = [1;2;3;6;2;2;3;6;1;6;4;4];
s = [2;4;2;4;2;2];
if length(s) ~= nPV
    error('容量向量 s 的长度必须等于光伏节点数。');
end

Ssum = sum(s);

% 网络等值时，内部节点为 [节点1; 节点2~7]
% 节点1不是光伏节点，所以容量权重为0
s_aug = [0; s];

disp('================ 光伏容量 ================');
fprintf('光伏容量向量 s = [');
fprintf(' %.4f', s);
fprintf(' ] MW\n');
fprintf('用于网络等值的容量向量 s_aug = [');
fprintf(' %.4f', s_aug);
fprintf(' ] MW\n');
fprintf('光伏总容量 Ssum = %.4f MW\n', Ssum);
fprintf('光伏总容量 / 系统基准 = %.6f p.u.\n', Ssum / Sbase_MVA);

%% ============================================================
%  3. 光伏控制模型类型
% ============================================================
% type = 1：恒功率模型
% type = 2：恒电流模型

ctrlType = [1;2;1;2;1;1];

% 如果 6 个光伏全是恒功率，改成：
% ctrlType = ones(nPV,1);

if length(ctrlType) ~= nPV
    error('ctrlType 的长度必须等于光伏节点数。');
end

%% ============================================================
%  4. 导纳矩阵分块
% ============================================================
% 此时节点0就是并网点。
%
% [Ip]   [Ypp  YpI] [V0]
% [II] = [YIp  YII] [U ]
%
% U = [V1; V2; ...; V7]
% 其中 V1 是无源节点，V2~V7 是光伏节点。

Ypp = Y(1,1);
YpI = Y(1,2:end);
YIp = Y(2:end,1);
YII = Y(2:end,2:end);

if length(s_aug) ~= nInternal
    error('s_aug 的长度必须等于内部节点数，即节点1 + 光伏节点数。');
end

%% ============================================================
%  5. 构造等值导纳矩阵 Yeq
% ============================================================
% 按原始方法等值。
% 内部节点包含节点1和光伏节点，但节点1的容量权重为0。

Yred = Ypp - YpI * (YII \ YIp);
Bmat = -YpI / YII;
Avec = -YII \ YIp;

a = s_aug.' * Avec / Ssum;
c = s_aug.' * (YII \ s_aug);
den = c / Ssum;

Yeq = [
    Yred + a * Bmat * s_aug / den,    -Bmat * s_aug / den;
    -Ssum * a / den,                  Ssum / den
];

Yeq_pp = Yeq(1,1);
Yeq_pI = Yeq(1,2);
Yeq_Ip = Yeq(2,1);
Yeq_II = Yeq(2,2);

disp('================ 等值参数 ================');
disp('Yred = ');
disp(Yred);
disp('A = ');
disp(Avec);
disp('B = ');
disp(Bmat);
disp('a = ');
disp(a);
disp('c = ');
disp(c);
disp('Yeq = ');
disp(Yeq);

%% ============================================================
%  6. 详细光伏控制参数
% ============================================================

pv.s = s;
pv.ctrlType = ctrlType;

pv.Sbase_MVA = Sbase_MVA;
pv.Vbase_kV = Vbase_kV;
pv.Vctrl_base_kV = Vctrl_base_kV;
pv.Ilimit_base_ratio = Ilimit_base_ratio;

pv.Id0_single = 0.5;
pv.Iq0_single = 0.0;

pv.Imax_single = 1.0;

pv.Imax_single_vec = [
     1.00;
     1.00;
     1.00;
     1.00;
     1.00;
     1.00;

    
];

if length(pv.Imax_single_vec) ~= nPV
    error('Imax_single_vec 的长度必须等于光伏节点数。');
end

% 关键：
% 控制电压基准改为 10 kV 后，若希望非限幅区恒功率结果不变，
% 需要令预故障电压 vpre = 10.5/10 = 1.05。
% 这样 p0 = vpre*Id0，与 v_ctrl = abs(V)*10.5/10 同口径。
pv.vpre = Vbase_kV / Vctrl_base_kV;

pv.normalConstP.vmin = 0.90;
pv.normalConstP.vmax = 1.20;

pv.constP.vL     = 0.90;
pv.constP.vtrip  = 0.4;
pv.constP.vblock = 0.19;

pv.constI.vL     = 0.90;
pv.constI.vtrip  = 0.4;
pv.constI.vblock = 0.19;

% 详细模型已使用脱网迭代，不再用平滑门控
% 该参数只给等值模型原始函数使用；取 0 表示硬脱网
pv.gateWidth = 0;

pv.priority = 'equal';

%% ============================================================
%  7. 详细模型脱网迭代参数
% ============================================================
% tripLatchAcrossVp = false:
%   每个 Vp 点都重新识别脱网集合，适合画静态 I-V 曲线。
%
% tripLatchAcrossVp = true:
%   随着 Vp 扫描，已经脱网的光伏保持脱网，类似锁存脱网。

tripLatchAcrossVp = false;

tripMask_global = false(nPV,1);

maxTripIter = nPV + 5;
tripTol = 1e-10;

%% ============================================================
%  8. 等值光伏参数：A+B=1
% ============================================================

idxP = (ctrlType == 1);
idxI = (ctrlType == 2);

SP = sum(s(idxP));
SI = sum(s(idxI));
Seq = Ssum;

Aeq = SP / Seq;
Beq = SI / Seq;

if abs(Aeq + Beq - 1) > 1e-10
    error('Aeq + Beq 不等于 1，请检查容量分组。');
end

pv_eq = struct();

pv_eq.Sbase_MVA = Sbase_MVA;
pv_eq.Vbase_kV = Vbase_kV;
pv_eq.Vctrl_base_kV = Vctrl_base_kV;
pv_eq.Ilimit_base_ratio = Ilimit_base_ratio;
pv_eq.Seq = Seq;

pv_eq.A = Aeq;
pv_eq.B = Beq;

pv_eq.Id0_single = 0.5;
pv_eq.Iq0_single = 0.0;

% 与详细模型一致，使用10 kV控制电压基准后的预故障电压
pv_eq.vpre = Vbase_kV / Vctrl_base_kV;

pv_eq.Imax_single = 1.0;

pv_eq.vL     = 0.90;
pv_eq.vtrip  = 0.4;
pv_eq.vblock = 0.19;

pv_eq.vp_normal_min = 0.90;
pv_eq.vp_normal_max = 1.20;
pv_eq.vp_min = 0.20;

pv_eq.gateWidth = pv.gateWidth;
pv_eq.priority  = pv.priority;

if ~(pv_eq.vblock < pv_eq.vtrip && pv_eq.vtrip < pv_eq.vL)
    error('等值光伏阈值设置错误，应满足 vblock < vtrip < vL。');
end

fprintf('\n================ 等值光伏参数 ================\n');
fprintf('SP = %.6f MW\n', SP);
fprintf('SI = %.6f MW\n', SI);
fprintf('Seq = %.6f MW\n', Seq);
fprintf('Aeq = %.6f\n', Aeq);
fprintf('Beq = %.6f\n', Beq);
fprintf('Aeq + Beq = %.6f\n', Aeq + Beq);
fprintf('Id_eq_single = %.6f p.u. on Seq base\n', pv_eq.Id0_single);
fprintf('Iq_eq_single = %.6f p.u. on Seq base\n', pv_eq.Iq0_single);
fprintf('Imax_eq_single = %.6f p.u. on Seq base\n', pv_eq.Imax_single);
fprintf('Ilimit_base_ratio_eq = %.6f\n', pv_eq.Ilimit_base_ratio);
fprintf('vpre_eq = %.6f p.u.\n', pv_eq.vpre);
fprintf('vL_eq = %.6f p.u.\n', pv_eq.vL);
fprintf('vtrip_eq = %.6f p.u.\n', pv_eq.vtrip);
fprintf('vblock_eq = %.6f p.u.\n', pv_eq.vblock);

%% ============================================================
%  9. 扫描并网点电压 Vp
% ============================================================

Vp_abs_vec = linspace(1, 0.2, 301);
theta_p = 0;

Ip_vec = zeros(size(Vp_abs_vec));
Ip_abs_vec = zeros(size(Vp_abs_vec));

V1_store = zeros(size(Vp_abs_vec));
VI_store = zeros(nPV, length(Vp_abs_vec));

Ipeq_vec = zeros(size(Vp_abs_vec));
Ipeq_abs_vec = zeros(size(Vp_abs_vec));
VIeq_store = zeros(size(Vp_abs_vec));

I_PVsum_detail_vec = zeros(size(Vp_abs_vec));
I_PVeq_vec = zeros(size(Vp_abs_vec));
eq_node_residual_vec = zeros(size(Vp_abs_vec));

tripMask_store = false(nPV, length(Vp_abs_vec));
tripIter_store = zeros(size(Vp_abs_vec));

% 等值模型脱网状态
% false：等值光伏在线
% true ：等值光伏脱网，I_PVeq = 0
tripEq_store = false(size(Vp_abs_vec));

%% ============================================================
%  10. fsolve 设置
% ============================================================

if exist('fsolve','file') ~= 2
    error('需要 Optimization Toolbox 中的 fsolve。');
end

opt = optimoptions('fsolve', ...
    'Display','off', ...
    'FunctionTolerance',1e-10, ...
    'StepTolerance',1e-10, ...
    'MaxIterations',800, ...
    'MaxFunctionEvaluations',80000);

% 详细模型未知量：
% U = [V1; V2; ...; V7]
% V1 为无源节点，V2~V7 为光伏节点
U0 = ones(nInternal,1);
x0 = [real(U0); imag(U0)];

% 等值模型未知量：
% VIeq
VIeq0 = 1 + 0j;
x0_eq = [real(VIeq0); imag(VIeq0)];

%% ============================================================
%  11. 逐点求解详细模型和等值模型
% ============================================================

for k = 1:length(Vp_abs_vec)

    Vp = Vp_abs_vec(k) * exp(1j*theta_p);

    %% ================= 详细模型：脱网集合迭代 =================

    if tripLatchAcrossVp
        tripMask = tripMask_global;
    else
        tripMask = false(nPV,1);
    end

    x_sol = x0;

    U = x_sol(1:nInternal) + 1j*x_sol(nInternal+1:end);
    V1 = U(1);
    VI = U(2:end);

    for tripIter = 1:maxTripIter

        tripMask_old = tripMask;

        % 当前脱网集合下求解：
        % U = [V1; Vpv]
        % 节点1无源，注入电流为0
        fun = @(x) residual_equation_trip_iter_with_node0_in_Y( ...
            x, Vp, YIp, YII, pv, tripMask);

        [x_sol, ~, exitflag] = fsolve(fun, x0, opt);

        if exitflag <= 0
            warning('详细模型：Vp = %.4f，脱网迭代 %d 时 fsolve 可能未收敛。', ...
                Vp_abs_vec(k), tripIter);
        end

        U = x_sol(1:nInternal) + 1j*x_sol(nInternal+1:end);
        V1 = U(1);
        VI = U(2:end);

        % 根据本次求解后的光伏节点电压判断新增脱网光伏
        for ii = 1:nPV

            if ~tripMask(ii)

                type_i = pv.ctrlType(ii);
                [~, vtrip_i, ~] = get_threshold_by_type(type_i, pv);

                % 脱网判断使用每个光伏节点控制RMS标幺值：
                %     v_ctrl = V_RMS / 10 kV
                v_ctrl_i = pv_voltage_control_pu(VI(ii), pv.Vbase_kV, pv.Vctrl_base_kV);

                if v_ctrl_i <= vtrip_i + tripTol
                    tripMask(ii) = true;
                end

            end

        end

        % 如果脱网集合不再变化，则收敛
        if isequal(tripMask, tripMask_old)
            break;
        end

        % 用本轮解作为下一轮初值
        x0 = x_sol;

    end

    if tripIter >= maxTripIter
        warning('详细模型：Vp = %.4f 脱网迭代达到最大次数。', Vp_abs_vec(k));
    end

    if tripLatchAcrossVp
        tripMask_global = tripMask;
    end

    % 稳定脱网集合下计算光伏电流
    I_PV_detail_vec = fIBR_model_trip_iter(VI, pv, tripMask);
    I_PVsum_detail = sum(I_PV_detail_vec);

    % 详细模型并网点电流
    % 节点0已经写入Y矩阵，所以恢复原始计算方式
    Ip = -(Ypp * Vp + YpI * U);

    Ip_vec(k) = Ip;
    Ip_abs_vec(k) = abs(Ip);

    V1_store(k) = V1;
    VI_store(:,k) = VI;

    I_PVsum_detail_vec(k) = I_PVsum_detail;

    tripMask_store(:,k) = tripMask;
    tripIter_store(k) = tripIter;

    x0 = x_sol;

    %% ================= 等值模型：脱网迭代 =================
    % Yeq_Ip * Vp + Yeq_II * VIeq = I_PVeq

    [VIeq, I_PVeq, tripEq, x_eq, exitflag_eq] = ...
        solve_eq_with_trip_iteration( ...
            Vp, ...
            Vp_abs_vec(k), ...
            Yeq_Ip, ...
            Yeq_II, ...
            pv_eq, ...
            x0_eq, ...
            opt ...
        );

    if exitflag_eq <= 0
        warning('等值模型：Vp = %.4f 时脱网迭代最终 fsolve 可能未收敛。', Vp_abs_vec(k));
    end

    % 等值模型并网点电流
    % Yeq 已经包含节点0-节点1线路影响
    Ipeq = -(Yeq_pp * Vp + Yeq_pI * VIeq);

    eq_node_residual = Yeq_Ip * Vp + Yeq_II * VIeq - I_PVeq;

    I_PVeq_vec(k) = I_PVeq;
    VIeq_store(k) = VIeq;

    Ipeq_vec(k) = Ipeq;
    Ipeq_abs_vec(k) = abs(Ipeq);
    eq_node_residual_vec(k) = eq_node_residual;

    tripEq_store(k) = tripEq;

    x0_eq = x_eq;

end

%% ============================================================
%  12. 为画图把横坐标恢复成从小到大
% ============================================================

[Vp_plot, idxPlot] = sort(Vp_abs_vec);

Ip_plot = Ip_vec(idxPlot);
Ip_abs_plot = Ip_abs_vec(idxPlot);

V1_plot = V1_store(idxPlot);
VI_plot = VI_store(:, idxPlot);

Ipeq_plot = Ipeq_vec(idxPlot);
Ipeq_abs_plot = Ipeq_abs_vec(idxPlot);
VIeq_plot = VIeq_store(idxPlot);

I_PVsum_detail_plot = I_PVsum_detail_vec(idxPlot);
I_PVeq_plot = I_PVeq_vec(idxPlot);
eq_node_residual_plot = eq_node_residual_vec(idxPlot);

tripMask_plot = tripMask_store(:, idxPlot);
tripCount_plot = sum(tripMask_plot, 1);
tripIter_plot = tripIter_store(idxPlot);

tripEq_plot = tripEq_store(idxPlot);

%% ============================================================
%  13. 电流换算
% ============================================================

Vp_actual_kV = Vp_plot * Vbase_kV;
Vp_pu_from_actual = Vp_actual_kV / Vbase_kV;

Ip_line_actual_kA = Ip_abs_plot * Ibase_kA;
Ip_line_pu_from_actual = Ip_line_actual_kA / Ibase_kA;

Ipeq_line_actual_kA = Ipeq_abs_plot * Ibase_kA;
Ipeq_line_pu_from_actual = Ipeq_line_actual_kA / Ibase_kA;

Ip_3ph_actual_kA = sqrt(3) * Ip_line_actual_kA;
Ip_3ph_pu_from_actual = Ip_3ph_actual_kA / Ibase_kA;

Ipeq_3ph_actual_kA = sqrt(3) * Ipeq_line_actual_kA;
Ipeq_3ph_pu_from_actual = Ipeq_3ph_actual_kA / Ibase_kA;

I_PVsum_detail_line_pu = abs(I_PVsum_detail_plot);
I_PVsum_detail_3ph_pu = sqrt(3) * I_PVsum_detail_line_pu;

I_PVeq_line_pu = abs(I_PVeq_plot);
I_PVeq_3ph_pu = sqrt(3) * I_PVeq_line_pu;

Ip_detail_complex_3ph = sqrt(3) * Ip_plot;
Ip_equiv_complex_3ph  = sqrt(3) * Ipeq_plot;

I_PVsum_detail_complex_3ph = sqrt(3) * I_PVsum_detail_plot;
I_PVeq_complex_3ph = sqrt(3) * I_PVeq_plot;

Ip_line_pu_theory = pv.Id0_single * Ssum / Sbase_MVA;
Ip_3ph_pu_theory  = sqrt(3) * Ip_line_pu_theory;

[~, idx1] = min(abs(Vp_plot - 1.0));

fprintf('\n================ 稳态电流校验 ================\n');
fprintf('理论线电流标幺值：Iline_pu = 0.5*Ssum/Sbase = %.6f\n', Ip_line_pu_theory);
fprintf('理论三相合成标幺值：I3ph_pu = sqrt(3)*Iline_pu = %.6f\n', Ip_3ph_pu_theory);
fprintf('详细模型 V^p≈1 时线电流标幺值 = %.6f\n', Ip_line_pu_from_actual(idx1));
fprintf('详细模型 V^p≈1 时三相合成标幺值 = %.6f\n', Ip_3ph_pu_from_actual(idx1));
fprintf('等值模型 V^p≈1 时线电流标幺值 = %.6f\n', Ipeq_line_pu_from_actual(idx1));
fprintf('等值模型 V^p≈1 时三相合成标幺值 = %.6f\n', Ipeq_3ph_pu_from_actual(idx1));
fprintf('详细模型光伏电流和 V^p≈1 时三相合成标幺值 = %.6f\n', I_PVsum_detail_3ph_pu(idx1));
fprintf('等值光伏电流 V^p≈1 时三相合成标幺值 = %.6f\n', I_PVeq_3ph_pu(idx1));
fprintf('V^p≈1 时脱网光伏数量 = %d\n', tripCount_plot(idx1));
fprintf('V^p≈1 时等值光伏脱网状态 tripEq = %d\n', tripEq_plot(idx1));
fprintf('等值节点方程残差 abs = %.4e\n', abs(eq_node_residual_plot(idx1)));

%% ============================================================
%  14. Vp = 1 时详细模型各光伏节点电压及等值模型光伏节点电压
% ============================================================

[~, idx_vp1] = min(abs(Vp_plot - 1.0));

Vp1 = Vp_plot(idx_vp1);

V1_detail_vp1 = V1_plot(idx_vp1);
V1_detail_abs_vp1 = abs(V1_detail_vp1);
V1_detail_ang_vp1 = angle(V1_detail_vp1) * 180/pi;

VI_detail_vp1 = VI_plot(:, idx_vp1);
VI_detail_abs_vp1 = abs(VI_detail_vp1);
VI_detail_ang_vp1 = angle(VI_detail_vp1) * 180/pi;

VIeq_vp1 = VIeq_plot(idx_vp1);
VIeq_abs_vp1 = abs(VIeq_vp1);
VIeq_ang_vp1 = angle(VIeq_vp1) * 180/pi;

node_id = (2:(nTotal-1)).';
trip_vp1 = tripMask_plot(:, idx_vp1);

T_detail = table( ...
    node_id, ...
    real(VI_detail_vp1), ...
    imag(VI_detail_vp1), ...
    VI_detail_abs_vp1, ...
    VI_detail_ang_vp1, ...
    trip_vp1, ...
    'VariableNames', {'Node', 'Real_VI', 'Imag_VI', 'Abs_VI', 'Angle_deg', 'Trip'} ...
);

T_eq = table( ...
    real(VIeq_vp1), ...
    imag(VIeq_vp1), ...
    VIeq_abs_vp1, ...
    VIeq_ang_vp1, ...
    'VariableNames', {'Real_VIeq', 'Imag_VIeq', 'Abs_VIeq', 'Angle_deg'} ...
);

fprintf('\n================ V^p = 1 时的光伏节点电压 ================\n');
fprintf('实际取到的 V^p = %.6f p.u.\n\n', Vp1);

fprintf('详细模型无源节点1电压：%.6f + j%.6f, |V1| = %.6f, angle = %.4f deg\n\n', ...
    real(V1_detail_vp1), imag(V1_detail_vp1), ...
    V1_detail_abs_vp1, V1_detail_ang_vp1);

disp('详细模型各光伏节点电压：');
disp(T_detail);

disp('等值模型光伏节点电压：');
disp(T_eq);

%% ============================================================
%  15. 画图
% ============================================================

%% 15.1 并网点电流详细模型随并网点电压变化

emtTextFontSize =18;      % EMT 标注字号，觉得还大可以改成 3.5
axisFontSize    = 16;     % 坐标轴刻度字号
labelFontSize   = 18;     % 坐标轴标题字号
legendFontSize  = 20;
figure;
plot(Vp_pu_from_actual, Ip_3ph_pu_from_actual, 'LineWidth', 1.8);
hold on;

EMT_points = [
    1.00, 0.1394488;
    0.80, 0.1384594;
    0.60, 0.137724;
    0.50, 0.1372324;
    0.40, 0.1370769;
    0.3,0.0085752;
    0.20, 0.00571
];
text_offset = [
    0.015, -0.008;
    0.015,  0.016;
    0.015,  0.006;
    0.015, -0.016;
    -0.06,  0.006;
    0.015,  0.008;
    0.015,  -0.025;
];
% text_offset = [
%     0.015, -0.008;
%     0.015,  0.006;
%     0.015,  0.006;
%     0.015, -0.004;
%    -0.015, 0.006;
%     0.015,  0.008;
%     0.015,  -0.025;
% ];


for kk = 1:size(EMT_points,1)

    x_emt = EMT_points(kk,1);
    y_emt = EMT_points(kk,2);
    dx = text_offset(kk,1);
    dy = text_offset(kk,2);
    plot(x_emt, y_emt, 'ko', ...
        'MarkerSize', 5, ...
        'MarkerFaceColor', 'k', ...
        'LineWidth', 1.2);

    if x_emt == 1.0
        text(x_emt - 0.15, y_emt - 0.02, ...
            sprintf('EMT (%.2f, %.4f)', x_emt, y_emt), ...
            'FontName', 'Times New Roman', ...
            'FontSize', emtTextFontSize, ...
            'Color', 'k', ...
            'VerticalAlignment', 'top', ...
            'Tag', 'EMTText');
    else
        text(x_emt + dx, y_emt + dy, ...
            sprintf('EMT (%.2f, %.4f)', x_emt, y_emt), ...
            'FontName', 'Times New Roman', ...
            'FontSize', emtTextFontSize, ...
            'Color', 'k', ...
            'VerticalAlignment', 'bottom', ...
            'Tag', 'EMTText');
    end

end
grid on;

xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylabel('$|I_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylim([-0.05, 0.25]);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', axisFontSize, ...
    'LineWidth', 1.2);

set(gcf, ...
    'Color', 'w', ...
    'Name', '并网点电流详细模型随并网点电压变化', ...
    'NumberTitle', 'off');


%% 15.2 并网点电流等值模型随并网点电压变化

figure;
plot(Vp_pu_from_actual, Ipeq_3ph_pu_from_actual, 'LineWidth', 1.8);
hold on;

EMT_points_eq = [
    1.00, 0.1394429;
    0.80, 0.138475;
    0.60, 0.1376324;
    0.50, 0.1373987;
    0.40, 0.1370176;
    0.3,0.00846;
    0.20, 0.00569
];

text_offset_eq = [
    0.015, -0.008;
    0.015,  0.016;
    0.015,  0.006;
    0.015, -0.016;
    -0.06,  0.006;
    0.015,  0.008;
    0.015,  -0.025;
];
% text_offset_eq = [
%     0.015, -0.008;
%     0.015,  0.006;
%     0.015,  0.006;
%     0.015, -0.004;
%    -0.015, 0.006;
%     0.015,  0.008;
%     0.015,  -0.025;
% ];

for kk = 1:size(EMT_points_eq,1)

    x_emt = EMT_points_eq(kk,1);
    y_emt = EMT_points_eq(kk,2);

    dx = text_offset_eq(kk,1);
    dy = text_offset_eq(kk,2);

    plot(x_emt, y_emt, 'ko', ...
        'MarkerSize', 5, ...
        'MarkerFaceColor', 'k', ...
        'LineWidth', 1.2);

    if x_emt == 1.0
        text(x_emt - 0.15, y_emt - 0.02, ...
            sprintf('EMTeq (%.2f, %.4f)', x_emt, y_emt), ...
            'FontName', 'Times New Roman', ...
            'FontSize', emtTextFontSize, ...
            'Color', 'k', ...
            'VerticalAlignment', 'top', ...
            'Tag', 'EMTText');
    else
        text(x_emt + dx, y_emt + dy, ...
            sprintf('EMTeq (%.2f, %.4f)', x_emt, y_emt), ...
            'FontName', 'Times New Roman', ...
            'FontSize', emtTextFontSize, ...
            'Color', 'k', ...
            'VerticalAlignment', 'bottom', ...
            'Tag', 'EMTText');
    end

end

grid on;

xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylabel('$|I_p^{\rm eq}|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylim([-0.05, 0.25]);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', axisFontSize, ...
    'LineWidth', 1.2);

set(gcf, ...
    'Color', 'w', ...
    'Name', '并网点电流等值模型随并网点电压变化', ...
    'NumberTitle', 'off');

% 
% % ============================================================
%  如果后面有统一字体代码，用这一版，避免 EMT 标注被重新放大
% ============================================================

fontName = 'Times New Roman';

figHandles = findall(0, 'Type', 'figure');

for iFig = 1:length(figHandles)

    fig = figHandles(iFig);
    set(fig, 'Color', 'w');

    axList = findall(fig, 'Type', 'axes');

    for iAx = 1:length(axList)

        ax = axList(iAx);

        set(ax, ...
            'FontName', fontName, ...
            'FontSize', axisFontSize, ...
            'LineWidth', 1.2);

        ax.XLabel.FontName = fontName;
        ax.XLabel.FontSize = labelFontSize;

        ax.YLabel.FontName = fontName;
        ax.YLabel.FontSize = labelFontSize;

        ax.Title.FontName = fontName;
        ax.Title.FontSize = labelFontSize;

    end

    lgdList = findall(fig, 'Type', 'legend');

    for iLgd = 1:length(lgdList)
        set(lgdList(iLgd), ...
            'FontName', fontName, ...
            'FontSize', 14);
    end

    textList = findall(fig, 'Type', 'text');

    for iTxt = 1:length(textList)

        txt = textList(iTxt);

        if strcmp(get(txt, 'Tag'), 'EMTText')
            set(txt, ...
                'FontName', fontName, ...
                'FontSize', emtTextFontSize);
        else
            set(txt, ...
                'FontName', fontName, ...
                'FontSize', labelFontSize);
        end

    end

end
% 15.3 并网点电流详细模型与等值模型随并网点电压变化

figure;

h_detail = plot(Vp_pu_from_actual, Ip_3ph_pu_from_actual, ...
    'LineWidth', 1.8, ...
    'DisplayName', 'Original Cluster Model');
hold on;

h_equiv = plot(Vp_pu_from_actual, Ipeq_3ph_pu_from_actual, ...
    '--', ...
    'LineWidth', 1.8, ...
    'DisplayName', 'Aggregated Equivalent Model');

EMT_points_compare =   [
    1.00, 0.1413024;
    0.80, 0.1577401;
    0.60, 0.18586;
    0.50, 0.20876;
    0.40, 0.2155;
    0.20,0.00567;
];
% EMT：空心圆圈，不显示坐标数字
h_emt = plot(EMT_points_compare(:,1), EMT_points_compare(:,2), ...
    'ko', ...
    'LineStyle', 'none', ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 1.2, ...
    'DisplayName', 'EMT');

EMTeq_points_compare =  [
    1.00, 0.1413024;
    0.80, 0.15749;
    0.60, 0.18586;
    0.50, 0.2081466;
    0.40, 0.2155;
    0.20,0.005677;
];

% EMTeq：空心三角形，不显示坐标数字
h_emteq = plot(EMTeq_points_compare(:,1), EMTeq_points_compare(:,2), ...
    'k^', ...
    'LineStyle', 'none', ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 1.2, ...
    'DisplayName', 'EMTeq');

grid on;
xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylabel('$|I_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

legend([h_detail, h_equiv, h_emt, h_emteq], ...
    {'Original', 'Aggregated', 'EMT', 'EMTeq'}, ...
    'Location', 'northeast');

% title('并网点电流详细模型与等值模型随并网点电压变化');
ylim([-0.05, 0.27]);
% 在坐标区内部右下角添加字母 A
text(0.95, 0.05, 'B', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 16, ...
    'FontWeight', 'bold', ...
    'Color', 'k');
set(gcf, 'Name', '并网点电流详细模型与等值模型随并网点电压变化', 'NumberTitle', 'off');

% 15.6 并网点电流实部、虚部详细模型与等值模型随并网点电压变化
figure;
plot(Vp_pu_from_actual, real(Ip_detail_complex_3ph), 'LineWidth', 1.6);
hold on;
plot(Vp_pu_from_actual, real(Ip_equiv_complex_3ph), '--', 'LineWidth', 1.6);
plot(Vp_pu_from_actual, imag(Ip_detail_complex_3ph), 'LineWidth', 1.6);
plot(Vp_pu_from_actual, imag(Ip_equiv_complex_3ph), '--', 'LineWidth', 1.6);

grid on;
xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylabel('$i_d,i_q({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);
% 
% 图例在图内右上角，排列为两行两列
lgd = legend( ...
    '{\fontsize{13}\it i_d}{\fontsize{12}\rm Original}', ...
    '{\fontsize{13}\it i_{d,\rm eq}}{\fontsize{12}\rm Aggregated}', ...
    '{\fontsize{13}\it i_q}{\fontsize{12}\rm Original}', ...
    '{\fontsize{13}\it i_{q,\rm eq}}{\fontsize{12}\rm Aggregated}', ...
    'Interpreter', 'tex', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14, ...
    'Location', 'northeast', ...
    'Orientation', 'horizontal', ...
    'NumColumns', 2 ...
);

lgd.Box = 'on';
% title('并网点电流实部、虚部详细模型与等值模型随并网点电压变化');
ylim([-0.1, 0.32]);
% 在坐标区内部右下角添加字母 B
text(0.95, 0.05, 'B', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 16, ...
    'FontWeight', 'bold', ...
    'Color', 'k');
set(gcf, 'Name', '并网点电流实部、虚部详细模型与等值模型随并网点电压变化', 'NumberTitle', 'off');

%% 15.4 并网点电流实部、虚部详细模型

largeLegendFontSize = 16;   % 这两个图右上角图例字号

figure;
plot(Vp_pu_from_actual, real(Ip_detail_complex_3ph), 'LineWidth', 1.6);
hold on;
plot(Vp_pu_from_actual, imag(Ip_detail_complex_3ph), '--', 'LineWidth', 1.6);
grid on;

xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylabel('$|I_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

lgd = legend('$i_d$', '$i_q$', ...
    'Interpreter', 'latex', ...
    'FontSize', largeLegendFontSize, ...
    'Location', 'northeast');

set(lgd, ...
    'FontName', 'Times New Roman', ...
    'FontSize', largeLegendFontSize, ...
    'Tag', 'LargeLegend');

ylim([-0.05, 0.25]);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', axisFontSize, ...
    'LineWidth', 1.2);

set(gcf, ...
    'Color', 'w', ...
    'Name', '并网点电流实部、虚部详细模型', ...
    'NumberTitle', 'off');


%% 15.5 并网点电流实部、虚部等值模型

figure;
plot(Vp_pu_from_actual, real(Ip_equiv_complex_3ph), 'LineWidth', 1.6);
hold on;
plot(Vp_pu_from_actual, imag(Ip_equiv_complex_3ph), '--', 'LineWidth', 1.6);
grid on;

xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylabel('$|I_p^{\rm eq}|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

lgd = legend('$i_{d,\rm eq}$', '$i_{q,\rm eq}$', ...
    'Interpreter', 'latex', ...
    'FontSize', largeLegendFontSize, ...
    'Location', 'northeast');

set(lgd, ...
    'FontName', 'Times New Roman', ...
    'FontSize', largeLegendFontSize, ...
    'Tag', 'LargeLegend');

ylim([-0.05, 0.25]);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', axisFontSize, ...
    'LineWidth', 1.2);

set(gcf, ...
    'Color', 'w', ...
    'Name', '并网点电流实部、虚部等值模型', ...
    'NumberTitle', 'off');



%% 15.7 并网点电流详细模型与等值模型误差绝对值

Ip_abs_error_3ph_pu = abs(Ip_3ph_pu_from_actual - Ipeq_3ph_pu_from_actual);

figure;
plot(Vp_pu_from_actual, Ip_abs_error_3ph_pu, 'LineWidth', 1.8);
grid on;
xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);
ylabel('$|I_p\!-\!I_p^{\rm eq}|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);
% title('并网点电流误差绝对值随并网点电压变化');
ylim([-0.05, 0.2]);
set(gcf, 'Name', '并网点电流详细模型与等值模型误差绝对值', 'NumberTitle', 'off');
%% 15.8 等值光伏电流与详细模型光伏电流和对比

figure;
plot(Vp_pu_from_actual, I_PVsum_detail_3ph_pu, 'LineWidth', 1.8);
hold on;
plot(Vp_pu_from_actual, I_PVeq_3ph_pu, '--', 'LineWidth', 1.8);
grid on;
xlabel('|V^p| / p.u.');
ylabel('|I_{PV}| / p.u.');
legend('详细模型光伏电流和', '等值光伏电流', 'Location', 'northeast');
title('详细模型光伏电流和与等值光伏电流对比');
ylim([-0.05, 0.25]);
%% 15.9 等值光伏电流实部、虚部

figure;
plot(Vp_pu_from_actual, real(I_PVeq_complex_3ph), 'LineWidth', 1.6);
hold on;
plot(Vp_pu_from_actual, imag(I_PVeq_complex_3ph), '--', 'LineWidth', 1.6);
grid on;
xlabel('|V^p| / p.u.');
ylabel('I_{PV,eq} / p.u.');
legend('Re(I_{PV,eq})', 'Im(I_{PV,eq})', 'Location', 'northeast');
title('等值光伏电流实部、虚部随并网点电压变化');
ylim([-0.05, 0.35]);
%% 15.10 等值节点方程残差

figure;
plot(Vp_pu_from_actual, abs(eq_node_residual_plot), 'LineWidth', 1.8);
grid on;
xlabel('|V^p| / p.u.');
ylabel('|Residual|');
title('等值节点方程残差');

%% 15.11 脱网光伏数量随并网点电压变化

figure;
stairs(Vp_pu_from_actual, tripCount_plot, 'LineWidth', 1.8);
grid on;
xlabel('$|V_p|({\rm p.u.}$)', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);
ylabel('Number of tripped IBR units(n)');
% title('详细模型脱网光伏数量随并网点电压变化');
set(gcf, 'Name', '脱网光伏数量随并网点电压变化', 'NumberTitle', 'off');
%% 15.12 各光伏节点端电压随并网点电压变化

figure;

% VI_plot 的维度是：nPV × 扫描点数
% 每一行对应一个光伏节点端电压
voltage_abs_pv = abs(VI_plot);

% 转置成：扫描点数 × nPV，便于一次性画出所有光伏节点曲线
voltage_abs_pv_plot = transpose(voltage_abs_pv);

plot(Vp_pu_from_actual, voltage_abs_pv_plot, ...
    'LineWidth', 1.5);

grid on;
hold on;

xlabel('$\vert V_p\vert({\rm p.u.})$', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

ylabel('$\vert V_I\vert({\rm p.u.})$', ...
    'Interpreter', 'latex', ...
    'FontSize', labelFontSize);

% 图例：bus2, bus3, ..., bus(nPV+1)
label_cell = cell(nPV, 1);

for kk = 1:nPV
    label_cell{kk} = sprintf('bus%d', kk+1);
end

% 图例横向放在图内上方
lgd = legend(label_cell, ...
    'Location', 'northeast', ...
    'Orientation', 'horizontal', ...
    'NumColumns', 3);
set(lgd, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 10, ...
    'Box', 'on');

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', axisFontSize, ...
    'LineWidth', 1.2);

set(gcf, ...
    'Color', 'w', ...
    'Name', '各光伏节点端电压随并网点电压变化', ...
    'NumberTitle', 'off');
% %% 15.13 Vp = 1 时详细模型与等值模型光伏节点电压相角对比
% 
% figure;
% 
% voltage_ang_all = [VI_detail_ang_vp1; VIeq_ang_vp1];
% 
% x = 1:length(voltage_ang_all);
% bar(x, voltage_ang_all, 'LineWidth', 1.2);
% grid on;
% 
% xticks(x);
% xticklabels(label_cell);
% ylabel('\angle V (deg)');
% xlabel('Bus(n)');
% % title(sprintf('V^p = %.4f p.u. 时详细模型与等值模型光伏节点电压相角', Vp1));
% 
% for kk = 1:length(voltage_ang_all)
%     text(x(kk), voltage_ang_all(kk), ...
%         sprintf('%.4f°', voltage_ang_all(kk)), ...
%         'HorizontalAlignment', 'center', ...
%         'VerticalAlignment', 'bottom', ...
%         'FontSize', 10);
% end
% set(gcf, 'Name', 'Vp = 1 时详细模型与等值模型光伏节点电压相角对比', 'NumberTitle', 'off');
% %% ============================================================
% %  统一设置所有图片字体和字号
% %  注意：EMT 标注单独保持小字号
% % ============================================================
% % 
% % 字体设置
% fontName = 'Times New Roman';
% 
% % 字号设置
% axisFontSize    = 16;   % 坐标轴刻度数字字号
% labelFontSize   = 18;   % x/y 坐标轴标题字号
% titleFontSize   = 10;   % 图标题字号
% legendFontSize  = 12;   % 图例字号
% emtTextFontSize = 12;    % EMT 标注字号，觉得还大可以改成 3.5
% 
% % 获取所有 figure
% figHandles = findall(0, 'Type', 'figure');
% 
% for iFig = 1:length(figHandles)
% 
%     fig = figHandles(iFig);
% 
%     % 设置图背景为白色
%     set(fig, 'Color', 'w');
% 
%     % 找到当前 figure 中所有坐标轴
%     axList = findall(fig, 'Type', 'axes');
% 
%     for iAx = 1:length(axList)
% 
%         ax = axList(iAx);
% 
%         % 坐标轴刻度数字字体和字号
%         set(ax, ...
%             'FontName', fontName, ...
%             'FontSize', axisFontSize, ...
%             'LineWidth', 1.2);
% 
%         % x 轴标签
%         ax.XLabel.FontName = fontName;
%         ax.XLabel.FontSize = labelFontSize;
% 
%         % y 轴标签
%         ax.YLabel.FontName = fontName;
%         ax.YLabel.FontSize = labelFontSize;
% 
%         % 标题
%         ax.Title.FontName = fontName;
%         ax.Title.FontSize = titleFontSize;
% 
%     end
% 
%     % 修改图例字体
% % 注意：Tag = LargeLegend 的图例保持大字号，不受统一 legendFontSize 影响
% lgdList = findall(fig, 'Type', 'legend');
% 
% for iLgd = 1:length(lgdList)
% 
%     lgd = lgdList(iLgd);
%     lgdTag = get(lgd, 'Tag');
% 
%     if strcmp(lgdTag, 'LargeLegend')
% 
%         set(lgd, ...
%             'FontName', fontName, ...
%             'FontSize', largeLegendFontSize);
% 
%     else
% 
%         set(lgd, ...
%             'FontName', fontName, ...
%             'FontSize', legendFontSize);
% 
%     end
% 
% end
% 
%     % 只单独修改 EMT 标注，不再把所有 text 都改成 18 号
%     textList = findall(fig, 'Type', 'text');
% 
%     for iTxt = 1:length(textList)
% 
%         txt = textList(iTxt);
%         txtStr = get(txt, 'String');
%         txtTag = get(txt, 'Tag');
% 
%         % 情况1：前面 text() 里设置了 'Tag','EMTText'
%         % 情况2：没有设置 Tag，但文字里包含 EMT
%         if strcmp(txtTag, 'EMTText') || contains(string(txtStr), 'EMT')
% 
%             set(txt, ...
%                 'FontName', fontName, ...
%                 'FontSize', emtTextFontSize);
% 
%         end
% 
%     end
% 
% end
% %% ============================================================
% %  保存所有图片为 PNG：按 figure 的 Name 命名
% % ============================================================
% 
% % 图片保存文件夹：桌面\项目excel\论文图片\同输入
% figSaveDir = fullfile(getenv('USERPROFILE'), ...
%     'Desktop', '项目excel', '论文图片', '同输入','含shunt','不同质，其余相同');
% 
% % 如果文件夹不存在，则自动创建
% if ~exist(figSaveDir, 'dir')
%     mkdir(figSaveDir);
% end
% 
% % 获取当前所有 figure
% figHandles = findall(0, 'Type', 'figure');
% 
% % 按 figure 编号排序
% [~, idxFig] = sort([figHandles.Number]);
% figHandles = figHandles(idxFig);
% 
% for iFig = 1:length(figHandles)
% 
%     fig = figHandles(iFig);
% 
%     % 设置白色背景
%     set(fig, 'Color', 'w');
% 
%     % 读取 figure 的 Name
%     figName = get(fig, 'Name');
% 
%     % 如果没有设置 Name，就用默认编号
%     if isempty(figName)
%         figName = sprintf('Figure_%02d', iFig);
%     end
% 
%     % 把文件名中的非法字符替换掉
%     figName = regexprep(figName, '[\\/:*?"<>|]', '_');
% 
%     % 避免文件名太长
%     if strlength(figName) > 120
%         figName = extractBefore(figName, 121);
%     end
% 
%     % 完整保存路径
%     filePath = fullfile(figSaveDir, [char(figName), '.png']);
% 
%     % 保存为 PNG，300 dpi
%     exportgraphics(fig, filePath, 'Resolution', 300);
% 
% end
% 
% fprintf('所有图片已按图名保存到文件夹：%s\n', figSaveDir);

%% ============================================================
%  16. 保存结果到工作区
% ============================================================

result.Sbase_MVA = Sbase_MVA;
result.Vbase_kV = Vbase_kV;
result.Vctrl_base_kV = Vctrl_base_kV;
result.Ilimit_base_ratio = Ilimit_base_ratio;
result.Ibase_kA = Ibase_kA;
result.Ibase_A = Ibase_A;

result.Y = Y;
result.Ypp = Ypp;
result.YpI = YpI;
result.YIp = YIp;
result.YII = YII;

result.s = s;
result.s_aug = s_aug;
result.Ssum = Ssum;
result.ctrlType = ctrlType;

result.Imax_single = pv.Imax_single;
result.Imax_single_vec = pv.Imax_single_vec;

result.tripLatchAcrossVp = tripLatchAcrossVp;
result.tripMask = tripMask_plot;
result.tripCount = tripCount_plot;
result.tripIter = tripIter_plot;

% 等值模型脱网状态
result.tripEq = tripEq_plot;

result.Seq = Seq;
result.SP = SP;
result.SI = SI;
result.Aeq = Aeq;
result.Beq = Beq;
result.pv_eq = pv_eq;

result.Yred = Yred;
result.A = Avec;
result.B = Bmat;
result.a = a;
result.c = c;
result.Yeq = Yeq;

result.Vp_abs_calc = Vp_abs_vec;
result.Vp_abs = Vp_plot;

result.V1 = V1_plot;
result.VI = VI_plot;
result.VIeq = VIeq_plot;

result.Ip = Ip_plot;
result.Ip_abs_line_pu = Ip_abs_plot;

result.Ipeq = Ipeq_plot;
result.Ipeq_abs_line_pu = Ipeq_abs_plot;

result.I_PVsum_detail = I_PVsum_detail_plot;
result.I_PVeq = I_PVeq_plot;
result.eq_node_residual = eq_node_residual_plot;

result.Vp_actual_kV = Vp_actual_kV;
result.Vp_pu_from_actual = Vp_pu_from_actual;

result.Ip_line_actual_kA = Ip_line_actual_kA;
result.Ipeq_line_actual_kA = Ipeq_line_actual_kA;

result.Ip_line_pu_from_actual = Ip_line_pu_from_actual;
result.Ipeq_line_pu_from_actual = Ipeq_line_pu_from_actual;

result.Ip_3ph_actual_kA = Ip_3ph_actual_kA;
result.Ipeq_3ph_actual_kA = Ipeq_3ph_actual_kA;

result.Ip_3ph_pu_from_actual = Ip_3ph_pu_from_actual;
result.Ipeq_3ph_pu_from_actual = Ipeq_3ph_pu_from_actual;

result.I_PVsum_detail_3ph_pu = I_PVsum_detail_3ph_pu;
result.I_PVeq_3ph_pu = I_PVeq_3ph_pu;

result.Ip_detail_complex_3ph = Ip_detail_complex_3ph;
result.Ip_equiv_complex_3ph = Ip_equiv_complex_3ph;
result.I_PVsum_detail_complex_3ph = I_PVsum_detail_complex_3ph;
result.I_PVeq_complex_3ph = I_PVeq_complex_3ph;

result.Ip_line_pu_theory = Ip_line_pu_theory;
result.Ip_3ph_pu_theory = Ip_3ph_pu_theory;

result.Ip_abs_error_3ph_pu = Ip_abs_error_3ph_pu;

result.idx_vp1 = idx_vp1;
result.Vp1 = Vp1;

result.V1_detail_vp1 = V1_detail_vp1;
result.V1_detail_abs_vp1 = V1_detail_abs_vp1;
result.V1_detail_ang_vp1 = V1_detail_ang_vp1;

result.VI_detail_vp1 = VI_detail_vp1;
result.VI_detail_abs_vp1 = VI_detail_abs_vp1;
result.VI_detail_ang_vp1 = VI_detail_ang_vp1;

result.VIeq_vp1 = VIeq_vp1;
result.VIeq_abs_vp1 = VIeq_abs_vp1;
result.VIeq_ang_vp1 = VIeq_ang_vp1;

result.T_detail_vp1 = T_detail;
result.T_eq_vp1 = T_eq;

assignin('base', 'Ip_Vp_trip_iter_node0_result', result);

disp('计算完成。结果已保存到工作区变量 Ip_Vp_trip_iter_node0_result。');

end

%% ========================================================================
%  构造包含节点0的系统导纳矩阵
% ========================================================================

function Y = build_Y_7bus(lineScale)

j = 1i;

% 物理节点：
%   节点0：并网点
%   节点1：无源中间节点
%   节点2~7：光伏节点
%
% MATLAB下标：
%   节点0 -> 1
%   节点1 -> 2
%   节点2 -> 3
%   ...
%   节点7 -> 8

Y = zeros(8,8);

% branch = [
%   from  to      R       X       B
% ];
%
% 注意：
% 这里第1、2列使用物理节点编号。
% 物理节点0在 MATLAB 中对应下标1，所以构造矩阵时要 +1。
% branch = [
%     0   1   0.0001   0.0003   0.000;
% 
%     1   2   0.002     0.0035      0.002;
%     1   3   0.001      0.00175     0.004;
%     1   4   0.002    0.0035    0.002;
%     1   5   0.001      0.00175     0.004;
%     1   6   0.002     0.0035    0.002;
%     1   7   0.002     0.0035     0.002;
% ];
branch = [
    0   1   0.0001   0.0003   0.000;

    1   2   1.2        1.8     0.002;
    1   3   0.8      0.81     0.004;
    1   4   0.61     0.9     0.002;
    1   5   0.75      0.9     0.004;
    1   6   0.42     0.66     0.002;
    1   7   0.9      1.1     0.002;
];

% branch = [
%          0     1   0.0001       0.0003        0.000;
%          1     2   0.020003948   0.047784128   0.01267331;
%          1     8   0.01705122    0.040730512   0.01080245;
%          2     3   0.00545986    0.010919732   0.00246726;
%          3     4   0.008586328   0.01164848    0.00211732;
%          4     5   0.014013452   0.012795688   0.00178855;
%          5     6   0.021978196   0.013881012   0.00156475;
%          6     7   0.0265598     0.016774688   0.00189094;
%          8     9   0.015861224   0.031722824   0.00716768;
%          9    10   0.009336844   0.01266666    0.00230240;
%         10    11   0.015238348   0.013914144   0.00194488;
%         11    12   0.023679288   0.014955396   0.00168586;
%         12    13   0.023679288   0.014955396   0.00168586;
% ];
for kk = 1:size(branch,1)

    m = branch(kk,1) + 1;
    n = branch(kk,2) + 1;

    r = branch(kk,3);
    xline = branch(kk,4);
    B = branch(kk,5);

    z = lineScale * (r + j*xline);
    y = 1/z;

    Y(m,m) = Y(m,m) + y + j*B/2;
    Y(n,n) = Y(n,n) + y + j*B/2;

    Y(m,n) = Y(m,n) - y;
    Y(n,m) = Y(n,m) - y;

end

disp('包含节点0的系统导纳矩阵 Y = ');
disp(Y);

end

%% ========================================================================
%  详细模型非线性方程残差：线路0-1写入Y后的原始分块形式
% ========================================================================

function F = residual_equation_trip_iter_with_node0_in_Y(x, Vp, YIp, YII, pv, tripMask)

nPV = length(pv.s);

% U = [V1; Vpv]
% V1 是无源节点1
% Vpv 是节点2~7光伏节点电压
U = x(1:nPV+1) + 1j*x(nPV+2:end);

Vpv = U(2:end);

I_PV = fIBR_model_trip_iter(Vpv, pv, tripMask);

% 节点1无源，所以第一个注入电流为0
Iinj = [0; I_PV];

res = YIp * Vp + YII * U - Iinj;

F = [real(res); imag(res)];

end

%% ========================================================================
%  等值模型：脱网迭代求解
% ========================================================================

function [VIeq, I_PVeq, tripEq, x_sol, exitflag_final] = ...
    solve_eq_with_trip_iteration(Vp, Vp_abs, Yeq_Ip, Yeq_II, pv_eq, x0_eq, opt)

% tripEq = false：等值光伏在线
% tripEq = true ：等值光伏脱网，I_PVeq = 0

tripEq = false;

maxTripIter = 5;
tripTol = 1e-10;

x_sol = x0_eq;
exitflag_final = 1;

for tripIter = 1:maxTripIter

    tripEq_old = tripEq;

    if tripEq

        % 已脱网：等值光伏电流强制为 0
        I_PVeq = 0;

        % 节点方程：
        % Yeq_Ip * Vp + Yeq_II * VIeq = 0
        %
        % 所以：
        % VIeq = -(Yeq_Ip * Vp) / Yeq_II
        VIeq = -(Yeq_Ip * Vp) / Yeq_II;

        x_sol = [real(VIeq); imag(VIeq)];
        exitflag_final = 1;

    else

        % 在线状态：
        % 这里不再把硬脱网门控 g 放进 fsolve
        fun_eq = @(x) residual_equation_eq_online(x, Vp, Yeq_Ip, Yeq_II, pv_eq);

        [x_sol, fval, exitflag] = fsolve(fun_eq, x_sol, opt);

        VIeq = x_sol(1) + 1j*x_sol(2);

        I_PVeq = equivalent_AB_current_no_trip_gate(VIeq, Vp, pv_eq);

        exitflag_final = exitflag;

        % 有时候 exitflag <= 0，但残差已经很小，可以认为可接受
        if exitflag <= 0 && norm(fval) < 1e-8
            exitflag_final = 1;
        end

        if exitflag_final <= 0
            warning('等值模型：Vp = %.4f，脱网迭代 %d 时 fsolve 可能未收敛。', ...
                Vp_abs, tripIter);
        end

        % 在线求解完成后，根据等值节点控制RMS标幺值判断是否脱网
        v_ctrl_eq = pv_voltage_control_pu(VIeq, pv_eq.Vbase_kV, pv_eq.Vctrl_base_kV);

        if v_ctrl_eq <= pv_eq.vtrip + tripTol
            tripEq = true;
        end

    end

    % 如果脱网状态不再变化，则停止
    if isequal(tripEq, tripEq_old)
        break;
    end

end

if tripIter >= maxTripIter
    warning('等值模型：Vp = %.4f 脱网迭代达到最大次数。', Vp_abs);
end

% 最终状态下再统一计算一次
if tripEq

    I_PVeq = 0;
    VIeq = -(Yeq_Ip * Vp) / Yeq_II;
    x_sol = [real(VIeq); imag(VIeq)];

else

    VIeq = x_sol(1) + 1j*x_sol(2);
    I_PVeq = equivalent_AB_current_no_trip_gate(VIeq, Vp, pv_eq);

end

end

%% ========================================================================
%  等值模型在线状态残差：不含脱网门控
% ========================================================================

function F = residual_equation_eq_online(x, Vp, Yeq_Ip, Yeq_II, pv_eq)

VIeq = x(1) + 1j*x(2);

% 在线状态下的等值光伏电流
% 不乘脱网门控 g
Ieq = equivalent_AB_current_no_trip_gate(VIeq, Vp, pv_eq);

res = Yeq_Ip * Vp + Yeq_II * VIeq - Ieq;

F = [real(res); imag(res)];

end

%% ========================================================================
%  详细光伏电流模型：原始版本
% ========================================================================

function I = fIBR_model(VI, pv)

s = pv.s(:);
typeVec = pv.ctrlType(:);

n = length(s);

I = zeros(n,1);

for kk = 1:n

    I(kk) = single_pv_current(VI(kk), s(kk), typeVec(kk), kk, pv);

end

end

%% ========================================================================
%  详细光伏电流模型：脱网迭代版本
% ========================================================================

function I = fIBR_model_trip_iter(VI, pv, tripMask)

s = pv.s(:);
typeVec = pv.ctrlType(:);

n = length(s);

I = zeros(n,1);

for kk = 1:n

    if tripMask(kk)

        % 已脱网光伏电流强制置 0
        I(kk) = 0;

    else

        % 在线光伏按原控制模型计算，但不再乘脱网门控
        I(kk) = single_pv_current_no_trip_gate(VI(kk), s(kk), typeVec(kk), kk, pv);

    end

end

end

%% ========================================================================
%  单台详细光伏电流函数：原始版本，保留
% ========================================================================

function I = single_pv_current(V, s_k, type, k, pv)

% 电流相角仍然跟随网络复电压相角
v_phase = abs(V);
v_phase_safe = max(v_phase, 1e-6);
eV = V / v_phase_safe;

% 光伏控制逻辑电压使用RMS标幺值：
%     v = V_RMS / 10 kV
v = pv_voltage_control_pu(V, pv.Vbase_kV, pv.Vctrl_base_kV);
v_safe = max(v, 1e-6);

cap = s_k / pv.Sbase_MVA;

Id0 = pv.Id0_single * cap;
Iq0 = pv.Iq0_single * cap;

if isfield(pv, 'Imax_single_vec') && ~isempty(pv.Imax_single_vec)

    if k > length(pv.Imax_single_vec)
        error('Imax_single_vec 的长度不足，无法读取第 %d 台光伏的限幅值。', k);
    end

    Imax_single_k = pv.Imax_single_vec(k);

else

    Imax_single_k = pv.Imax_single;

end

% 关键：
% Imax_single_k = 1 是按10kV控制基准；
% 换到10.5kV网络电流标幺基准下，需要乘 pv.Ilimit_base_ratio。
Imax = Imax_single_k * cap * pv.Ilimit_base_ratio;

p0 = pv.vpre * Id0;
q0 = pv.vpre * Iq0;

[~, vtrip, vblock] = get_threshold_by_type(type, pv);

if v >= pv.normalConstP.vmin && v <= pv.normalConstP.vmax

    u0 = [
        p0 / v_safe;
        q0 / v_safe
    ];

elseif v <= vblock

    u0 = [0; 0];

else

    switch type

        case 1
            u0 = [
                p0 / v_safe;
                q0 / v_safe
            ];

        case 2
            u0 = [
                Id0;
                Iq0
            ];

        otherwise
            error('未知控制类型 type = %d', type);

    end

end

u = project_current_limit(u0, Imax, pv.priority);

g = lvrt_gate_smooth(v, vtrip, pv.gateWidth);

id = u(1);
iq = u(2);

I_local = id + 1j*iq;

I = g * I_local * eV;

end

%% ========================================================================
%  单台详细光伏电流函数：不含脱网门控
% ========================================================================

function I = single_pv_current_no_trip_gate(V, s_k, type, k, pv)

% 电流相角仍然跟随网络复电压相角
v_phase = abs(V);
v_phase_safe = max(v_phase, 1e-6);
eV = V / v_phase_safe;

% 光伏控制逻辑电压使用RMS标幺值：
%     v = V_RMS / 10 kV
v = pv_voltage_control_pu(V, pv.Vbase_kV, pv.Vctrl_base_kV);
v_safe = max(v, 1e-6);

cap = s_k / pv.Sbase_MVA;

Id0 = pv.Id0_single * cap;
Iq0 = pv.Iq0_single * cap;

if isfield(pv, 'Imax_single_vec') && ~isempty(pv.Imax_single_vec)

    if k > length(pv.Imax_single_vec)
        error('Imax_single_vec 的长度不足，无法读取第 %d 台光伏的限幅值。', k);
    end

    Imax_single_k = pv.Imax_single_vec(k);

else

    Imax_single_k = pv.Imax_single;

end

% 关键：
% Imax_single_k = 1 是按10kV控制基准；
% 换到10.5kV网络电流标幺基准下，需要乘 pv.Ilimit_base_ratio。
Imax = Imax_single_k * cap * pv.Ilimit_base_ratio;

p0 = pv.vpre * Id0;
q0 = pv.vpre * Iq0;

[~, ~, vblock] = get_threshold_by_type(type, pv);

if v <= vblock

    % 封波：即使没脱网，只要低于封波阈值，电流指令也为 0
    u0 = [0; 0];

else

    if v >= pv.normalConstP.vmin && v <= pv.normalConstP.vmax

        u0 = [
            p0 / v_safe;
            q0 / v_safe
        ];

    else

        switch type

            case 1
                u0 = [
                    p0 / v_safe;
                    q0 / v_safe
                ];

            case 2
                u0 = [
                    Id0;
                    Iq0
                ];

            otherwise
                error('未知控制类型 type = %d', type);

        end

    end

end

u = project_current_limit(u0, Imax, pv.priority);

id = u(1);
iq = u(2);

I_local = id + 1j*iq;

I = I_local * eV;

end

%% ========================================================================
%  等值光伏 A/B 电流函数：原始版本，保留
% ========================================================================

function Ieq = equivalent_AB_current(Veq, Vp, pv_eq)

% 电流相角仍然跟随等值节点网络复电压相角
v_phase = abs(Veq);
v_phase_safe = max(v_phase, 1e-6);
eV = Veq / v_phase_safe;

% 等值光伏控制逻辑电压使用等值节点RMS标幺值：
%     v = V_RMS / 10 kV
v = pv_voltage_control_pu(Veq, pv_eq.Vbase_kV, pv_eq.Vctrl_base_kV);
v_safe = max(v, 1e-6);

% A/B区间切换使用并网点RMS标幺值
vp_abs = pv_voltage_control_pu(Vp, pv_eq.Vbase_kV, pv_eq.Vctrl_base_kV);

cap = pv_eq.Seq / pv_eq.Sbase_MVA;

Id0 = pv_eq.Id0_single * cap;
Iq0 = pv_eq.Iq0_single * cap;

% 关键：
% Imax = 1 是按10kV控制基准；
% 换到10.5kV网络电流标幺基准下，需要乘 pv_eq.Ilimit_base_ratio。
Imax = pv_eq.Imax_single * cap * pv_eq.Ilimit_base_ratio;

p0 = pv_eq.vpre * Id0;
q0 = pv_eq.vpre * Iq0;

if v <= pv_eq.vblock

    u_mix = [0; 0];

else

    u_constP_0 = [
        p0 / v_safe;
        q0 / v_safe
    ];

    u_constI_0 = [
        Id0;
        Iq0
    ];

    % 先分别限幅，再加权相加
    u_constP_lim = project_current_limit(u_constP_0, Imax, pv_eq.priority);
    u_constI_lim = project_current_limit(u_constI_0, Imax, pv_eq.priority);

    if vp_abs >= pv_eq.vp_normal_min && vp_abs <= pv_eq.vp_normal_max

        % 正常区：A 恒功率 + B 恒功率
        u_mix = pv_eq.A * u_constP_lim + pv_eq.B * u_constP_lim;

    elseif vp_abs >= pv_eq.vp_min && vp_abs < pv_eq.vp_normal_min

        % 低压区：A 恒功率 + B 恒电流
        u_mix = pv_eq.A * u_constP_lim + pv_eq.B * u_constI_lim;

    else

        u_mix = pv_eq.A * u_constP_lim + pv_eq.B * u_constI_lim;

    end

end

g = lvrt_gate_smooth(v, pv_eq.vtrip, pv_eq.gateWidth);

id = u_mix(1);
iq = u_mix(2);

I_local = id + 1j*iq;

Ieq = g * I_local * eV;

end

%% ========================================================================
%  等值光伏 A/B 电流函数：不含脱网门控
% ========================================================================

function Ieq = equivalent_AB_current_no_trip_gate(Veq, Vp, pv_eq)

% 电流相角仍然跟随等值节点网络复电压相角
v_phase = abs(Veq);
v_phase_safe = max(v_phase, 1e-6);
eV = Veq / v_phase_safe;

% 等值光伏控制逻辑电压使用等值节点RMS标幺值：
%     v = V_RMS / 10 kV
v = pv_voltage_control_pu(Veq, pv_eq.Vbase_kV, pv_eq.Vctrl_base_kV);
v_safe = max(v, 1e-6);

% A/B区间切换使用并网点RMS标幺值
vp_abs = pv_voltage_control_pu(Vp, pv_eq.Vbase_kV, pv_eq.Vctrl_base_kV);

cap = pv_eq.Seq / pv_eq.Sbase_MVA;

Id0 = pv_eq.Id0_single * cap;
Iq0 = pv_eq.Iq0_single * cap;

% 关键：
% Imax = 1 是按10kV控制基准；
% 换到10.5kV网络电流标幺基准下，需要乘 pv_eq.Ilimit_base_ratio。
Imax = pv_eq.Imax_single * cap * pv_eq.Ilimit_base_ratio;

p0 = pv_eq.vpre * Id0;
q0 = pv_eq.vpre * Iq0;

u_constP_0 = [
    p0 / v_safe;
    q0 / v_safe
];

u_constI_0 = [
    Id0;
    Iq0
];

% 先分别限幅
u_constP_lim = project_current_limit(u_constP_0, Imax, pv_eq.priority);
u_constI_lim = project_current_limit(u_constI_0, Imax, pv_eq.priority);

% 按并网点电压 Vp 选择 A/B 组合
if vp_abs >= pv_eq.vp_normal_min && vp_abs <= pv_eq.vp_normal_max

    % 0.9 <= |Vp| <= 1.2：
    % A*limit(恒功率) + B*limit(恒功率)
    u_mix = pv_eq.A * u_constP_lim + pv_eq.B * u_constP_lim;

elseif vp_abs >= pv_eq.vp_min && vp_abs < pv_eq.vp_normal_min

    % 0.2 <= |Vp| < 0.9：
    % A*limit(恒功率) + B*limit(恒电流)
    u_mix = pv_eq.A * u_constP_lim + pv_eq.B * u_constI_lim;

else

    u_mix = pv_eq.A * u_constP_lim + pv_eq.B * u_constI_lim;

end

id = u_mix(1);
iq = u_mix(2);

I_local = id + 1j*iq;

Ieq = I_local * eV;

end

%% ========================================================================
%  光伏控制逻辑电压：RMS 标幺值
% ========================================================================

function v_pu = pv_voltage_control_pu(V_complex_pu, Vbase_kV, Vctrl_base_kV)

% V_complex_pu 是网络方程中的复电压标幺值。
% 本代码的网络电压基准 Vbase_kV = 10.5 kV。
%
% EMT控制逻辑使用：
%     v_ctrl = 电压RMS / 10 kV
%
% 因此：
%     V_RMS(kV) = abs(V_complex_pu) * Vbase_kV
%     v_pu      = V_RMS(kV) / Vctrl_base_kV
%
% 注意：这里不乘 sqrt(3)。

V_rms_kV = abs(V_complex_pu) * Vbase_kV;

v_pu = V_rms_kV / Vctrl_base_kV;

end

%% ========================================================================
%  按详细控制类型读取阈值
% ========================================================================

function [vL, vtrip, vblock] = get_threshold_by_type(type, pv)

switch type

    case 1
        vL     = pv.constP.vL;
        vtrip  = pv.constP.vtrip;
        vblock = pv.constP.vblock;

    case 2
        vL     = pv.constI.vL;
        vtrip  = pv.constI.vtrip;
        vblock = pv.constI.vblock;

    otherwise
        error('未知控制模型类型 type = %d', type);

end

end

%% ========================================================================
%  电流限幅投影
% ========================================================================

function u = project_current_limit(u0, Imax, priority)

id0 = u0(1);
iq0 = u0(2);

switch priority

    case 'equal'

        mag = sqrt(id0^2 + iq0^2);

        if mag <= Imax
            u = u0;
        else
            u = u0 / mag * Imax;
        end

    case 'q_first'

        iq = max(min(iq0, Imax), -Imax);
        id_lim = sqrt(max(Imax^2 - iq^2, 0));
        id = max(min(id0, id_lim), -id_lim);
        u = [id; iq];

    case 'p_first'

        id = max(min(id0, Imax), -Imax);
        iq_lim = sqrt(max(Imax^2 - id^2, 0));
        iq = max(min(iq0, iq_lim), -iq_lim);
        u = [id; iq];

    otherwise

        error('priority 只能取 equal, q_first, p_first。');

end

end

%% ========================================================================
%  脱网门控函数
% ========================================================================

function g = lvrt_gate_smooth(v, vtrip, width)

if width <= 0

    if v > vtrip
        g = 1;
    else
        g = 0;
    end

    return;

end

v1 = vtrip - width;
v2 = vtrip + width;

if v <= v1

    g = 0;

elseif v >= v2

    g = 1;

else

    t = (v - v1) / (v2 - v1);

    g = t^2 * (3 - 2*t);

end

end

