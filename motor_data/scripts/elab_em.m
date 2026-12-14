clc
clear
close all

% Add Functions Folder
addpath functions

%% Load Data

% Motor Data
load('SM_1.mat')

%% EM Settings

% DC-link Voltage (V)
Vdc    = (420 / motorModel.data.Vdc) * motorModel.data.Vdc;
Vs_lim = 0.80 * Vdc / sqrt(3);     % Stator Voltage Limit (V)

% Peak Stator Current
Is_lim = motorModel.data.Imax;

% Speed Limit and Resolution (r/min)
nm_lim = motorModel.data.nmax;     % Speed Limit 
nm_stp = 100;

% Torque Limit and Resolution (Nm)
Tm_lim = 100 * ceil(motorModel.data.T0 / 100);
Tm_stp = 5;

% Temperature
Ts_0   = motorModel.data.tempCu;   % Reference Stator Temperature (°C)
Tm_0   = motorModel.data.tempPM;   % Reference PM Temperature (°C)
Ts_ref = motorModel.data.tempCu;   % Operative Stator Temperature (°C)
Tm_ref = motorModel.data.tempPM;   % Operative PM Temperature (°C)

%% Load Magnetic Model

Id = motorModel.FluxMap_dq.Id;
Iq = motorModel.FluxMap_dq.Iq;
Fd = motorModel.FluxMap_dq.Fd;
Fq = motorModel.FluxMap_dq.Fq;
pp = motorModel.data.p;

%% Build Symmetrical Maps

% Create Negative Maps
Id_neg = Id;
Iq_neg = flip(-Iq);
Fq_neg = flip(-Fq);
Fd_neg = flip(+Fd);

% Remove Last Row of Negative Maps
Id_neg(end,:) = [];
Iq_neg(end,:) = [];
Fq_neg(end,:) = [];
Fd_neg(end,:) = [];

% Merge q-axis Maps
Id = [Id_neg;Id];
Fd = [Fd_neg;Fd];
Iq = [Iq_neg;Iq];
Fq = [Fq_neg;Fq];

% Torque Map
Te = 1.5 * pp * (Fd .* Iq - Fq .* Id);

% dq Current Vectors
Id_vct = Id(1,:);
Iq_vct = Iq(:,1);

%% Reference Torque-Speed Point

% Set Torque Vector
Tm_min = - Tm_lim;
Tm_max = + Tm_lim;
Tm_vct = Tm_min : Tm_stp : Tm_max;

% Set Speed Vector
nm_min = 0;
nm_max = nm_lim;
nm_vct = nm_min : nm_stp : nm_max;

% Torque-Speed Map where evaluating the efficiency, currents, ...
[nm_map,Tm_map] = meshgrid(nm_vct,Tm_vct);

% Overall Number of Points to be evaluated
N_pnts = numel(nm_map);

%% Define Output Matrices

% dq Currents
Id_map  = zeros(size(nm_map));
Iq_map  = zeros(size(nm_map));
% dq Fluxes
Fd_map  = zeros(size(nm_map));
Fq_map  = zeros(size(nm_map));
% dq Voltages
Vd_map  = zeros(size(nm_map));
Vq_map  = zeros(size(nm_map));
% Losses
Plt_map = zeros(size(nm_map));
Plj_map = zeros(size(nm_map));
Pli_map = zeros(size(nm_map));
Plm_map = zeros(size(nm_map));
% Ghost Matrix
ghs_map = zeros(size(nm_map)); % flag 0 -> true, 1-> false, provides information if the point can be operated
% Efficiency Map
Eff_map = zeros(size(nm_map));

%% Efficiency Mapping

parfor i = 1 : N_pnts
    
    % Select Torque-Speed Point
    Tm_ref = Tm_map(i); %abs position [1 2 3; 4 5 6]
    nm_ref = nm_map(i);

    % Extract the equivalent dq currents that obtain that torque
    [T_iso,~,~,~,idx_iso] = iso_levels_computation(unique(Id),unique(Iq),Te,[Tm_ref Tm_ref]);

    % dq Equivalent Currents
    Id_iso = T_iso(1,idx_iso);
    Iq_iso = T_iso(2,idx_iso);

    % Remove Points with Positive d-axis Current
    range  = find(Id_iso <= 0);
    Id_iso = Id_iso(range);
    Iq_iso = Iq_iso(range);

    % Electric Frequency
    fe_ref = (pp * nm_ref) / 60;

    % PM Losses Maps ah fe = fe_ref
    P_pm_map = motorModel.IronPMLossMap_dq.Ppm * ((fe_ref / motorModel.IronPMLossMap_dq.f0) ^ motorModel.IronPMLossMap_dq.expPM);
    P_pm_iso = interp2(motorModel.IronPMLossMap_dq.Id, motorModel.IronPMLossMap_dq.Iq, P_pm_map,Id_iso,abs(Iq_iso),'linear');

    % Hysteresis Losses Maps ah fe = fe_ref
    P_hs_map = motorModel.IronPMLossMap_dq.Pfes_h * ((fe_ref / motorModel.IronPMLossMap_dq.f0) ^ motorModel.IronPMLossMap_dq.expH) + ...
               motorModel.IronPMLossMap_dq.Pfer_h * ((fe_ref / motorModel.IronPMLossMap_dq.f0) ^ motorModel.IronPMLossMap_dq.expH);
    P_hs_iso = interp2(motorModel.IronPMLossMap_dq.Id, motorModel.IronPMLossMap_dq.Iq, P_hs_map,Id_iso,abs(Iq_iso),'linear');

    % Eddy Currents Losses Maps ah fe = fe_ref
    P_ec_map = motorModel.IronPMLossMap_dq.Pfes_c * ((fe_ref / motorModel.IronPMLossMap_dq.f0) ^ motorModel.IronPMLossMap_dq.expC) + ...
               motorModel.IronPMLossMap_dq.Pfer_c * ((fe_ref / motorModel.IronPMLossMap_dq.f0) ^ motorModel.IronPMLossMap_dq.expC);
    P_ec_iso = interp2(motorModel.IronPMLossMap_dq.Id, motorModel.IronPMLossMap_dq.Iq, P_ec_map,Id_iso,abs(Iq_iso),'linear');

    % Iron Losses for the considered (Id_iso,Iq_iso,fe_ref)
    P_li_iso = P_ec_iso + P_hs_iso;

    % Electric Pulsation
    we_ref = 2 * pi * fe_ref;

    % Compute dq Fluxes
    Fd_iso = interp2(Id,Iq,Fd,Id_iso,Iq_iso,"linear");
    Fq_iso = interp2(Id,Iq,Fq,Id_iso,Iq_iso,"linear");

    % Compute Back-Emf
    Ed_iso = - we_ref * Fq_iso;
    Eq_iso = + we_ref * Fd_iso;
    Es_iso = hypot(Ed_iso,Eq_iso);
    
    % Compute Back-Emf Powers
    Pe_iso = ((3 / 2) * (Id_iso .* Ed_iso + Iq_iso .* Eq_iso)) + (P_pm_iso + P_li_iso);
    Qe_iso =  (3 / 2) * (Id_iso .* Eq_iso - Iq_iso .* Ed_iso);

    % Compute Stator Currents
    if fe_ref == 0
        Isd_iso = Id_iso;
        Isq_iso = Iq_iso;
    else
        Isd_iso = (2 / 3) * (1 ./ (Es_iso .* Es_iso)) .* (Ed_iso .* Pe_iso + Eq_iso .* Qe_iso);
        Isq_iso = (2 / 3) * (1 ./ (Es_iso .* Es_iso)) .* (Eq_iso .* Pe_iso - Ed_iso .* Qe_iso);
    end
    Is_iso = hypot(Isd_iso,Isq_iso);

    % Compute Stator Resistance
    k_skin = interp2(motorModel.acLossFactor.f,motorModel.acLossFactor.T,motorModel.acLossFactor.k,fe_ref,Ts_ref,"linear");
    k_temp = (234.5 + Ts_ref) / (234.5 + Ts_0);
    Rs     = motorModel.data.Rs * k_temp * k_skin;

    % Compute Joule Losses
    P_lj_iso = (3 / 2) * Rs * (Is_iso .* Is_iso);

    % Compute Overall Losses
    P_lt_iso = P_lj_iso + P_li_iso + P_pm_iso;

    % Compute Stator dq Voltages
    Vsd_iso = Rs * Isd_iso + Ed_iso;
    Vsq_iso = Rs * Isq_iso + Eq_iso;
    Vs_iso  = hypot(Vsd_iso,Vsq_iso);

    % Extract Points that comply with voltage and current limits
    range_valid   = find((Is_iso <= Is_lim) & (Vs_iso <= Vs_lim));
    range_unvalid = find((Is_iso >  Is_lim) | (Vs_iso >  Vs_lim));

    % Check if the considered (nm_ref,Tm_ref) can be operated
    if isempty(range_valid)
        % dq Currents
        Id_map(i)  = NaN;
        Iq_map(i)  = NaN;
        % dq Fluxes
        Fd_map(i)  = NaN;
        Fq_map(i)  = NaN;
        % dq Voltages
        Vd_map(i)  = NaN;
        Vq_map(i)  = NaN;
        % Losses
        Plt_map(i) = NaN;
        Plj_map(i) = NaN;
        Pli_map(i) = NaN;
        Plm_map(i) = NaN;
        % Ghost Matrix
        ghs_map(i) = 1; % flag 0 -> true, 1-> false, provides information if the point can be operated
    else
        
        % Remove Invalid Points from the Losses such to remove them for
        % computing the minimum
        P_lt_iso(range_unvalid) = NaN;

        % Minimum Losses Point
        [~,idx] = min(P_lt_iso);
        % dq Currents
        Id_map(i) = Id_iso(idx);
        Iq_map(i) = Iq_iso(idx);
        % dq Fluxes
        Fd_map(i) = Fd_iso(idx);
        Fq_map(i) = Fq_iso(idx);
        % dq Voltages
        Vd_map(i) = Vsd_iso(idx);
        Vq_map(i) = Vsq_iso(idx);
        % Losses
        Plt_map(i) = P_lt_iso(idx);
        Plj_map(i) = P_lj_iso(idx);
        Pli_map(i) = P_li_iso(idx);
        Plm_map(i) = P_pm_iso(idx);
        % Ghost Matrix
        ghs_map(i) = 0;


    end
    
    % Print Executed Point
    fprintf(['Speed = ' num2str(nm_ref) ' rpm, Torque = ' num2str(Tm_ref) ' Nm - done! \n'])


end

% Rule Out from Torque and Speed the Invaild Points
Tm_map(ghs_map > 0.5) = NaN;
nm_map(ghs_map > 0.5) = NaN;

% Compute Powers and Power Factor
Pm_map = Tm_map .* ((pi / 30) * nm_map);
Pe_map = (3 / 2) * (Id_map .* Vd_map + Iq_map .* Vq_map);
Qe_map = (3 / 2) * (Id_map .* Vq_map - Iq_map .* Vd_map);
pf_map = cos(atan2(Qe_map,Pe_map));

% Efficiency
Eff_map(Tm_map > 0)  = Pm_map(Tm_map > 0) ./ Pe_map(Tm_map > 0);
Eff_map(Tm_map < 0)  = Pe_map(Tm_map < 0) ./ Pm_map(Tm_map < 0);
Eff_map(Eff_map > 1) = 1;
Eff_map(Eff_map < 0) = 0;
Eff_map(Tm_map == 0) = 0;
Eff_map(nm_map == 0) = 0;

%% Save Results

% save(['EM_Vdc_' num2str(Vdc) 'V.mat'],'Tm_map','nm_map','Id_map','Iq_map','Vdc','Vs_lim','Is_lim');
% movefile(['EM_Vdc_' num2str(Vdc) 'V.mat'],"em_results/")

%% Plot Results

% Find Zero Torque Index
idx_0 = find(Tm_map(:,1) == 0);

% Speed range
xi = 0;
xf = nm_lim;
% Speed step
xs = round(2 * nm_lim / round(nm_lim / 2e3));
% Font
lwd = 3.5;          % Waveforms Linewidth
fnt = 18;           % Plot Font Size
lgd = 15;           % Legend Font Size
grid_ctr = 0.35;    % Grid Linewidth

% Countorf Levels
n_lvls = 24;

% (d,q) Stator Current (A)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Id_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Id_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${i}_{s-d}~(A)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Iq_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Iq_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${i}_{s-q}~(A)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

% (d,q) Stator Voltage (V)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Vd_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Vd_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${v}_{s-d}~(V)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Vq_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Vq_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${v}_{s-q}~(V)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

% (d,q) Stator Flux (V)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Fd_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Fd_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${\lambda}_{s-d}~(Vs)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Fq_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Fq_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${\lambda}_{s-q}~(Vs)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

% Mechanical Power (W)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Pm_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Pm_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${P}_{m}~(W)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

% Electrical Power (W)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Pe_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Pe_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${P}_{e}~(W)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

% Efficiency (adim)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Eff_map(idx_0:end,:),[0:0.1:0.9 0.91:0.01:0.98]);
contourf(nm_map,Tm_map,Eff_map,[0:0.1:0.9 0.91:0.01:0.98],'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${\eta}$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

% Power Factor (adim)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),pf_map(idx_0:end,:),[0:0.1:0.9 0.91:0.01:0.98]);
contourf(nm_map,Tm_map,abs(pf_map),0:0.05:1,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${pf}$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

% Losses (W)
figure()
subplot1 = subplot(1,1,1);
% contourf(nm_map(idx_0:end,:),Tm_map(idx_0:end,:),Pe_map(idx_0:end,:),n_lvls);
contourf(nm_map,Tm_map,Plt_map,n_lvls,'ShowText','on');
hold on
grid on
ax = gca;
ax.GridAlpha = grid_ctr;
title('Mapping ${P}_{l}~(W)$','Interpreter','latex');
xlabel('Speed (r/m)');
ylabel('Torque (Nm)');
view(2)
colorbar(subplot1);
colormap turbo
set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
