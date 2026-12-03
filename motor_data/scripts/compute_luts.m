clc
clear
close all

%% LOAD DATA

% load('syreDefaultMotor.mat')
load('SM_1.mat')

addpath functions/
addpath end_data/
load('max_torque.mat')

%% CURRENT LIMIT

% Maximum Stator Current
IsMax = motorModel.data.Imax;

%% LOAD FLUX MAPS

% Load Maps
Id = motorModel.FluxMap_dq.Id;
Iq = motorModel.FluxMap_dq.Iq;
Fd = motorModel.FluxMap_dq.Fd;
Fq = motorModel.FluxMap_dq.Fq;
pp = motorModel.data.p;

%% BUILD SYMMETRICAL MAPS

% Create Negative Map
Id_neg = Id;
Iq_neg = flip(-Iq);
Fq_neg = flip(-Fq);
Fd_neg = flip(+Fd);

% Remove Zero Point
Id_neg(end,:) = [];
Iq_neg(end,:) = [];
Fd_neg(end,:) = [];
Fq_neg(end,:) = [];

% Merge q-axis Maps
Id = cat(1,Id_neg,Id);
Fd = cat(1,Fd_neg,Fd);
Iq = cat(1,Iq_neg,Iq);
Fq = cat(1,Fq_neg,Fq);

%% HIGH RESOLUTION FLUX MAPS (2 QUADRANTS)

% New Resolution for Flux Maps
Np = 512;

% Create Regular Current Vectors
Id_ref = linspace(-1.05*IsMax,0.05*IsMax,Np);
Iq_ref = linspace(-0.05*IsMax,1.05*IsMax,Np); % A bit of negative Iq 

% Vectors for Gridded Interpolant
IdVect = Id(1,:);
IqVect = Iq(:,1);

% Compute Interpolant Functions
IntD = griddedInterpolant({IqVect,IdVect},Fd,'linear','none');
IntQ = griddedInterpolant({IqVect,IdVect},Fq,'linear','none');

% Direct Maps
[Id,Iq] = meshgrid(Id_ref,Iq_ref);
Fd      = IntD({Iq_ref,Id_ref});
Fq      = IntQ({Iq_ref,Id_ref});
Fs      = hypot(Fd,Fq);
Te      = 1.5 * pp * (Fd .* Iq - Fq .* Id);
Is      = hypot(Id,Iq);

%% DEFINE VECTORS

% Torque Resolution
nte = 21;

% P.U. Torque Vector
te_pu_vct = linspace(0,1,nte);

%% COMPUTE CONTROL LUTs

% Define LUT
Id_LUT = zeros(nte,length(MTPF.FS));
Iq_LUT = zeros(nte,length(MTPF.FS));
Fd_LUT = zeros(nte,length(MTPF.FS));
Fq_LUT = zeros(nte,length(MTPF.FS));

% Select Flux Limit
for idx = 1 : length(MTPF.FS)
    
    % Set Flux Limit
    Fs_lim = MTPF.FS(idx);

    % Set Maximum Torque
    Te_lim = MTPF.TE(idx);

    % Define Torque Levels
    T_levels = te_pu_vct * Te_lim;
    % Compute IsoTorque (Id,Iq) Profiles
    [T_iso_i,~,n_occ,ix_lvl,idx_vct] = iso_levels_computation(unique(Id),unique(Iq),Te,T_levels);
    % Compute IsoTorque (Fd,Fq) Profiles
    T_iso_f = zeros(size(T_iso_i));
    T_iso_f(:,ix_lvl) = T_iso_i(:,ix_lvl);
    T_iso_f(1,idx_vct) = interp2(Id,Iq,Fd,T_iso_i(1,idx_vct),T_iso_i(2,idx_vct));
    T_iso_f(2,idx_vct) = interp2(Id,Iq,Fq,T_iso_i(1,idx_vct),T_iso_i(2,idx_vct));

    % Compute LUT
    index = 1;

    for i = 1 : length(T_levels)

        % Load Occurrences of the considered Torque Level
        tmp_occ = n_occ(i);

        % Check Occurrences
        if tmp_occ == 0

        else
            % Occurrences of Torque Level
            for z = 1 : tmp_occ
                % Load IsoTorque Points
                tmp_1 = index + 1;
                tmp_2 = index + T_iso_i(2,index);

                if z == 1
                    tmp_id = T_iso_i(1,tmp_1:tmp_2);
                    tmp_iq = T_iso_i(2,tmp_1:tmp_2);
                    tmp_fd = T_iso_f(1,tmp_1:tmp_2);
                    tmp_fq = T_iso_f(2,tmp_1:tmp_2);
                else
                    tmp_id_oc = T_iso_i(1,tmp_1:tmp_2);
                    tmp_iq_oc = T_iso_i(2,tmp_1:tmp_2);
                    tmp_fd_oc = T_iso_f(1,tmp_1:tmp_2);
                    tmp_fq_oc = T_iso_f(2,tmp_1:tmp_2);

                    tmp_id = cat(2,tmp_id,tmp_id_oc);
                    tmp_iq = cat(2,tmp_iq,tmp_iq_oc);
                    tmp_fd = cat(2,tmp_fd,tmp_fd_oc);
                    tmp_fq = cat(2,tmp_fq,tmp_fq_oc);
                end
                index = index + T_iso_i(2,index) + 1;
            end

            % Current Amplitude
            tmp_is = hypot(tmp_id,tmp_iq);

            % Flux Amplitude
            tmp_fs = hypot(tmp_fd,tmp_fq);

            % Load Angle
            tmp_la = atan2(tmp_fq,tmp_fd);

            % Apply Flux and Current Limit
            range = find((tmp_is <= MTPF.IS_MAX) & (tmp_fs <= Fs_lim));
            tmp_id = tmp_id(range);
            tmp_iq = tmp_iq(range);
            tmp_fd = tmp_fd(range);
            tmp_fq = tmp_fq(range);
            tmp_is = tmp_is(range);

            % Select Minimum Current Point
            [~,min_idx] = min(tmp_is);

            % Fill the LUTs
            if ~isempty(range)
                Id_LUT(i,idx) = tmp_id(min_idx);
                Iq_LUT(i,idx) = tmp_iq(min_idx);
                Fd_LUT(i,idx) = tmp_fd(min_idx);
                Fq_LUT(i,idx) = tmp_fq(min_idx);
            else
                Id_LUT(i,idx) = NaN;
                Iq_LUT(i,idx) = NaN;
                Fd_LUT(i,idx) = NaN;
                Fq_LUT(i,idx) = NaN;
            end

        end
    end
end

% Torque LUT
Te_LUT = 1.5 * pp * (Fd .* Iq - Fq .* Id);

% Build Meshgrid of the Maps
[Fs_in_LUT,te_in_LUT] = meshgrid(MTPF.FS,te_pu_vct);
Te_Ref_LUT = te_in_LUT .* repmat(MTPF.TE',size(te_in_LUT,1),1);
% Te_Err = max(Te_Ref_LUT - Te)

% Save Results
CTRL_MAPS.FS_MAX     = MTPF.FS;
CTRL_MAPS.TE_MAX     = MTPF.TE;
CTRL_MAPS.IS_MAX     = MTPF.IS_MAX;
CTRL_MAPS.TE_PU_LUT  = te_in_LUT;
CTRL_MAPS.FS_MAX_LUT = Fs_in_LUT;
CTRL_MAPS.ID_LUT     = Id_LUT;
CTRL_MAPS.IQ_LUT     = Iq_LUT;
CTRL_MAPS.FD_LUT     = Fd_LUT;
CTRL_MAPS.FQ_LUT     = Fq_LUT;
save('ctrl_maps.mat','CTRL_MAPS')
movefile('ctrl_maps.mat','end_data/')

%% PLOT RESULTS

% % Plot Settings
% lwd = 3.5;          % Waveforms Linewidth
% fnt = 18;           % Plot Font Size
% lgd = 15;           % Legend Font Size
% grid_ctr = 0.35;    % Grid Linewidth
% 
% % Plot Results
% figure()
% sgtitle('Control Maps CVC - Not Normalized')
% subplot1 = subplot(1,2,1);
% surf(Fs_in_LUT,Te_Ref_LUT,Id_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (Nm)')
% zlabel('i_{d}^{*} (A)')
% legend('i_{d}^{*} (A)','Location','best')
% title('i_{d}^{*} = (\lambda_{s,lim},T_{e}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% subplot1 = subplot(1,2,2);
% surf(Fs_in_LUT,Te_Ref_LUT,Iq_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (Nm)')
% zlabel('i_{q}^{*} (A)')
% legend('i_{q}^{*} (A)','Location','best')
% title('i_{q}^{*} = (\lambda_{s,lim},T_{e}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% 
% figure()
% sgtitle('Control Maps FVC - Not Normalized')
% subplot1 = subplot(1,2,1);
% surf(Fs_in_LUT,Te_Ref_LUT,Fd_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (Nm)')
% zlabel('\lambda_{d}^{*} (Vs)')
% legend('\lambda_{d}^{*} (Vs)','Location','best')
% title('\lambda_{d}^{*} = (\lambda_{s,lim},T_{e}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% subplot1 = subplot(1,2,2);
% surf(Fs_in_LUT,Te_Ref_LUT,Fq_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (Nm)')
% zlabel('\lambda_{q}^{*} (Vs)')
% legend('\lambda_{q}^{*} (Vs)','Location','best')
% title('\lambda_{q}^{*} = (\lambda_{s,lim},T_{e}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% 
% figure()
% sgtitle('Control Maps CVC - Normalized')
% subplot1 = subplot(1,2,1);
% surf(Fs_in_LUT,te_in_LUT,Id_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (pu)')
% zlabel('i_{d}^{*} (A)')
% legend('i_{d}^{*} (A)','Location','best')
% title('i_{d}^{*} = (\lambda_{s,lim},T_{e,pu}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% subplot1 = subplot(1,2,2);
% surf(Fs_in_LUT,te_in_LUT,Iq_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (pu)')
% zlabel('i_{q}^{*} (A)')
% legend('i_{q}^{*} (A)','Location','best')
% title('i_{q}^{*} = (\lambda_{s,lim},T_{e,pu}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% 
% figure()
% sgtitle('Control Maps FVC - Normalized')
% subplot1 = subplot(1,2,1);
% surf(Fs_in_LUT,te_in_LUT,Fd_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (pu)')
% zlabel('\lambda_{d}^{*} (Vs)')
% legend('\lambda_{d}^{*} (Vs)','Location','best')
% title('\lambda_{d}^{*} = (\lambda_{s,lim},T_{e,pu}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% subplot1 = subplot(1,2,2);
% surf(Fs_in_LUT,te_in_LUT,Fq_LUT)
% hold on
% grid on
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e}^{*} (pu)')
% zlabel('\lambda_{q}^{*} (Vs)')
% legend('\lambda_{q}^{*} (Vs)','Location','best')
% title('\lambda_{q}^{*} = (\lambda_{s,lim},T_{e,pu}^{*})')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

%% PLOT CONTROL LIMITS

% figure()
% sgtitle('Torque Control - Operating Region')
% subplot1 = subplot(1,2,1);
% plot(Id_LUT(:),Iq_LUT(:),'*','MarkerSize',10,'MarkerEdgeColor',[0 0.8 0],'MarkerFaceColor',[0,0.8,0])
% hold on
% grid on
% plot(Id_LUT(:,end),Iq_LUT(:,end),'b','LineWidth',lwd)
% [~,idx] = min(Id_LUT(end,:));
% plot(Id_LUT(end,1:idx),Iq_LUT(end,1:idx),'r','LineWidth',lwd)
% plot(Id_LUT(end,idx:end),Iq_LUT(end,idx:end),'m','LineWidth',lwd)
% xlabel('i_{d}^{*} (A)')
% ylabel('i_{q}^{*} (A)')
% legend('i_{dq}^{*}','MTPA','MTPV','CL','Location','best')
% title('CVC')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');
% subplot1 = subplot(1,2,2);
% plot(Fd_LUT(:),Fq_LUT(:),'*','MarkerSize',10,'MarkerEdgeColor',[0 0.8 0],'MarkerFaceColor',[0,0.8,0])
% hold on
% grid on
% plot(Fd_LUT(:,end),Fq_LUT(:,end),'b','LineWidth',lwd)
% [~,idx] = min(Fd_LUT(end,:));
% plot(Fd_LUT(end,1:idx),Fq_LUT(end,1:idx),'r','LineWidth',lwd)
% plot(Fd_LUT(end,idx:end),Fq_LUT(end,idx:end),'m','LineWidth',lwd)
% xlabel('\lambda_{d}^{*} (Vs)')
% ylabel('\lambda_{q}^{*} (Vs)')
% legend('\lambda_{dq}^{*}','MTPA','MTPV','CL','Location','best')
% title('FVC')
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

%% EOF

clc
clear
