clc
clear
close all

%% LOAD DATA

addpath functions/
%load('syreDefaultMotor.mat')
load('SM_1.mat')

%% DEFINE VECTORS

% Number of Points for Flux Limit
nfs = 20;

% Maximum Torque Vector
Te_vct = zeros(nfs,1);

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

%% COMPUTE MAX TORQUE PER FLUX

% Min/Max Flux
Fs_max = max(Fs,[],'all');
Fs_min = Fs_max / nfs;

% Define Stator Flux Limit Vector
Fs_vct = linspace(Fs_min,Fs_max,nfs);

% Computation of Iso-Flux in terms of (Id,Iq)
[Fs_iso_i,~,n_occ,ix_lvl,idx_vct] = iso_levels_computation(unique(Id),unique(Iq),Fs,Fs_vct);

% Computation of Iso-Flux in terms of (Fd,Fq)
Fs_iso_f = zeros(size(Fs_iso_i));
Fs_iso_f(:,ix_lvl) = Fs_iso_i(:,ix_lvl);
Fs_iso_f(1,idx_vct) = interp2(Id,Iq,Fd,Fs_iso_i(1,idx_vct),Fs_iso_i(2,idx_vct),'linear');
Fs_iso_f(2,idx_vct) = interp2(Id,Iq,Fq,Fs_iso_i(1,idx_vct),Fs_iso_i(2,idx_vct),'linear');

% Start Maximum Torque Profile
index = 1;

for i = 1 : length(Fs_vct)
    
    % Load Occurrences for the Considered Flux Level
    tmp_occ = n_occ(i);

    % Occurrences of the Flux Level
    for z = 1 : tmp_occ
        
        % Extract the Index o the (dq) combinations
        tmp_1 = index + 1;
        tmp_2 = index + Fs_iso_i(2,index);

        if z == 1
            tmp_id = Fs_iso_i(1,tmp_1:tmp_2);
            tmp_iq = Fs_iso_i(2,tmp_1:tmp_2);
            tmp_fd = Fs_iso_f(1,tmp_1:tmp_2);
            tmp_fq = Fs_iso_f(2,tmp_1:tmp_2);
        else
            tmp_id_occ = Fs_iso_i(1,tmp_1:tmp_2);
            tmp_iq_occ = Fs_iso_i(2,tmp_1:tmp_2);
            tmp_fd_occ = Fs_iso_f(1,tmp_1:tmp_2);
            tmp_fq_occ = Fs_iso_f(2,tmp_1:tmp_2);
            tmp_id = cat(2,tmp_id,tmp_id_occ);
            tmp_iq = cat(2,tmp_iq,tmp_iq_occ);
            tmp_fd = cat(2,tmp_fd,tmp_fd_occ);
            tmp_fq = cat(2,tmp_fq,tmp_fq_occ);
        end
        
        % Go to next Iso-line
        index = index + Fs_iso_i(2,index) + 1;

    end

    % Stator Current Amplitude
    tmp_is = hypot(tmp_id,tmp_iq);

    % Compute Torque
    tmp_te = 1.5 * pp * (tmp_fd .* tmp_iq - tmp_fq .* tmp_id);

    % Apply the Current Limit
    tmp_te = tmp_te(tmp_is <= IsMax);

    % Compute the Maximum Torque
    if ~isempty(tmp_te)
        Te_vct(i) = max(tmp_te);
    end

end

% Rename Vars
Fs_max_vct = Fs_vct;
Te_max_vct = Te_vct;

% Remove Points on the Right of MTPA
[Tmax,idx_vct] = max(Te_max_vct);
Te_max_vct(idx_vct:end) = Tmax;

% Save Results
MTPF.FS     = Fs_max_vct;
MTPF.TE     = Te_max_vct;
MTPF.IS_MAX = IsMax; 
save('max_torque.mat','MTPF')
movefile('max_torque.mat','end_data/')

% % Plot Settings
% lwd = 3.5;          % Waveforms Linewidth
% fnt = 18;           % Plot Font Size
% lgd = 15;           % Legend Font Size
% grid_ctr = 0.35;    % Grid Linewidth
% 
% % Plot Results
% figure()
% subplot1 = subplot(1,1,1);
% plot(Fs_max_vct,Te_max_vct,'b','Linewidth',lwd)
% hold on
% grid on
% legend('T_{e,max} (Nm)','Location','northwest')
% xlabel('\lambda_{s,lim} (Vs)')
% ylabel('T_{e,max} (Nm)')
% title(['T_{e,max}(\lambda_{s,lim}) @ I_{s,lim} = ' num2str(IsMax) ' A'])
% set(subplot1,'FontSize',fnt,'FontName','Times New Roman');

%% EOF

clc
clear
