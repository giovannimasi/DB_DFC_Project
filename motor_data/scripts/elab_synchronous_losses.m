clc
clear
close all

%% Load Data

%load('syreDefaultMotor.mat')
load('SM_1.mat')

%% Rescale Starting Loss and Flux Maps

% Resolution of Rescaled Maps
Nd_ref = 64;
Nq_ref = 32;

% Vectors for Gridded Interpolant
IdVect_l = motorModel.IronPMLossMap_dq.Id(1,:);
IqVect_l = motorModel.IronPMLossMap_dq.Iq(:,1);
IdVect_f = motorModel.FluxMap_dq.Id(1,:);
IqVect_f = motorModel.FluxMap_dq.Iq(:,1);

% Compute Interpolant Objects
Int_Ppm = griddedInterpolant({IqVect_l,IdVect_l},motorModel.IronPMLossMap_dq.Ppm,'linear','none');
Int_Psh = griddedInterpolant({IqVect_l,IdVect_l},motorModel.IronPMLossMap_dq.Pfes_h,'linear','none');
Int_Psc = griddedInterpolant({IqVect_l,IdVect_l},motorModel.IronPMLossMap_dq.Pfes_c,'linear','none');
Int_Prh = griddedInterpolant({IqVect_l,IdVect_l},motorModel.IronPMLossMap_dq.Pfer_h,'linear','none');
Int_Prc = griddedInterpolant({IqVect_l,IdVect_l},motorModel.IronPMLossMap_dq.Pfer_c,'linear','none');
Int_Fd  = griddedInterpolant({IqVect_f,IdVect_f},motorModel.FluxMap_dq.Fd,'linear','none');
Int_Fq  = griddedInterpolant({IqVect_f,IdVect_f},motorModel.FluxMap_dq.Fq,'linear','none');

% Interpolation Limits
IdMin = min(IdVect_f,[],'all');
IdMax = max(IdVect_f,[],'all');
IqMin = min(IqVect_f,[],'all');
IqMax = max(IqVect_f,[],'all');

% New Breakpoints Vectors
Id_ref = linspace(IdMin, IdMax, (Nd_ref + 1));
Iq_ref = linspace(IqMin, IqMax, (Nq_ref + 1));

% Rescale Losses and Flux Maps
Ppm     = Int_Ppm({Iq_ref,Id_ref});
Psh     = Int_Psh({Iq_ref,Id_ref});
Psc     = Int_Psc({Iq_ref,Id_ref});
Prh     = Int_Prh({Iq_ref,Id_ref});
Prc     = Int_Prc({Iq_ref,Id_ref});
Fd      = Int_Fd({Iq_ref,Id_ref});
Fq      = Int_Fq({Iq_ref,Id_ref});
Fs      = hypot(Fd,Fq);

% % Plot Losses Maps
% [Id,Iq] = meshgrid(Id_ref,Iq_ref);
% figure
% subplot(1,3,1)
% surf(Id(:,Id_ref<=0),Iq(:,Id_ref<=0),(Psh(:,Id_ref<=0) + Prh(:,Id_ref<=0)))
% hold on
% grid on
% legend('P_h (W)')
% xlabel('i_d (A)')
% ylabel('i_q (A)')
% title('P_h(i_d,i_q)')
% subplot(1,3,2)
% surf(Id(:,Id_ref<=0),Iq(:,Id_ref<=0),(Psc(:,Id_ref<=0) + Prc(:,Id_ref<=0)))
% hold on
% grid on
% legend('P_c (W)')
% xlabel('i_d (A)')
% ylabel('i_q (A)')
% title('P_c(i_d,i_q)')
% subplot(1,3,3)
% surf(Id(:,Id_ref<=0),Iq(:,Id_ref<=0),Ppm(:,Id_ref<=0))
% hold on
% grid on
% legend('P_{pm} (W)')
% xlabel('i_d (A)')
% ylabel('i_q (A)')
% title('P_{pm}(i_d,i_q)')

%% Frequency Vector

% Max Frequency according to Max Speed
fe_max = motorModel.data.nmax * motorModel.data.p / 60;

% Frequency Vector
Nf_ref = 32;
fe_vct = linspace(0,fe_max,Nf_ref);

%% PM + Iron Losses

% Create Grid
[~,~,fe] = ndgrid(Iq_ref,Id_ref,fe_vct);

% Compute Normalized Speed Grid
nm_pu = (60 / motorModel.data.p) * fe * (1 / motorModel.IronPMLossMap_dq.n0);

% Create PM Losses 3-D Array
Pl_pm = Ppm .* (nm_pu .^ motorModel.IronPMLossMap_dq.expPM);

% Create Eddy Current Losses 3-D Array
Pl_ec = Psc .* (nm_pu .^ motorModel.IronPMLossMap_dq.expC) + ...
        Prc .* (nm_pu .^ motorModel.IronPMLossMap_dq.expC);

% Create Hysteresis Losses 3-D Array
Pl_hs = Psh .* (nm_pu .^ motorModel.IronPMLossMap_dq.expH) + ...
        Prh .* (nm_pu .^ motorModel.IronPMLossMap_dq.expH);

% Overall PM + Iron Losses
Pl_pmi = Pl_pm + Pl_ec + Pl_hs;

% Overall PM + Iron Losses Current Map
Fs                        = repmat(Fs,1,1,Nf_ref);
Ipmi_map                  = (1 / (3 * pi)) * (Pl_pmi ./ (fe .* Fs));
Ipmi_map(:,:,fe_vct == 0) = 0;
Ipmi_map(1,:,:) = Ipmi_map(2,:,:); 

% Save Data and Move File
Iq_vct = Iq_ref;
Id_vct = Id_ref;
addpath end_data/
save('pm_iron_losses.mat','Id_vct','Iq_vct','fe_vct','Ipmi_map')
movefile('pm_iron_losses.mat','end_data/')

%% Skin Effect Losses

% Temperature Vector
Ts_vct = motorModel.acLossFactor.T(:,1);

% Create MeshGrid
[Iq,Id,fe,Ts] = ndgrid(Iq_ref,Id_ref,fe_vct,Ts_vct);
Is            = hypot(Id,Iq);

% Frequency Factor
k_skin = interp2(motorModel.acLossFactor.f,motorModel.acLossFactor.T,motorModel.acLossFactor.k,fe,Ts,'linear');

% % Plot Frequency Factor
% figure()
% surf(motorModel.acLossFactor.f,motorModel.acLossFactor.T,motorModel.acLossFactor.k)
% hold on
% grid on
% legend('k_{ac}')
% xlabel('f_e (Hz)')
% ylabel('\Theta_s (°C)')
% title('k_{ac}(f_e,\Theta_s)')

% Reference Temperature
Ts_ref = motorModel.data.tempCu;
k_temp = (234.5 + Ts) / (234.5 + Ts_ref);

% Skin Effect + Temperature Joule Losses
Pskt = (3 / 2) * motorModel.data.Rs * (k_skin - 1) .* k_temp .* (Is .^ 2);

% Skin Effect + Temperature Equivalent Voltage Drops
Vskt_map = (2 / 3) * (Pskt ./ Is);
Vskt_map(Is == 0) = 0;

% Resistance
Rs = motorModel.data.Rs;

% Save Data and Move File
Iq_vct = Iq_ref;
Id_vct = Id_ref;
save('skin_losses.mat','Id_vct','Iq_vct','fe_vct','Ts_vct','Vskt_map','Rs','Ts_ref')
movefile('skin_losses.mat','end_data/')

