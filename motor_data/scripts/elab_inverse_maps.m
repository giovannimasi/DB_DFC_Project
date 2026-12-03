clc
clear
close all

%% Load Direct Maps

% load("syreDefaultMotor.mat")
load('SM_1.mat')

% Load Flux Maps
pp = motorModel.data.p;
Id = motorModel.FluxMap_dq.Id;
Iq = motorModel.FluxMap_dq.Iq;
Fd = motorModel.FluxMap_dq.Fd;
Fq = motorModel.FluxMap_dq.Fq;

% PM Flux
Fm = interp2(Id,Iq,Fd,0,0,'linear');

% Load Electric Data
Rs_ref = motorModel.data.Rs;
Ts_ref = motorModel.data.tempCu;
Rs     = Rs_ref;  

%% Build Symmetrical Maps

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

% Merge q-axis Map
Id_merge = cat(1,Id_neg,Id);
Fd_merge = cat(1,Fd_neg,Fd);
Iq_merge = cat(1,Iq_neg,Iq);
Fq_merge = cat(1,Fq_neg,Fq);

% Rename Variables
Id     = Id_merge;
Iq     = Iq_merge;
Fd     = Fd_merge;
Fq     = Fq_merge;

%% DIRECT MAPS - CHANGE RESOLUTION

% Interpolation Limits
% d-axis max current
IdMax = max(Id,[],'all');
% d-axis min current
IdMin = min(Id,[],'all');
% q-axis max current
IqMax = max(Iq,[],'all');
% q-axis min current
IqMin = min(Iq,[],'all');

% Create Regular Current Vectors
Np_ref = 128;
Id_ref = linspace(IdMin, IdMax, (Np_ref + 1));
Iq_ref = linspace(IqMin, IqMax, (Np_ref + 1));

% Vectors for Gridded Interpolant
IdVect = Id(1,:);
IqVect = Iq(:,1);

% Compute Interpolant Functions
intD = griddedInterpolant({IqVect,IdVect},Fd,'linear','none');
intQ = griddedInterpolant({IqVect,IdVect},Fq,'linear','none');

% Direct Maps
[Id,Iq] = meshgrid(Id_ref,Iq_ref);
Fd      = intD({Iq_ref,Id_ref});
Fq      = intQ({Iq_ref,Id_ref});
Te      = 1.5 * pp * (Fd .* Iq - Fq .* Id);

% Save Direct Maps
save('dir_maps.mat','Id','Iq','Fd','Fq','Te','pp','Fm')
movefile('dir_maps.mat','end_data/')

% % Flux and Torque Maps
% figure
% subplot(1,3,1)
% surf(Id,Iq,Fd)
% hold on
% grid on
% legend('\lambda_d (Vs)')
% xlabel('i_d (A)')
% ylabel('i_q (A)')
% title('\lambda_d(i_d,i_q)')
% subplot(1,3,2)
% surf(Id,Iq,Fq)
% hold on
% grid on
% legend('\lambda_q (Vs)')
% xlabel('i_d (A)')
% ylabel('i_q (A)')
% title('\lambda_q(i_d,i_q)')
% subplot(1,3,3)
% surf(Id,Iq,Te)
% hold on
% grid on
% legend('T_e (Nm)')
% xlabel('i_d (A)')
% ylabel('i_q (A)')
% title('T_e(i_d,i_q)')

%% COMPUTE INVERSE MAPS

% % Flux and Torque Maps
% figure
% subplot(1,3,1)
% surf(Fd,Fq,Id)
% hold on
% grid on
% legend('i_d (A)')
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% title('i_d(\lambda_d,\lambda_q)')
% subplot(1,3,2)
% surf(Fd,Fq,Iq)
% hold on
% grid on
% legend('i_q (A)')
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% title('i_q(\lambda_d,\lambda_q)')
% subplot(1,3,3)
% surf(Fd,Fq,Te)
% hold on
% grid on
% legend('T_e (Nm)')
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% title('T_e(\lambda_d,\lambda_q)')

% Compute the irregular grid limits
FdMin  = min(Fd,[],'all');
FdMax  = max(Fd,[],'all');
FqMin  = 0;
FqMax  = max(Fq,[],'all');

% Create Regular Flux Vectors
fD_vct  = linspace(FdMin,FdMax,(Np_ref + 1));
fQ_vct  = linspace(FqMin,FqMax,(Np_ref + 1));
[fD,fQ] = meshgrid(fD_vct,fQ_vct);

% Enumeration of the Elements
index=1:1:numel(Id);

% Vectors for Scattered Interpolant
IdVect = Id(index)';
IqVect = Iq(index)';
FdVect = Fd(index)';
FqVect = Fq(index)';

% Filt NaN
IdVect = IdVect(~isnan(FdVect));
IqVect = IqVect(~isnan(FdVect));
FqVect = FqVect(~isnan(FdVect));
FdVect = FdVect(~isnan(FdVect));

% Compute Interpolant Functions
intD   = scatteredInterpolant(FdVect,FqVect,IdVect,'linear','linear');
intQ   = scatteredInterpolant(FdVect,FqVect,IqVect,'linear','linear');

% Inverse Maps
iD = intD(fD,fQ);
iQ = intQ(fD,fQ);
tE = 1.5 * pp * (fD .* iQ - fQ .* iD);

% % Plot Results
% figure()
% surf(fD,fQ,iD);
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% zlabel('i_d (A)')
% title('i_d(\lambda_d,\lambda_q)')
% 
% figure()
% surf(fD,fQ,iQ);
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% zlabel('i_q (A)')
% title('i_q(\lambda_d,\lambda_q)')
% 
% % Compare Results
% figure()
% surf(Fd(Iq_ref>=0,:),Fq(Iq_ref>=0,:),Id(Iq_ref>=0,:),'FaceColor','b');
% hold on
% grid on
% surf(fD,fQ,iD,'FaceColor','r');
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% zlabel('i_d (A)')
% title('i_d(\lambda_d,\lambda_q)')
% 
% figure()
% surf(Fd(Iq_ref>=0,:),Fq(Iq_ref>=0,:),Iq(Iq_ref>=0,:),'FaceColor','b');
% hold on
% grid on
% surf(fD,fQ,iQ,'FaceColor','r');
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% zlabel('i_q (A)')
% title('i_q(\lambda_d,\lambda_q)')
% 
% figure()
% surf(Fd(Iq_ref>=0,:),Fq(Iq_ref>=0,:),Te(Iq_ref>=0,:),'FaceColor','b');
% hold on
% grid on
% surf(fD,fQ,tE,'FaceColor','r');
% xlabel('\lambda_d (Vs)')
% ylabel('\lambda_q (Vs)')
% zlabel('T_e (Nm)')
% title('T_e(\lambda_d,\lambda_q)')

% Save Inverse Maps
save('inv_maps.mat','iD','iQ','fD','fQ','tE','pp','Fm')
movefile('inv_maps.mat','end_data/')
