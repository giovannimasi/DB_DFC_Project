clc
clear
close all

%% LOAD MOTOR DATA

% load('syreDefaultMotor.mat')
load('SM_1.mat')

Id = motorModel.FluxMap_dq.Id;
Iq = motorModel.FluxMap_dq.Iq;
Fd = motorModel.FluxMap_dq.Fd;
Fq = motorModel.FluxMap_dq.Fq;

%% REDUCE RESOLUTION OF FLUX MAPS

% Resolution of Inductances Maps
Nd = 21;
Nq = 11;

% Compute Interpolant Objects
intD = griddedInterpolant({Iq(:,1),Id(1,:)},Fd,'linear','none');
intQ = griddedInterpolant({Iq(:,1),Id(1,:)},Fq,'linear','none');

% Define New dq Current Domain
IdMin   = min(Id,[],'all');
IdMax   = max(Id,[],'all');
IqMin   = min(Iq,[],'all');
IqMax   = max(Iq,[],'all');
Id_new  = linspace(IdMin,IdMax,Nd); 
Iq_new  = linspace(IqMin,IqMax,Nq);
% [Id,Iq] = meshgrid(Id_new,Iq_new);
[Iq,Id] = ndgrid(Iq_new,Id_new);

Fd      = intD({Iq_new,Id_new});
Fq      = intQ({Iq_new,Id_new});

% Zero Current Indexes
idx_zero_d = find(Id_new == 0);
idx_zero_q = find(Iq_new == 0);

%% APPARENT INDUCTANCES

% PM Flux Map (Fm(iq) = Fd(id=0))
Fm = intD(Iq,zeros(size(Id)));
% Fm_b = interp2(Id,Iq,Fd,zeros(size(Id)),Iq,'spline');
% Fm_c = interpn(Iq,Id,Fd,Iq,zeros(size(Id)),'spline');

% figure;
% surf(Id,Iq,Fm_a,'FaceColor','b');
% hold on, grid on
% surf(Id,Iq,Fm_b,'FaceColor','r');
% surf(Id,Iq,Fm_c,'FaceColor','g');
% xlabel('id (A)'), ylabel('iq (A)'), zlabel('Fm (Vs)');

% Ld Map (Ld(id,iq))
Ld = (Fd - Fm) ./ Id;

if (~isempty(idx_zero_d))
    Ld(:,idx_zero_d) = 0.5 * (Ld(:,idx_zero_d-1)+Ld(:,idx_zero_d+1));
end

% Lq Map (Lq(id,iq))
Lq = Fq ./ Iq;

if (~isempty(idx_zero_q))
    Lq(idx_zero_q,:) = Lq(idx_zero_q+1,:);
end

% % Plot Results
% figure
% sgtitle('Apparent Inductances')
% subplot(1,3,1)
% contourf(Id,Iq,1e6*Ld,20,'ShowText','on')
% colorbar
% colormap turbo
% xlabel('id (A)')
% ylabel('iq (A)')
% legend('Ld (\muH)')
% title('Ld(id,iq)')
% subplot(1,3,2)
% contourf(Id,Iq,1e6*Lq,20,'ShowText','on')
% colorbar
% colormap turbo
% xlabel('id (A)')
% ylabel('iq (A)')
% legend('Lq (\muH)')
% title('Lq(id,iq)')
% subplot(1,3,3)
% contourf(Id,Iq,1e3*Fm,20,'ShowText','on')
% colorbar
% colormap turbo
% xlabel('id (A)')
% ylabel('iq (A)')
% legend('\lambda_m (mVs)')
% title('\lambda_m(id,iq)')
% 
% figure()
% surf(Id,Iq,Fd,'FaceColor','b');
% hold on;
% surf(Id,Iq,(Ld .*Id + Fm), 'FaceColor','r');
% 
% figure()
% surf(Id,Iq,Fq,'FaceColor','b');
% hold on;
% surf(Id,Iq,(Lq .*Iq), 'FaceColor','r');

%% Differential Inductances

% Compute Current Resolution
dId = Id(1,2)-Id(1,1);
dIq = Iq(2,1)-Iq(1,1);

[ldd,ldq] = gradient(Fd,dId,dIq);
[lqd,lqq] = gradient(Fq,dId,dIq);

% % Plot Results
% figure()
% sgtitle('Differential Inductances')
% subplot(2,2,1)
% contourf(Id,Iq,1e6*ldd,20,'ShowText','on')
% colorbar
% colormap turbo
% xlabel('id (A)')
% ylabel('iq (A)')
% legend('ldd (\muH)')
% title('ldd(id,iq)')
% subplot(2,2,2)
% contourf(Id,Iq,1e6*ldq,20,'ShowText','on')
% colorbar
% colormap turbo
% xlabel('id (A)')
% ylabel('iq (A)')
% legend('ldq (\muH)')
% title('ldq(id,iq)')
% subplot(2,2,3)
% contourf(Id,Iq,1e6*lqd,20,'ShowText','on')
% colorbar
% colormap turbo
% xlabel('id (A)')
% ylabel('iq (A)')
% legend('lqd (\muH)')
% title('lqd(id,iq)')
% subplot(2,2,4)
% contourf(Id,Iq,1e6*lqq,20,'ShowText','on')
% colorbar
% colormap turbo
% xlabel('id (A)')
% ylabel('iq (A)')
% legend('lqq (\muH)')
% title('lqq(id,iq)')

%% Save Results

Fm_map = Fm;
save('ind_maps.mat','Id','Iq','Ld','Lq','Fm_map','ldd','lqq','ldq')
movefile('ind_maps.mat','end_data/')






