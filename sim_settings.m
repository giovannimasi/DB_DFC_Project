clc
clear
close all

%% Load Maps

addpath sim_data/
load("inv_maps.mat")
load("pm_iron_losses.mat")
load("skin_losses.mat")
load("vsi_errors.mat")
load("ctrl_maps.mat")
load("ind_maps.mat")

%% FIX 2026a PID-2DOF
SarutationOutMin = [];

%% VSI

% DC-Link Voltage
vdc_vect = 300 : 10 : 420;
Vdc = min(vdc_vect) + rand * (max(vdc_vect) - min(vdc_vect));

% Switching Frequency
fsw = 9e3;

% Normalized Dead-Time
dt_norm = t_dead * fsw;

% Inverter Type (1 -> PWM, 2-> Average) 
vsi_type = 2;

% Solver Max Step Time
if (vsi_type < 1.5)
    dt_max_solver = 1 / fsw / 100;
else
    dt_max_solver = 1 / fsw / 10;
end

%% DIGITAL CONTROLLER

% Sampling Frequency
fs = fsw;

% Time Delay (MCU + PWM)
Td = 0.5 / fs;

% Bandwidth of PI Controllers
fb = fs / 20;
wb = 2*pi*fb;

% Ratio Zero/Bandwidth (ki = wb*kp*zi)
zi = 0.1;  

% Deadbeat Flux Controller Type (1 -> FVC ab, 2 -> FVC dq, 3 -> FPC dqs) 
db_type = 3;

%% SET ACCELERATION AND TORQUE RATE

% Set Acceleration
am_ref  = 3000; % rpm/s

% Set Torque Rate
tm_rate = 1e9; % Nm/s

% Reversal Frequency
tm_rev_freq = 8; % Hz

% Max Speed
nm_max = 18100;

%% PTO SETTINGS

% PTO Performance
pm_pto = 60;
fb_pto = 35;
wb_pto = 2 * pi * fb_pto;

% PI Gains
com     = wb_pto / sqrt(1 + tand(pm_pto)*tand(pm_pto));
kp_pto  = com * tand(pm_pto);
ki_pto  = com * wb_pto;

%% CONTROL MAPS SETTINGS

% Safety Coefficent for Voltage Margin (0.90 - 1.0)
kvdc = 0.92;

%% OBSERVER SETTINGS

% Flux Maps for Itheta Estimator
Fd_est = Ld .* Id + Fm_map;
Fq_est = Lq .* Iq;

% Estimated PM Flux
Fm_est = Fm;

% Estimated Stator Resistance
Rt_est = Rs + mean(rd_vsi);

% Observer Gain
fg = 20;
wg = 2 * pi * fg;





