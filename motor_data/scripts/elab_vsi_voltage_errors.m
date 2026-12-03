clc
clear
close all

%% ON-STATE MOSFET RESISTANCE

% Rated ON-State Resistance
rd_rated = 2.1e-3; % Value at 25°C

% Normalized Resistance Profile (from Datasheet)
td_norm = [25 50 75 100 125 150 175];
rd_norm = [1 1.05 1.1 1.18 1.25 1.4 1.55];

% Data Fitting
[xData, yData] = prepareCurveData( td_norm, rd_norm );

% Set up fittype and options.
ft = fittype( 'exp2' );
opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
opts.Display = 'Off';
opts.StartPoint = [0.976444666448179 0.00194373474089569 9.19109298194862e-09 0.0960964691836008];

% Fit model to data.
fit_rd = fit( xData, yData, ft, opts );

% Normalized Resistance Profile
td_norm = 25 : 5 : 175;
rd_norm = fit_rd(td_norm);

% Number of Modules in Parallel
n_parallel = 2;

% Overall ON-State Resistance
td_vsi = td_norm;
rd_vsi = rd_rated * rd_norm / n_parallel;

figure()
plot(td_vsi,rd_vsi,'b')

%% DEAD-TIME

% VSI Dead-Time
t_dead = 700e-9;

%% SWITCHING LOSSES (not mandatory for motor control purposes)

% Normalized Switching Energy Profiles (from datasheet)
is_norm = [50 100 200 300 400 500 600];
e_on    = [4 4.8 6 7.5 9 10 11];  % Eon (mJ)
e_off   = [1 1 2 3.5 5.5 7.5 10];  % Eoff (mJ)
e_tot   = e_on + e_off;

% Data Fitting
[xData, yData] = prepareCurveData( is_norm, e_tot );
ft = fittype( 'poly2' );
fit_es = fit( xData, yData, ft );

% Normalized Energy Profile
is_norm = 0 : 50 : 800;
es_norm = fit_es(is_norm);

% Energy Profile of One-Phase for Simulation
is_vsi = n_parallel * is_norm;
es_vsi = 1e-3 * n_parallel * es_norm * 2;

figure()
plot(is_norm,es_norm,'r')

%% SAVE RESULTS
save('vsi_errors.mat','td_vsi','rd_vsi','t_dead','is_vsi','es_vsi');
movefile('vsi_errors.mat','end_data/')



