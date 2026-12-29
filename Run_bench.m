% Find the experiment of interest in "Experiment_Info"
% Copy (from "clear all..." to "... Run_bench") and paste 
% into command window to run "Run_bench" 

close all
% Set lower and upper bounds for optimized parameters:
bounds = [5         18;              % log10(Goff), molec/s
         0.0001     0.9999;          % R
         10         18];             % log10molecules of sites of 13C

%% Constants
av_n            = 6.02e23;          % molecule/mole
in.R13_PDB      = 0.0112372; 
dens_sw         = 1028;             % density of sw: kg/m3

in.bulk_f13c    = 1;                % fraction of 13C in BULK SOLID
 
%% EXPERIMENT SPECIFIC
% set initial volume to 10mL + recorded bag volume
vol_0           = (water_wt(1) + 10)/1000;          % g--> kg

%%%% Initial solution conditions
in.DIC          = DIC * dens_sw * av_n;              % molec/m3

%%%% Volumes
in.vtot         = vol_0 / dens_sw   ;       % kg *  m3/kg = m3

%% Correct units, ect. for input
% make a vect for step change in volume
t_4wt       = 0:1:(t_data_in(end)*60*60);
t_4wt(end)  = t_data_in(end)*60*60;

for i = 1:length(t_data_in)
    ind(i) = find(min (abs(t_4wt-t_data_in(i)*60*60)) == ...
        abs(t_4wt-t_data_in(i)*60*60));
end

wt_vct             = zeros(1,length(t_4wt));
wt_vct(1:ind(1)-1) = in.vtot*dens_sw*1000;

for i = 1:length(ind)-1
    wt_vct(ind(i):ind(i+1)-1) = water_wt(i);
end

wt_vct(end)     = water_wt(end);

% Input for water wt interpolation
in.water_wt     = wt_vct/1000/dens_sw;
in.t_data       = t_4wt+10;                   % for interpolation in ODE script

in.vtot_interp  = griddedInterpolant(in.t_data, in.water_wt, 'linear', 'nearest');

%% t, y data to use in optimizer
t_data          = t_data_in*60*60;          % seconds
tend            = t_data(end);              % time for reaction, hours

y_data_MC       = in.d13c_data;

% Measurement error on d13C is larger for larger permil: correct for this
err_d13c        = 0.15;
err_d13c_pct    = 0.05;     % 5 percent

err_d13c = 0.15 * ones(size(y_data_MC));     % default constant error
mask = abs(y_data_MC) >= 10;                 % values >= 10‰ get relative error
err_d13c(mask) = err_d13c_pct  * abs(y_data_MC(mask));


%% Parameter Bounds         
lb              = bounds(:,1);   
ub              = bounds(:,2); 

%% Set up Monte Carlo on initial guesss
MC      = 100; %500;

MC_k1   = lb(1):0.01:ub(1);
MC_k2   = lb(2):0.01:ub(2);
MC_k3   = lb(3):0.01:ub(3);

%% Preallocate "save" arrays
k0_save      = zeros(MC,3);
k_fit_save   = zeros(MC,3);
res_save     = zeros(MC,length(t_data));
normres_save = zeros(MC,1);

%% Run MC optimizer
ode_opt = odeset('RelTol',  1e-3, ...
            'AbsTol',       1e-6, ...
            'InitialStep',  1e-7, ...
            'MaxStep',      500);  

lsq_opt = optimoptions('lsqnonlin', ...
    'FunctionTolerance',    1e-8, ...    % Stop if change in cost function small
    'StepTolerance',        1e-8, ...    % Stop if change in parameters small
    'OptimalityTolerance',  1e-5, ...       
    'MaxFunctionEvaluations',20000, ... 
    'MaxIterations', 20000, ...
    'FiniteDifferenceType', 'central',... 
    'OutputFcn',@outfun_bench);

for i = 1:MC   
    i     % track progress

    y_data = y_data_MC + err_d13c .* randn(size(y_data_MC));

    d13c_in = in.d13c + rand*in.d13c_err;

    in.R13          = (d13c_in/1000+1)*in.R13_PDB;

    in.c13_0        = ( (in.R13)/(1+in.R13) ) * in.DIC;       % molec/m3
    in.c12_0        = (1 - (in.R13)/(1+in.R13) ) *in.DIC;     % molec/m3 

           
    IG_k1 = MC_k1(randi(length(MC_k1)));
    IG_k2 = MC_k2(randi(length(MC_k2)));
    IG_k3 = MC_k3(randi(length(MC_k3)));

    k0 = [  IG_k1;      
            IG_k2;
            IG_k3];
                   
[k_fit, ~, residual, exitflag, output, lambda, J] = lsqnonlin( @(k) ...
                       lsq_d13c ...
                       (k, t_data, y_data, in, tend, ode_opt), ...
                       k0, lb, ub, lsq_opt);
 
 result(i).J        = J;
 result(i).lambda   = lambda;
 d13c_in_save(i)    = d13c_in;
 exitflag_save(i)   = exitflag;
 output_save(i)     = output;
 k0_save(i,:)       = k0';                  
 k_fit_save(i,:)    = k_fit';
 res_save(i,:)      = residual;
 normres_save(i)    = norm(residual);
 
 % Retrieve history from the persistent variable
 history(i) = outfun_bench([],[], 'get');
end
 
% Inspect what was logged
disp(history)


%% Save relevant output
save(ex, 'd13c_in_save',...
    'exitflag_save',...
    'output_save',...
    'k0_save',...
    'k_fit_save',...
    'res_save', ...
    'normres_save',...
    'result',...
    'ex',...
    'in','tend','MC','t_data_in',...
    'water_wt','t_data_in',...
    'history')

