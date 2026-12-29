% this script runs the optimized parameters determined from "Run_bench"
% thought the ODE to reproduce the continuous versions of the modelled d13c
% vs. time curves and plots them against the measured data. 

close all; clear all

load   t30b3.mat
tit = 't30b3';

dens_sw  = 1028;        % density of sw: kg/m3

tend = tend;
k_out = k_fit_save;     % matrix where the opitimized paramter values are saved

%% Run ODE
ode_opt = odeset('RelTol',1e-5, 'AbsTol',1e-7, 'InitialStep', 1e-6);

for i = 1:length(k_fit_save(:,1))
    i

    d13c_in         = d13c_in_save(i); 
    in.R13          = (d13c_in/1000+1)*in.R13_PDB;

    in.c13_0        = ( (in.R13)/(1+in.R13) ) * in.DIC;       % molec/m3
    in.c12_0        = (1 - (in.R13)/(1+in.R13) ) *in.DIC;     % molec/m3 

    k = [k_fit_save(i,1); k_fit_save(i,2); k_fit_save(i,3)];

    y0 = [  in.c13_0;            % bulk [13C]
            in.c12_0;            % bulk [12C]
            10.^k(3)];           % surf 13C, moles surf


    optimized_out = ode15s(@(t,y) ODE_bench(t, y, k, in), ...
        [0 tend], y0, ode_opt);
    
    opt(i).time         = optimized_out.x;
    opt(i).b13c         = optimized_out.y(1,:);
    opt(i).b12c         = optimized_out.y(2,:);
    
    opt(i).s13c         = optimized_out.y(3,:);
    opt(i).s12c         = 10.^k(3)-optimized_out.y(3,:);
    
    
    opt(i).b_r13    = (opt(i).b13c)./(opt(i).b12c);
    
    opt(i).b_d13c   = ((opt(i).b_r13)./in.R13_PDB - 1) *1000;
    
    opt(i).s_f13    = (opt(i).s13c)./(opt(i).s13c + opt(i).s12c);
    opt(i).s_r12    = (opt(i).s12c)./(opt(i).s13c);
    
end

% interpolate d13C value at measured timepoints
for i = 1:length(k_fit_save(:,1))
    model_d13c(i,:) = interp1(opt(i).time/60/60,opt(i).b_d13c,t_data_in);
end


%%
figure(1)
for i = 1:length(k_fit_save(:,1))
    plot(opt(i).time/60/60,opt(i).b_d13c,'-',...
        'HandleVisibility', 'off')
    hold on
end

plot(t_data_in,in.d13c_data,'o',...
    'MarkerFaceColor',[0.92 0.34 0.71],...
    'MarkerEdgeColor',[0.6 0.2 0.5])

ylim([-2 max(in.d13c_data)])

xlabel('time, hr')
ylabel('d13c')
title([tit ' - all MC fits'])

legend('Measured data')
grid on
