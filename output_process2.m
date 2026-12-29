% First run "output_process1" 

close all; clear all

load t30b3_out.mat
%tit = 't30b1';

thresh = 10;    % set threshold residual score if you want to filter by score (per mil)
av_n = 6.02e23; % molec/mol

% Covert k mtx from molecules to moles
k_fit_save(:,1) = log10(10.^k_fit_save(:,1)/av_n);   % molec/s --> moles/s
k_fit_save(:,3) = log10(10.^k_fit_save(:,3)/av_n);   % molec --> moles

% Output matrix
out_mtx(:,1)    = k_fit_save(:,1);                   % log10(Goff), mol/s
out_mtx(:,2)    = k_fit_save(:,2);                   % R, Gon/Goff
out_mtx(:,3)    = k_fit_save(:,3);                   % log10(sites), moles

out_mtx(:,4)    = 10.^(k_fit_save(:,1));             % Goff, mol/s
out_mtx(:,5)    = 10.^(k_fit_save(:,3));             % Sites, mol

out_mtx(:,6)    = out_mtx(:,4).*(1-out_mtx(:,2));    % Net rate, mol/s

out_mtx(:,10)   = out_mtx(:,6)./(in.BET_sa_m2g*in.mass)/100^2;     % Net, mol/cm2/s BET
out_mtx(:,11)   = out_mtx(:,4)./(in.BET_sa_m2g*in.mass)/100^2;     % Goff, mol/cm2/s BET
out_mtx(:,12)   = out_mtx(:,5)./(in.BET_sa_m2g*in.mass);           % Site density, mol/m2 BET

out_mtx(:,13)   = normres_save;                      % Norm(res) 
out_mtx(:,14)   = exitflag_save;                     % Exit Flag
out_mtx(:,15)   = 1:1:MC;                            % Index

out_mtx(:,16)   = d13c_in_save;

out_mtx(:,17)   = (10.^out_mtx(:,3))./(in.mass/101); % reactive moles/ total moles in solid


%% FILTERING 
% Filter by Exit Flag - only save when EF = 1
filt_ef1 = out_mtx((out_mtx(:,14) == 1),:);
filt_ef1_OL = filt_ef1;

% Optional: Additional filter after EF = 1 filter
% filt_ef1_OL = filt_ef1_OL((filt_ef1_OL(:,13) < thresh),:);
% filt_ef1_OL = sortrows(filt_ef1_OL,2);

% Filter by residual score only - set by "thesh" value
filt_scr = out_mtx((out_mtx(:,13) < thresh),:);
filt_scr = sortrows(filt_scr,1);
filt_scr = filt_scr(1:end,:);

%% MTX Outlier
% Matrix of results for analysis
mtx_outlier = [in.d13c                     in.d13c_err       ...          % intial 13C value, count
            mean(filt_ef1_OL(:,16))        std(filt_ef1_OL(:,16)) ...     % Initial d13C
            length(filt_ef1_OL(:,1)) ...                                  % count
            mean(filt_ef1_OL(:,13))        std(filt_ef1_OL(:,13)) ...     % Norm(Res)
            mean(filt_ef1_OL(:,2))         std(filt_ef1_OL(:,2)) ...      % Gon/Goff
            mean(filt_ef1_OL(:,5))         std(filt_ef1_OL(:,5)) ...      % Sites, mol
            mean(filt_ef1_OL(:,4))         std(filt_ef1_OL(:,4)) ...      % Goff, mol/s
            mean(filt_ef1_OL(:,6))         std(filt_ef1_OL(:,6)) ...      % Net, mol/s
            mean(filt_ef1_OL(:,10))        std(filt_ef1_OL(:,10)) ...     % Net, mol/cm2/s - BET
            mean(filt_ef1_OL(:,11))        std(filt_ef1_OL(:,11)) ...     % Goff, mol/cm2/s - BET
            mean(filt_ef1_OL(:,12))        std(filt_ef1_OL(:,12)) ...     % Site density, mol/m2 - BET
            mean(filt_ef1_OL(:,17))        std(filt_ef1_OL(:,17))];       % Fraction of total moles in 'reactive' surface

%% MTX SCORE 
% Matrix of results for analysis
mtx_scr     = [in.d13c                  in.d13c_err       ...       % intial 13C value, count
            mean(filt_scr(:,16))        std(filt_scr(:,16)) ...     % Initial d13C
            length(filt_scr(:,1)) ...                               % Count
            mean(filt_scr(:,13))        std(filt_scr(:,13)) ...     % Norm(Res)
            mean(filt_scr(:,2))         std(filt_scr(:,2)) ...      % Gon/Goff
            mean(filt_scr(:,5))         std(filt_scr(:,5)) ...      % Sites, mol
            mean(filt_scr(:,4))         std(filt_scr(:,4)) ...      % Goff, mol/s
            mean(filt_scr(:,6))         std(filt_scr(:,6)) ...      % Net, mol/s
            mean(filt_scr(:,10))        std(filt_scr(:,10)) ...     % Net, mol/cm2/s - BET
            mean(filt_scr(:,11))        std(filt_scr(:,11)) ...     % Goff, mol/cm2/s - BET
            mean(filt_scr(:,12))        std(filt_scr(:,12)) ...     % Site density, mol/m2 - BET
            mean(filt_scr(:,17))        std(filt_scr(:,17))];       % Fraction of total moles in 'reactive' surface

%% FIGURES


%% Figure 2
figure(2)
subplot(1,4,1)
histogram(log10(filt_ef1_OL(:,11)))
xline(log10(mean(filt_ef1_OL(:,11))),'--')
xlabel('log_{10}G_{off}, mol cm^{-2} s^{-1}')
ylabel('count')
title(['Mean : ' num2str(log10(mean(filt_ef1_OL(:,11))),'%.2f')])

subplot(1,4,2)
histogram(filt_ef1_OL(:,2))
xline(mean(filt_ef1_OL(:,2)),'--')
xlabel('R')
title(['Mean : ' num2str(mean(filt_ef1_OL(:,2)),'%.2f')])

subplot(1,4,3)
histogram(log10(filt_ef1_OL(:,12)))
xline(log10(mean(filt_ef1_OL(:,12))),'--')
xlabel('log_{10}S, mol m^{-2}')
title(['Mean : ' num2str(log10(mean(filt_ef1_OL(:,12))),'%.2f')])

subplot(1,4,4)
histogram(log10(filt_ef1_OL(:,10)))
xline(log10(mean(filt_ef1_OL(:,10))),'--')
xlabel('log_{10}Net Rate, mol cm^{-2} s^{-1}')
title(['Mean : ' num2str(log10(mean(filt_ef1_OL(:,10))),'%.2f')])

%% Figure 3
figure(3)
subplot(1,3,1)
scatter(log10(filt_ef1_OL(:,11)), log10(filt_ef1_OL(:,12)), ...
    40, filt_ef1_OL(:,13), 'filled')
xlabel('log_{10}(G_{off}), moles cm^{-2} s^{-1}'); 
ylabel('log_{10}(Sites), moles m^{-2}')
%ylim([-4.4 -3.4])
%xlim([-13.2 -12.4])

subplot(1,3,2)
scatter(log10(filt_ef1_OL(:,11)), filt_ef1_OL(:,2), ...
    40, filt_ef1_OL(:,13), 'filled')
xlabel('log_{10}(G_{off}), moles cm^{-2} s^{-1}'); ylabel('R')
%ylim([0 1])
%xlim([-13.2 -12.4])

subplot(1,3,3)
scatter(log10(filt_ef1_OL(:,12)), filt_ef1_OL(:,2), ...
    40, filt_ef1_OL(:,13), 'filled')
xlabel('log_{10}(Sites), moles m^{-2}')
ylabel('R')
%ylim([0 1])
%xlim([-4.4 -3.4])

colorbar
ylabel(colorbar, 'Score')

%% Figure 4 - Continuous model output of solution and solid
figure(4)
subplot(1,2,1)
for i = 1:length(filt_ef1_OL(:,1))
    plot(opt(filt_ef1_OL(i,15)).time/60/60,opt(filt_ef1_OL(i,15)).b_d13c,...
        'Color',[0.7 0.7 0.7])
    hold on
end
errorbar(t_data_in,in.d13c_data,ones(1,length(in.d13c_data))*0.15,...
    'o','MarkerSize',8,...
    'MarkerFaceColor',[0.99 0.54 0.81],...
    'MarkerEdgeColor',[0.42 0.04 0.21],...
    'Color', [0.82 0.24 0.62])

title('Bulk Aqueous Reservoir Composition')
xlabel('time, hr'); ylabel('\delta^{13}C')

annotation('textbox', [0.15 0.7 0.3 0.1], ...
    'String', ['n = ' num2str(length(filt_ef1_OL(:,1)))], ...
    'FitBoxToText', 'on', ...
    'EdgeColor', 'none', ...
    'FontSize', 8)

subplot(1,2,2)
for i = 1:length(filt_ef1_OL(:,1))
    plot(opt(filt_ef1_OL(i,15)).time/60/60,opt(filt_ef1_OL(i,15)).s_f13,...
        'Color',[0.7 0.7 0.7])
    hold on
end

title('Reactive Surface Site Composition')
xlabel('time, hr'); 
ylabel(['Surface ^{13}C/C_{total}'])
%ylim([0 1])
%xlim([0 200])

%% Figure 5

figure(5)
subplot(2,3,1)
for i = 1:length(filt_ef1_OL(:,1))
    plot(opt(filt_ef1_OL(i,15)).time/60/60,opt(filt_ef1_OL(i,15)).b_d13c,...
        'Color',[0.7 0.7 0.7])
    hold on
end
errorbar(t_data_in,in.d13c_data,ones(1,length(in.d13c_data))*0.15,...
    'o','MarkerSize',8,...
    'MarkerFaceColor',[0.99 0.54 0.81],...
    'MarkerEdgeColor',[0.42 0.04 0.21],...
    'Color', [0.82 0.24 0.62])

% title('Bulk Aqueous Reservoir Composition')
xlabel('time, hr'); ylabel('\delta^{13}C')
%xlim([0 150])

annotation('textbox', [0.15 0.7 0.3 0.1], ...
    'String', ['n = ' num2str(length(filt_ef1_OL(:,1)))], ...
    'FitBoxToText', 'on', ...
    'EdgeColor', 'none', ...
    'FontSize', 8)

subplot(2,3,2)
for i = 1:length(filt_ef1_OL(:,1))
    plot(opt(filt_ef1_OL(i,15)).time/60/60,opt(filt_ef1_OL(i,15)).s_f13,...
        'Color',[0.7 0.7 0.7])
    hold on
end

% title('Reactive Surface Site Composition')
xlabel('time, hr'); 
ylabel(['Reactive surface fraction ^{13}C'])
%ylim([0 1])
%xlim([0 150])


subplot(2,3,3)
histogram(log10(filt_ef1_OL(:,10)))
%xline(log10(mean(filt_ef1_OL(:,10))),'--')
xlabel('log_{10}Net Rate, mol cm^{-2} s^{-1}')
%xlim([-12.8 -12.6])
%title(['Mean : ' num2str(log10(mean(filt_ef1_OL(:,10))),'%.2f')])

% Cross plots: 
subplot(2,3,4)
scatter(log10(filt_ef1_OL(:,11)), log10(filt_ef1_OL(:,12)), ...
    40, filt_ef1_OL(:,13), 'filled')
xlabel('log_{10}(G_{off}), moles cm^{-2} s^{-1}'); 
ylabel('log_{10}(Sites), moles m^{-2}')
%ylim([-4.2 -3.4])
%xlim([-13.5 -12])

subplot(2,3,5)
scatter(log10(filt_ef1_OL(:,11)), filt_ef1_OL(:,2), ...
    40, filt_ef1_OL(:,13), 'filled')
xlabel('log_{10}(G_{off}), moles cm^{-2} s^{-1}'); 
ylabel('R (G_{on}/G_{off})')
%ylim([0 1])
%xlim([-13.5 -12])

subplot(2,3,6)
scatter(log10(filt_ef1_OL(:,12)), filt_ef1_OL(:,2), ...
    40, filt_ef1_OL(:,13), 'filled')
xlabel('log_{10}(Sites), moles m^{-2}')
ylabel('R (G_{on}/G_{off})')
%ylim([0 1])
%xlim([-4.2 -3.4])

colorbar
ylabel(colorbar, 'Score')


