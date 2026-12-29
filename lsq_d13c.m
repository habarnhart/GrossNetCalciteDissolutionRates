function res = lsq_d13c(k, t_data, y_data, in, tend, ode_opt)        
    
    in2 = in;

    k;

    %% Define initial condition
    y0  = [ in2.c13_0;                          % bulk 13C, molec/m3
            in2.c12_0;                          % bulk 12C, molec/m3
            10.^k(3)];                          % Molecules sites 13C
   
    %% Run ODE for test param
    y_mod = ode15s(@(t,y) ODE_bench(t, y, k, in2), [0 tend], y0, ode_opt);
    
    %% Interpolate to find 13C, 12C, 13R, d13C at measurement times
    mod_13c = interp1(y_mod.x, y_mod.y(1,:), t_data);
    mod_12c = interp1(y_mod.x, y_mod.y(2,:), t_data);
        
    mod_r13  = mod_13c./mod_12c;
    mod_d13c = (mod_r13./in2.R13_PDB-1)*1000;  
   
    mod_d13c_cont = (((y_mod.y(1,:))./(y_mod.y(2,:)))./in2.R13_PDB-1)*1000;

%% Residual - norm r13C 
       
    d13c_res= (mod_d13c - y_data);
    
    res = [d13c_res];

end
