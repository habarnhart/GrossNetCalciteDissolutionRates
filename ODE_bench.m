function dydt = ODE_bench(t, y, k, in2)
  
    dydt = zeros(3,1);              % initialize matrix

    vtot = in2.vtot_interp(t);
    
    R = k(2);

    %%%% -- For linear (Gon/Goff) --
    Goff    = 10.^k(1);                % Goff, mol/s
    Gon     = 10.^k(1) * R;            % Gon,  mol/s 
    
    %%%% -- "Fractions" -- 
   
    f13_b = y(1)./ (y(1)+y(2));    % fraction 13C in solution
    f12_b = y(2)./ (y(1)+y(2));    % fraction 12C in solution
  
    f13_s = y(3)./ (10.^k(3));     % fraction of 13C in reactive surface
    f12_s = 1-f13_s;               % fraction of 12C in reactive surface
        
    
    %%%%%%%%%% -- EQUATIONS -- %%%%%%%%%%
    %%%% BULK   
    dydt(1) = ( Goff * f13_s - Gon * f13_b )./ vtot;  
   
    dydt(2) = ( Goff * f12_s - Gon * f12_b )./ vtot;
   
    % %%%% SURFACE  
    dydt(3) = Gon * f13_b - Goff * f13_s + (Goff - Gon)*in2.bulk_f13c;

end
