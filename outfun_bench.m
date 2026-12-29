function stop = outfun_bench(k_fit,optimValues,state)
stop = false;
    persistent itcount history
    
    switch state
        case 'init'
            itcount = 0;
            history = struct('iter',[],'x',[],'resnorm',[]);
            
        case 'iter'
            itcount = itcount + 1;
            history.iter(end+1,1)    = itcount;
            history.x(end+1,:)       = k_fit(:)';             % store parameters
            history.resnorm(end+1,1) = optimValues.resnorm;
            
            %fprintf('Iteration %d, Resnorm: %g\n', itcount, optimValues.resnorm);
            
        case 'done'
            %fprintf('Total iterations: %d\n', itcount);
            
        case 'get'
            % Special "get" call to retrieve history
            stop = history;
            return
    end
end