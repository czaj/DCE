function err_mtx = generateRandomDraws(EstimOpt)
% Function generates pseudo-random draws from standard normal distribution

callerStream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU> % the draws are seeded with Seed1: the caller's random stream is put back when the function ends
if isfield(EstimOpt,'Seed1') == 1
   rng(EstimOpt.Seed1);
end
show = ~isfield(EstimOpt,'Display') || EstimOpt.Display ~= 0; % EstimOpt.Display = 0: print nothing
if show
    cprintf('Simulation with ');
    cprintf('*blue',[num2str(EstimOpt.NRep) ' ']);
end

if EstimOpt.Draws == 1
    if show, cprintf('*blue','Pseudo-random '); cprintf('draws \n'); end
    err_mtx = randn(EstimOpt.NP*EstimOpt.NRep,EstimOpt.NVarA);
elseif EstimOpt.Draws == 2 % LHS
    if show, cprintf('*blue','Latin Hypercube Sampling '); cprintf('draws \n'); end
    err_mtx = lhsnorm(zeros((EstimOpt.NVarA)*EstimOpt.NP,1), ...
        diag(ones(EstimOpt.NVarA*EstimOpt.NP,1)),EstimOpt.NRep);
    err_mtx = reshape(err_mtx,[EstimOpt.NRep*EstimOpt.NP,EstimOpt.NVarA]);
elseif EstimOpt.Draws >= 3 % Quasi random draws
    if show, fprintf('QMC draws (type %d; skip = %g; leap = %g)\n',EstimOpt.Draws,EstimOpt.HaltonSkip,EstimOpt.HaltonLeap); end
    err_mtx = dceQuasiDraws(EstimOpt,EstimOpt.NVarA);
    %     err_mtx = err_mtx(:,2:EstimOpt.NVarA+1);
    
    % Transform err_mtx to draws from standard normal
    if EstimOpt.NP*EstimOpt.NRep < 3e+7
        err_mtx = icdf('Normal',err_mtx,0,1); %to be cut down later
    else % this is for very large number of draws * variables
        for i = 1:EstimOpt.NVarA
            err_mtx(:,i) = icdf('Normal',err_mtx(:,i),0,1); %to be cut down later
        end
    end
end

end

