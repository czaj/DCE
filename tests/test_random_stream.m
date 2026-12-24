function test_random_stream(models)
% MXL, GMXL and LML seed their draws with EstimOpt.Seed1. The caller's random stream
% must be the same after the call as before it: a simulation study that draws data,
% estimates, draws again, ... must get different data in every replication. Before, the
% functions left the global stream seeded with Seed1, so everything the caller drew after
% an estimation was the same in every replication. (MIMIC, HMNL and HMXL:
% test_hybrid_random_stream.)
%
% For each model, with scrambled Sobol draws (Draws = 6, the default) and with
% pseudo-random draws (Draws = 1, taken from the global stream itself):
%   - the numbers the caller draws before, between and after two estimations, and after
%     one that stops with an error, are those it would have drawn without them;
%   - the two estimations are identical (the draws of the model are still seeded);
%   - a stream of the caller's own (here with one substream for each replication) is still
%     the global stream, the same object in the same state.
if nargin < 1, models = {'MXL','GMXL','LML'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
[I,R,E,O] = choices();
J = I; J.W = ones(E.NP+1,1); % weights of a wrong size stop the likelihood, after the draws are made
for m = cellstr(models)
    for draws = [6 1]
        F = E; F.Draws = draws;
        rng(20261224,'twister'); expected = rand(1,4);
        rng(20261224,'twister'); drawn = zeros(1,4);
        drawn(1) = rand; a = estimate(m{1},I,R,F,O); % the bounds of LML come from a quick MXL_d
        drawn(2) = rand; b = estimate(m{1},I,R,F,O);
        drawn(3) = rand; G = F;
        if strcmp(m{1},'LML'), G.Bounds = a.EstimOpt.Bounds'; end % given, so that LML itself stops and not the quick MXL_d (two attributes: a row of lower and a row of upper bounds)
        try, estimate(m{1},J,R,G,O); stopped = ''; catch problem, stopped = problem.message; end
        drawn(4) = rand;
        assert(contains(stopped,'incompatible sizes') && isequal(drawn,expected),'%s, Draws = %d: the caller''s random stream was changed (drew %s, expected %s).',...
            m{1},draws,mat2str(drawn,6),mat2str(expected,6));
        assert(isequal(a.bhat,b.bhat) && isequal(a.LL,b.LL),'%s, Draws = %d: two identical calls gave different results (LL %.10f and %.10f).',m{1},draws,a.LL,b.LL);
        own = RandStream('mrg32k3a','Seed',5); own.Substream = 3; before = RandStream.setGlobalStream(own); x = rand; at = own.State; %#ok<NASGU>
        estimate(m{1},I,R,F,O); now = RandStream.getGlobalStream; same = now == own && own.Substream == 3 && isequal(own.State,at); RandStream.setGlobalStream(before);
        assert(same,'%s, Draws = %d: the caller''s own stream is not the global stream any more, or its state was changed.',m{1},draws);
        fprintf('RANDOM_STREAM_PASS %s Draws = %d, LL %.6f\n',m{1},draws,a.LL);
    end
end
end

function [I,R,E,O] = choices()
% Simulated choices with two normal coefficients.
rng(8,'twister'); N = 40; T = 5; A = 3;
X = randn(A*T*N,2); who = repelem((1:N)',A*T); b = [1 .7]+randn(N,2)*.5;
[~,c] = max(reshape(sum(X.*b(who,:),2),A,T*N)-log(-log(rand(A,T*N))),[],1);
I = struct('Y',reshape(double((1:A)' == c),[],1),'Xa',X); E = struct('NP',N,'NCT',T,'NAlt',A,'NRep',30,'HessEstFix',1);
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'random_stream'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; O.OutputFcn = []; O.MaxIter = 3;
[~,R.MNL] = evalc('MNL(I,R,E,O)');
E.WTP_space = 0; E.FullCov = 0; E.Dist = [0 0]; E.NOrder = 2; E.NGrid = 50;
end

function r = estimate(model,I,R,E,O) %#ok<INUSD>
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = [];
[~,r] = evalc('feval(model,I,R,E,O)');
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end
