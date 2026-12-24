function test_hybrid_random_stream
% MIMIC, HMNL and HMXL seed their draws with EstimOpt.Seed1. The caller's random
% stream must be the same after the call as before it: a simulation study that
% draws new data, estimates, draws again, ... must get different data in every
% replication. Before the fix the functions left the global stream seeded with
% Seed1, so everything the caller drew after the first call repeated from the
% second replication on (rng(Seed1) without putting the stream back).
%
% For each model, with scrambled Sobol draws (Draws = 6, the default) and with
% pseudo-random draws (Draws = 1, taken from the global stream itself):
%   - the numbers the caller draws before, between and after two estimations are
%     the numbers it would have drawn without the estimations;
%   - the two estimations are identical (the draws of the model are still seeded).
% Data of hybrid_public_fixture, one iteration.
global B_backup %#ok<GVMIS>
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for m = {'MIMIC','HMNL','HMXL'}
    for draws = [6 1]
        F = hybrid_public_fixture(m{1});
        E = F.EstimOpt; E.OutputDir = tempdir; E.Draws = draws;
        [~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
        O.MaxIterations = 1; O.Display = 'off'; O.OutputFcn = [];
        R.(F.field).b0 = F.b0;
        rng(20261224,'twister'); expected = rand(1,3);
        rng(20261224,'twister'); drawn = zeros(1,3);
        drawn(1) = rand;
        B_backup = [];
        [~,r1] = evalc('feval(F.model,I,R,E,O)');
        drawn(2) = rand;
        B_backup = [];
        [~,r2] = evalc('feval(F.model,I,R,E,O)');
        drawn(3) = rand;
        B_backup = [];
        assert(isequal(drawn,expected),'%s, Draws = %d: the caller''s random stream was changed (drew %s, expected %s).',...
            m{1},draws,mat2str(drawn,6),mat2str(expected,6));
        assert(isequal(r1.bhat,r2.bhat) && isequal(r1.LL,r2.LL),'%s, Draws = %d: two identical calls gave different results (LL %.10f and %.10f).',...
            m{1},draws,r1.LL,r2.LL);
        fprintf('HYBRID_RANDOM_STREAM_PASS %s Draws = %d, LL %.6f\n',m{1},draws,r1.LL);
    end
end
end
