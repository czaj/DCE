function test_mdcev_random_stream
% MMDCEV seeds its draws with EstimOpt.Seed1, and MMDCEV_demand and MDCEV_demand seed theirs
% (MMDCEV_demand makes the draws of the model again; with EstimOpt.SobolLayout = 'global' the
% error draws of both use the global stream too). The caller's random stream must be the same
% after a call as before it: a simulation study that draws new data, estimates, draws again, ...
% must get different data in every replication. Before the fix the global stream was left
% seeded, so everything the caller drew repeated from the second replication on.
%   - The numbers the caller draws before, between and after the calls are the ones it would
%     have drawn without them, for draws taken from the global stream itself (Draws = 1, 2),
%     Halton draws and scrambled Sobol draws of both layouts;
%   - a caller with a stream of its own as the global one (e.g. one substream for each
%     replication) keeps it: the global stream is still the caller's object;
%   - two identical calls give identical results (the draws of the model are still seeded).
% Data of vce_fixture, one iteration, CPU, no files.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
stream = RandStream.getGlobalStream; restoreStream = onCleanup(@() RandStream.setGlobalStream(stream)); %#ok<NASGU>
O = optimset('Algorithm','quasi-newton','GradObj','on','MaxIter',1,'Display','off');
for m = {'MMDCEV','MDCEV'}
    [I,E,R] = entry(m{1});
    for s = {{1,'respondent'},{2,'respondent'},{4,'respondent'},{6,'respondent'},{6,'global'}}
        E.Draws = s{1}{1}; E.SobolLayout = s{1}{2}; name = sprintf('%s, Draws = %d, %s layout',m{1},s{1}{:});
        rng(20261224,'twister'); expected = rand(1,4);
        rng(20261224,'twister'); drawn = zeros(1,4);
        drawn(1) = rand; [r1,D1] = run(m{1},I,R,E,O);
        drawn(2) = rand; [r2,D2] = run(m{1},I,R,E,O);
        drawn(3) = rand; evalc([m{1} '_demand(r2,[])']);
        drawn(4) = rand;
        assert(isequal(drawn,expected),'%s: the caller''s random stream was changed (drew %s, expected %s).',name,mat2str(drawn,6),mat2str(expected,6));
        assert(isequal(r1.bhat,r2.bhat) && isequal(r1.LL,r2.LL) && isequal(D1,D2),'%s: two identical calls gave different results.',name);
        own = RandStream('mrg32k3a','Seed',1); RandStream.setGlobalStream(own); own.Substream = 2; x = rand(1,2); own.Substream = 2; y = zeros(1,2);
        y(1) = rand; run(m{1},I,R,E,O); y(2) = rand;
        assert(isequal(x,y) && RandStream.getGlobalStream == own,'%s: the caller''s own stream is no longer the global one.',name);
    end
    fprintf('%s_RANDOM_STREAM_PASS\n',m{1});
end
fprintf('test_mdcev_random_stream passed\n');
end

function [r,D] = run(model,I,R,E,O)
global B_backup %#ok<GVMIS>
B_backup = []; [~,r] = evalc([model '(I,R,E,O)']); [~,D] = evalc([model '_demand(r,[])']);
end

function [I,E,R] = entry(model)
% Fixture of the likelihood tests in the layout of the public functions: NAlt*NCT*NP rows.
c = vce_fixture(model,2,0,0,0,6,8,3,3); E = c.opt; I = c.data;
I.Y = I.Y(:); I.priceMat = I.priceMat(:); I.I = 2000*ones(numel(I.Y),1);
if strcmp(model,'MMDCEV'), I.Xa = reshape(permute(I.Xa,[1 3 2]),E.NAlt*E.NCT*E.NP,E.NVarA); I = rmfield(I,'err'); end
I = rmfield(I,{'Xm','Xu'});
E.Display = 0; E.ConstVarActive = 0; E.HessEstFix = 1; E.Seed1 = 123; E.Seed2 = 456; E.NSim = 8;
R = struct(model,struct('b0',c.b)); R.([model '_d']) = R.(model);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end
