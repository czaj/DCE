function test_mnl_transformations()
% MNL with transformed attributes (NLTVariables): the likelihood against a direct computation and
% the analytical gradient against its finite differences, also at the parameters 0 and 2, which have
% their own formulas. Before, the gradient of a Yeo-Johnson parameter equal to 2 had the opposite
% sign for negative values of the attribute.
s = RandStream('mt19937ar','Seed',4); A = 3; T = 6; N = 40; K = 3; X = randn(s,A*T*N,K);
[~,c] = max(rand(s,A,T*N),[],1); Y = zeros(A*T*N,1); Y(sub2ind([A,T*N],c,1:T*N)) = 1; b = [.8;-.5;.4];
E = struct('RealMin',0,'NVarA',K,'NVarM',0,'NVarS',0,'WTP_space',0,'WTP_matrix',[],'NP',N,'NAlt',A,'NCTMiss',T*ones(N,1), ...
    'NVarNLT',2,'NLTVariables',[1;2],'NLTType',2,'NumGrad',0,'ExpB',[],'mCT',0);
for type = 1:2
    E.NLTType = type; Z = X; if type == 1, Z(:,1:2) = abs(Z(:,1:2))+.1; end
    for lambda = [.7 0 2 1.3;1.6 2 0 2]
        B = [b;lambda]; [f,g] = LL_mnl(Y,Z,zeros(A*T*N,0),zeros(A*T*N,0),E,B); f = f(:);
        W = Z; for k = 1:2, W(:,k) = arrayfun(@(x) transformed(x,lambda(k),type),Z(:,k)); end
        v = reshape(W*b,A,[]); direct = sum(reshape(Y,A,[]).*(v-log(sum(exp(v),1))),1)';
        assert(max(abs(f-direct)) < 1e-10,'NLTType %d, parameters %s: likelihood differs by %.2g.',type,mat2str(lambda'),max(abs(f-direct)));
        J = zeros(size(g)); h = 1e-4;
        for k = 1:numel(B)
            e = zeros(size(B)); e(k) = h;
            J(:,k) = reshape(LL_mnl(Y,Z,zeros(A*T*N,0),zeros(A*T*N,0),E,B+e)-LL_mnl(Y,Z,zeros(A*T*N,0),zeros(A*T*N,0),E,B-e),[],1)/(2*h);
        end
        gap = max(abs(g-J),[],1);
        assert(max(gap) < 1e-6,'NLTType %d, parameters %s: gradient differs from finite differences by %s.',type,mat2str(lambda'),mat2str(gap,2));
        fprintf('MNL_TRANSFORMATION_PASS NLTType %d, parameters %s: likelihood %.1e, gradient %.1e\n',type,mat2str(lambda'),max(abs(f-direct)),max(gap));
    end
end
end

function t = transformed(x,lambda,type)
if type == 1 % Box-Cox
    if lambda == 0, t = log(x); else, t = (x^lambda-1)/lambda; end
elseif x >= 0 % Yeo-Johnson
    if lambda == 0, t = log1p(x); else, t = ((1+x)^lambda-1)/lambda; end
elseif lambda == 2
    t = -log1p(-x);
else
    t = -((1-x)^(2-lambda)-1)/(2-lambda);
end
end
