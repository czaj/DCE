function [effects,rows] = hybrid_answer_effects(model,Results,E,INPUT)
% What the data tell about a latent variable with one indicator: the change of the coefficients that goes with one standard deviation of the answer. After the estimation.
%
%   [effects,rows] = hybrid_answer_effects(model,Results,EstimOpt,INPUT)
%
%   Results   bhat, ihess and Identification (from hybrid_loadings.m)
%   INPUT     as the model has it at the end: Xstr and Xmea with one row for each respondent
%
%   effects   [] without such a latent variable, and in MIMIC and HLC; otherwise
%               Latent, Indicator   the latent variables with one indicator, and their indicators (OLS, ordered probit or two categories)
%               Effects, Std, P     coefficients x latent variables; with ScaleLV = 1 the last row is the effect on scale. Of a lognormal coefficient: on its logarithm
%               Multiplier          interactions x Multiplier = Effects (with FullCov = 2 the covariance with the random part of the coefficient comes on top)
%               Names, Heads        names of the rows and of the columns
%               Details             the same numbers in the four columns of a results table for every latent variable
%   rows      the rows about these latent variables for the results file
%
% How much of a single answer is the latent variable and how much is error is an assumption, and the loading l and the interaction g depend on it. What does not depend on it
% is the covariance of a coefficient with the answer among respondents with the same covariates. Divided by the standard deviation of the answer among them it is the
% change of the coefficient that goes with one standard deviation of the answer: g*l*s/sqrt(l^2*s+v), where v is the variance of the error (sigma^2 in an OLS equation, 1 in an ordered
% probit, pi^2/3 in a logit) and s the share of the variance of the latent variable that the covariates in Xstr leave (1 without them). Its sign is that of the relation with the
% answer, whatever the sign of the loading. Standard errors by the delta method from ihess: a loading that is held adds nothing, one that is estimated does.
effects = []; rows = cell(0,2); if isempty(Results.Identification), return, end
try, [effects,rows] = calculate(model,Results,E,INPUT,Results.Identification); catch problem % the results of the estimation do not depend on it
    rows = {'One indicator',sprintf('the effects of one SD of the answer were not calculated: %s',problem.message)};
end
end

function [effects,rows] = calculate(model,Results,E,INPUT,check)
effects = []; rows = cell(0,2);
L = E.NLatent; J = size(INPUT.Xmea,2); D = E.NVarStr; M = 0; if strcmp(model,'HLC'), M = E.NVarC; elseif ~strcmp(model,'MIMIC'), M = E.NVarM; end
at = hybrid_places(model,E,M,D,E.NVarMeaExp,INPUT.Xmea); x = Results.bhat(:); l = zeros(0,1); j = zeros(0,1); K = size(at.G,1);
for k = 1:L
    i = find(E.MeaMatrix(k,:) == 1); if ~isscalar(i) || sum(E.MeaMatrix(:,i) == 1) > 1, continue, end
    if at.Type(i) == 0 || at.Type(i) == 2 || (at.Type(i) == 1 && numel(unique(INPUT.Xmea(~isnan(INPUT.Xmea(:,i)),i))) == 2), l(end+1,1) = k; j(end+1,1) = i; end %#ok<AGROW>
end
Sx = zeros(D); if D > 0, Sx = cov(INPUT.Xstr,1); end, n = numel(l); loading = at.load(sub2ind([L J],l,j)); sigma = at.sigma(j)'; fixed = ones(n,1); fixed(at.Type(j) == 1) = pi^2/3; together = strcmp(model,'HMXL') && E.FullCov == 2;
names = compose("LV %d",(1:L)'); if ~strcmp(model,'HLC') && isfield(E,'NamesLV') && numel(E.NamesLV) == L, names = strtrim(string(E.NamesLV(:))); end % HLC keeps other names there
asked = string((1:J)'); if isfield(E,'NamesMea') && numel(E.NamesMea) == J, asked = strtrim(string(E.NamesMea(:))); end, plain = asked == string((1:J)'); asked(plain) = "indicator "+asked(plain);

if n > 0 && any(strcmp(model,{'HMNL','HMXL'}))
    value = answer(x); value(value == 0) = 0; slopes = zeros(numel(value),numel(x)); % no -0
    for p = 1:numel(x), y = x; y(p) = y(p)+1e-30i; slopes(:,p) = reshape(imag(answer(y)),[],1)/1e-30; end
    variance = sum((slopes*Results.ihess).*slopes,2); unknown = ~(variance > 0); % held at zero by LVMatrix, or no standard errors at all
    if isfield(E,'BLimit') && numel(E.BLimit) == numel(x), unknown = unknown | any(slopes(:,E.BLimit(:) == 1) ~= 0,2); end % depends on a parameter without curvature
    if isfield(Results,'Weak') && ~isempty(Results.Weak.Curvature), unknown = unknown | sum((slopes*Results.Weak.Directions).^2,2) > Results.Weak.Share*variance; end % as importance_results.m
    variance(unknown) = NaN; se = reshape(sqrt(variance),size(value)); p = reshape(pv(value(:),se(:)),size(value));
    lines = strtrim(string(E.NamesA(:))); logs = E.Dist(:) == 1; lines(logs) = lines(logs)+" (log)"; if ~isempty(at.bs), lines(end+1,1) = "Scale"; end
    details = zeros(size(value,1),4*n); details(:,1:4:end) = value; details(:,3:4:end) = se; details(:,4:4:end) = p;
    effects = struct('Latent',l,'Indicator',j,'Multiplier',multiplier(x),'Effects',value,'Std',se,'P',p,'Names',{cellstr(lines)},'Heads',{cellstr(names(l)+": "+asked(j))},'Details',details);
end

for need = [1 0]
    h = check.Held(check.Held(:,5) == need,:); if isempty(h), continue, end
    text = ''; if need, text = ', which no data can tell,'; end
    rows(end+1,:) = {'One indicator',sprintf('%s: loading%s held at %s (assumed reliability of the answer %s)%s',strjoin(names(h(:,1))+" ("+asked(h(:,2))+")",', '),text,several("%.3g",h(:,3)),several("%g",h(:,4)),times(h(:,1)))}; %#ok<AGROW>
end
if ~isempty(check.Assumed), rows(end+1,:) = {'One indicator',sprintf('%s: the loading is estimated from the assumption that %s%s',strjoin(names(check.Assumed),', '),check.Why,times(check.Assumed))}; end
if check.Open > 0, rows(end+1,:) = {'Not identified',sprintf('%d combination(s) of the parameters of %s, which no data can tell',check.Open,strjoin(names(check.LeftLatent),', '))}; end

    function m = answer(x) % coefficients x latent variables with one indicator
        [w,F] = multiplier(x); g = reshape(x(at.G),K,L); if ~isempty(at.bs), g = [g;reshape(x(at.bs),1,L)]; end
        if ~together, m = g(:,l).*w; return, end
        C = eye(K+L); C(1:K,1:K) = 0; C(at.Place) = x(at.V); C(K+1:end,:) = C(K+1:end,:)./sqrt(sum(C(K+1:end,:).^2,2)).*sqrt(F); % the latent variables are correlated with each other and with the random parts of the coefficients
        b = g*C(K+1:end,:); b(1:K,:) = b(1:K,:)+C(1:K,:); m = b*C(K+l,:).'.*(w./F(l).');
    end
    function [w,F] = multiplier(x) % F: the share of the variance of every latent variable that the covariates leave
        a = reshape(x(at.A),D,L); F = 1./(1+sum(a.*(Sx*a),1)).'; v = fixed; own = sigma > 0; v(own) = exp(2*x(sigma(own))); w = reshape(x(loading).*F(l)./sqrt(x(loading).^2.*F(l)+v),1,n);
    end
    function text = times(which) % how the sizes of the interactions are to be read
        text = ''; [~,i] = ismember(which,l); w = multiplier(x); w = w(i(i > 0)); if strcmp(model,'MIMIC') || together || isempty(w), return, end
        what = 'Interactions'; if strcmp(model,'HLC'), what = 'Effects on the classes'; end, text = sprintf('. %s x %s = effects of one SD of the answer',what,several("%.2f",w));
    end
end

function text = several(form,x), text = strjoin(unique(compose(form,x(:)),'stable'),', '); end
