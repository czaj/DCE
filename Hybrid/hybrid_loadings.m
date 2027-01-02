function [E,b0,check] = hybrid_loadings(model,INPUT,E,b0)
% Latent variables with one indicator, before the estimation of MIMIC, HMNL, HMXL and HLC: loadings that no data can determine are held.
%
%   [EstimOpt,b0,check] = hybrid_loadings(model,INPUT,EstimOpt,b0)
%
%   EstimOpt.IndicatorReliability   the share of the variance of the answer that is the latent variable, the rest being measurement error. It sets the loading of
%                                   a latent variable with one indicator: sqrt(r/(1-r)) for an ordered indicator, sqrt(r) standard deviations of the answer in an OLS equation
%                                   [] (default): 0.5, which is a loading of 1 for an ordered indicator, and only where the data cannot determine the loading (hybrid_identification.m)
%                                   above 0: for all latent variables with one indicator; one number, or one for each latent variable
%                                   0: nothing is held, there is only the warning
%
%   b0      starting values, one set in every column: the loading gets its value and keeps its sign; the interactions with the latent variable are
%           changed so that what the data tell, the effect of one standard deviation of the answer, stays the same. BActive holds the loading
%   check   the result of hybrid_identification.m and: Held, one row for every loading that is held (latent variable, indicator, loading, reliability, 1 if the data could not
%           determine it); Assumed, latent variables with one indicator whose loading is estimated; Rows for the results file
%
% The fit does not depend on the value of the reliability where the data cannot determine the loading, as long as the coefficients keep a random part of their own (in HLC
% it does a little, because the class probabilities are not linear in the latent variables). The sizes of the interactions do: they are proportional to 1/sqrt(r), while their signs, their z statistics and the product of interaction and sqrt(r) stay the same.
check = []; L = E.NLatent; J = size(INPUT.Xmea,2); if L == 0 || J == 0, return, end
r = []; if isfield(E,'IndicatorReliability'), r = E.IndicatorReliability; end, given = ~isempty(r); if ~given, r = .5; end
if ~isnumeric(r) || ~any(numel(r) == [1 L]) || any(~(r >= 0 & r < 1)), error([model ':IndicatorReliability'],'EstimOpt.IndicatorReliability must be one number, or one for each latent variable, from 0 to less than 1; it is %s.',mat2str(r)), end
r = repmat(r(:),L/numel(r),1); Xstr = INPUT.Xstr; Xexp = zeros(size(Xstr,1),0); if E.NVarMeaExp > 0, Xexp = INPUT.Xmea_exp; end, Xm = zeros(size(Xstr,1),0);
switch model
    case 'HLC', Xm = INPUT.XXc;
    case {'HMNL','HMXL'}
        if E.NVarM > 0 && E.mCT == 0, Xm = INPUT.Xm; if strcmp(model,'HMXL'), Xm = Xm'; end
        elseif E.NVarM > 0, n = size(INPUT.Xm,1); Xm = reshape(permute(INPUT.Xm,[1 3 2]),[],E.NVarM); Xstr = repelem(Xstr,n,1); Xexp = repelem(Xexp,n,1); end
end
if ~isfield(E,'BActive') || isempty(E.BActive), E.BActive = ones(1,size(b0,1)); end
try, check = hybrid_identification(model,E,b0(:,1),Xm,Xstr,Xexp,INPUT.Xmea); catch problem % the estimation does not depend on it
    if E.Display ~= 0, fprintf('The check whether the data can determine the loadings of the latent variables stopped with an error: %s\n',problem.message), end, return
end
type = E.MeaSpecMatrix(:)'; if isscalar(type), type = repmat(type,1,J); end, n = size(check.Single,1); needed = false(n,1); needed(check.Hold) = true;
names = compose("LV %d",(1:L)'); if ~strcmp(model,'HLC') && isfield(E,'NamesLV') && numel(E.NamesLV) == L, names = strtrim(string(E.NamesLV(:))); end % HLC keeps other names there
asked = string((1:J)'); if isfield(E,'NamesMea') && numel(E.NamesMea) == J, asked = strtrim(string(E.NamesMea(:))); end
check.Held = zeros(0,5); check.Assumed = zeros(0,1); check.Rows = cell(0,2); open = 0;
for i = 1:n
    at = check.Single(i,1); l = check.Single(i,2); j = check.Single(i,3);
    if r(l) == 0 || ~(given || needed(i)), if needed(i), open = open+1; check.LeftLatent = union(check.LeftLatent,l); else, check.Assumed(end+1,1) = l; end, continue, end
    old = b0(at,:); noise = 1; if type(j) == 1, noise = pi/sqrt(3); end, value = sqrt(r(l)/(1-r(l)))*noise; % standard deviation of the error
    if type(j) == 0 % the unit of the answer is known: its standard deviation, without what covariates explain
        y = INPUT.Xmea(:,j); x = ones(numel(y),1); if E.NVarMeaExp > 0 && E.MeaExpMatrix(j) ~= 0, x = [x,INPUT.Xmea_exp]; end, use = all(isfinite([y,x]),2); [q,~] = qr(x(use,:),'econ'); s = sqrt(mean((y(use)-q*(q'*y(use))).^2));
        sigma = at+size(x,2); noise = exp(b0(sigma,:)); value = sqrt(r(l))*s; b0(sigma,:) = log(sqrt(1-r(l))*s);
    elseif type(j) == 2 % the thresholds and the effects of the covariates are in units of the error
        w = E.NVarMeaExp*(E.MeaExpMatrix(j) ~= 0); cuts = numel(unique(INPUT.Xmea(~isnan(INPUT.Xmea(:,j)),j)))-1; unit = sqrt((1+value^2)./(1+old.^2));
        b0(at+(1:w+1),:) = b0(at+(1:w+1),:).*unit; b0(at+w+(2:cuts),:) = b0(at+w+(2:cuts),:)+log(unit);
    end
    side = sign(old); side(side == 0) = 1; b0(at,:) = side*value; E.BActive(at) = 0; check.Held(end+1,:) = [l,j,value,r(l),needed(i)];
    rows = links(model,E,l); b0(rows,:) = b0(rows,:).*max(abs(old)./sqrt(old.^2+noise.^2),.1)/sqrt(r(l)); % what the data tell stays as it was
end

what = 'Interactions'; if strcmp(model,'MIMIC'), what = 'Loadings'; elseif strcmp(model,'HLC'), what = 'Effects on the classes'; end
for need = [1 0]
    h = check.Held(check.Held(:,5) == need,:); if isempty(h), continue, end
    list = strjoin(names(h(:,1))+" ("+asked(h(:,2))+")",', '); value = strjoin(unique(compose("%.3g",h(:,3)),'stable'),', '); share = strjoin(unique(compose("%g",h(:,4)),'stable'),', '); factor = strjoin(unique(compose("%.2f",sqrt(h(:,4))),'stable'),', ');
    text = ''; if need, text = ', which no data can tell,'; end, effect = ''; if ~strcmp(model,'MIMIC'), effect = sprintf('. %s x %s = effects of one SD of the answer',what,factor); end
    check.Rows(end+1,:) = {'One indicator',sprintf('%s: loading%s held at %s (assumed reliability of the answer %s)%s',list,text,value,share,effect)};
    if need
        text = ''; if ~strcmp(model,'MIMIC'), text = sprintf('Multiplied by %s they are the effects of one standard deviation of the answer, which the data tell. ',factor); end
        if strcmp(model,'MIMIC'), what = 'structural coefficients'; else, what(1) = lower(what(1)); end, word = 'do not'; if strcmp(model,'HLC'), word = 'hardly'; end % the class probabilities are not linear in the latent variable
        same = sprintf('The fit, the signs and the significance of the %s %s depend on this value, their sizes do. ',what,word);
        if strcmp(model,'MIMIC') && size(Xstr,2) == 0, same = 'The fit does not depend on this value. '; end
        warning([model ':OneIndicator'],['%s: latent variables with one indicator whose loading cannot be estimated: %s. Nothing in the model tells how much of the answer is the latent variable and how much is measurement error. ', ...
            'The loading is held at %s, which means that a share of %s of the variance of the answer is the latent variable (EstimOpt.IndicatorReliability). %s%s', ...
            'See "How many indicators" in Hybrid/README.md.'],model,list,value,share,same,text)
    elseif E.Display ~= 0, fprintf('%s.\n',check.Rows{end,2})
    end
end
if check.Left+open > 0
    about = names(check.LeftLatent); if isempty(about), about = names; end, about = strjoin(about,', ');
    check.Rows(end+1,:) = {'Not identified',sprintf('%d combination(s) of the parameters of %s, which no data can tell',check.Left+open,about)};
    warning([model ':NotIdentified'],['%s: no data can tell %d combination(s) of the parameters of %s (loadings, interactions, structural coefficients, covariance factor). The estimates of these parameters depend on starting values and draws, and their ', ...
        'standard errors mean nothing. Hold some of them (EstimOpt.BActive and starting values) or use more indicators. See "How many indicators" in Hybrid/README.md.'],model,check.Left+open,about)
end
if ~isempty(check.Assumed)
    why = 'the coefficients vary with the latent variables only'; if size(Xstr,2) > 0, why = 'the covariates in Xstr change the coefficients through the latent variable only'; elseif strcmp(model,'HMXL') && E.FullCov == 0, why = 'the coefficients have no other correlation (FullCov = 1 would allow it)'; end
    text = sprintf('%s: one indicator; the loading is estimated from the assumption that %s',strjoin(names(check.Assumed),', '),why);
    check.Rows(end+1,:) = {'One indicator',text}; if E.Display ~= 0, fprintf('%s. See "How many indicators" in Hybrid/README.md.\n',text), end
end
end

function rows = links(model,E,l)
% numbers of the parameters that multiply latent variable l in the choices: the interactions, or its effects on the classes, and its effect on scale
rows = zeros(1,0); K = E.NVarA;
if strcmp(model,'HLC'), rows = K*E.NClass+E.NVarC+l+(0:E.NClass-2)*(E.NVarC+E.NLatent);
elseif ~strcmp(model,'MIMIC')
    at = hybrid_lv_indices(model,E); rows = at((l-1)*K+(1:K)); if isfield(E,'ScaleLV') && E.ScaleLV == 1, rows = [rows,at(end)+E.NVarS-E.NLatent+l]; end
end
end
