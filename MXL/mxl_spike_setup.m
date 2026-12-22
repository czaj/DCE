function [idx,at,inMass,held] = mxl_spike_setup(opt)
%MXL_SPIKE_SETUP Which MXL coefficients have an estimated probability mass.
%
% Syntax:   [idx,at,inMass,held] = mxl_spike_setup(EstimOpt)
%
% Reads EstimOpt.Spike (0/1 per attribute) and EstimOpt.SpikeAt (location of
% the mass on the scale of the coefficient, default 0) and lists the 2^J
% patterns of J masses:
%    idx    - 1 x J, attributes with a mass; empty when the option is off
%    at     - 1 x J, location of each mass
%    inMass - J x 2^J logical, true when mass j is active in pattern m; the
%             first pattern is the one with no mass active
%    held   - NVarA x 2^J, the value a coefficient is held at in pattern m,
%             NaN when it follows its continuous distribution
%
% The single place that defines the order of the masses, which is also the
% order of their logits at the end of the parameter vector.
idx = [];
at = [];
inMass = false(0,1);
held = [];
if ~isfield(opt,'Spike') || ~any(opt.Spike), return; end
idx = find(opt.Spike(:)');
J = numel(idx);
at = zeros(1,J);
if isfield(opt,'SpikeAt') && ~isempty(opt.SpikeAt)
    if isscalar(opt.SpikeAt), at(:) = opt.SpikeAt; else, at(:) = opt.SpikeAt(idx); end
end
if nargout < 3, return; end
inMass = mod(floor((0:2^J-1)./2.^(0:J-1)'),2) == 1;
held = NaN(opt.NVarA,2^J);
rows = NaN(J,2^J);
location = repmat(at(:),1,2^J);
rows(inMass) = location(inMass);
held(idx,:) = rows;
end
