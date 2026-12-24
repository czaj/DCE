function [used,first] = hybrid_used_rows(MissingInd,rowsP)
% Rows of the long data from which MIMIC, HMNL and HMXL read the variables that describe
% a respondent (Xstr, Xmea, Xmea_exp): rows with MissingInd == 0 only. The rows of a
% choice task without an answer may hold NaN, or anything else, in every column.
%   rowsP  rows of one respondent, NAlt*NCT
%   used   true for the rows that count (all rows of a respondent who has none with
%          MissingInd == 0)
%   first  index of the first of them for every respondent
used = reshape(MissingInd(:) == 0,rowsP,[]);
used(:,~any(used,1)) = true;
[~,first] = max(used,[],1);
first = first(:)+(0:size(used,2)-1)'*rowsP;
used = used(:);
end
