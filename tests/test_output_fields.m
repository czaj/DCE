function test_output_fields(outDir)
% An estimation reports the files it wrote: Results.OutputFile (the .xlsx
% file), Results.OutputLog (the text log of the screen output) and, as the
% last lines of the screen output,
%   Results saved to: <full path>
%   Screen output saved to: <full path>
% Checked with MNL on simulated data: a relative output folder, the log, a
% second run with xlsOverwrite = 0, an output folder that cannot be created
% and Display = 0. Needs Tools with printOutputLinks.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
here = pwd; hadDiary = strcmpi(get(0,'Diary'),'on'); oldDiary = get(0,'DiaryFile'); oldWarn = warning;
cleanup = onCleanup(@() restore(here,hadDiary,oldDiary,oldWarn)); %#ok<NASGU>
diary off
cd(outDir); outDir = pwd;

rng(20261224,'twister');
NP = 60; NCT = 4; NAlt = 3;
X = randn(NP*NCT*NAlt,2);
V = reshape(X*[0.8;-0.5],NAlt,[]);
P = exp(V)./sum(exp(V),1);
U = rand(1,NP*NCT);
choice = 1 + (U > P(1,:)) + (U > sum(P(1:2,:),1));
Y = zeros(NAlt,NP*NCT);
Y(sub2ind(size(Y),choice,1:NP*NCT)) = 1;
I = struct('Y',Y(:),'Xa',X); %#ok<NASGU>
e = struct('NAlt',NAlt,'NCT',NCT,'NP',NP,'RobustStd',0,'HessEstFix',4,'Display',1, ...
    'ProjectName','fields','OutputDir','results');           % a folder relative to the current one
[~,in,old,e,oo] = evalc('DataCleanDCE(I,e)'); oo.Display = 'off';
plain = @(s) s;                                               % batch mode: the lines are checked exactly
if usejava('desktop')                                        % the paths may be hyperlinks there
    plain = @(s) regexprep(s,'<a href="[^"]*">|</a>','');
end

% the fields, and the last two lines of the output
[txt,r] = evalc('MNL(in,old,e,oo)'); L = plain(printed(txt));
xlsx = fullfile(outDir,'results','MNL_results_fields.xlsx');
assert(ischar(r.OutputFile) && strcmp(r.OutputFile,xlsx) && isfile(xlsx),'OutputFile: %s',r.OutputFile);
assert(ischar(r.OutputLog) && strcmp(r.OutputLog,e.OutputLogFile) && isfile(r.OutputLog) && ...
    strcmpi(get(0,'Diary'),'on') && strcmp(r.OutputLog,get(0,'DiaryFile')),'OutputLog: %s',r.OutputLog);
assert(strncmp(r.OutputLog,fullfile(outDir,'results'),numel(fullfile(outDir,'results'))),'The log is not a full path: %s',r.OutputLog);
assert(strcmp(L{end-1},['Results saved to: ' xlsx]) && strcmp(L{end},['Screen output saved to: ' r.OutputLog]), ...
    'Last lines: %s | %s',L{end-1},L{end});
assert(isequal(size(r.R_out,2) > 1,true) && ~isempty(r.R_out));
fprintf('OUTPUT_FIELDS_PASS file %s, log %s\n',r.OutputFile,r.OutputLog);

% the log holds the screen output and ends with the two lines
r1 = MNL(in,old,e,oo); %#ok<NASGU>
diary off                                                    % the log is complete once the diary is closed
logged = plain(printed(fileread(e.OutputLogFile)));
diary(e.OutputLogFile);                                      % continue it
assert(any(contains(logged,'LL at convergence')) && strcmp(logged{end-1},['Results saved to: ' xlsx]) && ...
    strcmp(logged{end},['Screen output saved to: ' r.OutputLog]),'The log does not end with the two lines.');
fprintf('OUTPUT_FIELDS_PASS the log ends with the two lines\n');

% xlsOverwrite = 0: the first file is kept and the new name is reported
e2 = e; e2.xlsOverwrite = 0;
[txt,r2] = evalc('MNL(in,old,e2,oo)'); L = plain(printed(txt));
xlsx2 = fullfile(outDir,'results','MNL_results_fields(1).xlsx');
assert(strcmp(r2.OutputFile,xlsx2) && isfile(xlsx2) && isfile(xlsx) && strcmp(L{end-1},['Results saved to: ' xlsx2]),'%s',r2.OutputFile);
fprintf('OUTPUT_FIELDS_PASS xlsOverwrite = 0 reports %s\n',r2.OutputFile);

% an output folder that cannot be created does not stop the estimation
fid = fopen(fullfile(outDir,'a file'),'w'); fclose(fid);
e3 = e; e3.OutputDir = fullfile(outDir,'a file','below');
lastwarn('');
[txt,r3] = evalc('MNL(in,old,e3,oo)'); L = plain(printed(txt)); [~,id] = lastwarn;
assert(max(abs(r3.bhat - r.bhat)) < 1e-4,'Estimates differ: %g',max(abs(r3.bhat - r.bhat)));        % the same maximum (the start differs: B_backup)
assert(ischar(r3.OutputFile) && isempty(r3.OutputFile) && strcmp(id,'writeResultsXlsx:ExportFailed'),'OutputFile [%s], last warning %s',r3.OutputFile,id);
assert(~any(contains(L,'Results saved to:')) && strcmp(L{end},['Screen output saved to: ' r.OutputLog]) && strcmp(r3.OutputLog,r.OutputLog));
diary off
e4 = struct('NAlt',NAlt,'NCT',NCT,'NP',NP,'RobustStd',0,'HessEstFix',4,'Display',1, ...
    'ProjectName','fields','OutputDir',fullfile(outDir,'a file','below'));
lastwarn('');
[txt4,in4,old4,e4,oo4] = evalc('DataCleanDCE(I,e4)'); oo4.Display = 'off';
[~,r4] = evalc('MNL(in4,old4,e4,oo4)');
assert(strcmp(e4.OutputDir,fullfile(outDir,'output')) && contains(txt4,'Warning'),'No redirection: OutputDir %s; printed: %s',e4.OutputDir,txt4);
assert(strcmp(r4.OutputFile,fullfile(outDir,'output','MNL_results_fields.xlsx')) && isfile(r4.OutputFile) && isfile(r4.OutputLog),'OutputFile [%s], OutputLog [%s]',r4.OutputFile,r4.OutputLog);
assert(max(abs(r4.bhat - r.bhat)) < 1e-4);
diary off
fprintf('OUTPUT_FIELDS_PASS an output folder that cannot be created: results returned, output redirected to %s\n',e4.OutputDir);

% Display = 0: no file, no fields, no lines
e0 = e; e0.Display = 0; e0.ProjectName = 'quiet';
[txt,r0] = evalc('MNL(in,old,e0,oo)');
assert(~isfield(r0,'OutputFile') && ~isfield(r0,'OutputLog') && isempty(r0.R_out) && ~contains(txt,'saved to:') && ...
    ~isfile(fullfile(outDir,'results','MNL_results_quiet.xlsx')));
fprintf('OUTPUT_FIELDS_PASS Display = 0 writes and reports nothing\n');
end

function L = printed(txt)
% the printed lines, without empty lines at the end
L = regexp(strtrim(txt),'\r?\n','split')';
end

function restore(here,hadDiary,oldDiary,oldWarn)
diary off
cd(here);
warning(oldWarn);
if hadDiary, diary(oldDiary); end
end
