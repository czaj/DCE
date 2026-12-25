function test_output_fields(outDir)
% An estimation reports the files it wrote: Results.OutputFile (the .xlsx
% file), Results.OutputLog (the text log of the screen output) and, as the
% last lines of the screen output,
%   Results saved to: <full path>
%   Screen output saved to: <full path>
% Checked with MNL on simulated data: a relative output folder, the log, a
% second run, which keeps the file of the first one, a third one that replaces
% it (xlsOverwrite = 1), a second stage, which replaces the file of the first
% one and no other (none with xlsOverwrite = 0), an output folder that cannot be
% created, Display = 0,
% and a genOutput without the two names (an older Tools), with which the
% estimation must still finish. Needs Tools with printOutputLinks.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
here = pwd; hadDiary = strcmpi(get(0,'Diary'),'on'); oldDiary = get(0,'DiaryFile'); oldWarn = warning; oldPath = path;
cleanup = onCleanup(@() restore(here,hadDiary,oldDiary,oldWarn,oldPath)); %#ok<NASGU>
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

% a second run: the first file is kept and the new name is reported; the log holds
% the screen output and ends with the two lines
first = dir(xlsx); xlsx2 = fullfile(outDir,'results','MNL_results_fields(1).xlsx');
r1 = MNL(in,old,e,oo);
diary off                                                    % the log is complete once the diary is closed
logged = plain(printed(fileread(e.OutputLogFile)));
diary(e.OutputLogFile);                                      % continue it
assert(any(contains(logged,'LL at convergence')) && strcmp(logged{end-1},['Results saved to: ' xlsx2]) && ...
    strcmp(logged{end},['Screen output saved to: ' r.OutputLog]),'The log does not end with the two lines.');
now2 = dir(xlsx); assert(strcmp(r1.OutputFile,xlsx2) && isfile(xlsx2) && now2.datenum == first.datenum && now2.bytes == first.bytes,'The file of the first run was replaced by the second one (%s).',r1.OutputFile);
fprintf('OUTPUT_FIELDS_PASS the log ends with the two lines; the second run reports %s\n',r1.OutputFile);

% xlsOverwrite = 1: the first file is replaced
e2 = e; e2.xlsOverwrite = 1; e2.ProjectName = 'replaced'; other = fullfile(outDir,'results','MNL_results_replaced.xlsx');
[~,r2] = evalc('MNL(in,old,e2,oo)'); delete(other); copyfile(xlsx,other); before = dir(other); pause(1.1)
[txt,r2(2)] = evalc('MNL(in,old,e2,oo)'); L = plain(printed(txt)); after = dir(other);
assert(strcmp(r2(1).OutputFile,other) && strcmp(r2(2).OutputFile,other) && after.datenum > before.datenum && numel(dir(fullfile(outDir,'results','MNL_results_replaced*'))) == 1 && ...
    strcmp(L{end-1},['Results saved to: ' other]),'xlsOverwrite = 1: %s and %s',r2.OutputFile);
fprintf('OUTPUT_FIELDS_PASS xlsOverwrite = 1 replaces the file\n');

% The second stage of an estimation replaces the file of the first one. A run with another specification
% that was stopped before its first iteration and is started again does not
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; es = e; es.ProjectName = 'stage'; o1 = oo; o1.OutputFcn = @outputf; o2 = o1; o2.FunctionTolerance = 1e-9; o3 = o1; o3.OutputFcn = @stopped; s = old; ew = es; ew.WTP_space = 1; ew.WTP_matrix = 2; %#ok<NASGU>
[~,s.MNL] = evalc('MNL(in,s,es,o1)'); f1 = s.MNL.OutputFile; [txt,s.MNL] = evalc('MNL(in,s,es,o2)');
assert(strcmp(s.MNL.OutputFile,f1) && contains(txt,'This run replaces the file of the previous stage'),'The second stage wrote %s.',s.MNL.OutputFile);
stage2 = fileread(f1); id = ''; try, evalc('MNL(in,s,ew,o3)'); catch ex, id = ex.identifier; end
[txt,r6] = evalc('MNL(in,s,ew,o1)');
assert(strcmp(id,'test:stopped') && ~strcmp(r6.OutputFile,f1) && strcmp(fileread(f1),stage2) && ~contains(txt,'continues') && ~isequal(r6.b0_old,s.MNL.bhat),'A model in WTP-space, started again after it was stopped, wrote %s.',r6.OutputFile);
ek = es; ek.ProjectName = 'both'; ek.xlsOverwrite = 0; s = old; [~,s.MNL] = evalc('MNL(in,s,ek,o1)'); [txt,r7] = evalc('MNL(in,s,ek,o2)');
assert(isequal(r7.b0_old,s.MNL.bhat) && ~strcmp(r7.OutputFile,s.MNL.OutputFile) && contains(txt,'The existing file is kept'),'The second stage with xlsOverwrite = 0 wrote %s.',r7.OutputFile);
fprintf('OUTPUT_FIELDS_PASS a second stage replaces the file of the first one, but not with xlsOverwrite = 0; another specification does not\n');

% an output folder that cannot be created does not stop the estimation
fid = fopen(fullfile(outDir,'a file'),'w'); fclose(fid);
e3 = e; e3.OutputDir = fullfile(outDir,'a file','below');
lastwarn('');
[txt,r3] = evalc('MNL(in,old,e3,oo)'); L = plain(printed(txt)); [~,id] = lastwarn;
assert(max(abs(r3.bhat - r.bhat)) < 1e-4,'Estimates differ: %g',max(abs(r3.bhat - r.bhat)));        % the same maximum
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

% An older Tools, whose genOutput does not return the two names: the estimation
% finishes and returns the table, only the two fields are missing. A genOutput
% with one output, put first on the path, stands for the older Tools here; it
% passes the call on to the genOutput of the Tools under test.
older = fullfile(outDir,'older tools'); mkdir(older);
fid = fopen(fullfile(older,'genOutput.m'),'w');
fprintf(fid,'%s\n','function ResultsOut = genOutput(varargin)','% one output, as before 2026-12-24', ...
    'current = getappdata(0,''test_output_fields_genOutput'');','ResultsOut = current(varargin{:});','end');
fclose(fid);
setappdata(0,'test_output_fields_genOutput',@genOutput);     % bound to the genOutput of Tools before it is shadowed
addpath(older);
outputs = nargout('genOutput');
e5 = e; e5.ProjectName = 'older';
[~,r5] = evalc('MNL(in,old,e5,oo)');
rmpath(older); rmappdata(0,'test_output_fields_genOutput');
assert(outputs == 1 && nargout('genOutput') >= 3,'The stand-in for an older genOutput was not used.');
assert(~isfield(r5,'OutputFile') && ~isfield(r5,'OutputLog'),'Fields that an older Tools cannot give.');
assert(isequaln(r5.R_out(:,1),r.R_out(:,1)) && max(abs(r5.bhat - r.bhat)) < 1e-4 && ...
    isfile(fullfile(outDir,'results','MNL_results_older.xlsx')),'With an older genOutput the results are not as before.');
fprintf('OUTPUT_FIELDS_PASS a genOutput with one output (older Tools): estimation finishes, table returned, no new fields\n');
end

function stop = stopped(varargin), stop = false; error('test:stopped','stopped'); end %#ok<STOUT,INUSD>

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function L = printed(txt)
% the printed lines, without empty lines at the end
L = regexp(strtrim(txt),'\r?\n','split')';
end

function restore(here,hadDiary,oldDiary,oldWarn,oldPath)
diary off
cd(here);
path(oldPath);
if isappdata(0,'test_output_fields_genOutput'), rmappdata(0,'test_output_fields_genOutput'); end
warning(oldWarn);
if hadDiary, diary(oldDiary); end
end
