function test_hybrid_auto
% hybrid_likelihood on the CPU and the GPU: the same values, the backend that was asked for,
% and the CPU without a message where the Parallel Computing Toolbox is not installed.
hasGPU = gpuDeviceCount('available') > 0;
if hasGPU, device = gpuDevice; hasGPU = device.SupportsDouble && device.AvailableMemory > 1e9; end
if ~hasGPU, fprintf('No usable GPU: only the CPU path is tested.\n'); end
C = hybrid_fixture('HMXL',1,1,3,3,2,1,[2 2 4 7]);
for change = 0:2
    a = C.Args;
    if change == 1, a{10}(1) = a{10}(1)+.2; end
    if change == 2, a{5}(:,2) = a{5}(:,2)+[.1;-.2;.3;.1]; end
    a{9}.GPU = 'cpu'; [fc,gc] = hybrid_likelihood('HMXL',a,true);
    for mode = {'auto','gpu'}
        a{9}.GPU = mode{1};
        for repeat = 1:2
            [f,g,backend] = hybrid_likelihood('HMXL',a,true);
            assert(max(abs(f-fc)) < 1e-8 && max(abs(g-gc),[],'all') < 1e-6);
            fprintf('Hybrid routing %s -> %s, input change %d, call %d\n',mode{1},backend,change,repeat);
            assert(strcmp(backend,'cpu') || hasGPU,'The backend is %s without a usable GPU.',backend);
            assert(~hasGPU || ~strcmp(mode{1},'gpu') || strcmp(backend,'gpu'),'GPU = ''gpu'' was evaluated on the CPU (input change %d, call %d).',change,repeat);
            a{10}(1) = a{10}(1)+.03;
            cpuArgs = a; cpuArgs{9}.GPU = 'cpu';
            d = hybrid_prepare('HMXL',cpuArgs);
            [fc,gc] = hybrid_evaluate(d,a{10},2,true,0,[]);
        end
        a = C.Args;
        if change == 1, a{10}(1) = a{10}(1)+.2; end
        if change == 2, a{5}(:,2) = a{5}(:,2)+[.1;-.2;.3;.1]; end
        cpuArgs = a; cpuArgs{9}.GPU = 'cpu';
        d = hybrid_prepare('HMXL',cpuArgs); [fc,gc] = hybrid_evaluate(d,a{10},2,true,0,[]);
    end
end
for bad = {'invalid',struct('unexpected',1)}
    a{9}.GPU = bad{1}; failed = false;
    try, hybrid_likelihood('HMXL',a,true); catch ex, failed = strcmp(ex.identifier,'DCE:Hybrid:GPUOption'); end
    assert(failed,'Invalid GPU options must be rejected.');
end
% The toolbox licensed but not installed (its folders off the path): before the fix every evaluation
% stopped with "Unrecognized function or variable 'getCurrentTask'", also with GPU = 'cpu'.
a{9}.GPU = 'cpu'; [fc,gc] = hybrid_likelihood('HMXL',a,true);
kept = path; putBack = onCleanup(@() withToolbox(kept)); %#ok<NASGU>
folders = strsplit(kept,pathsep); rmpath(strjoin(folders(contains(folders,fullfile('toolbox','parallel'))),pathsep));
clear hybrid_likelihood
assert(exist('getCurrentTask','file') == 0,'The Parallel Computing Toolbox is still on the path.');
for mode = {'cpu','auto'}
    a{9}.GPU = mode{1}; [f,g,backend] = hybrid_likelihood('HMXL',a,true);
    assert(strcmp(backend,'cpu') && isequal(f,fc) && isequal(g,gc),'Without the Parallel Computing Toolbox the values differ.');
end
clear putBack
fprintf('HYBRID_ROUTING_PASSED\n');
end

function withToolbox(kept)
path(kept); clear hybrid_likelihood
end
