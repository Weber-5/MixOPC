function [p,g,opt,config]=benchmarkCase()
%BENCHMARKCASE Current performance reference. Does not launch a solve.
% The numerical runtime and thread settings live in the launcher.
config=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'benchmark.json')));
[p,g]=hubocp.chain(config.nx);
assert(numel(p.inputs.ul)==config.ny,'hubocp:Benchmark','Unexpected algebraic dimension.');
g.parameters=config.initialDesign(:).';
opt=config.options;
opt.intervals=config.intervals;
end
