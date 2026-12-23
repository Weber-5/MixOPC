function [solution,report,nlp]=solve_hub_ocp(problem,guess,options)
%SOLVE_HUB_OCP Solve ICLOCS physical callbacks with sparse local collocation.
%   [p,g]=hubocp.chain(100);
%   [s,r,nlp]=solve_hub_ocp(p,g,struct('intervals',30));
%   [s2,r2]=hubocp.solve(nlp,s);  % reuse transcription and multipliers
% See +hubocp/options.m for supported controls.
if nargin<3,options=struct();end
nlp=hubocp.transcribe(problem,guess,options);
[solution,report]=hubocp.solve(nlp);
end
