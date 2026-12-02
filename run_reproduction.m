function run_reproduction(dataRoot)
%RUN_REPRODUCTION Reproduce the BEI analysis of Fig. 2, C to E, and fig. S1.
%
%   run_reproduction            reads the ONCat BEI download from data/
%   run_reproduction(dataRoot)  reads it from dataRoot
%
% dataRoot is any folder that contains the six normalized_sample_Run_* folders
% of the ONCat BEI dataset (doi:10.14461/oncat.data/3422267) at any depth, so
% the ONCat zip file can be extracted as it is. The fixed wavelength windows,
% masks, specimen thicknesses and wire-axis annotations come from config/; no
% precomputed BEI maps are read. Results are written to results/.
%
% Method references:
%   Malamud et al., J. Appl. Crystallogr. 56, 143-154 (2023).
%   https://doi.org/10.1107/S1600576722011323
%   Santisteban et al., J. Nucl. Mater. 425, 218-227 (2012).
%   https://doi.org/10.1016/j.jnucmat.2011.06.043

repoRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(repoRoot,'src'));

if nargin < 1 || isempty(dataRoot)
    dataRoot = fullfile(repoRoot,'data');
end
dataRoot = char(dataRoot);
if ~isfolder(dataRoot)
    error(['Data folder not found:\n  %s\nExtract the ONCat BEI zip file into ' ...
        'data/ in this repository, or call run_reproduction(dataRoot).'],dataRoot);
end

resultsRoot = fullfile(repoRoot,'results');
if ~isfolder(resultsRoot); mkdir(resultsRoot); end

% R_hkl maps and alignment-angle fractions for the three Zn reflections
% {10-12}, {10-11} and {10-10} (Materials and Methods).
fprintf('Recomputing BEI maps and orientation distributions...\n');
analysis = reproduce_analysis(dataRoot,fullfile(repoRoot,'config'), ...
    fullfile(repoRoot,'reference'),resultsRoot);
save(fullfile(resultsRoot,'recomputed_analysis.mat'),'analysis','-v7.3');

fprintf('Rendering figures...\n');
make_figures(analysis,resultsRoot);

fprintf('\nReproduction complete. Results are in:\n  %s\n',resultsRoot);
end
