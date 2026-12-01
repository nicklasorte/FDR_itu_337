function root = setup_fdr337_rev1()
%SETUP_FDR337_REV1 Add the FDR_itu_337 library to the MATLAB path.
%   root = setup_fdr337_rev1() adds src/ to the MATLAB path and returns the
%   repository root. Call it once per MATLAB session before you call any
%   fdr_* function. It is safe to call more than once.
%
%   From another repository that pins FDR_itu_337 as a submodule in
%   external/FDR_itu_337:
%       run(fullfile(repo_root, "external", "FDR_itu_337", "setup_fdr337_rev1.m"))
%   or
%       addpath(fullfile(repo_root, "external", "FDR_itu_337"));
%       setup_fdr337_rev1();

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "src"));
end
