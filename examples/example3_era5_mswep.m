%% Example 3: global 1-degree CEI from ERA5 TPW and MSWEP precipitation
% Template that reproduces the CEI fields of the original analysis
% (2021/06.TPW_3hourly, b1cal_Ex_R_PW_Prob.m; Kim et al. 2024) with the
% functions in src. 'Reference', 0.005 reproduces the stored fields; use
% 0.5 for Eq. (2) of the paper (see README).
% The input files are not part of this repository.
%
% Inputs (same as the original scripts)
%   TPW_ERA5.mat  TPW_all  180 x 360 x nt uint16, fill 65535, scale 10
%   P_MSWEP.mat   P_all    180 x 360 x nt uint16, fill 65535, scale 10
%   3-hourly, 1979-01-01 to 2016-12-31 (38 years), rows 1 to 180 = 89.5N
%   to 89.5S, columns 1 to 360 = 179.5W to 179.5E
%
% Output: one file per (N, D) with CIaall1 / CIwall1 (moving sums), named
% as before so that the plotting scripts can read them, plus the options.

clear; clc
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));

dataDir = pwd;                            % folder with the .mat inputs
outDir = pwd;

load(fullfile(dataDir, 'TPW_ERA5.mat'), 'TPW_all');
load(fullfile(dataDir, 'P_MSWEP.mat'), 'P_all');

mask = false(180, 360);
mask(31:150, :) = true;                   % 60N to 60S, as in the original

N_values = [0.5 1 5 10];                  % events per year
D_values = [1 4 8 16 40 80];              % 3h, 12h, 1d, 2d, 5d, 10d

for N = N_values
    for D = D_values
        tic
        out = cei_grid(P_all, TPW_all, 'Mask', mask, ...
            'FillValue', 65535, 'ScaleFactor', 10, ...
            'Duration', D, 'EventsPerYear', N, 'NumYears', 38, ...
            'StepHours', 3, 'MinSepDays', 4.5, 'Accumulation', 'moving', ...
            'Reference', 0.005, 'UseParallel', true, 'Verbose', true);
        CIaall1 = out.CEI;   %#ok<NASGU>
        CIwall1 = out.CEIwet; %#ok<NASGU>
        ceiOptions = out.opts; %#ok<NASGU>
        fname = fullfile(outDir, sprintf('CEI_ERA5_MSWEP_N%g_D%d.mat', N, D));
        save(fname, 'CIaall1', 'CIwall1', 'ceiOptions', '-v7.3');
        fprintf('N = %g, D = %d done in %.0f s\n', N, D, toc);
    end
end

%% Check against a stored legacy file (optional)
% old = load('PW_R_Prob_ERA5_N1_D8.mat', 'CIaall1');
% new = load('CEI_ERA5_MSWEP_N1_D8.mat', 'CIaall1');
% d = new.CIaall1 - old.CIaall1;
% fprintf('max |difference| = %.3g\n', max(abs(d(:)), [], 'omitnan'));
