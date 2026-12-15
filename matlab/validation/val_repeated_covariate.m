function val_repeated_covariate
% Covariates in repeated-measures (longitudinal) designs.
%
% A repeated-measures design carries one block of columns per subject (xX.iB),
% and the data are only permuted within subjects, by Draper-Stoneman: the rows of
% the columns the contrast is defined on are permuted, everything else stays with
% its scan. A covariate in such a design is one of three things:
%
%   (a) constant within every subject (TIV, sex, age at baseline). It lies in the
%       space spanned by the subject columns and cannot change any contrast that
%       is estimable once the subjects are modelled. The statistic must be
%       identical to the one without it.
%   (b) varying within subjects, as a nuisance variable (a per-scan quality
%       rating, a drift). It stays attached to its scan, and the permutation null
%       must be calibrated even if it is correlated with time.
%   (c) varying within subjects, as the effect of interest (time coded as a
%       covariate, as in CAT's "covariate by group" longitudinal model). With two
%       data points per subject a within-subject permutation is a sign flip and
%       stays valid even if subjects differ in their slopes. With three or more it
%       relies on the slope being the same in every subject, and is liberal if it
%       is not - which the parametric test is as well. tfce_estimate_stat warns in
%       exactly that case.
%
% The checks establish that tfce_estimate_stat sorts covariates into (a) and
% (b), that it warns for (c) only where it should, and that the permutation null
% behaves as stated in each case. The permutations are drawn, applied and
% evaluated by the subfunctions the toolbox uses.
%
% ______________________________________________________________________
% Christian Gaser
% ______________________________________________________________________

val_util('header','Covariates in repeated-measures designs');
val_util('extract','classify_block_covariates','covariate_slopes_at_risk', ...
         'get_exchangeability_blocks','get_design_labels', ...
         'get_permutation_labels','make_Pset','permuted_design','calc_GLM');

rng(6);
n_vox  = 3000;
n_perm = 500;
tol    = 0.015;

% ---------------------------------------------------------------------
% which covariates are absorbed by the subject effects
% ---------------------------------------------------------------------
n_s = 16; n_tp = 3;
[subj, tp] = scans(n_s, n_tp);
tiv  = repelem(1500 + 120*randn(n_s,1), n_tp);       % constant within subject
iqr  = randn(n_s*n_tp,1);                            % per-scan quality rating
age  = repelem(60 + 8*randn(n_s,1), n_tp) + (tp-1);  % age at scan
vcov = randn(n_s*n_tp,1);                            % placeholder of a voxel-wise covariate
xX   = flex_design(ind(tp), center([tiv iqr age vcov]), ind(subj));

[absorbed, varying] = classify_block_covariates(xX.X, xX.iC, subj, xX.iC(4));
val_util('result','constant covariate is absorbed', isequal(absorbed, xX.iC(1)), ...
  sprintf('absorbed: %s', mat2str(absorbed)));
val_util('result','time-varying covariates are kept', isequal(varying, xX.iC(2:3)), ...
  sprintf('varying: %s, voxel-wise column left out', mat2str(varying)));

% covariate by group: a subject-constant covariate stays absorbed after the
% interaction, time does not
n_g = 2; [subj2, tp2] = scans(n_s*n_g, n_tp);
G    = ind(1 + (subj2 > n_s));
tc   = center(tp2 - 1);
tiv2 = center(repelem(1500 + 120*randn(n_s*n_g,1), n_tp));
xX2  = flex_design(G, [G.*tc G.*tiv2], ind(subj2));
[absorbed, varying] = classify_block_covariates(xX2.X, xX2.iC, subj2, []);
val_util('result','covariate x group classified correctly', ...
  isequal(absorbed, xX2.iC(3:4)) && isequal(varying, xX2.iC(1:2)), ...
  sprintf('absorbed %s, varying %s', mat2str(absorbed), mat2str(varying)));

% the absorbed covariate leaves the statistic untouched
Y = single(randn(n_s*n_tp, n_vox)'); dim = [n_vox 1]; mask = (1:n_vox)';
c  = [-1 0 1]';
x0 = flex_design(ind(tp), [], ind(subj));
x1 = flex_design(ind(tp), center(tiv), ind(subj));
t0 = calc_GLM(Y, x0, con(c, x0), mask, dim);
t1 = calc_GLM(Y, x1, con(c, x1), mask, dim);
d  = max(abs(t1(:)-t0(:)))/max(abs(t0(:)));
val_util('result','absorbed covariate: statistic unchanged', d < 1e-5, ...
  sprintf('max rel |t - t_nocov| = %.1e', d));

% ---------------------------------------------------------------------
% the warning for a covariate of interest
% ---------------------------------------------------------------------
[subj4, tp4] = scans(n_s, 4); t4 = center(tp4 - 1);
[subj2t, tp2t] = scans(n_s, 2); t2 = center(tp2t - 1);
x_slope4 = flex_design(ones(n_s*4,1), t4, ind(subj4));
x_slope2 = flex_design(ones(n_s*2,1), t2, ind(subj2t));
x_time4  = flex_design(ind(tp4), center(randn(n_s*4,1)), ind(subj4));

s = setup(x_slope4, [0 1], subj4);
val_util('result','warns: covariate of interest, 4 time points', ...
  covariate_slopes_at_risk(x_slope4.iC, s.ind_X, s.blk), 'slope over time');
s = setup(x_slope2, [0 1], subj2t);
val_util('result','silent: covariate of interest, 2 time points', ...
  ~covariate_slopes_at_risk(x_slope2.iC, s.ind_X, s.blk), 'a sign flip');
s = setup(x_time4, [-1 0 0 1 0], subj4);
val_util('result','silent: time as a factor, 4 time points', ...
  ~covariate_slopes_at_risk(x_time4.iC, s.ind_X, s.blk), 'covariate in the design, contrast on iH');

% ---------------------------------------------------------------------
% calibration of the permutation null
% ---------------------------------------------------------------------
fprintf('\n  uncorrected false-positive rate at alpha = 0.05 (nominal 0.050)\n');

% (b) nuisance correlated with time and with a strong effect, time contrast
drift = 0.7*(tp-1) + randn(n_s*n_tp,1);
xX = flex_design(ind(tp), center(drift), ind(subj));
Y  = null_data(subj, n_vox) + 3*center(drift)/std(drift);
fpr = fpr_perm(Y, xX, [-1 0 1 0], subj, n_perm);
report('nuisance correlated with time: calibrated', abs(fpr-0.05) < tol, fpr);

% (c) slope with 2 time points and subject-specific slopes: no warning, valid
tyr = (tp2t-1).*(0.8 + 0.4*rand(n_s*2,1));
xX  = flex_design(ones(n_s*2,1), center(tyr), ind(subj2t));
Y   = null_data(subj2t, n_vox) + random_slopes(subj2t, tyr, 0.5, n_vox);
fpr = fpr_perm(Y, xX, [0 1], subj2t, n_perm);
report('slope, 2 tp, random slopes: calibrated', abs(fpr-0.05) < tol, fpr);

% (c) slope difference with 4 time points, common slope only: valid
n_g = 2; [subj3, tp3] = scans(n_s*n_g, 4);
G   = ind(1 + (subj3 > n_s));
tyr = (tp3-1).*(0.8 + 0.4*rand(n_s*n_g*4,1));
xX  = flex_design(G, G.*center(tyr), ind(subj3));
Y   = null_data(subj3, n_vox) - tyr;
fpr = fpr_perm(Y, xX, [0 0 1 -1], subj3, n_perm);
report('slope diff., 4 tp, common slope: calibrated', abs(fpr-0.05) < tol, fpr);

% (c) the same with subject-specific slopes: liberal, which the warning is for
Y   = null_data(subj3, n_vox) - tyr + random_slopes(subj3, tyr, 0.5, n_vox);
fpr = fpr_perm(Y, xX, [0 0 1 -1], subj3, n_perm);
report('slope diff., 4 tp, random slopes: liberal', fpr > 0.05 + tol, fpr, ...
  'as the warning says');

val_util('summary');

%---------------------------------------------------------------
function fpr = fpr_perm(Y, xX, c_eff, subj, n_perm)
% uncorrected permutation FPR, with the permutations built as tfce_estimate_stat
% builds them for a repeated-measures design (Draper-Stoneman within subjects)
s    = setup(xX, c_eff, subj);
xCon = con(s.c, xX);
n    = size(xX.X,1);
dim  = [size(Y,2) 1]; mask = (1:size(Y,2))';
Yt   = single(Y');

[perm_labels, n_perm] = get_permutation_labels(n_perm, 0, s.n_cond, ...
    numel(s.ind_label), s.ind_label, s.label, s.blk, s.ind_label_gt0, ...
    s.unique_labels, numel(s.unique_labels));

t0  = calc_GLM(Yt, xX, xCon, mask, dim);
cnt = zeros(size(t0));
for p = 1:n_perm
  Pset = make_Pset(perm_labels(p,:), s.n_cond, n, numel(s.ind_label), s.ind_label);
  xXp  = xX;
  xXp.X = permuted_design(xX.X, Pset, [], s.ind_X, 0, s.n_exch_blocks, ...
      s.n_cond, s.exch_blocks);
  cnt = cnt + (calc_GLM(Yt, xXp, xCon, mask, dim) >= t0);
end
fpr = mean(cnt/n_perm <= 0.05);

%---------------------------------------------------------------
function s = setup(xX, c_eff, subj)
% the steps of tfce_estimate_stat between the contrast and the permutation labels
s.c = [c_eff(:); zeros(size(xX.X,2) - numel(c_eff), 1)];
xCon = con(s.c, xX);
n = size(xX.X,1);

[ok, c0, F_rows, s.ind_X, s.exch_blocks, s.n_exch_blocks, is_eoi, s.n_cond, ~, ...
  ind_exch_blocks] = get_exchangeability_blocks(xCon, xX, true);
if ~ok, error('contrast refused'); end
evalc(['[lbl, ~, ~] = get_design_labels(s.n_cond, n, xX, c0, s.exch_blocks, ' ...
       's.n_exch_blocks, ind_exch_blocks, is_eoi, F_rows, true);']);
s.label = lbl(:)';

if ~isempty(find(xX.iH == s.ind_X(1), 1))
  defined = find(any(xX.X(:,xX.iH(s.ind_X)),2));
else
  defined = find(any(xX.X(:,s.ind_X),2));
end
s.ind_label = defined';
s.blk = subj(defined)';

if all(ismember(s.ind_X, xX.iC))
  s.ind_label_gt0 = find(s.label(defined) > 0);
else
  s.ind_label_gt0 = find(s.label > 0);
end
s.unique_labels = unique(s.label(s.ind_label_gt0));

%---------------------------------------------------------------
function xX = flex_design(H, C, B)
% a flexible factorial design laid out as SPM lays it out: X = [H C B]
nH = size(H,2); nC = size(C,2); nB = size(B,2);
xX.X  = [H C B];
xX.iH = 1:nH;
xX.iC = nH + (1:nC);
xX.iB = nH + nC + (1:nB);
xX.iG = [];
xX.W  = speye(size(H,1));
xX.name = [compose('H%d',1:nH) compose('C%d',1:nC) compose('B%d',1:nB)];

function xCon = con(c, xX)
xCon.c = c(:); xCon.STAT = 'T'; xCon.eidf = 1; xCon.name = 'test';
if numel(xCon.c) < size(xX.X,2)
  xCon.c(size(xX.X,2)) = 0;
end

function [subj, tp] = scans(n_s, n_tp)
subj = repelem((1:n_s)', n_tp);
tp   = repmat((1:n_tp)', n_s, 1);

function M = ind(labels)
M = full(sparse(1:numel(labels), labels, 1));

function x = center(x)
x = x - mean(x,1);

function Y = null_data(subj, n_vox)
% random intercept per subject and scan noise, no effect of interest
a = 1.5*randn(max(subj), n_vox);
Y = a(subj,:) + randn(numel(subj), n_vox);

function Y = random_slopes(subj, t, sd, n_vox)
b = sd*randn(max(subj), n_vox);
Y = b(subj,:).*t;

function report(name, passed, fpr, detail)
if nargin < 4, detail = ''; end
val_util('result', name, passed, strtrim(sprintf('FPR %.4f %s', fpr, detail)));
