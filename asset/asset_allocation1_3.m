%% Exercises 1-3 - Group 03, Version A (Computational Finance - Asset Management 2026/27)
% Static portfolios: mean-variance and resampling (Ex. 1), Black-Litterman (Ex. 2),
% risk-based allocations under correlation stress (Ex. 3). Weights are estimated once on
% the Estimation Period (2010-2019) and evaluated on 2020-2023; they are written to
% output/Group03_Weights.xlsx (sheet STATIC_WEIGHTS), copied from the exam template.
% Requires the Financial and Optimization Toolboxes (Portfolio object, fmincon); run on R2024b.
% Data files (Exam_Asset_Prices.xlsx, Exam_Asset_Mapping.xlsx, BL_Reference_Weights_A.xlsx,
% Weights_Template_Version_A.xlsx) are read from the code folder, from code/data or from ../data.

%% General setting
clear; close all; clc; 

codeDir = fileparts(mfilename('fullpath'));
if isempty(codeDir), codeDir = pwd; end
candidates = {codeDir, fullfile(codeDir, 'data'), fullfile(codeDir, '..', 'data')};
hasData = cellfun(@(d) isfile(fullfile(d, 'Exam_Asset_Prices.xlsx')), candidates);
if ~any(hasData)
    error('Exam_Asset_Prices.xlsx not found in the code folder, in code/data or in ../data.');
end
dataDir = candidates{find(hasData, 1)};
outDir = fullfile(codeDir, 'output');
if ~isfolder(outDir), mkdir(outDir); end

% read prices
fileName = 'Exam_Asset_Prices.xlsx';
sheetName = 'Sheet1';

pricesFile  = fullfile(dataDir, fileName);
TBL = readtable(pricesFile, 'Sheet', sheetName, 'VariableNamingRule', 'preserve');
rawDates = TBL{:,1};
assetNames = TBL.Properties.VariableNames(2:end);
prices = TBL{:,2:end};

if isdatetime(rawDates)
    dates = rawDates;
elseif isnumeric(rawDates)
    dates = datetime(rawDates, 'ConvertFrom', 'excel');
else
    dates = datetime(rawDates);
end

validRows = ~any(ismissing(prices), 2);
dates = dates(validRows);
prices = prices(validRows,:);

% daily simple returns
ret = prices(2:end,:) ./ prices(1:end-1,:) - 1;
[T, N] = size(ret);
retDates = dates(2:end);

% split estimation and evaluation periods
estEnd = datetime(2019,12,30);

isEst = retDates <= estEnd;
isEva = retDates > estEnd;

retEst = ret(isEst,:);   % estimation sample: used for mu, Sigma, weights
retEva = ret(isEva,:);   % evaluation sample: used only for realized performance

T_est = size(retEst,1);  

rfAnnual = 0; % risk free rate
periodsPerYear = 252;
nFrontier = 100; % grid points

% read groups
fileName = 'Exam_Asset_Mapping.xlsx';
sheetName = 'Mapping';

groupsFile  = fullfile(dataDir, fileName);
map = readtable(groupsFile, 'Sheet', sheetName);
% assets belonging to each group, taken from the mapping file
equityAssets  = map.Asset(strcmp(map.Group, 'Equity'));
govBondAssets = map.Asset(strcmp(map.Group, 'Government Bonds'));
creditAssets  = map.Asset(strcmp(map.Group, 'Credit'));
realAssets    = map.Asset(strcmp(map.Group, 'Real Assets'));

% selector vectors: G*w = total weight in the group
G_equity = zeros(1,N);  G_equity(ismember(assetNames, equityAssets))  = 1;
G_gov    = zeros(1,N);  G_gov(ismember(assetNames, govBondAssets))    = 1;
G_credit = zeros(1,N);  G_credit(ismember(assetNames, creditAssets))  = 1;
G_real   = zeros(1,N);  G_real(ismember(assetNames, realAssets))      = 1;

% one row per group
G = [G_equity; G_gov; G_credit; G_real];
groupNames = {'Equity','GovBonds','Credit','RealAssets'};


%% 1 Mean–Variance Allocation and Robustness
%% 1a — Classical opportunity set

% annualized expected returns and the covariance matrix
mu = mean(retEst, 1)' * periodsPerYear; 
Sigma = cov(retEst) * periodsPerYear;
Sigma = (Sigma + Sigma')/2;
assetVol = sqrt(diag(Sigma));
% correlation matrix
corrMat = corrcoef(retEst, 'Rows', 'pairwise');

% portfolio object
p_1a = Portfolio('AssetList',assetNames, 'RiskFreeRate', rfAnnual);
p_1a = setAssetMoments(p_1a,mu,Sigma);
p_1a = setDefaultConstraints(p_1a);  % Fully invested + long-only
% constraint parameters
maxWeight = 0.3;
pc_1a = setBounds(p_1a,zeros(N,1),maxWeight*ones(N,1)); %lb; ub

WFront_1a = estimateFrontier(pc_1a, nFrontier);
[volFront_1a,retFront_1a] = estimatePortMoments(pc_1a,WFront_1a);

wGMV_1a = estimateFrontierLimits(pc_1a, 'min');          % first frontier point
wMS_1a  = estimateMaxSharpeRatio(pc_1a);           
[volGMV_1a, retGMV_1a] = estimatePortMoments(pc_1a, wGMV_1a);
[volMS_1a,  retMS_1a] = estimatePortMoments(pc_1a, wMS_1a);

% plot the constrained efficient frontiers
figure('Name','Efficient frontier');
plot(100*volFront_1a, 100*retFront_1a, 'LineWidth', 2); hold on;
scatter(100*volGMV_1a, 100*retGMV_1a, 70, 'filled');
scatter(100*volMS_1a,  100*retMS_1a,  70, 'filled');
xlabel('Annualized volatility (%)');
ylabel('Expected annual return (%)');
legend('Constrained efficient frontier', 'GMV', 'Max Sharpe', 'Location', 'best');
title('1a - Efficient frontier, estimation period 2010-2019');
grid on;


%% 1b — Multi-asset mandate
% Equity exposure between 35% and 60%; Government Bonds >= 15%; Credit <= 30%; 
% Real Assets between 10% and 25%; maximum single-asset weight = 22.5%. 

% portfolio object
p_1b = Portfolio('AssetList',assetNames, 'RiskFreeRate', rfAnnual);
p_1b = setAssetMoments(p_1b,mu,Sigma);
p_1b = setDefaultConstraints(p_1b);  % Fully invested + long-only
% constraint parameters
maxWeight_1b = 0.225;
pc_1b = setBounds(p_1b,zeros(N,1),maxWeight_1b*ones(N,1)); %lb; ub
% G_eq * w >= 35%   -->   -G_eq * w <= -35%
G_ineq =  [-G_equity; G_equity; -G_gov; G_credit; -G_real; G_real];
b_ineq = [-0.35; 0.60; -0.15; 0.30; -0.10; 0.25];
pc_1b = setInequality(pc_1b, G_ineq, b_ineq);

WFront_1b = estimateFrontier(pc_1b, nFrontier);
[volFront_1b, retFront_1b] = estimatePortMoments(pc_1b,WFront_1b);

wGMV_1b = estimateFrontierLimits(pc_1b, 'min');  % first frontier point
wMS_1b  = estimateMaxSharpeRatio(pc_1b);           
[volGMV_1b, retGMV_1b] = estimatePortMoments(pc_1b, wGMV_1b);
[volMS_1b,  retMS_1b] = estimatePortMoments(pc_1b, wMS_1b);

% plot the constrained efficient frontiers
figure('Name','Efficient frontier');
plot(100*volFront_1b, 100*retFront_1b, 'LineWidth', 2); hold on;
scatter(100*volGMV_1b, 100*retGMV_1b, 70, 'filled');
scatter(100*volMS_1b,  100*retMS_1b,  70, 'filled');
xlabel('Annualized volatility (%)');
ylabel('Expected annual return (%)');
legend('Constrained efficient frontier', 'GMV', 'Max Sharpe', 'Location', 'best');
title('1b - Efficient frontier multi-asset mandate, estimation period 2010-2019');
grid on;


%% 1c — Bootstrap-resampled allocation 
nResamples = 100;           % number of bootstrap samples
rng(2026,'twister');
Wbootstrap = zeros(N,nResamples);

for b = 1:nResamples
    % Draw T historical observations WITH replacement
    bootstrapRows = randi(T_est,T_est,1);
    Rb = retEst(bootstrapRows,:); %We bootstrap dates/observations, not assets independently 
    % Re-estimate annualized moments
    muB = mean(Rb,1)' * periodsPerYear;
    SigmaB = cov(Rb) * periodsPerYear;

    % Numerical symmetry
    SigmaB = (SigmaB + SigmaB') / 2;

    % Same Portfolio problem as 1b
    % portfolio object
    pB = setAssetMoments(pc_1b,muB,SigmaB);
    % selection rule
    Wbootstrap(:,b) = estimateMaxSharpeRatio(pB);

end
% Average the selected weights across bootstrap samples
wResampled = mean(Wbootstrap,2);
% Useful diagnostic: dispersion of optimal weights across resamples
bootstrapWeightStd = std(Wbootstrap,0,2);

ResamplingDiagnostics = table( assetNames(:),100*wResampled, 100*bootstrapWeightStd, ...
    'VariableNames',{'Asset','AverageWeightPct','BootstrapWeightStdPct'});
disp(ResamplingDiagnostics);


%% Compare allocation distance from the classical solution
% L1 distance summarizes how much the allocation changes relative
% to the classical baseline. It is NOT realized turnover.

deltaResampled = sum(abs(wResampled-wMS_1b));
fprintf('L1 distance from 1b Max Sharpe: %.2f (L1 weight change)\n', deltaResampled);


%% Summary tables

% Weights
labels = {'GMV_1a','MaxSharpe_1a','MaxSharpe_1b','Resampled_1c'};
wEW = ones(N,1)/N;                               % reference only
W = [wGMV_1a, wMS_1a, wMS_1b, wResampled];          % N x 4

WeightTable = array2table(100*W, 'VariableNames', labels);
WeightTable = addvars(WeightTable, assetNames(:), 'Before', 1, 'NewVariableNames', 'Asset');
disp(WeightTable);

% Correlation
disp(array2table(round(corrMat,2), 'VariableNames', assetNames, 'RowNames', assetNames));

expRet = (mu' * W)';                                % expected annual return
vol    = sqrt(sum(W .* (Sigma*W), 1))';             % expected annual volatility
HHI    = sum(W.^2, 1)';
DR     = (assetVol' * W)' ./ vol;                   % Diversification Ratio
grpExp = (G * W)';                                  % 4 x 4: portfolios x groups

% Construction-period diagnostics
Diagnostics = table(labels(:), 100*expRet, 100*vol, expRet./vol, 100*max(W,[],1)', ...
    HHI, 1./HHI, DR, 100*grpExp(:,1), 100*grpExp(:,2), 100*grpExp(:,3), 100*grpExp(:,4), ...
    'VariableNames', {'Portfolio','ExpRetPct','VolPct','ExpSharpe','MaxWeightPct', ...
    'HHI','EffN','DR','EquityPct','GovPct','CreditPct','RealPct'});
disp(Diagnostics);

% Realized Evaluation Period Performance 
Wall = [W, wEW];
labelsAll = [labels, {'EqualWeight'}];
Perf = table();
for k = 1:size(Wall,2)
    m = computePerformanceMetrics(retEva * Wall(:,k), periodsPerYear, rfAnnual);
    Perf = [Perf; m];                               % stack one row per portfolio
end
Perf.Properties.RowNames = labelsAll;               % AnnReturn = CAGR here
disp(Perf);

% Correlation heat-map
corrEva = corrcoef(retEva);
figure('Units','centimeters','Position',[2 2 18 8]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile; imagesc(corrMat); caxis([-1 1]); axis square; title('Estimation 2010-2019');
set(gca,'XTick',1:N,'XTickLabel',assetNames,'YTick',1:N,'YTickLabel',assetNames, ...
    'TickLabelInterpreter','none','FontSize',7); xtickangle(45);
nexttile; imagesc(corrEva); caxis([-1 1]); axis square; title('Evaluation 2020-2023');
set(gca,'XTick',1:N,'XTickLabel',assetNames,'YTick',1:N,'YTickLabel',[], ...
    'TickLabelInterpreter','none','FontSize',7); xtickangle(45);
colorbar;
% exportgraphics(gcf, fullfile(outDir,'fig_ex1_corr.pdf'), 'ContentType','vector');

% realised performance of each single asset (each column of eye(N) = 100% in one asset)
PerfAssets = table();
I = eye(N);
for k = 1:N
    m = computePerformanceMetrics(retEva * I(:,k), periodsPerYear, rfAnnual);
    PerfAssets = [PerfAssets; m];
end
PerfAssets.Properties.RowNames = assetNames;
disp(PerfAssets);

%% Figure: efficient frontiers 1a vs 1b
figure('Units','centimeters','Position',[2 2 16 9]); hold on; grid on; box on;

% frontiers
plot(100*volFront_1a, 100*retFront_1a, 'LineWidth', 1.8, 'Color', [0 0.45 0.74]);
plot(100*volFront_1b,    100*retFront_1b,    'LineWidth', 1.8, 'Color', [0.85 0.33 0.10]);   % 1b

% GMV (circles) and Max Sharpe (diamonds), same colour as their frontier
scatter(100*volGMV_1a, 100*retGMV_1a, 45, [0 0.45 0.74], 'filled', 'o');
scatter(100*volMS_1a,  100*retMS_1a,  55, [0 0.45 0.74], 'filled', 'd');
scatter(100*volGMV_1b,    100*retGMV_1b,    45, [0.85 0.33 0.10], 'filled', 'o');           % 1b
scatter(100*volMS_1b,     100*retMS_1b,     55, [0.85 0.33 0.10], 'filled', 'd');           % 1b

% tangency lines from r_f = 0 to each Max Sharpe portfolio
plot([0 100*volMS_1a], [0 100*retMS_1a], ':', 'Color', [0 0.45 0.74]);
plot([0 100*volMS_1b],    [0 100*retMS_1b],    ':', 'Color', [0.85 0.33 0.10]);             % 1b

xlim([0 15]); ylim([0 13]);
xlabel('Annualized volatility (%)');
ylabel('Expected annual return (%)');
legend({'Frontier 1a', 'Frontier 1b', ...
        'GMV 1a', 'Max Sharpe 1a', 'GMV 1b', 'Max Sharpe 1b', ...
        'Tangency 1a (r_f = 0)', 'Tangency 1b (r_f = 0)'}, ...
        'Location', 'southeast', 'FontSize', 8);

% export as PDF
exportgraphics(gcf, fullfile(outDir, 'fig_ex1_frontiers.pdf'), 'ContentType', 'vector');

%% 2 — Black–Litterman Portfolio Construction
%% 2a — Baseline Black–Litterman allocation
% modelling input and data
marketRiskPremium = 0.05;
c1 = [1;1;1];
c2 = [1;1;0.25];
tau = 1/T_est;

% read Black-Litterman reference weights
fileName = 'BL_Reference_Weights_A.xlsx';
refFile  = fullfile(dataDir, fileName);
refTbl   = readtable(refFile);                 % columns: Asset, ReferenceWeight
% align reference weights with the price columns (same order as assetNames)
[found, loc] = ismember(assetNames, refTbl.Asset);
assert(all(found), 'Reference weights are missing for some assets.');
wRef = refTbl.ReferenceWeight(loc);            % N x 1, same order as assetNames

% mandate
maxWeight_2a = 0.25;
marketVariance = wRef' * Sigma * wRef;
lambda = marketRiskPremium / marketVariance;

% Reverse optimization: implied equilibrium excess returns.
piEq = lambda * Sigma * wRef;

% Encode investment views
iRealAsset_A = find(strcmp(assetNames,'RealAsset_A'),1);
iEquity_C = find(strcmp(assetNames, 'Equity_C'),1);
iEquity_B = find(strcmp(assetNames,'Equity_B'),1);
iCredit_A = find(strcmp(assetNames, 'Credit_A'),1);
iCredit_B = find(strcmp(assetNames, 'Credit_B'),1);

K = 3;
P = zeros(K,N);
P(1,iRealAsset_A) = 1;
P(2,iEquity_C) = 1;
P(2,iEquity_B) = -1;
P(3,iCredit_A) = 1;
P(3,iCredit_B) = -1;
Q = [0.045;0.01;0.0075];

viewNames = {'RealAsset_A excess return';'Equity_C minus Equity_B'; 'Credit_A minus Credit_B'};
disp(table(viewNames,Q*100,P*piEq*100, ...
    'VariableNames',{'View','Q_Pct','PriorViewValuePct'}));

% Build view uncertainty and compute the BL posterior
viewVariance = diag(P * Sigma * P');
Omega_2a = tau * diag(c1 .* viewVariance);

% Posterior mean
% muBL = pi + tau*Sigma*P' * [P*tau*Sigma*P' + Omega]^{-1} * (Q-P*pi)
priorMeanCov = tau * Sigma;
middle_2a = P * priorMeanCov * P' + Omega_2a;
innovation = Q - P*piEq; % view surprise
muBL_2a = piEq + priorMeanCov * P' * (middle_2a \ innovation);

% Posterior uncertainty of the mean estimate
M_2a = priorMeanCov - priorMeanCov * P' * (middle_2a \ (P*priorMeanCov));
M_2a = (M_2a + M_2a')/2;

% Predictive covariance of returns = return covariance + uncertainty in mean.
SigmaBL_2a = Sigma + M_2a;
SigmaBL_2a = (SigmaBL_2a + SigmaBL_2a')/2;

PosteriorTable_2a = table(assetNames(:),100*piEq,100*muBL_2a,10000*(muBL_2a-piEq), ...
    'VariableNames',{'Asset','PriorPct','BLPct','ShiftBps'});
disp(PosteriorTable_2a);

ViewCheck_2a = table(viewNames,100*(P*piEq),100*Q,100*(P*muBL_2a), ...
    diag(Omega_2a), ...
    'VariableNames',{'View','PriorPct','TargetPct','PosteriorPct','ViewVariance'});
disp(ViewCheck_2a);

% Optimize the BL portfolio with the Portfolio object
p_2a = Portfolio('AssetList',assetNames, 'RiskFreeRate', rfAnnual);
p_2a = setAssetMoments(p_2a,muBL_2a,SigmaBL_2a);
p_2a = setDefaultConstraints(p_2a);  % Fully invested + long-only
pBL_2a = setBounds(p_2a,zeros(N,1),maxWeight_2a*ones(N,1)); %lb; ub
% G_eq * w >= 35%   -->   -G_eq * w <= -35%
G_ineq =  [-G_equity; G_equity];
b_ineq = [-0.35; 0.65];
pBL_2a = setInequality(pBL_2a, G_ineq, b_ineq);

wMS_2a  = estimateMaxSharpeRatio(pBL_2a);    

% Compare prior information and the final allocation
activeWeight_2a = wMS_2a - wRef;
blReturn_2a = wMS_2a' * muBL_2a;
blVol_2a = sqrt(wMS_2a' * SigmaBL_2a * wMS_2a);
blSharpe_2a = blReturn_2a / blVol_2a;

AllocationTable_2a = table(assetNames(:),100*wRef,100*wMS_2a,100*activeWeight_2a, ...
    'VariableNames',{'Asset','ReferenceWeightPct','BLWeightPct','ActiveWeightPct'});
disp(AllocationTable_2a);

fprintf('BL expected excess return: %.2f%%\n',100*blReturn_2a);
fprintf('BL estimated volatility:   %.2f%%\n',100*blVol_2a);
fprintf('BL estimated Sharpe:       %.3f\n',blSharpe_2a);
fprintf('BL equity exposure:        %.2f%%\n', 100*(G_equity*wMS_2a));

%% Checks
% posterior shifts with one view at a time (equities: rows 1-4)
for k = 1:3
    Pk = P(k,:);  Om = tau * (c1(k) * (Pk*Sigma*Pk'));
    muK = piEq + priorMeanCov*Pk' * ((Pk*priorMeanCov*Pk' + Om) \ (Q(k) - Pk*piEq));
    fprintf('View %d alone, equity shifts (bps): %s\n', k, mat2str(round(10000*(muK(1:4)-piEq(1:4)))'));
end

% unconstrained BL optimum with View 3 only (should give ~46.5% Credit_A, ~-26.5% Credit_B)
P3 = P(3,:);  Om3 = tau * (P3*Sigma*P3');
mid3 = P3*priorMeanCov*P3' + Om3;
mu3  = piEq + priorMeanCov*P3' * (mid3 \ (Q(3) - P3*piEq));
S3   = Sigma + priorMeanCov - priorMeanCov*P3' * (mid3 \ (P3*priorMeanCov));
fprintf('Unconstrained BL weights with View 3 only (%%): %s\n', mat2str(round(100 * ((lambda*S3) \ mu3)', 2)));

%% 2b — Confidence experiment
% Build new view uncertainty and compute the BL posterior
Omega_2b = tau * diag(c2 .* viewVariance);

% Posterior mean
middle_2b = P * priorMeanCov * P' + Omega_2b;
muBL_2b = piEq + priorMeanCov * P' * (middle_2b \ innovation);

% Posterior uncertainty of the mean estimate
M_2b = priorMeanCov - priorMeanCov * P' * (middle_2b \ (P*priorMeanCov));
M_2b = (M_2b + M_2b')/2;

% Predictive covariance of returns = return covariance + uncertainty in mean.
SigmaBL_2b = Sigma + M_2b;
SigmaBL_2b = (SigmaBL_2b + SigmaBL_2b')/2;

ViewCheck_2b = table(viewNames,100*(P*piEq),100*Q,100*(P*muBL_2b), ...
    diag(Omega_2b), ...
    'VariableNames',{'View','PriorPct','TargetPct','PosteriorPct','ViewVariance'});
disp(ViewCheck_2b);

% Optimize the BL portfolio with the Portfolio object
pBL_2b = setAssetMoments(pBL_2a,muBL_2b,SigmaBL_2b);
wMS_2b  = estimateMaxSharpeRatio(pBL_2b);    

% Compare prior information and the final allocation
activeWeight_2b = wMS_2b - wRef;
blReturn_2b = wMS_2b' * muBL_2b;
blVol_2b = sqrt(wMS_2b' * SigmaBL_2b * wMS_2b);
blSharpe_2b = blReturn_2b / blVol_2b;

AllocationTable_2b = table(assetNames(:),100*wRef,100*wMS_2b,100*activeWeight_2b, ...
    'VariableNames',{'Asset','ReferenceWeightPct','BLWeightPct','ActiveWeightPct'});
disp(AllocationTable_2b);

fprintf('BL expected excess return: %.2f%%\n',100*blReturn_2b);
fprintf('BL estimated volatility:   %.2f%%\n',100*blVol_2b);
fprintf('BL estimated Sharpe:       %.3f\n',blSharpe_2b);
fprintf('BL equity exposure:        %.2f%%\n\n', 100*(G_equity*wMS_2b));

disp(table(assetNames(:), 10000*(muBL_2b - muBL_2a), ...
    'VariableNames', {'Asset','Change_2b_vs_2a_Bps'}));

%% 2c — Framework comparison

% bridge portfolios under the BL mandate (one ingredient changed at a time)
pHist = setAssetMoments(pBL_2a, mu, Sigma);       % historical moments, BL mandate
wMS_hist_2c = estimateMaxSharpeRatio(pHist);

pPi = setAssetMoments(pBL_2a, piEq, Sigma);       % equilibrium prior, no views, BL mandate
wMS_pi_2c = estimateMaxSharpeRatio(pPi);

% check: with the prior only, the optimiser should give back the reference portfolio
fprintf('Max |w_pi - w_ref| = %.2e\n', max(abs(wMS_pi_2c - wRef)));

% weights of all portfolios compared
labels_2c = {'Reference','MaxSharpe_1a','MaxSharpe_1b','MS_hist_BLmandate', ...
             'MS_pi_BLmandate','BL_base','BL_highconf'};
W_2c = [wRef, wMS_1a, wMS_1b, wMS_hist_2c, wMS_pi_2c, wMS_2a, wMS_2b];

WeightTable_2c = array2table(100*W_2c, 'VariableNames', labels_2c);
WeightTable_2c = addvars(WeightTable_2c, assetNames(:), 'Before', 1, 'NewVariableNames', 'Asset');
disp(WeightTable_2c);

% expected returns fed to the optimiser by each framework
ExpReturnCompare = table(assetNames(:), 100*mu, 100*piEq, 100*muBL_2a, 100*muBL_2b, ...
    'VariableNames', {'Asset','Historical_Pct','Prior_pi_Pct','BL_2a_Pct','BL_2b_Pct'});
disp(ExpReturnCompare);



%% Construction-period diagnostics and Realized Evaluation Period Performance 
labels_new  = {'Reference','BL_base','BL_highconf'};
W_new       = [wRef, wMS_2a, wMS_2b];
muModels    = {piEq, muBL_2a, muBL_2b};             % each portfolio with its own model
SigmaModels = {Sigma, SigmaBL_2a, SigmaBL_2b};
nP = size(W_new, 2);

% construction-period diagnostics
expRet_2c = zeros(nP,1); vol_2c = zeros(nP,1); DR_2c = zeros(nP,1);
for k = 1:nP
    w = W_new(:,k);  S = SigmaModels{k};
    expRet_2c(k) = muModels{k}' * w;
    vol_2c(k)    = sqrt(w' * S * w);
    DR_2c(k)     = (sqrt(diag(S))' * w) / vol_2c(k);
end
HHI_2c    = sum(W_new.^2, 1)';
grpExp_2c = (G * W_new)';

Diagnostics_2c = table(labels_new(:), 100*expRet_2c, 100*vol_2c, expRet_2c./vol_2c, ...
    100*max(W_new,[],1)', HHI_2c, 1./HHI_2c, DR_2c, ...
    100*grpExp_2c(:,1), 100*grpExp_2c(:,2), 100*grpExp_2c(:,3), 100*grpExp_2c(:,4), ...
    'VariableNames', {'Portfolio','ExpRetPct','VolPct','ExpSharpe','MaxWeightPct', ...
    'HHI','EffN','DR','EquityPct','GovPct','CreditPct','RealPct'});
disp(Diagnostics_2c);

% realised Evaluation-Period performance
Perf_2c = table();
for k = 1:nP
    m = computePerformanceMetrics(retEva * W_new(:,k), periodsPerYear, rfAnnual);
    Perf_2c = [Perf_2c; m];
end
Perf_2c.Properties.RowNames = labels_new;           % AnnReturn = CAGR here
disp(Perf_2c);

%% 3 — Diversification under Correlation Stress
%% 3a — Three risk-based allocations 
% Portfolio object
p_3a = Portfolio('AssetList',assetNames, 'RiskFreeRate', rfAnnual);
p_3a = setAssetMoments(p_3a,assetVol,Sigma);
p_3a = setDefaultConstraints(p_3a);  % Fully invested + long-only

% constraint parameters
maxWeight_3a = 0.25;
lb = zeros(N,1);
ub = maxWeight_3a * ones(N,1);
p_3a = setBounds(p_3a,lb,ub);
% G_eq * w >= 30%   -->   -G_eq * w <= -30%
G_gov_real = zeros(1,N); 
G_gov_real(ismember(assetNames, realAssets)) = 1;
G_gov_real(ismember(assetNames, govBondAssets)) = 1;
G_ineq =  [-G_equity; -G_gov_real];
b_ineq = [-0.30; -0.25];

p_3a = setInequality(p_3a, G_ineq, b_ineq);

wGMV_3a = estimateFrontierLimits(p_3a, 'min');
% MDP trick: with assetVol as proxy mean and rf = 0, the Sharpe ratio maximised by
% estimateMaxSharpeRatio is w'*sigma / sqrt(w'*Sigma*w), i.e. the Diversification Ratio
% The GMV depends only on Sigma and the constraints, so the proxy mean does not affect it
wMDP_3a  = estimateMaxSharpeRatio(p_3a); 

% ERC: the objective minimizes squared deviations from 1/N
targetBudget = ones(N,1)/N;
rrcFunction = @(w) (w .* (Sigma*w)) / (w' * Sigma * w);
ercObjective = @(w) sum((rrcFunction(w) - targetBudget).^2);

Aeq = ones(1,N);
beq = 1;

options = optimoptions('fmincon','Display','off','Algorithm','sqp', ...
    'ConstraintTolerance',1e-10,'OptimalityTolerance',1e-10, ...
    'StepTolerance',1e-12,'MaxIterations',2000);

% ERC: non-convex under the mandate -> multi-start, keep the best solution
starts = [ones(N,1)/N, wGMV_3a, wMDP_3a, (1./assetVol)/sum(1./assetVol)];   % EW, GMV, MDP, inverse vol
bestValue = Inf;  wERC_3a = [];
for j = 1:size(starts,2)
    [wTry, valTry, flagTry] = fmincon(ercObjective, starts(:,j), G_ineq, b_ineq, ...
        Aeq, beq, lb, ub, [], options);
    fprintf('start %d: objective %.6f (flag %d)\n', j, valTry, flagTry);
    if flagTry > 0 && valTry < bestValue
        bestValue = valTry;  wERC_3a = wTry;
    end
end

if isempty(wERC_3a)
    error('Constrained ERC did not converge from any start.'); 
end

%% Compare allocations
labels_3a = {'GMV';'MDP';'ERC'};
W_3a = [wGMV_3a, wMDP_3a, wERC_3a];
nPortfolios = size(W_3a,2);

disp(array2table(100*W_3a,'RowNames',assetNames(:), ...
    'VariableNames',{'GMVPct','MDPPct', 'ERCPct'}));

% Construction-period diagnostics
HHI_3a = sum(W_3a.^2,1)';
estVol_3a = sqrt(sum(W_3a .* (Sigma*W_3a),1))';
DR_3a = (assetVol'*W_3a)' ./ estVol_3a;

% relative risk contributions (Euler): RRC_i = w_i*(Sigma*w)_i / (w'*Sigma*w), sum to 1
RRC_3a = (W_3a .* (Sigma*W_3a)) ./ sum(W_3a .* (Sigma*W_3a), 1);
riskBudgetError_3a = sum((RRC_3a - 1/N).^2, 1)';     % distance from equal risk contributions

Metrics_3a = table(labels_3a,HHI_3a,1./HHI_3a,100*estVol_3a,DR_3a,100*max(W_3a,[],1)',riskBudgetError_3a,100*(G*W_3a)', ...
    'VariableNames',{'Portfolio','HHI','Neff','EstVolPct','DR','MaxWeightPct','RiskBudgetError','GroupExposurePct'});
disp(Metrics_3a);

disp(array2table(100*RRC_3a, 'RowNames', assetNames(:), 'VariableNames', {'GMV','MDP','ERC'}));

% marginal contribution to risk: MRC_i = (Sigma*w)_i / sigma_P
MRC_3a = (Sigma * W_3a) ./ sqrt(sum(W_3a .* (Sigma*W_3a), 1));
disp(array2table(100*MRC_3a, 'RowNames', assetNames(:), 'VariableNames', {'GMV','MDP','ERC'}));

%% 3b — Correlation stress with frozen weights

alpha = 0.50;
% Target correlation matrix: every pair moves perfectly together.
CorrTarget = ones(N);

% Convex combination of two valid correlation matrices.
% This moves every off-diagonal correlation toward +1 while preserving
% the diagonal at 1 and keeping the matrix positive semidefinite.
CorrStress = (1-alpha)*corrMat + alpha*CorrTarget;
CorrStress = (CorrStress + CorrStress')/2;
CorrStress(1:N+1:end) = 1;

% Rebuild covariance with THE SAME individual asset volatilities.
Dvol = diag(assetVol);
SigmaStress = Dvol * CorrStress * Dvol;
SigmaStress = (SigmaStress + SigmaStress')/2;

% Diagnostics for the stress construction
offDiagMask = ~eye(N);
avgOffDiagCorr = mean(CorrStress(offDiagMask));
minCorrEigenvalue = min(eig(CorrStress));
maxAssetVolError = max(abs(sqrt(diag(SigmaStress)) - assetVol));

% Evaluate the frozen portfolios under the stressed risk model.
vol_3b = sqrt(sum(W_3a .* (SigmaStress*W_3a),1));
DR_3b = (assetVol' * W_3a) ./ vol_3b;

% Numerical validation
if minCorrEigenvalue < -1e-8
    error('A stressed correlation matrix is not positive semidefinite.');
end
if maxAssetVolError > 1e-10
    error('The stress unexpectedly changed individual asset volatilities.');
end
% Compare stressed vs original (3a) values
if any(vol_3b' < estVol_3a - 1e-8)
    warning('A long-only portfolio volatility unexpectedly fell under the stress.');
end
if any(DR_3b' > DR_3a + 1e-8)
    warning('Diversification Ratio unexpectedly increased under the stress.');
end

%% Tables
RRC_3b = (W_3a .* (SigmaStress*W_3a)) ./ sum(W_3a .* (SigmaStress*W_3a), 1);   % stressed RRC, frozen weights
riskBudgetError_3b = sum((RRC_3b - 1/N).^2, 1)';
eqRRC_3a = 100 * (G_equity * RRC_3a)';                                          % equity share of risk
eqRRC_3b = 100 * (G_equity * RRC_3b)';

% (1) what responds to the stress: volatility, DR, risk-contribution balance
RiskComparison_3b = table(labels_3a, 100*estVol_3a, 100*vol_3b', 100*(vol_3b' - estVol_3a), ...
    DR_3a, DR_3b', riskBudgetError_3a, riskBudgetError_3b, eqRRC_3a, eqRRC_3b, ...
    'VariableNames', {'Portfolio','VolBasePct','VolStressPct','VolChangePp', ...
                      'DRBase','DRStress','RBEBase','RBEStress','EquityRRCBasePct','EquityRRCStressPct'});
disp(RiskComparison_3b);

% (2) relative risk contributions, original vs stressed (same frozen weights)
RRCcompare_3b = array2table(100*[RRC_3a(:,1) RRC_3b(:,1) RRC_3a(:,2) RRC_3b(:,2) RRC_3a(:,3) RRC_3b(:,3)], ...
    'RowNames', assetNames(:), ...
    'VariableNames', {'GMV_base','GMV_stress','MDP_base','MDP_stress','ERC_base','ERC_stress'});
disp(RRCcompare_3b);

% (3) check: metrics that must NOT change with frozen weights and unchanged asset volatilities
Invariant_3b = table(labels_3a, HHI_3a, 1./HHI_3a, 100*max(W_3a,[],1)', 100*(assetVol'*W_3a)', ...
    'VariableNames', {'Portfolio','HHI','Neff','MaxWeightPct','WeightedAvgVolPct'});
disp(Invariant_3b);

% average pairwise correlation before and after the stress
fprintf('Average off-diagonal correlation: %.3f -> %.3f\n', mean(corrMat(offDiagMask)), mean(CorrStress(offDiagMask)));

%% 3c — Re-optimization under stress 
p_3c = setAssetMoments(p_3a,assetVol,SigmaStress); % the GMV does not depend on expected returns
wGMV_3c = estimateFrontierLimits(p_3c, 'min');

% ERC: the objective minimizes squared deviations from 1/N
rrcFunction_3c = @(w) (w .* (SigmaStress*w)) / (w' * SigmaStress * w);
ercObjective_3c = @(w) sum((rrcFunction_3c(w) - targetBudget).^2);

% ERC: non-convex under the mandate -> multi-start, keep the best solution
starts_3c = [ones(N,1)/N, wGMV_3c, wERC_3a, (1./assetVol)/sum(1./assetVol)];   % EW, GMV, ERC, inverse vol
bestValue = Inf;  wERC_3c = [];
for j = 1:size(starts_3c,2)
    [wTry, valTry, flagTry] = fmincon(ercObjective_3c, starts_3c(:,j), G_ineq, b_ineq, ...
        Aeq, beq, lb, ub, [], options);
    fprintf('start %d: objective %.6f (flag %d)\n', j, valTry, flagTry);
    if flagTry > 0 && valTry < bestValue
        bestValue = valTry;  wERC_3c = wTry;
    end
end

if isempty(wERC_3c)
    error('Constrained ERC did not converge from any start.'); 
end

%% 3c — Comparison tables (all metrics under SigmaStress)
labels_3c = {'GMV';'ERC'};
W_3c = [wGMV_3c, wERC_3c];
W_frozen = W_3a(:,[1 3]);                       % GMV and ERC of 3a, frozen weights

% Metrics of the re-optimized portfolios under the stressed model
vol_3c = sqrt(sum(W_3c .* (SigmaStress*W_3c), 1));
DR_3c  = (assetVol' * W_3c) ./ vol_3c;
RRC_3c = (W_3c .* (SigmaStress*W_3c)) ./ sum(W_3c .* (SigmaStress*W_3c), 1);
riskBudgetError_3c = sum((RRC_3c - 1/N).^2, 1)';
HHI_3c = sum(W_3c.^2, 1)';
eqRRC_3c = 100 * (G_equity * RRC_3c)';

% How much the weights move: L1 distance between base and stressed solution
L1_3c = sum(abs(W_3c - W_frozen), 1)';

% Check: the re-optimized GMV cannot be riskier than the frozen one
if vol_3c(1) > vol_3b(1) + 1e-8
    warning('Re-optimized GMV has higher volatility than the frozen GMV.');
end

% (1) weights, base vs re-optimized
Weights_3c = array2table(100*[W_frozen(:,1) W_3c(:,1) W_frozen(:,2) W_3c(:,2)], ...
    'RowNames', assetNames(:), ...
    'VariableNames', {'GMV_base','GMV_reopt','ERC_base','ERC_reopt'});
disp(Weights_3c);

% (2) relative risk contributions under SigmaStress, frozen vs re-optimized
RRCcompare_3c = array2table(100*[RRC_3b(:,1) RRC_3c(:,1) RRC_3b(:,3) RRC_3c(:,2)], ...
    'RowNames', assetNames(:), ...
    'VariableNames', {'GMV_frozen','GMV_reopt','ERC_frozen','ERC_reopt'});
disp(RRCcompare_3c);

% (3) portfolio metrics under SigmaStress, frozen vs re-optimized
RiskComparison_3c = table(labels_3c, 100*vol_3b([1 3])', 100*vol_3c', ...
    DR_3b([1 3])', DR_3c', riskBudgetError_3b([1 3]), riskBudgetError_3c, ...
    1./HHI_3a([1 3]), 1./HHI_3c, eqRRC_3b([1 3]), eqRRC_3c, 100*L1_3c, ...
    'VariableNames', {'Portfolio','VolFrozenPct','VolReoptPct','DRFrozen','DRReopt', ...
                      'RBEFrozen','RBEReopt','NeffFrozen','NeffReopt', ...
                      'EquityRRCFrozenPct','EquityRRCReoptPct','L1FromBasePct'});
disp(RiskComparison_3c);

disp(array2table([assetVol, corrMat(:,5), CorrStress(:,5)], 'RowNames', assetNames, ...
    'VariableNames', {'Vol','Corr_GovA_base','Corr_GovA_stress'}))

%% 3 — Realized Evaluation Period Performance
labels_3perf = {'GMV','MDP','ERC','GMV_stress','ERC_stress'};
W_3perf = [W_3a, W_3c];                             % N x 5

Perf_3 = table();
for k = 1:size(W_3perf,2)
    m = computePerformanceMetrics(retEva * W_3perf(:,k), periodsPerYear, rfAnnual);
    Perf_3 = [Perf_3; m];                           % stack one row per portfolio
end
Perf_3.Properties.RowNames = labels_3perf;          % AnnReturn = CAGR here
disp(Perf_3);

%% Supporting statistics quoted in the text of the report
fprintf('\n---------- Supporting statistics quoted in the report ----------\n');
% Exercise 1: end points of the two frontiers
fprintf('1a frontier: GMV vol %.2f%%, highest return %.2f%% | 1b frontier: GMV vol %.2f%%, highest return %.2f%%\n', ...
    100*volGMV_1a, 100*max(retFront_1a), 100*volGMV_1b, 100*max(retFront_1b));
% Exercise 1.4 and 3.4: calendar-year 2022 returns and the change in volatilities and correlations
is2022 = year(retDates) == 2022;
disp(array2table(100*[prod(1 + ret(is2022,:), 1) - 1; assetVol'; std(retEva)*sqrt(periodsPerYear)], ...
    'VariableNames', assetNames, 'RowNames', {'Return2022Pct','VolEstPct','VolEvaPct'}));
iFI = ismember(assetNames, [govBondAssets; creditAssets]);
iEq = ismember(assetNames, equityAssets);
iAll = true(1, N);
pairs = {'all pairs', iAll, iAll; 'within fixed income', iFI, iFI; 'fixed income - equity', iFI, iEq; 'within equity', iEq, iEq};
for k = 1:size(pairs, 1)
    fprintf('Average correlation, %s: %.2f (2010-2019) -> %.2f (2020-2023)\n', pairs{k,1}, ...
        pairMean(corrMat, pairs{k,2}, pairs{k,3}), pairMean(corrEva, pairs{k,2}, pairs{k,3}));
end
named = {'Credit_A','Credit_B'; 'GovBond_A','Equity_A'; 'Credit_A','Equity_A'};
for k = 1:size(named, 1)
    a = strcmp(assetNames, named{k,1});  b = strcmp(assetNames, named{k,2});
    fprintf('Correlation %s - %s: %.2f -> %.2f\n', named{k,1}, named{k,2}, corrMat(a,b), corrEva(a,b));
end
% Exercise 1.3: share of the L1 distance due to GovBond_B
iGB = strcmp(assetNames, 'GovBond_B');
fprintf('1c: L1 distance %.1f%%, of which GovBond_B %.1f%%\n', 100*deltaResampled, 100*abs(wResampled(iGB) - wMS_1b(iGB)));
% Exercise 2: risk aversion, correlations with the reference, view volatility, one view at a time
fprintf('2a: lambda = %.2f\n', lambda);
corrRef = (Sigma*wRef) ./ (assetVol * sqrt(wRef'*Sigma*wRef));
disp(array2table(corrRef', 'VariableNames', assetNames, 'RowNames', {'CorrWithReference'}));
fprintf('2a: volatility of the View 3 portfolio %.2f%%\n', 100*sqrt(P(3,:)*Sigma*P(3,:)'));
for k = 2:3
    Pk = P(k,:);  Om = tau * (c1(k) * (Pk*Sigma*Pk'));
    muK = piEq + priorMeanCov*Pk' * ((Pk*priorMeanCov*Pk' + Om) \ (Q(k) - Pk*piEq));
    fprintf('2a: View %d alone -> posterior Equity_C - Equity_B spread %.2f%%\n', k, 100*(P(2,:)*muK));
end
fprintf('2c: Neff of MS hist. (BL mandate) %.2f\n', 1/sum(wMS_hist_2c.^2));
% Exercise 3c: share of capital reallocated (half the L1 distance)
fprintf('3c: capital reallocated GMV %.1f%%, ERC %.1f%%\n', 50*L1_3c(1), 50*L1_3c(2));

%% Export weights to the template (Exercises 1-3)
groupID = "Group03";                                 

% Portfolio_IDs as in the template (do not rename) and the matching weights
portfolioIDs = {'E1_GMV_BASE','E1_MAXSHARPE_BASE','E1_MAXSHARPE_MANDATE','E1_MAXSHARPE_RESAMPLED', ...
                'E2_BL_BASE','E2_BL_HIGHCONF', ...
                'E3_GMV','E3_MDP','E3_ERC','E3_GMV_STRESS','E3_ERC_STRESS'};
W_export = [wGMV_1a, wMS_1a, wMS_1b, wResampled, ...
            wMS_2a, wMS_2b, ...
            wGMV_3a, wMDP_3a, wERC_3a, wGMV_3c, wERC_3c];

% Clean numerical noise (e.g. 1e-11) and make each column sum exactly to 1
W_export(abs(W_export) < 1e-8) = 0;
W_export = W_export ./ sum(W_export, 1);

% Checks required by the template
if any(W_export(:) < 0),                      error('Negative weight found.'); end
if any(abs(sum(W_export,1) - 1) > 1e-12),      error('Weights do not sum to 1.'); end

% Copy the empty template into the output folder and fill the copy
templateFile = fullfile(dataDir, 'Weights_Template_Version_A.xlsx');
outFile = fullfile(outDir, 'Group03_Weights.xlsx');
copyfile(templateFile, outFile);

staticTbl = readtable(outFile, 'Sheet', 'STATIC_WEIGHTS');
nRows = height(staticTbl);
weightCol = zeros(nRows,1);
for r = 1:nRows
    k = find(strcmp(portfolioIDs, staticTbl.Portfolio_ID{r}));   % which portfolio
    i = find(strcmp(assetNames,   staticTbl.Asset{r}));          % which asset
    if isempty(k) || isempty(i)
        error('Row %d: unknown Portfolio_ID or Asset.', r);
    end
    weightCol(r) = W_export(i,k);
end

% Write values only (no formulas): Group_ID in column A, Weight in column F
writematrix(repmat(groupID, nRows, 1), outFile, 'Sheet', 'STATIC_WEIGHTS', 'Range', 'A2');
writematrix(weightCol,             outFile, 'Sheet', 'STATIC_WEIGHTS', 'Range', 'F2');
writematrix(groupID,               outFile, 'Sheet', 'INFO',           'Range', 'A2');

fprintf('Weights written to %s (%d rows)\n', outFile, nRows);

%% Local functions
function m = pairMean(C, a, b)
% average correlation between the assets selected by a and b (distinct pairs only)
    block = C(a, b);
    if isequal(a, b)
        block = block(triu(true(size(block)), 1));
    end
    m = mean(block(:));
end
