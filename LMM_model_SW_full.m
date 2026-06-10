% Assemble cells and fit linear mixed-effects model
% Assumes variables in workspace:
%   BBsPlus_ind, BBwPlus_ind, BBsMinus_ind, BBwMinus_ind
% Each is a 1x8 cell array, each cell is an N_i-by-2 numeric array.
% We use column 1 (duration). Missing entries can be NaN or empty.
clearvars
load("beta_bursts_info.mat");
% clearvars -except BBsPlus_ind BBwPlus_ind BBsMinus_ind BBwMinus_ind
clearvars -except BBs_ind_L BBs_ind_R BBw_ind_L BBw_ind_R
BBsPlus_ind = BBs_ind_R;
BBwPlus_ind = BBw_ind_R;
BBsMinus_ind = BBs_ind_L;
BBwMinus_ind = BBw_ind_L; 
%%
% LME fit for Duration with State, Group, interaction, and random intercept+slopes
% Requires workspace variables:
%   BBsPlus_ind, BBwPlus_ind, BBsMinus_ind, BBwMinus_ind
% Each is a 1x8 or 8x1 cell array. Each cell: Ni-by-2 numeric; we use column 1.

useREML = true; % true -> REML, false -> ML

% Subject IDs in the specified order
subjectIDs = {'WUE02','WUE03','WUE04','WUE06','WUE07','WUE09','WUE10','WUE11'};

% Helper to stack one condition
function T = stackCondition(cellArr, stateName, groupName, subjectIDs)
    nSubjects = numel(cellArr);
    Duration = [];
    State = {};
    Group = {};
    Subject = {};
    for s = 1:nSubjects
        A = cellArr{s};
        if isempty(A)
            d = []; % skip
        else
            % if A has at least one column, take first column
            if ~isnumeric(A)
                error('Each cell must contain a numeric array.');
            end
            if size(A,2) < 1
                d = [];
            else
                d = A(:,1);
            end
        end
        % Convert empty arrays or NaNs handled below
        n = numel(d);
        if n>0
            Duration = [Duration; d(:)];
            State = [State; repmat({stateName}, n, 1)];
            Group = [Group; repmat({groupName}, n, 1)];
            % assign subject ID for each row (repeat)
            if s <= numel(subjectIDs)
                sid = subjectIDs{s};
            else
                sid = sprintf('S%02d', s);
            end
            Subject = [Subject; repmat({sid}, n, 1)];
        end
    end
    % Build table; convert to categorical for factors
    T = table(double(Duration), categorical(State), categorical(Group), categorical(Subject), ...
        'VariableNames', {'Duration','State','Group','Subject'});
end

% Build tables for the four conditions
T1 = stackCondition(BBsPlus_ind,  'Stand', 'Plus',  subjectIDs);
T2 = stackCondition(BBwPlus_ind,  'Walk',  'Plus',  subjectIDs);
T3 = stackCondition(BBsMinus_ind, 'Stand', 'Minus', subjectIDs);
T4 = stackCondition(BBwMinus_ind, 'Walk',  'Minus', subjectIDs);

% Combine into one table
tbl = [T1; T2; T3; T4];

% Ensure Duration numeric and mark missing rows (rows with NaN Duration) are left as NaN
% fitlme omits observations with NaN in any required field by default.
tbl.Duration = double(tbl.Duration);

% Optional: set reference levels if you want specific reference coding
% For example, make Stand and Plus the reference levels (common default)
tbl.State = reordercats(tbl.State, {'Stand','Walk'});
tbl.Group = reordercats(tbl.Group, {'Plus','Minus'});

% Display head of table for sanity check
disp(head(tbl,20));

% Fit the model
if useREML
    fitMethod = 'REML';
else
    fitMethod = 'ML';
end

% Formula: fixed effects State*Group, random intercept and State slope by Subject
formula = 'Duration ~ State*Group + (1 + State|Subject)';

lme = fitlme(tbl, formula, 'FitMethod', fitMethod);

% Display core outputs
disp(lme)                     % brief summary
disp('Fixed-effects coefficients (table):')
disp(lme.Coefficients)        % fixed-effects table (Name, Estimate, SE, tStat, DF, pValue, etc.)

% Correct way to get covariance parameters (random-effects covariances and residual variance)
[psi, residVar, stats] = covarianceParameters(lme);
disp('covarianceParameters output (psi for random-effects terms, residVar for residual var):')
psi  % cell array for each random-effects grouping term
residVar

% If you want the structured display (like std and correlation), compute from psi:
% psi{1} is the covariance matrix for Subject random effects (if only one random term)
if ~isempty(psi) && ~isempty(psi{1})
    covMat = psi{1}; % e.g., 2x2 matrix if (1 + State|Subject)
    fprintf('Random-effects covariance matrix (Subject):\n');
    disp(covMat);
    % convert to std and corr
    sd = sqrt(diag(covMat));
    corrMat = covMat ./ (sd * sd');
    fprintf('Random-effects stds:\n'); disp(sd);
    fprintf('Random-effects correlation matrix:\n'); disp(corrMat);
end

% ANOVA (marginal tests)
disp('ANOVA (marginal tests):')
disp(anova(lme))

% Diagnostics plots (uncomment to show)
figure;
subplot(2,2,1); plotResiduals(lme,'fitted'); title('Residuals vs Fitted');
subplot(2,2,2); plotResiduals(lme,'histogram'); title('Residuals Histogram');
subplot(2,2,3); plotResiduals(lme,'probability'); title('Normal Q-Q');
% Replace plotEffects(lme,'Fixed') with this:
feTable = lme.Coefficients;           % table with Estimate and SE
names = feTable.Name;
est = feTable.Estimate;
se  = feTable.SE;
ci95 = 1.96 * se;                     % approximate 95% CI

subplot(2,2,4)
hold on
h = errorbar(1:numel(est), est, -ci95, ci95, 'o', 'MarkerFaceColor','b');
xlim([0.5 numel(est)+0.5])
xticks(1:numel(est))
xticklabels(names)
xtickangle(30)
yline(0,'--k')
xlabel('Fixed-effect term')
ylabel('Estimate (±95% CI)')
title('Fixed Effects Estimates')
grid on
hold off
