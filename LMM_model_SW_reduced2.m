% Reduced LME: pool hemispheres (no Group). Model: Duration ~ State + (1 + State | Subject)
% Assumes BBs_ind and BBw_ind exist in workspace and use the same subject ordering.
clearvars
load("beta_bursts_info.mat");
clearvars -except BBs_ind BBw_ind 
%%
useREML = true; % set false to use ML if comparing fixed-effect models

% Subject IDs in the specified order
subjectIDs = {'WUE02','WUE03','WUE04','WUE06','WUE07','WUE09','WUE10','WUE11'};

% Helper to stack one condition (Stand or Walk)
function T = stackCondition(cellArr, stateName, subjectIDs)
    nSubjects = numel(cellArr);
    Duration = [];
    State = {};
    Subject = {};
    for s = 1:nSubjects
        A = cellArr{s};
        % Skip empty or non-numeric gracefully
        if isempty(A)
            d = [];
        else
            if ~isnumeric(A)
                error('Each cell must contain a numeric array.');
            end
            if size(A,2) < 1
                d = [];
            else
                d = A(:,1);
            end
        end
        if ~isempty(d)
            n = numel(d);
            Duration = [Duration; d(:)];
            State = [State; repmat({stateName}, n, 1)];
            if s <= numel(subjectIDs)
                sid = subjectIDs{s};
            else
                sid = sprintf('S%02d', s);
            end
            Subject = [Subject; repmat({sid}, n, 1)];
        end
    end
    T = table(double(Duration), categorical(State), categorical(Subject), ...
        'VariableNames', {'Duration','State','Subject'});
end

% Build tables for Stand and Walk (pooled across hemispheres)
Tstand = stackCondition(BBs_ind, 'Stand', subjectIDs);
Twalk  = stackCondition(BBw_ind, 'Walk',  subjectIDs);

% Combine into single table
tbl = [Tstand; Twalk];

% Ensure reference level for State (Stand first)
tbl.State = reordercats(tbl.State, {'Stand','Walk'});

% Quick sanity check
disp(head(tbl,20));

% Fit reduced LME
if useREML
    fitMethod = 'REML';
else
    fitMethod = 'ML';
end

formula = 'Duration ~ State + (1 + State|Subject)';
lmeReduced = fitlme(tbl, formula, 'FitMethod', fitMethod);

% Display model summary and fixed effects
disp(lmeReduced)
disp('Fixed-effects coefficients:')
disp(lmeReduced.Coefficients)

% Get covariance parameters (random-effects covariance and residual variance)
[psi, residVar, stats] = covarianceParameters(lmeReduced);
disp('Random-effects covariance (psi):')
psi
disp('Residual variance:')
residVar

% If psi{1} exists, display covariance matrix, stds and correlations
if ~isempty(psi) && ~isempty(psi{1})
    covMat = psi{1};
    fprintf('Random-effects covariance matrix for Subject:\n');
    disp(covMat);
    sd = sqrt(diag(covMat));
    fprintf('Random-effects std devs:\n'); disp(sd);
    corrMat = covMat ./ (sd * sd');
    fprintf('Random-effects correlation matrix:\n'); disp(corrMat);
end

% ANOVA (marginal tests)
disp('ANOVA (marginal tests):')
disp(anova(lmeReduced))

% Diagnostics and fixed-effect estimates plot
figure;
subplot(2,2,1); plotResiduals(lmeReduced,'fitted'); title('Residuals vs Fitted');
subplot(2,2,2); plotResiduals(lmeReduced,'histogram'); title('Residuals Histogram');
subplot(2,2,3); plotResiduals(lmeReduced,'probability'); title('Normal Q-Q');

% Plot fixed-effect estimates with exact 95% CIs
fe = lmeReduced.Coefficients;
names = fe.Name;
est = fe.Estimate;
ci = coefCI(lmeReduced); % Nx2 [lower upper]
lower = ci(:,1); upper = ci(:,2);
errneg = est - lower;
errpos = upper - est;

subplot(2,2,4)
hold on
errorbar(1:numel(est), est, errneg, errpos, 'o','MarkerFaceColor','b')
xlim([0.5 numel(est)+0.5])
xticks(1:numel(est)); xticklabels(names); xtickangle(30)
yline(0,'--k')
xlabel('Fixed-effect term'); ylabel('Estimate (95% CI)')
title('Fixed Effects Estimates')
grid on
hold off
