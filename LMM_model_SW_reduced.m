% Reduced LME: pool Plus and Minus (no Group fixed effect)
% Uses random intercept and random State slope per Subject.
% Each cell array (BBsPlus_ind, BBwPlus_ind, BBsMinus_ind, BBwMinus_ind)
% is 1x8 or 8x1; each cell is Ni-by-2 numeric (we use column 1).
clearvars
load("beta_bursts_info.mat");
clearvars -except BBsPlus_ind BBwPlus_ind BBsMinus_ind BBwMinus_ind

%%

useREML = true; % set false to use ML (use ML when comparing fixed-effect models)

% Subject IDs in desired order
subjectIDs = {'WUE02','WUE03','WUE04','WUE06','WUE07','WUE09','WUE10','WUE11'};

% Helper to stack one condition (works for all four inputs)
function T = stackCondition(cellArr, stateName, subjectIDs)
    nSubjects = numel(cellArr);
    Duration = [];
    State = {};
    Subject = {};
    for s = 1:nSubjects
        A = cellArr{s};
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
        n = numel(d);
        if n>0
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

% Build tables for all four conditions (pooling Plus/Minus)
T1 = stackCondition(BBsPlus_ind,  'Stand', subjectIDs);
T2 = stackCondition(BBwPlus_ind,  'Walk',  subjectIDs);
T3 = stackCondition(BBsMinus_ind, 'Stand', subjectIDs);
T4 = stackCondition(BBwMinus_ind, 'Walk',  subjectIDs);

% Combine
tbl = [T1; T2; T3; T4];

% Ensure reference level for State
tbl.State = reordercats(tbl.State, {'Stand','Walk'});

% Show first rows for sanity
disp(head(tbl,20))

% Fit reduced LME
fitMethod = ternary(useREML, 'REML', 'ML'); % helper below
formula = 'Duration ~ State + (1 + State|Subject)';
lmeReduced = fitlme(tbl, formula, 'FitMethod', fitMethod);

% Display results
disp(lmeReduced)
disp('Fixed-effects coefficients:')
disp(lmeReduced.Coefficients)

% Random-effects covariance parameters
[psi, residVar] = covarianceParameters(lmeReduced);
disp('Random-effects covariance matrix for Subject (psi{1}):')
psi{1}
disp('Residual variance:')
residVar

% ANOVA (marginal tests)
disp('ANOVA (marginal tests):')
disp(anova(lmeReduced))

% Diagnostics: residuals and fixed-effect estimates plot
figure;
subplot(2,2,1); plotResiduals(lmeReduced,'fitted'); title('Residuals vs Fitted');
subplot(2,2,2); plotResiduals(lmeReduced,'histogram'); title('Residuals Histogram');
subplot(2,2,3); plotResiduals(lmeReduced,'probability'); title('Normal Q-Q');

% Fixed-effect estimates plot (no external helper)
fe = lmeReduced.Coefficients;
names = fe.Name;
est = fe.Estimate;
se  = fe.SE;
ci = coefCI(lmeReduced); % exact 95% CI
lower = ci(:,1);
upper = ci(:,2);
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

% Helper ternary function (local)
function out = ternary(cond, a, b)
    if cond, out = a; else out = b; end
end
