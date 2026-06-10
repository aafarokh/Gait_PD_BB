% Load data
load("swing_stance_BBds_stnMinus.mat");  % provides bbd_stance_allll, bbd_swing_allll
stBBdM = bbd_stance_allll;
swBBdM = bbd_swing_allll;

load("swing_stance_BBds_stnPlus.mat");   % provides bbd_stance_allll, bbd_swing_allll
stBBdP = bbd_stance_allll;
swBBdP = bbd_swing_allll;

% Make column vectors (ensure column orientation)
stBBdM = stBBdM(:);
swBBdM = swBBdM(:);
stBBdP = stBBdP(:);
swBBdP = swBBdP(:);

% Combine into one vector and create factors
Duration = [stBBdM; swBBdM; stBBdP; swBBdP];

nM_st = numel(stBBdM);
nM_sw = numel(swBBdM);
nP_st = numel(stBBdP);
nP_sw = numel(swBBdP);

State = [repmat({'Stance'}, nM_st, 1);
         repmat({'Swing'},  nM_sw, 1);
         repmat({'Stance'}, nP_st, 1);
         repmat({'Swing'},  nP_sw, 1)];

Group = [repmat({'STNminus'}, nM_st + nM_sw, 1);
         repmat({'STNplus'},  nP_st + nP_sw, 1)];

% If lengths don't match, ensure grouping aligns with Duration length
% Create observation ID (one ID per measurement)
ObsID = (1:numel(Duration))';

% Build table for fitlme
tbl = table(Duration, categorical(State), categorical(Group), categorical(ObsID), ...
    'VariableNames', {'Duration', 'State', 'Group', 'ObsID'});

% Fit full LMM: fixed effects State, Group, and interaction; random intercept per ObsID
% Note: if ObsID is unique per row, the random-effect variance will be ~0.
lmeFormula = 'Duration ~ State*Group + (1|ObsID)';

lme = fitlme(tbl, lmeFormula);

% Display model summary and ANOVA (fixed-effect tests)
disp(lme);
disp('ANOVA (Type III) for fixed effects:');
anovaResults = anova(lme, 'DFMethod','Satterthwaite');
disp(anovaResults);

% Estimated marginal means (grouped predictions)
% Compute predicted marginal means for combinations of State x Group:
[newState, newGroup] = ndgrid({'Stance','Swing'}, {'STNminus','STNplus'});
predTbl = table(categorical(newState(:)), categorical(newGroup(:)), ...
    categorical((numel(Duration)+1:numel(Duration)+numel(newState(:)))'), ...
    'VariableNames', {'State','Group','ObsID'}); % ObsID dummy values not used for fixed effects prediction
[ypred, yCI] = predict(lme, predTbl, 'Conditional', false); % marginal (fixed-effects) predictions

emm = table(cellstr(predTbl.State), cellstr(predTbl.Group), ypred, yCI(:,1), yCI(:,2), ...
    'VariableNames', {'State','Group','PredictedDuration','Lower95CI','Upper95CI'});
disp('Predicted marginal means (fixed-effects):');
disp(emm);

% Optional: pairwise comparisons (State within each Group)
% Use linearHypothesis through coefTest for contrasts:
% Example: test Stance vs Swing for STNminus
% Build contrast vector for (State_Swing) + (State:Group interaction) terms depending on coding.
% A simple approach is to predict and subtract:
tbl_STNminus_Stance = table(categorical({'Stance'}), categorical({'STNminus'}), categorical(0), ...
    'VariableNames', {'State','Group','ObsID'});
tbl_STNminus_Swing  = table(categorical({'Swing'}),  categorical({'STNminus'}), categorical(0), ...
    'VariableNames', {'State','Group','ObsID'});
pS = predict(lme, tbl_STNminus_Stance, 'Conditional', false);
pW = predict(lme, tbl_STNminus_Swing,  'Conditional', false);
fprintf('Difference (Swing - Stance) for STNminus (predicted): %.4f\n', pW - pS);

% End of script
