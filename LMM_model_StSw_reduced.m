% Pool STN+ and STN- data and fit reduced LMM with State as fixed effect only.
% Assumes the two MAT files define bbd_stance_allll and bbd_swing_allll as in prior code.

% Load data
load("swing_stance_BBds_stnMinus.mat");  % provides bbd_stance_allll, bbd_swing_allll
stBBdM = bbd_stance_allll(:);
swBBdM = bbd_swing_allll(:);

load("swing_stance_BBds_stnPlus.mat");   % provides bbd_stance_allll, bbd_swing_allll
stBBdP = bbd_stance_allll(:);
swBBdP = bbd_swing_allll(:);

% Pool all durations into one vector and create State factor
Duration = [stBBdM; swBBdM; stBBdP; swBBdP];
n_st = numel(stBBdM) + numel(stBBdP);
n_sw = numel(swBBdM) + numel(swBBdP);

State = [repmat({'Stance'}, n_st, 1);
         repmat({'Swing'},  n_sw, 1)];

% Create observation ID (one ID per measurement) for a random intercept
ObsID = (1:numel(Duration))';

% Build table
tbl = table(Duration, categorical(State), categorical(ObsID), ...
    'VariableNames', {'Duration','State','ObsID'});

% Reduced LMM: fixed effect = State only; random intercept per observation
% Note: with unique ObsID per row the random effect will be ~0. If you have a real grouping (subject, channel),
% replace 'ObsID' with that grouping variable.
lmeFormula = 'Duration ~ State + (1|ObsID)';
lme = fitlme(tbl, lmeFormula);

% Display results
disp(lme);
disp('ANOVA (Type III) for fixed effect State:');
anovaResults = anova(lme, 'DFMethod','Satterthwaite');
disp(anovaResults);

% Predicted marginal means for Stance and Swing (fixed-effects only)
predTbl = table(categorical({'Stance'; 'Swing'}), categorical((numel(Duration)+1:numel(Duration)+2)'), ...
    'VariableNames', {'State','ObsID'});
[ypred, yCI] = predict(lme, predTbl, 'Conditional', false);
emm = table({'Stance'; 'Swing'}, ypred, yCI(:,1), yCI(:,2), ...
    'VariableNames', {'State','PredictedDuration','Lower95CI','Upper95CI'});
disp('Predicted marginal means (fixed-effects):');
disp(emm);

% Optional: test difference Swing - Stance (predicted)
diff_SW = ypred(2) - ypred(1);
fprintf('Predicted difference (Swing - Stance): %.4f\n', diff_SW);
