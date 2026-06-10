clear 

load("swing_stance_BBds_stnMinus.mat")
stBBdM = bbd_stance_allll; swBBdM = bbd_swing_allll;

load("swing_stance_BBds_stnPlus.mat")
stBBdP = bbd_stance_allll; swBBdP = bbd_swing_allll;

%%
figure; 
scatter(ones(length(stBBdM),1),stBBdM,'filled','k');
hold on; scatter(4*ones(length(swBBdM),1),swBBdM,'filled','k');
hold on; 
plot([1,4],[mean(stBBdM),mean(swBBdM)],'k--o'); hold on

scatter(2*ones(length(stBBdP),1),stBBdP,'filled','b');
hold on; scatter(5*ones(length(swBBdP),1),swBBdP,'filled','b');
hold on; 
plot([2,5],[mean(stBBdP),mean(swBBdP)],'b--o'); hold on

stBBdall = [stBBdM;stBBdP]; swBBdall = [swBBdM;swBBdP];
scatter(0*ones(length(stBBdall),1),stBBdall,'filled','r');
hold on; scatter(3*ones(length(swBBdall),1),swBBdall,'filled','r');
hold on
plot([0,3],[mean(stBBdall),mean(swBBdall)],'r-*'); 

xlim([-1 6])
ylim([80 220])

[h,p] = ttest2(stBBdall,swBBdall)
[hp,pp] = ttest2(stBBdP,swBBdP)
[hm,pm] = ttest2(stBBdM,swBBdM)
