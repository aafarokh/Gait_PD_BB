clear

% Add JIDT jar library to the path, and disable warnings that it's already there:
warning('off','MATLAB:Java:DuplicateClass');
javaaddpath('/Users/amirali/Documents/MATLAB/infodynamics-dist-1/infodynamics.jar');
% Add utilities to the path
addpath('/Users/amirali/Documents/MATLAB/infodynamics-dist-1/demos/octave');

%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
load('/Users/amirali/Desktop/PD_Gait_SW/beta_bursts_info.mat');

%~~~~~~~~Plot the beta burst durations~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
x1=ones(1,size(BBs,1)); x2= 2*ones(1,size(BBw,1));
y1=BBs(:,1); y2=BBw(:,1);
% y=[y1 y2];
figure;
swarmchart(x1,y1,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
hold on; 
swarmchart(x2,y2,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);
    line([1-.4 1+.4],[mean(BBs(:,1)) mean(BBs(:,1))],'Color','k','LineWidth',2); hold on
    scatter(1,mean(BBs(:,1)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k'); hold on
    line([2-.4 2+.4],[mean(BBw(:,1)) mean(BBw(:,1))],'Color','k','LineWidth',2); hold on
    scatter(2,mean(BBw(:,1)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k')
    xticks([1 2])
    xticklabels({'S','W'})
    set(gca,'FontWeight','bold','FontSize',12)
    ylabel('Beta burst duration (ms)')
figure;
for i=1:8
    swarmchart(ones(1,size(BBs_ind{i},1)),BBs_ind{i}(:,1),'filled'); hold on
end
    line([1-.4 1+.4],[mean(BBs(:,1)) mean(BBs(:,1))],'Color','k','LineWidth',2); hold on
    scatter(1,mean(BBs(:,1)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k')
for i=1:8
    swarmchart(2*ones(1,size(BBw_ind{i},1)),BBw_ind{i}(:,1),'filled'); hold on
end
    line([2-.4 2+.4],[mean(BBw(:,1)) mean(BBw(:,1))],'Color','k','LineWidth',2); hold on
    scatter(2,mean(BBw(:,1)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k')
    xticks([1 2])
    xticklabels({'S','W'})
    set(gca,'FontWeight','bold','FontSize',12)
    ylabel('Beta burst duration (ms)')
% %~~~~~~~~Plot the beta burst amplitudes~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% x1=ones(1,size(BBs,1)); x2= 2*ones(1,size(BBw,1));
% y1=BBs(:,2); y2=BBw(:,2);
% % y=[y1 y2];
% figure;
% swarmchart(x1,y1,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
% hold on; 
% swarmchart(x2,y2,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5)
%     line([1-.4 1+.4],[mean(BBs(:,2)) mean(BBs(:,2))],'Color','k','LineWidth',2); hold on
%     scatter(1,mean(BBs(:,2)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k'); hold on
%     line([2-.4 2+.4],[mean(BBw(:,2)) mean(BBw(:,2))],'Color','k','LineWidth',2); hold on
%     scatter(2,mean(BBw(:,2)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k')
% figure; 
% for i=1:8
%     swarmchart(ones(1,size(BBs_ind{i},1)),BBs_ind{i}(:,2),'filled'); hold on
% end
%     line([1-.4 1+.4],[mean(BBs(:,2)) mean(BBs(:,2))],'Color','k','LineWidth',2); hold on
%     scatter(1,mean(BBs(:,2)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k')
% for i=1:8
%     swarmchart(2*ones(1,size(BBw_ind{i},1)),BBw_ind{i}(:,2),'filled'); hold on
% end
%     line([2-.4 2+.4],[mean(BBw(:,2)) mean(BBw(:,2))],'Color','k','LineWidth',2); hold on
%     scatter(2,mean(BBw(:,2)),140,'d','LineWidth',2,'MarkerFaceColor','w','MarkerEdgeColor','k')

%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '20');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
info=zeros(8,1);
ymean=[]; E=[]; pval=[];

%this is to chop the data in S or W with respect to the size of the
%smallest group (equipopulization)
figure; title('MI between the states and all the BBd'); hold on
for i=1:8
    if size(BBs_ind{i},1) >= size(BBw_ind{i},1)
        data = [[ones(size(BBw_ind{i},1),1);2*ones(size(BBw_ind{i},1),1)],[BBs_ind{i}(1:size(BBw_ind{i},1),1);BBw_ind{i}(:,1)]];
        data = data(randperm(size(data, 1)), :);
    elseif size(BBs_ind{i},1) < size(BBw_ind{i},1)
        data = [[ones(size(BBs_ind{i},1),1);2*ones(size(BBs_ind{i},1),1)],[BBs_ind{i}(:,1);BBw_ind{i}(1:size(BBs_ind{i},1),1)]];
        data = data(randperm(size(data, 1)), :);
    end

% %this is to consider all the data from S and W regardless of their sizes
% data = [[ones(size(BBw_ind{i},1),1);2*ones(size(BBw_ind{i},1),1)],[BBs_ind{i}(1:size(BBw_ind{i},1),1);BBw_ind{i}(:,1)]];
% data = data(randperm(size(data, 1)), :);

% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(data(:,1)));
destination = octaveToJavaDoubleArray(zscore(data(:,2)));
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

% info(i)=result;
% ymean=[ymean, measDist.getMeanOfDistribution()];
% E=[E,measDist.getStdOfDistribution()];
% pval=[pval, measDist.pValue];
infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end


errorbar(i,mean(shuffled_mean), mean(shuffledstD),'o','LineWidth',2)
hold on
scatter((i+.2)*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(i,0,'*','m','LineWidth',2)
        hold on
    end
% ylim([-0.01 0.5])
% xlim([0 3])
hold on
swarmchart((i+.2)*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(i*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);
drawnow
end
ylabel('Mututal Information (nats)')
xlabel('I (state; BBd)')
set(gca,'FontSize',12,'FontWeight','bold')
% xticks([1 2])
% xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})



% figure; title('MI between the states and BBd for each subject')
% errorbar(ymean, E,'x','LineWidth',2)
% hold on
% scatter(1:1:8,info,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
% for i=1:8
%     if pval(i)<0.05
%         scatter(i,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% end
% % ylim([-.5 0.5])
% xlim([0 9])
% ylabel('Mututal Information (nats)')
% xlabel('Subjects')
% set(gca,'FontSize',12,'FontWeight','bold')
% % yticks([0 1])
% % yticklabels({'0','1'})

%% ------------------------------------------------------------------------
%The same as above, for the whole subjects together though:
clear data
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:

% %This is to remove subject 1, to run a sensitivity analysis and makes sure
% %if this subject does not bias the information analysis:
% BBs=[]; BBw=[]; 
% for i=2:length(filenames)
%     BBs=[BBs;BBs_ind{1,i}];
%     BBw=[BBw;BBw_ind{1,i}];
% end

%this is to chop the data in S or W with respect to the size of the
%smallest group (equipopulization)
% if size(BBs_ind{i},1) >= size(BBw_ind{i},1)
if size(BBs,1) >= size(BBw,1)
    data = ones(size(BBw,1)+size(BBw,1),2);
    data(size(BBw,1)+1:end,1)=2*ones(size(BBw,1),1);
    data(1:size(BBw,1),2)=BBs(1:size(BBw,1),1);
    data(size(BBw,1)+1:end,2)=BBw(:,1);
% elseif size(BBs_ind{i},1) < size(BBw_ind{i},1)
elseif size(BBs,1) < size(BBw,1)
    data = ones(size(BBs,1)+size(BBs,1),2);
    data(size(BBs,1)+1:end,1)=2*ones(size(BBs,1),1);
    data(1:size(BBs,1),2)=BBs(:,1);
    data(size(BBs,1)+1:end,2)=BBw(1:size(BBs,1),1);
end

% %this is to consider all the data from S and W regardless of their sizes
% data = ones(size(BBs,1)+size(BBw,1),2);
% data(size(BBs,1)+1:end,1)=2*ones(size(BBw,1),1);
% data(1:size(BBs,1),2)=BBs(:,1);
% data(size(BBs,1)+1:end,2)=BBw(:,1);

data = data(randperm(size(data, 1)), :);


% if size(BBsMinus_ind{i},1) >= size(BBwMinus_ind{i},1)
if size(BBsMinus,1) >= size(BBwMinus,1)
    dataminus = ones(size(BBwMinus,1)+size(BBwMinus,1),2);
    dataminus(size(BBwMinus,1)+1:end,1)=2*ones(size(BBwMinus,1),1);
    dataminus(1:size(BBwMinus,1),2)=BBsMinus(1:size(BBwMinus,1),1);
    dataminus(size(BBwMinus,1)+1:end,2)=BBwMinus(:,1);
% elseif size(BBsMinus_ind{i},1) < size(BBwMinus_ind{i},1)
elseif size(BBsMinus,1) < size(BBwMinus,1)
    dataminus = ones(size(BBsMinus,1)+size(BBsMinus,1),2);
    dataminus(size(BBsMinus,1)+1:end,1)=2*ones(size(BBsMinus,1),1);
    dataminus(1:size(BBsMinus,1),2)=BBsMinus(:,1);
    dataminus(size(BBsMinus,1)+1:end,2)=BBwMinus(1:size(BBsMinus,1),1);
end
dataminus=dataminus(randperm(size(dataminus, 1)), :);

% if size(BBsPlus_ind{i},1) >= size(BBwPlus_ind{i},1)
if size(BBsPlus,1) >= size(BBwPlus,1)
    dataplus = ones(size(BBwPlus,1)+size(BBwPlus,1),2);
    dataplus(size(BBwPlus,1)+1:end,1)=2*ones(size(BBwPlus,1),1);
    dataplus(1:size(BBwPlus,1),2)=BBsPlus(1:size(BBwPlus,1),1);
    dataplus(size(BBwPlus,1)+1:end,2)=BBwPlus(:,1);
% elseif size(BBsPlus_ind{i},1) < size(BBwPlus_ind{i},1)
elseif size(BBsPlus,1) < size(BBwPlus,1)
    dataplus = ones(size(BBsPlus,1)+size(BBsPlus,1),2);
    dataplus(size(BBsPlus,1)+1:end,1)=2*ones(size(BBsPlus,1),1);
    dataplus(1:size(BBsPlus,1),2)=BBsPlus(:,1);
    dataplus(size(BBsPlus,1)+1:end,2)=BBwPlus(1:size(BBsPlus,1),1);
end
dataplus=dataplus(randperm(size(dataplus, 1)), :);

%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(1*data(:,1)));
destination = octaveToJavaDoubleArray(zscore(1*data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '20');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the states and all the BBd'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);


%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and all the BBds'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (states; BBd)')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the states and all the BBd'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);
%% ------------------------------------STN-
%~~~ The same as above for STN- group
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(1*dataminus(:,1)));
destination = octaveToJavaDoubleArray(zscore(1*dataminus(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '20');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the states and all the BBd for STN -'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);


%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and all the BBds'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (states; BBd)')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the states and all the BBd for STN -'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);
%% -----------------------------STN+
%~~~~~~~ The same as above for STN+ group
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(1*dataplus(:,1)));
destination = octaveToJavaDoubleArray(zscore(1*dataplus(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '20');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the states and all the BBd for STN +'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);


%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and all the BBds'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (states; BBd)')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the states and all the BBd for STN +'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);
%% ------------------------------------------------------------------------
%The same as above, for the mean of the BB duration though:
clear data infoResult shuffled_mean shuffledstD pvals
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
data(:,1) = [ones(8,1);2*ones(8,1)];
Sfeatures = zeros(8,1); Wfeatures = zeros(8,1);
for i=1:8
    Sfeatures(i)=[mean(BBs_ind{i}(:,1))];
    Wfeatures(i)=[mean(BBw_ind{i}(:,1))];
end
data(:,2) = [Sfeatures;Wfeatures];
%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(data(:,1)));
destination = octaveToJavaDoubleArray(zscore(data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '4');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the states and mean of the BBd'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.7,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 1])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and mean of the BBd'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (state; mean(BBd))')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the states and mean of the BBd'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.7,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 1])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%% ------------------------------------------------------------------------
%The same as above, for the mean of the BB duration in STN-:
clear data infoResult shuffled_mean shuffledstD pvals
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
data(:,1) = [ones(8,1);2*ones(8,1)];
Sfeatures = zeros(8,1); Wfeatures = zeros(8,1);
for i=1:8
    Sfeatures(i)=[mean(BBsMinus_ind{i}(:,1))];
    Wfeatures(i)=[mean(BBwMinus_ind{i}(:,1))];
end
data(:,2) = [Sfeatures;Wfeatures];
%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(data(:,1)));
destination = octaveToJavaDoubleArray(zscore(data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '4');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the states and mean of the BBd for STN -'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.7,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 1])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and mean of the BBd'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (state; mean(BBd))')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the states and mean of the BBd for STN -'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.7,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 1])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%% ------------------------------------------------------------------------
%The same as above, for the mean of the BB duration in STN+:
clear data infoResult shuffled_mean shuffledstD pvals Sfeatures Wfeatures 
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
data(:,1) = [ones(8,1);2*ones(8,1)];
Sfeatures = zeros(8,1); Wfeatures = zeros(8,1);
for i=1:8
    Sfeatures(i)=[mean(BBsPlus_ind{i}(:,1))];
    if ~isempty(BBwPlus_ind{i})
        Wfeatures(i)=[mean(BBwPlus_ind{i}(:,1))];
    else
        Wfeatures(i)=0;
    end
end
data(:,2) = [Sfeatures;Wfeatures];
%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(data(:,1)));
destination = octaveToJavaDoubleArray(zscore(data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '4');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the states and mean of the BBd for STN +'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.7,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 1])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and mean of the BBd'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (state; mean(BBd))')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the states and mean of the BBd for STN +'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.7,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 1])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);
%% ------------------------------------------------------------------------
%To compute the mutual information between individual stride lengths/velocities and BBd:
clear data
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
SLvalues = [72.38, 52.23, 61.99, 64.56, 53.32, 62.03, 66.12, 54.58];
SLstd    = [.04, .04, .03, .09, .06, .06, .07, .05];
SVvalues = [65.8, 44.26, 50.4, 55.65, 49.37, 52.57, 60.66, 46.26];
SVstd    = [.06, .05, .04, .07, .07, .05, .05, .05];
SL={}; SV={};
data=[];
for i=1:length(filenames)
    makeSLs=[]; makeSVs=[];
    for ij=1:size(BBw_ind{i},1)
        makeSLs(ij)=SLvalues(i)+(rand-0.5)*2*SLstd(i);
        makeSVs(ij)=SVvalues(i)+(rand-0.5)*2*SVstd(i);
    end
    SL{i}=makeSLs';
    SV{i}=makeSVs';
    
    data = [data;[SV{i},BBw_ind{i}(:,1)]];
end


% %this is to consider all the data from S and W regardless of their sizes
% data = ones(size(BBs,1)+size(BBw,1),2);
% data(size(BBs,1)+1:end,1)=2*ones(size(BBw,1),1);
% data(1:size(BBs,1),2)=BBs(:,1);
% data(size(BBs,1)+1:end,2)=BBw(:,1);

data = data(randperm(size(data, 1)), :);
%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(1*data(:,1)));
destination = octaveToJavaDoubleArray(zscore(1*data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '20');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the stride lengths and all the BBd'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (stride length; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);


%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and all the BBds'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (states; BBd)')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the states and all the BBd'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
% ylim([-0.01 0.5])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; mean(BBd))')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%% Correlation between BBd mean and Stride length/velocity
AA= [SLvalues', Wfeatures];
[rhol, pvvl]=corr(SLvalues', Wfeatures)
figure;         scatter(AA(:,1),AA(:,2), 'filled','MarkerFaceColor','k')
%         hold on
%         txt=['\rho = ', num2str(round(rho,2)),' , p-val= ', num2str(round(pval,2))];
%         hold on
%         text(txtrefs(1),txtrefs(2),txt,'FontSize',12)
hold on

AB= [SVvalues', Wfeatures];
[rhov, pvV]=corr(SVvalues', Wfeatures)
figure;         scatter(AB(:,1),AB(:,2), 'filled','MarkerFaceColor','k')
%         hold on
%         txt=['\rho = ', num2str(round(rho,2)),' , p-val= ', num2str(round(pval,2))];
%         hold on
%         text(txtrefs(1),txtrefs(2),txt,'FontSize',12)
hold on


%% All subjects togehter and MI between the swing/stance states and all BBds for STN- :
clear data
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
load('/Users/amirali/Desktop/PD_Gait_SW_BB/swing_stance_BBds_stnMinus.mat');

%this is to chop the data in S or W with respect to the size of the
%smallest group (equipopulization)

% % if 

%     size(bbd_stance_allll,1) >= size(bbd_swing_allll,1)
%     data = ones(size(bbd_swing_allll,1)+size(bbd_swing_allll,1),2);
%     data(size(bbd_swing_allll,1)+1:end,1)=2*ones(size(bbd_swing_allll,1),1);
%     data(1:size(bbd_swing_allll,1),2)=bbd_stance_allll(1:size(bbd_swing_allll,1),1);
%     data(size(bbd_swing_allll,1)+1:end,2)=bbd_swing_allll;

% % elseif size(BBs_ind{i},1) < size(BBw_ind{i},1)
% %     data = ones(size(BBs,1)+size(BBs,1),2);
% %     data(size(BBs,1)+1:end,1)=2*ones(size(BBs,1),1);
% %     data(1:size(BBs,1),2)=BBs(:,1);
% %     data(size(BBs,1)+1:end,2)=BBw(1:size(BBs,1),1);
% % end

% %this is to consider all the data from Stance and Swing regardless of their sizes
data = ones(size(bbd_stance_allll,1)+size(bbd_swing_allll,1),2);
data(size(bbd_stance_allll,1)+1:end,1)=2*ones(size(bbd_swing_allll,1),1);
data(1:size(bbd_stance_allll,1),2)=bbd_stance_allll(:,1);
data(size(bbd_stance_allll,1)+1:end,2)=bbd_swing_allll(:,1);

data = data(randperm(size(data, 1)), :);
%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(1*data(:,1)));
destination = octaveToJavaDoubleArray(zscore(1*data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '4');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the swing and stance states and all the BBds for STN-'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([0 1])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; BBd)')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);


%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and all the BBds'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (states; BBd)')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the swing and stance states and all the BBds for STN-'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([0 1])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; BBd)')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%% ------------------------------------------------------------------------
%All subjects togehter and MI between the swing/stance states and all BBds for STN+ :
clear data
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
load('/Users/amirali/Desktop/PD_Gait_SW_BB/swing_stance_BBds_stnPlus.mat');

%this is to chop the data in S or W with respect to the size of the
%smallest group (equipopulization)

% % if 

%     size(bbd_stance_allll,1) >= size(bbd_swing_allll,1)
%     data = ones(size(bbd_swing_allll,1)+size(bbd_swing_allll,1),2);
%     data(size(bbd_swing_allll,1)+1:end,1)=2*ones(size(bbd_swing_allll,1),1);
%     data(1:size(bbd_swing_allll,1),2)=bbd_stance_allll(1:size(bbd_swing_allll,1),1);
%     data(size(bbd_swing_allll,1)+1:end,2)=bbd_swing_allll;

% % elseif size(BBs_ind{i},1) < size(BBw_ind{i},1)
% %     data = ones(size(BBs,1)+size(BBs,1),2);
% %     data(size(BBs,1)+1:end,1)=2*ones(size(BBs,1),1);
% %     data(1:size(BBs,1),2)=BBs(:,1);
% %     data(size(BBs,1)+1:end,2)=BBw(1:size(BBs,1),1);
% % end

% %this is to consider all the data from Stance and Swing regardless of their sizes
data = ones(size(bbd_stance_allll,1)+size(bbd_swing_allll,1),2);
data(size(bbd_stance_allll,1)+1:end,1)=2*ones(size(bbd_swing_allll,1),1);
data(1:size(bbd_stance_allll,1),2)=bbd_stance_allll(:,1);
data(size(bbd_stance_allll,1)+1:end,2)=bbd_swing_allll(:,1);

data = data(randperm(size(data, 1)), :);
%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(1*data(:,1)));
destination = octaveToJavaDoubleArray(zscore(1*data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '4');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the swing and stance states and all the BBds for STN+'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([0 1])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; BBd)')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);


%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and all the BBds'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (states; BBd)')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the swing and stance states and all the BBds for STN+'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([0 1])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; BBd)')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);

%% ------------------------------------------------------------------------
%All subjects togehter and MI between the swing/stance states and all BBds:
clear data
%%-------------------------------------------------------------------------
% 0. Load/prepare the data:
load('/Users/amirali/Desktop/PD_Gait_SW_BB/swing_stance_BBds_stnPlus.mat');
stanceBBd_stnPlus=bbd_stance_allll;
swingBBd_stnPlus=bbd_swing_allll;
clear bbd_stance_allll bbd_swing_allll
load('/Users/amirali/Desktop/PD_Gait_SW_BB/swing_stance_BBds_stnMinus.mat');
stanceBBd_stnMinus=bbd_stance_allll;
swingBBd_stnMinus=bbd_swing_allll;

%this is to chop the data in S or W with respect to the size of the
%smallest group (equipopulization)

% % if 
% bbd_stance_allll =[stanceBBd_stnMinus;stanceBBd_stnPlus]; bbd_stance_allll = bbd_stance_allll(randperm(size(bbd_stance_allll,1)),:);
% bbd_swing_allll = [swingBBd_stnMinus;swingBBd_stnPlus]; bbd_swing_allll = bbd_swing_allll(randperm(size(bbd_swing_allll,1)),:);
% 
%     size(bbd_stance_allll,1) >= size(bbd_swing_allll,1)
%     data = ones(size(bbd_swing_allll,1)+size(bbd_swing_allll,1),2);
%     data(size(bbd_swing_allll,1)+1:end,1)=2*ones(size(bbd_swing_allll,1),1);
%     data(1:size(bbd_swing_allll,1),2)=bbd_stance_allll(1:size(bbd_swing_allll,1),1);
%     data(size(bbd_swing_allll,1)+1:end,2)=bbd_swing_allll;

% % elseif size(BBs_ind{i},1) < size(BBw_ind{i},1)
% %     data = ones(size(BBs,1)+size(BBs,1),2);
% %     data(size(BBs,1)+1:end,1)=2*ones(size(BBs,1),1);
% %     data(1:size(BBs,1),2)=BBs(:,1);
% %     data(size(BBs,1)+1:end,2)=BBw(1:size(BBs,1),1);
% % end

% %this is to consider all the data from Stance and Swing regardless of their sizes
data = ones(size(stanceBBd_stnMinus,1)+size(swingBBd_stnMinus,1)+size(stanceBBd_stnPlus,1)+size(swingBBd_stnPlus,1),2);
data(size(stanceBBd_stnMinus,1)+size(stanceBBd_stnPlus,1)+1:end,1)=2*ones(size(swingBBd_stnMinus,1)+size(swingBBd_stnPlus,1),1);
data(1:size(stanceBBd_stnMinus,1)+size(stanceBBd_stnPlus,1),2)=[stanceBBd_stnMinus;stanceBBd_stnPlus];
data(size(stanceBBd_stnMinus,1)+size(stanceBBd_stnPlus,1)+1:end,2)=[swingBBd_stnMinus;swingBBd_stnPlus];
data = data(randperm(size(data, 1)), :);
%~~~~~~~
% Column indices start from 1 in Matlab:
source = octaveToJavaDoubleArray(zscore(1*data(:,1)));
destination = octaveToJavaDoubleArray(zscore(1*data(:,2)));
%%-------------------------------------------------------------------------
% 1. Construct the calculator:
calc = javaObject('infodynamics.measures.continuous.kraskov.MutualInfoCalculatorMultiVariateKraskov2');
% 2. Set any properties to non-default values:
% calc.setProperty('NOISE_LEVEL_TO_ADD', '0.0');
calc.setProperty('NORMALISE', 'true');
calc.setProperty('k', '4');
calc.setProperty('NUM_THREADS', '16');
calc.setProperty('NORM_TYPE', 'MAX_NORM');
calc.setProperty('TIME_DIFF', '0');
%--------------------------------------------------------------------------
for k=1:100
% 3. Initialise the calculator for (re-)use:
calc.initialise();
% 4. Supply the sample data:
calc.setObservations(source, destination);
% 5. Compute the estimate:
result = calc.computeAverageLocalOfObservations();
% fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats\n',result);

% 6. Compute the (statistical significance via) null distribution empirically (e.g. with 100 permutations):
permnum = 100;
measDist = calc.computeSignificance(permnum);

fprintf('MI_Kraskov (KSG) alg. 2(col_0 -> col_1) = %.4f nats (null: %.4f +/- %.4f std dev.; p(surrogate > measured)=%.5f from %d surrogates)\n', ...
	result, measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(), measDist.pValue, permnum);

infoResult(k)=result;
shuffled_mean(k)=measDist.getMeanOfDistribution();
shuffledstD(k)=measDist.getStdOfDistribution();
pvals(k)=measDist.pValue;
end

figure; title('MI between the swing and stance states and all the BBds'); hold on
errorbar(mean(shuffled_mean), mean(shuffledstD),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([0 1])
xlim([0 3])
ylabel('Mututal Information (nats)')
xlabel('I (state; BBd)')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean,'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);


%%This is the figure without considering the distribution and the for loop-
% figure; title('MI between the states and all the BBds'); hold on
% errorbar(measDist.getMeanOfDistribution(), measDist.getStdOfDistribution(),'x','LineWidth',2)
% hold on
% scatter(1,result,'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
% hold on
%     if measDist.pValue<0.05
%         scatter(1,-0.5,'*','m','LineWidth',2)
%         hold on
%     end
% ylim([-0.5 0.5])
% xlim([0 2])
% ylabel('Mututal Information (nats)')
% xlabel('I (states; BBd)')
% set(gca,'FontSize',12,'FontWeight','bold')
% xticklabels({})
% % yticks([0 1])
% % yticklabels({'0','1'})

figure; title('MI between the swing and stance states and all the BBds'); hold on
errorbar(mean(shuffled_mean)/log(2), mean(shuffledstD)/log(2),'x','LineWidth',2)
hold on
scatter(2*ones(k),infoResult/log(2),'filled','+','MarkerEdgeColor','r','MarkerFaceColor','w','LineWidth',2);
hold on
    if mean(pvals)<0.05
        scatter(1.5,.2,'*','m','LineWidth',2)
        hold on
    end
ylim([0 1])
xlim([0 3])
ylabel('Mututal Information (bits)')
xlabel('I (state; BBd)')
set(gca,'FontSize',12,'FontWeight','bold')
xticks([1 2])
xticklabels({'Shuffled','Original'})
% yticks([0 1])
% yticklabels({'0','1'})
hold on
swarmchart(2*ones(k),infoResult/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5); 
swarmchart(1*ones(k),shuffled_mean/log(2),'filled','MarkerFaceAlpha',0.5,'MarkerEdgeAlpha',0.5);