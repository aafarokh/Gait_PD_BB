% for i=1:8
%     Sfeatures(i)=[mean(BBs_ind{i}(:,1))];
%     Wfeatures(i)=[mean(BBw_ind{i}(:,1))];
% end
% Ls=ones(1,8);
% Lw=2*ones(1,8);
% 
% % L=[Ls;Lw];
% % [R,ntrial]=buildr([Sfeatures;Wfeatures],L);
% 
% [Rs,ntS]=buildr(Sfeatures,Ls);
% [Rw,ntW]=buildr(Wfeatures,Lw);

%%

R=zeros(1,1,8);
opts.nt=ones(8,1);

for i=1:8
    R(1,1,i)=(mean(BBs_ind{i}(:,1)))';
%     opts.nt(i)=numel(BBs_ind{i}(:,1));
end

% nb=1;
% option='ceqspace';
% Rs = binr(Rs, ntS, nb,option);

opt.nt=ntS;
opt.method='gs';
opt.bias='naive';

X = information(R, opt, 'I')
