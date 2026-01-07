% Main Loop  across subjects

clear
clc
close('all')


tic

% Contains Triplet Comp Rdat code
load IndDat
load parmfinal.mat
parm_i = parm;


Ns = size(Rdat,1);    % number of subj
Nd = size(Rdat,2);    % number of conditions

np = Ns+Nd+6; % number of parameters (6 since I added a new t1 parameter)

options = optimoptions('particleswarm','SwarmSize',50,'UseParallel',true,'Display','iter','MaxIter',1000,'InitialPoints',parm_i);

%options = optimoptions('particleswarm','SwarmSize',50,'UseParallel',true,'Display','iter','MaxIter',1000);


reps = 1;  % number of replications per subject


%% Quantum upper and lower bounds
%Final Fit
lb = eps.*ones(np,1); 
ub = (0.7).*ones(np,1);
lb(2) = 10; %well width
ub(2) = 15; 
lb(3) = 25; %the end/edge portion/tunneling region 
ub(3) = 32; 
lb(4) = 1; %time
ub(4) = 6;
lb(5) = 1; %lambda
ub(5) = 3; 
lb(6)=0.7; ub(6)=1; %height middle portion
lb(7+Nd:np) = 0; ub(7+Nd:np) = 250; 

%% Fitting
seV = zeros(reps,1); 
ParmM = zeros(reps,np);
driftV = zeros(reps,Ns,Nd);
% wgt = .2;    % amount of jitter
for n = 1:reps
    %change it to the model you want to fit
    BSM = @(parm) fit_model_final(parm,Rdat);
    [parm, se] = particleswarm(BSM,np,lb,ub,options);
    seV(n) =  se;
    ParmM(n,:) =  parm';
    % driftV(n,:,:) = drift;
    disp(se)
end  % reps

[se, Ind] = min(seV);    % pick best fit Index 
parm = ParmM(Ind,:);
% drift = driftV(Ind,:,:);
disp(se)
disp(parm)


%% Save data
% newnLL = "IndDat_int1_qq_nLLS.mat";
% newParm = "IndDat_int1_qq_ParmS.mat";
% save(newnLL,"nLLS");
% save(newParm,"ParmS");

%% Create drift matrix

load IndDat
condition_size = size(Rdat,2);
data_size = size(Rdat,1);
N = 101;
E0 = 1;
E1 = parm(1);
w1 = parm(2);
r1 = parm(3);
t2 = parm(4); 
lambda = parm(5);
Em = parm(6);
E2 = parm(7:6+condition_size);
alpha = parm(7+condition_size:6+condition_size+data_size);
w1 = round(w1);
w2 = round(w1); 
r1 = round(r1);
r2 = round(r1); 
middle = N - w1 - w2 - r1 - r2;
for d = 1:data_size
    for j = 1:condition_size
        psi0 = 1/sqrt(N).*ones(N,1);
        H1 = double_well_final([E0,alpha(d),E1,w1,middle,E2(j),r1,Em]); %symmetric well: w1=w2,r1=r2
        psif = expm(-1i.*H1.*t2)*psi0;
        probA = sum(abs(psif(r1+1:r1+w1)).^2);
        probB = sum(abs(psif(r1+w1+middle+1:r1+2*w1+middle)).^2);
        drift(d,j) = lambda*(probB - probA); 
    end
end
