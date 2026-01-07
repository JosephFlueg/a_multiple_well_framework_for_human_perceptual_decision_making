load IndDat
data=Rdat;
load parmfinal.mat

N = 101;
E0 = 10;
E1 = parm(1);
w1 = parm(2);
r1 = parm(3);
t2 = parm(4); 
lambda = parm(5);
Em = parm(6); %Em for energy of the middle portion

condition_size = size(data,2);
E2 = parm(7:6+condition_size);

data_size = size(data,1);
sigma = parm(7+condition_size:6+condition_size+data_size);

%Round width to integers
w1 = round(w1);
w2 = round(w1); %assumes w1 and w2 are the same width
r1 = round(r1);
r2 = round(r1); %assumes r1 and r2 are the same width
middle = N - w1 - w2 - r1 - r2;

se = eps; 
drift = ones(data_size,condition_size);

start=8;
last=200;
gap=2;

points=round((last-start+gap)/gap);
probs=ones(condition_size,points);
for k=1:condition_size
    for j=1:points
        alpha=(start+(j-1)*gap);
        psi0 = 1/sqrt(N).*ones(N,1);
        H1 = double_well_final([E0,alpha,E1,w1,middle,E2(k),r1,Em]); %symmetric well: w1=w2,r1=r2

        psif = expm(-1i.*H1.*t2)*psi0;
        % Drift rate always positive towards the right boundary. 
        probA = sum(abs(psif(r1+1:r1+w1)).^2);
        probB = sum(abs(psif(r1+w1+middle+1:r1+2*w1+middle)).^2);

        probs(k,j)=lambda*(probB - probA);
    end
end

xaxis=start:gap:last;

figure
plot(xaxis,probs(1,:))
figure
plot(xaxis,probs(2,:))
figure
plot(xaxis,probs(3,:))
figure
plot(xaxis,probs(4,:))
figure
plot(xaxis,probs(5,:))

figure
plot(xaxis,probs(3,:))
xlabel('Arousal (alpha)')
ylabel('Performance (drift rate)')
title('8% Coherence')

%% Calculating Original MPMW Prediction for Yerkes-Dodson

alpha=80;
probsMPMW=zeros(5,N);

for k=1:5
    
    H1 = double_well_final([E0,alpha,E1,w1,middle,E2(k),r1,Em]); %symmetric well: w1=w2,r1=r2
    [V,D] = eig(H1);
    [dd,ind] = sort(diag(D));
    Ds = D(ind,ind);
    Vs = V(:,ind);
    % bound=dd(dd<1000);
    % maximum=max(bound);
    % maxind=find(dd==maximum);
    maxind=N;
    
    for i=1:maxind
        psif = Vs(:,i);
        probA = sum(abs(psif(r1+1:r1+w1)).^2);
        probB = sum(abs(psif(r1+w1+middle+1:r1+2*w1+middle)).^2);
        %probsMPMW(i)=lambda*(probB - probA);
        probsMPMW(k,i)=lambda*(probB);
    end

end

figure
plot(dd,probsMPMW(2,:))
figure
plot(dd,probsMPMW(3,:))
figure
plot(dd,probsMPMW(5,:))


xlabel('Arousal (energy eigenvalue)')
ylabel('Performance (drift rate)')
title('32% Coherence, at alpha=80')
