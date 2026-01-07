function [se, drift] = fit_model_final(parm,data)
% function [H] = Hamiltonian1(parm)

N = 101;
E0 = 1;
E1 = parm(1);
w1 = parm(2);
r1 = parm(3);
t2 = parm(4); 
lambda = parm(5);
Em = parm(6); %Em for energy of the middle portion

condition_size = size(data,2);
E2 = parm(7:6+condition_size);

data_size = size(data,1);
alpha = parm(7+condition_size:6+condition_size+data_size);

%Round width to integers
w1 = round(w1);
w2 = round(w1); %assumes w1 and w2 are the same width
r1 = round(r1);
r2 = round(r1); %assumes r1 and r2 are the same width
middle = N - w1 - w2 - r1 - r2;

%Constrain E1 and E2
E1 = (E1 < Em)*E1 + (E1 >= Em)*Em; %forces E1 to be no larger than Em (at most equal)
E2 = (E2 < Em).*E2 + (E2 >= Em).*Em; %E2 becomes equal to Em if it's larger

se = eps; %start the squared error at the real number closest to zero
drift = ones(data_size,condition_size);

points=1:N;
variance=(middle-1)/2;
half=(N+1)/2;

for d = 1:data_size
    for j = 1:condition_size
        psi0 = 1/sqrt(N).*ones(N,1);
        H1 = double_well_final([E0,alpha(d),E1,w1,middle,E2(j),r1,Em]); %symmetric well: w1=w2,r1=r2
        psif = expm(-1i.*H1.*t2)*psi0;
        % Drift rate always positive towards the right boundary. 
        probA = sum(abs(psif(r1+1:r1+w1)).^2);
        probB = sum(abs(psif(r1+w1+middle+1:r1+2*w1+middle)).^2);
        drift(d,j) = lambda*(probB - probA); 
        se = se + (data(d,j) - drift(d,j))^2;
    end
end



end

