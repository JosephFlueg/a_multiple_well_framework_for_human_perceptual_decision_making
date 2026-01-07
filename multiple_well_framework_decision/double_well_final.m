function [H] = double_well_final(parm)
% function [H] = Hamiltonian1(parm)

N = 101;
E0 = parm(1);
alpha = parm(2);
E1 = parm(3);
w1 = parm(4);
gap = parm(5);
E2 = parm(6);
r1 = parm(7);
Em = parm(8);

w2 = w1; 
r2 = r1;

H = zeros(N,N);

H(1:r1,1:r1) = H(1:r1,1:r1) + diag(E0.*ones(r1,1));
H(r1+1:r1+w1,r1+1:r1+w1) = H(r1+1:r1+w1,r1+1:r1+w1) + diag(E1.*ones(w1,1));
H(r1+w1+1:r1+w1+gap,r1+w1+1:r1+w1+gap) = H(r1+w1+1:r1+w1+gap,r1+w1+1:r1+w1+gap) + diag(Em.*ones(gap,1));
H(r1+w1+gap+1:r1+2*w1+gap,r1+w1+gap+1:r1+2*w1+gap) = H(r1+w1+gap+1:r1+2*w1+gap,r1+w1+gap+1:r1+2*w1+gap) + diag(E2.*ones(w2,1));
H(r1+2*w1+gap+1:N,r1+2*w1+gap+1:N) = H(r1+2*w1+gap+1:N,r1+2*w1+gap+1:N) + diag(E0.*ones(r2,1));

K = kinetic(N,1);
H = -alpha*K + H;  

end
