function K = elemKVEMT(coor,h)
Nv = size(coor,1);
% plane stress

[dM,Pis,Pi,area] = calculatePi(coor);


G0 = h*area*dM*dM';

Kc = Pis'*G0*Pis;

II = eye(size(Pi));
% alpha = 1/10*sum(volume)*trace(Kc);
alpha = 1/2*trace(Kc);
Ks = alpha * ((II - Pi)' * (II - Pi));

AK = Kc+Ks;
K = AK;

