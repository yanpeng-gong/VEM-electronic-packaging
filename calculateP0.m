function [P0] = calculateP0(node,elem,E,nu,alpha,T)

sumElem = size(elem,1); % the number of element
sumNode = size(node,1);

C = E/(1-nu^2)*[1,nu,0;nu,1,0;0,0,(1-nu)/2];

P0 = zeros(2*sumNode,1);
for n = 1:sumElem
    index = elem{n};
    coor = node(index,:);
    sumnode1=size(coor,1)
    [dM,Pis,Pi,area] = calculatePi(coor);

    Pis = blkdiag(Pis,Pis);
    Pi = blkdiag(Pi,Pi);

    A1 = [1,0;0,0;0,1];
    A2 = [0,0;0,1;1,0];
    A = [A1,A2];

    dM1 = blkdiag(dM',dM');

    T1=T(index,:);
    nn=size(T1,1);
    T2=sum(T1)/nn;


    strain0=alpha*T2*[1 1 0]';

    P00=Pis'*dM1'*A'*area*C*strain0;

    P0(index,:) = P0(index,:)+P00(1:sumnode1);
    P0(index+sumNode,:) = P0(index+sumNode,:)+P00(sumnode1+1:end);
    
end