function [T0] = calculateT00(node,elem,T)
sumElem = size(elem,1); % the number of element
sumNode = size(node,1);


T0 = zeros(sumElem,1);
for n = 1:sumElem
    index = elem{n};
    

    T1=T(index,:);
    nn=size(T1,1);
    T2=sum(T1)/nn;

    
    T0(n,:) = T0(n,:)+T2
end