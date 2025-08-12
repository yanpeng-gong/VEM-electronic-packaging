function [u] = calculateU(node,ux,uy)
sumnode=size(node,1)
u=zeros(sumnode,1);
for n=1:sumnode
    x=ux(n,1)
    y=uy(n,1)
    u0= sqrt(x^2 + y^2);
 u(n,:) = u(n,:)+u0 ;
end