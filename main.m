clear;

load("mesh1.mat")
% node = getMap(node);
sumNode = size(node,1);
%Material parameters
h=20;
alpha=7.4E-6;
E= 460000; nu = 0.3; % plane stress
mat.E = E; mat.nu = nu;


nodeD= find(sqrt((node(:,1)).^2 + (node(:,2)).^2)>59.9);
nodeT= find(sqrt((node(:,1)).^2 + (node(:,2)).^2)<20.01);
sD = size(nodeD,1);
sT = size(nodeT,1);
%nodeT =node1(date2)

fixTNode1 = [nodeD,ones(sD,1),0*ones(sD,1)];
fixTMes1 = [fixTNode1(:,1),fixTNode1(:,3)];
fixTNode2 = [nodeT,ones(sT,1),500*ones(sT,1)];
fixTMes2 = [fixTNode2(:,1),fixTNode2(:,3)];

nodeX = find(node(:,1)<0.01);
nodeY = find(node(:,2)<0.01);
sX = size(nodeX,1);
sY = size(nodeY,1);
fixNode3 = [nodeX,ones(sX,1),zeros(sX,1)];
fixMes3 = [fixNode3(:,1),fixNode3(:,3)];
fixNode4 = [nodeY,2*ones(sY,1),zeros(sY,1)];
fixMes4 = [fixNode4(:,1)+(fixNode4(:,2)-1)*sumNode,fixNode4(:,3)];


auxT = auxstructure(node,elem);

%face = findFace(node,elem,nodeT);
%press = [face,ones(length(face),1)*(-10)];
%nodeForce = getForce(node,sumNode,sumNode,elem,auxT,1,press,'y');


T=zeros(sumNode,1)

GKT = globalKT(node,elem,h);
[GKT,TNEW] = boundaryConditionT(GKT, T,fixTMes1(:,1),fixTMes2(:,1),1);

%求结点温度
T0 = GKT\TNEW;

T=full(T0);
figure;
showsolution(node,elem,T);
title('$T$','Interpreter','latex','FontSize',40);


P0=calculateP0(node,elem,mat.E,mat.nu,alpha,T);
P=P0
%P=P0+nodeForce;

GKU = globalKU(node,elem,mat);
[GKU,P] = boundaryCondition(GKU,P,fixMes3(:,1),fixMes3(:,2),fixMes4(:,1),fixMes4(:,2),1);

uh = GKU\P;

uh = full(uh);

ux = uh(1:sumNode);
uy = uh(sumNode+1:end);


% stress
[stress,mises] = calculateStress(node,elem,uh,mat,alpha,T);
%Polar coordinates
[r0, theta,sigma_r, sigma_theta] = convertStressToPolar(node,stress)
u=calculateU(node,ux,uy);

figure
showmesh(node,elem); 

figure;
showsolution(node+[ux,uy],elem,mises);
title('$Mises$','Interpreter','latex','FontSize',40)
figure;
showsolution(node+[ux,uy],elem,sigma_r);
title('$sigmar$','Interpreter','latex','FontSize',40)
figure;
showsolution(node+[ux,uy],elem,sigma_theta);
title('$sigmatheta$','Interpreter','latex','FontSize',40)
figure;
showsolution(node+[ux,uy],elem,u);
title('$u$','Interpreter','latex','FontSize',40)
figure;
showsolution(node+[ux,uy],elem,ux);
title('$u_x$','Interpreter','latex','FontSize',40)
figure;
showsolution(node+[ux,uy],elem,uy);
title('$u_y$','Interpreter','latex','FontSize',40)

