function [r0, theta,sigma_r, sigma_theta] = convertStressToPolar(node,stress)
    % 将直角坐标系下的坐标转换为极坐标系下的坐标
sumnode=size(node,1)
X=node(:,1);
Y=node(:,2);
r0=zeros(sumnode,1);
theta0=zeros(sumnode,1);
sigma_r=zeros(sumnode,1);
sigma_theta=zeros(sumnode,1);
for n=1:sumnode
x=X(n,1);
y=Y(n,1);
r = sqrt(x^2 + y^2);
theta = atan2(y, x); % 使用 atan2 来自动处理象限
r0(n,:)=r0(n,:)+r ;

sigma_x=stress(n,1);
sigma_y=stress(n,2);
tau_xy=stress(n,3);

cos_theta = cos(theta);
sin_theta = sin(theta);
    
sigma_r0 = sigma_x * cos_theta^2 + sigma_y * sin_theta^2 + 2 * tau_xy * sin_theta * cos_theta;
sigma_theta0 = sigma_x * sin_theta^2 + sigma_y * cos_theta^2 - 2 * tau_xy * sin_theta * cos_theta;



sigma_r(n,:) = sigma_r(n,:)+sigma_r0 ;
sigma_theta(n,:) = sigma_theta(n,:)+sigma_theta0  ;
theta0(n,:)=theta0(n,:)+theta ;
end