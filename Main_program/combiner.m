function[V,W,I1,I2,I3,I4]=combiner(V1,V2,V3,V4,U)
V=[V1,V2,V3,V4];
%（第一行应该输出了所有的信号?，理想情况，注意归一保证能量守恒，相位差的表示，比较输出的能量和初始的能量，自由度可能不能是16，调研一下U的自由度）
W=V*U;
I1=(norm(W(1))).^2;
I2=(norm(W(2))).^2;
% figure
% Ir=reshape(Isaver/3600,2*n+1,2*n+1);
% surf(xplot,yplot,Ir)
% shading flat
% view([0,0,-1]);
% xlabel('Angular position \lambda/B')
% ylabel('Angular position \lambda/B')
% zlabel(' photons/pixel')
% title('planetary  per pixel')
% figure
% Ir=reshape(Isaver/3600,2*n+1,2*n+1);
% surf(xplot,yplot,Ir)
% shading flat
% view([0,0,-1]);
% xlabel('Angular position \lambda/B')
% ylabel('Angular position \lambda/B')
% zlabel(' photons/pixel')
% title('planetary  per pixel')
I3=(norm(W(3))).^2;
I4=(norm(W(4))).^2;
end

