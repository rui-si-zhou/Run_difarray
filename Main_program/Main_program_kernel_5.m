clearvars -except Bp1 Bp2 Bp3 Bp4 Bp5 qe NB s rk tt

load("D:\Program Files\Polyspace\R2020b\bin\sunspot\Is.mat")
Bp1=Date1;
Bp2=Date2;
Bp3=Date3;
Bp4=Date4;
Bp5=Date5;
load('D:\Program Files\Polyspace\R2020b\bin\params.mat', 'params');
% 现在可以直接使用 params 结构体中的所有参数
% 获取所有字段名称
fields = fieldnames(params);

% 遍历每个字段并将其展开为变量
for i = 1:numel(fields)
    % 为每个字段生成一个独立的变量
    eval([fields{i} ' = params.' fields{i} ';']);
end



thetak5=[0,2/5*pi,4/5*pi,6/5*pi,8/5*pi];
x1=0.851*NB*cos(thetak5(1));y1=0.851*NB*sin(thetak5(1));
x2=0.851*NB*cos(thetak5(2));y2=0.851*NB*sin(thetak5(2));
x3=0.851*NB*cos(thetak5(3));y3=0.851*NB*sin(thetak5(3));
x4=0.851*NB*cos(thetak5(4));y4=0.851*NB*sin(thetak5(4));
x5=0.851*NB*cos(thetak5(5));y5=0.851*NB*sin(thetak5(5));
% plambda=NK*50*tt*(rk.^2)*pi*5000/4*qe;%photon/s/m2/nm
flux0=a1*NK*pi*rk.^2;
wave=a2;%A

h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
flux=flux0*erg.*a2*1e-10/(h*c);
n_1 = find(abs(wave - minlam*1e10) < 1);
n_2 = find(abs(wave - maxlam*1e10) < 2);
h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
flux=flux0*erg.*a2*1e-10/(h*c);
Lambda_range=minlam:det_lambda:maxlam;
dlam=(maxlam-minlam)*1e10;
%if wave>=7um & wave<=12um


nlam=round((maxlam-minlam)/det_lambda)+1;
flux_dwave=round((n_2-n_1)/nlam);%0.5um的间距分隔波长；

sumflux=zeros(1,nlam);
for k=1:nlam
sumflux(k)=sum(flux(n_1+(k-1)*flux_dwave:n_1+(k)*flux_dwave),1)*dlam/(n_2-n_1);
end

plam=sumflux*tt*qe;
%plambda=plam(maxlam,minlam,NK,tt,rk,qe,per);%流量的计算问题；
%plambda=NK*50*tt*(rk.^2)*pi/4*5000*qe;
%plambda=2.5*2.5*1*NK*50*tt*(rk.^2)*pi/4*5000*qe; %photon/s/m2/nm

ksize=0;


if params.planet==1
    if params.wave==1
%导入行星流量 10pc处的地球样本
Flux_planet=M(:,10);%(12um_32:70;11um:70:116;10um:116:171;9um:171:241;8um:241:330)unit:erg/(s.cm.^-2.um）
k=[1 32 70 116 171 241 330];
I0_planet=zeros(1,nlam);
for k_fplanet=1:nlam
    n_lambda=Lambda_range(k_fplanet);
    n_Flux=Flux_planet(k(k_fplanet):k(k_fplanet+1));
    I0_planet(k_fplanet)=(sum(n_Flux)/length(n_Flux))*4*pi*rk.^2*tt*qe*(n_lambda)/(6.626e-27*3e8);%unit:photons
end
    end
    if params.wave==2
       p_wave=M(:,1);
       p_flux=M(:,2);
       [~, n_p_min] = min(p_wave-minlam*1e6);
       [~, n_p_max] = min(p_wave-maxlam*1e6);
    d_n_p=round((n_p_max2-n_p_min)/nlam);
    I0_planet=zeros(1,nlam);
for k_fplanet=1:nlam
    n_lambda=Lambda_range(k_fplanet);
    n_Flux=p_flux(n_p_min+(k_fplanet-1)*d_n_p:n_p_min+(k_fplanet)*d_n_p);
    I0_planet(k_fplanet)=(sum(n_Flux)/length(n_Flux))*4*pi*rk.^2*tt*qe;%unit:photons
end
    end
        
        
        
        
        
        
        
elseif params.planet==2
    p_wave=M(:,1);
    p_flux=M(:,2);
    n_p_1=find(abs(p_wave - minlam*1e10) < 5);
    n_p_2=find(abs(p_wave - maxlam*1e10) < 10);
    d_n_p=round((n_p_2- n_p_1)/nlam);
    I0_planet=zeros(1,nlam);
    k_flux=blackbody_flux(165,[minlam*1e10,minlam*1e10+1],6.99e9,10)*1e4/p_flux(n_p_1);%流量/A-/um
for k_fplanet=1:nlam
    n_lambda=Lambda_range(k_fplanet);
    n_Flux=p_flux(n_p_1+(k_fplanet-1)*d_n_p:n_p_1+(k_fplanet)*d_n_p);
    I0_planet(k_fplanet)= k_flux*(sum(n_Flux)/length(n_Flux))*4*pi*rk.^2*tt*qe*(n_lambda)/(6.626e-27*3e8);%unit:photons
end
end




numberof=2.*Nh+1;
numN=(numberof).^2;
alphasn=zeros(1,100);
betasn=zeros(1,100);
%alpha1和beta1表示行星距离恒星的角距单位为角秒，alpha、beta是行星初始位置
kk=0;
Date=cell(1,4);

RR=50;
x_plot=-2:0.01:2;
y_plot=-2:0.01:2;
n=length(x_plot);
nn=(n).^2;
Isave25= zeros(1,nn );
Isave34= zeros(1,nn );
Isave1=zeros(1,nn );
Isave2=zeros(1,nn );
Isave3=zeros(1,nn );
Isave4=zeros(1,nn );
Isave5=zeros(1,nn );
Istar=zeros(1,nn );
Ip25=zeros(1,nn );
Ip34=zeros(1,nn);
Vsave=zeros(1, nn);
Iplanet=zeros(1,nn);
snrk=zeros(1,nn);
snrk25=zeros(1,nn);
snrk34=zeros(1,nn);
alphasn258=zeros(1,1000);
 betasn258=zeros(1,1000);
alphasn256=zeros(1,1000);
 betasn256=zeros(1,1000);
alphasn348=zeros(1,1000);
 betasn348=zeros(1,1000);
alphasn346=zeros(1,1000);
 betasn346=zeros(1,1000);
number=0;
kk1=0;
kk2=0;
kk3=0;
kk4=0;
Istar1=zeros(1, nn);
Istar2=zeros(1, nn);
Istar3=zeros(1,nn);
Istar4=zeros(1,nn);
Istar5=zeros(1,nn);
pixel_planet=D_star_planet/Distance;
i_lambda=0;

for lambda=Lambda_range
    i_lambda=i_lambda+1;
    plambda=plam(i_lambda);
    I_planet=I0_planet(i_lambda);
    
    Is1=Bp1{1,i_lambda};
    Is2=Bp2{1,i_lambda};
    Is3=Bp3{1,i_lambda}; 
    Is4=Bp4{1,i_lambda}; 
    Is5=Bp5{1,i_lambda}; 
for kdet=0
detopd=kdet/100*lambda;
dk=detopd/lambda*NB*1/2;
dd=-dk+(dk+dk)*rand(8,1);
dx1=dk;dy1=dk;
dx2=0;dy2=0;
dx3=0;dy3=0;
dx4=0;dy4=0;
dx5=0;dy5=0;

x11=x1+dx1;
x22=x2+dx2;
x33=x3+dx3;
x44=x4+dx4;
x55=x5+dx5;

y11=y1+dy1;
y22=y2+dy2;
y33=y3+dy3;
y44=y4+dy4;
y55=y5+dy5;

%改成圆形
% for detlambda=1:ndlam
%     lambda=7*10.^-6+0.5*10.^-6*detlambda;
klam=1/lambda;%宽波段波长的叠加sum（1/lambda）


%     kkk=detlambda;
    Is=1;

   
%     ksp=200;
% Istar12=zeros(1,ksp);
% Istar34=zeros(1,ksp);
% %此处计算恒星产生的泊松误差
% for number=1:ksp
   
%     Istar1=0;Istar2=0;Istar3=0;Istar4=0;
%     ws1=0;ws2=0;ws3=0;ws4=0;
  


end

%%a=1;


I11=sum(sum(Is1));
I22=sum(sum(Is2));
I33=sum(sum(Is3));
I44=sum(sum(Is4));
I55=sum(sum(Is5));
number=0;
kk1=0;
kk=0;


Vs1=0;Vs2=0;Vs3=0;Vs4=0;Vs5=0;
 for alpha1=x_plot
 for beta1=y_plot
        number=1+number;
        alphap=pixel_planet*alpha1;
        betap=pixel_planet*beta1;
        phi1=2.*pi.*(alphap.*(x1+dx1)+betap.*(y1+dy1))*klam;
        phi2=2.*pi.*(alphap.*(x2+dx2)+betap.*(y2+dy2))*klam;
        phi3=2.*pi.*(alphap.*(x3+dx3)+betap.*(y3+dy3))*klam;
        phi4=2.*pi.*(alphap.*(x4+dx4)+betap.*(y4+dy4))*klam;
        phi5=2.*pi.*(alphap.*(x5+dx5)+betap.*(y5+dy5))*klam;
        
        w1=Vs1+1*(cos(phi1)+1i*sin(phi1))+...
            Vs2+1*(cos(phi2)+1i.*sin(phi2))+...
            Vs3+1*(cos(phi3)+1i.*sin(phi3))+...
            Vs4+1*(cos(phi4)+1i.*sin(phi4))+...
            Vs5+1*(cos(phi5)+1i.*sin(phi5));%x,y不应该这么加baseline，lambada和;望远镜本身有指向
        w2=Vs1+1*(cos(phi1)+1i*sin(phi1))+...
            Vs2*(cos(2/5*pi)+1i*sin(2/5*pi))+1*(cos(phi2+2/5*pi)+1i.*sin(phi2+2/5*pi))+...
            Vs3*(cos(4/5*pi)+1i*sin(4/5*pi))+1*(cos(phi3+4/5*pi)+1i.*sin(phi3+4/5*pi))+...
            Vs4*(cos(6/5*pi)+1i*sin(6/5*pi))+1*(cos(phi4+6/5*pi)+1i.*sin(phi4+6/5*pi))+...
            Vs5*(cos(8/5*pi)+1i*sin(8/5*pi))+1*(cos(phi5+8/5*pi)+1i.*sin(phi5+8/5*pi));
        w3=Vs1+1*(cos(phi1)+1i*sin(phi1))+...
            Vs2*(cos(4/5*pi)+1i*sin(4/5*pi))+1*(cos(phi2+4/5*pi)+1i.*sin(phi2+4/5*pi))+...
            Vs3*(cos(8/5*pi)+1i*sin(8/5*pi))+1*(cos(phi3+8/5*pi)+1i.*sin(phi3+8/5*pi))+...
            Vs4*(cos(2/5*pi)+1i*sin(2/5*pi))+1*(cos(phi4+2/5*pi)+1i.*sin(phi4+2/5*pi))+...
            Vs5*(cos(6/5*pi)+1i*sin(6/5*pi))+1*(cos(phi5+6/5*pi)+1i.*sin(phi5+6/5*pi));
        w4=Vs1+1*(cos(phi1)+1i*sin(phi1))+...
            Vs2*(cos(6/5*pi)+1i*sin(6/5*pi))+1*(cos(phi2+6/5*pi)+1i.*sin(phi2+6/5*pi))+...
            Vs3*(cos(2/5*pi)+1i*sin(2/5*pi))+1*(cos(phi3+2/5*pi)+1i.*sin(phi3+2/5*pi))+...
            Vs4*(cos(8/5*pi)+1i*sin(8/5*pi))+1*(cos(phi4+8/5*pi)+1i.*sin(phi4+8/5*pi))+...
            Vs5*(cos(4/5*pi)+1i*sin(4/5*pi))+1*(cos(phi5+4/5*pi)+1i.*sin(phi5+4/5*pi));  
        w5=Vs1+1*(cos(phi1)+1i*sin(phi1))+...
            Vs2*(cos(8/5*pi)+1i*sin(8/5*pi))+1*(cos(phi2+8/5*pi)+1i.*sin(phi2+8/5*pi))+...
            Vs3*(cos(6/5*pi)+1i*sin(6/5*pi))+1*(cos(phi3+6/5*pi)+1i.*sin(phi3+6/5*pi))+...
            Vs4*(cos(4/5*pi)+1i*sin(4/5*pi))+1*(cos(phi4+4/5*pi)+1i.*sin(phi4+4/5*pi))+...
            Vs5*(cos(2/5*pi)+1i*sin(2/5*pi))+1*(cos(phi5+2/5*pi)+1i.*sin(phi5+2/5*pi));
%         V1=V10*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V2=V20*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V3=V30*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V4=V40*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
        I1=(norm(w1)).^2;
        I2=(norm(w2)).^2;
        I3=(norm(w3)).^2;
        I4=(norm(w4)).^2;
        I5=(norm(w5)).^2;
        Vs1=0;Vs2=0;Vs3=0;Vs4=0;Vs5=0;
        Ip1=(abs(w1)).^2;
        Ip2=(abs(w2)).^2;
        Ip3=(abs(w3)).^2;
        Ip4=(abs(w4)).^2;
        Ip5=(abs(w5)).^2;
%         [V,W,I1,I2,I3,I4,I5]=combiner5(V1,V2,V3,V4,V5,U);
%         [Vs,Ws,Is1,Is2,Is3,Is4,Is5]=combiner5(Vs1,Vs2,Vs3,Vs4,Vs5,U);
%         [Vp,Wp,Ip1,Ip2,Ip3,Ip4,Ip5]=combiner5(V1-Vs1,V2-Vs2,V3-Vs3,V4-Vs4,V5-Vs5,U);%U不应该放在循环里面，应该是确定的值 设置最低阈值优化U10.^-3
%         Vsave(1,number)=V1;        
        Ip25(1,number)=(Ip2-Ip5)*I_planet+Ip25(1,number);
        Ip34(1,number)=(Ip3-Ip4)*I_planet+Ip34(1,number);
        Istar1(1,number)=I11*plambda+Istar1(1,number);
        Istar2(1,number)=I22*plambda+Istar2(1,number);
        Istar3(1,number)=I33*plambda+Istar3(1,number);
        Istar4(1,number)=I44*plambda+Istar4(1,number);
        Istar5(1,number)=I55*plambda+Istar5(1,number);
        %+Istar(1,number); 
        Isave25(1,number)= Istar2(1,number)-Istar5(1,number);%+Isave(1,number);
        Isave34(1,number)=Istar3(1,number)-Istar4(1,number);%+Isave(1,number);  
%         Istar(1,number)=(Is1)*plambda;%+Istar(1,number); 
        snrk25(1,number)=abs(Ip25(1,number))/sqrt(abs(Isave25(1,number)^2+abs(Ip25(1,number))+abs(Istar2(1,number)+Istar5(1,number))));%.^2+Ip25(1,number)));
        snrk34(1,number)=abs(Ip34(1,number))/sqrt(abs(Isave34(1,number)^2+abs(Ip34(1,number))+abs(Istar3(1,number)+Istar4(1,number))));%.^2+Ip34(1,number)));
%         else
%             Isave(1,number)=0+Isave(1,number);
%             Iplanet(1,number)=0+Iplanet(1,number);
%             snrk(1,number)=0;
        if snrk25(1,number)>=10
            kk1=kk1+1;
            alphasn258(1,kk1)=alpha1;
            betasn258(1,kk1)=beta1;
        end
%         
%         if snrk25(1,number)>=60
%             kk2=kk2+1;
%             alphasn256(1,kk2)=alpha1;
%             betasn256(1,kk2)=beta1;
%         end
%         
%         if snrk34(1,number)>=180
%             kk3=kk3+1;
%             alphasn348(1,kk3)=alpha1;
%             betasn348(1,kk3)=beta1;
%         end
       
        if snrk34(1,number)>=10
            kk4=kk4+1;
            alphasn346(1,kk4)=alpha1;
            betasn346(1,kk4)=beta1;
        end
        
        
%          snrk(1,number)=snr(abs(Iplanet(1,number)),abs((Isave(1,number))));

        
end        
end
end

% end
% [theta1,rho1,zsnr]= cart2pol(X,Y,zsnr);
% [theta,rho,zz15] = cart2pol(X,Y,Z15);
% [thetas,rhos,zss]=cart2pol(X,Y,zs);
% [thetap,rhop,zpp]=cart2pol(X,Y,zp);
% kki=0;
% kn=n*2+1;
% qn=(n*2+1).^2;
% thetao1=zeros(1,qn);
% zsnro1=zeros(1,qn);
% thetao=zeros(1,qn);
% thetaos=zeros(1,qn);
% thetaop=zeros(1,qn);
% zzo=zeros(1,qn);
% zop=zeros(1,qn);
% zos=zeros(1,qn);
% for iix=1:kn
%     for iiy=1:kn
%         kki=kki+1;
%         if zz(iix,iiy)==0
%         kki=kki-1;
%         else
%         thetao(1,kki)=theta(iix,iiy);
%         zzo(1,kki)=zz(iix,iiy);
%         end
%     end
% end
% kki=0;
% for iix=1:kn
%     for iiy=1:kn
%         kki=kki+1;
%         if zsnr(iix,iiy)==0
%         kki=kki-1;
%         else
%         thetao1(1,kki)=theta1(iix,iiy);
%         zsnro1(1,kki)=zsnr(iix,iiy);
%         end
%     end
% end
% kki=0;
% for iix=1:kn
%     for iiy=1:kn
%         kki=kki+1;
%         if zss(iix,iiy)==0
%         kki=kki-1;
%         else
%         thetaos(1,kki)=thetas(iix,iiy);
%         zos(1,kki)=zss(iix,iiy);
%         end
%     end
% end
% kki=0;
% for iix=1:kn
%     for iiy=1:kn
%         kki=kki+1;
%         if zpp(iix,iiy)==0
%         kki=kki-1;
%         else
%         thetaop(1,kki)=thetap(iix,iiy);
%         zop(1,kki)=zpp(iix,iiy);
%         end
%     end
% end

% figure
% plot(thetao,zzo,'*k')
% figure
% plot(thetaos,zos,'*b')
% figure
% plot(thetaop,zop,'*r')
% plot(thetao1,zsnro1,'*')
 

% figure 
% plot(thetao1,zsnro1,'*')
% hold on

[X,Y]=meshgrid(-n:n);
Isave25(1,1)=0;
Isave34(1,1)=0;
Isave1(1,1)=0;
Isave2(1,1)=0;
Isave4(1,1)=0;
Isave5(1,1)=0;
snrk25(1,1)=0;
snrk34(1,1)=0;
Z25=reshape(Isave25,n,n);
Z34=reshape(Isave34,n,n);
Z1=reshape(Isave1,n,n);
Z2=reshape(Isave2,n,n);
Z3=reshape(Isave3,n,n);
Z4=reshape(Isave4,n,n);
Z5=reshape(Isave5,n,n);
% zs=reshape(Istar,n,n);
% zp=reshape(Iplanet,n,n);
zsnr25=reshape(snrk25,n,n);
zsnr34=reshape(snrk34,n,n);
Ip_25=reshape(Ip25,n,n);
Ip_34=reshape(Ip34,n,n);
max_snr=max(max(zsnr25));
efficiency=kk1/number;
fprintf('最大信噪比为: %s\n', max_snr);
fprintf('探测效率为: %s\n', efficiency);

% 指定新建文件夹的路径
if params.star==1&&params.planet==1
% 指定新建文件夹的路径
folderPath = 'D:\date\Output_5tel_SE';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_5tel_SE\kernel-5_SNR.eps';
savePath2 = 'D:\date\Output_5tel_SE\kernel-5_Star_signal.eps';
savePath3 = 'D:\date\Output_5tel_SE\kernel-5_Planet_signal.eps';
savePath4 = 'D:\date\Output_5tel_SE\kernel-5_snr_10.eps';
savePath5 = 'D:\date\Output_5tel_SE\kernel-5_snr_10_k1.eps';
savePath6 ='D:\date\Output_5tel_SE\kernel-5_snr_10_k1.eps';
savePath='D:\date\Output_5tel_SE\kernel_5.mat';
end
if params.star==2&&params.planet==1
folderPath = 'D:\date\Output_5tel_ME';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_5tel_ME\kernel-5_SNR.eps';
savePath2 = 'D:\date\Output_5tel_ME\kernel-5_Star_signal.eps';
savePath3 = 'D:\date\Output_5tel_ME\kernel-5_Planet_signal.eps';
savePath4 = 'D:\date\Output_5tel_ME\kernel-5_snr_10.eps';
savePath5 = 'D:\date\Output_5tel_ME\kernel-5_snr_10_k1.eps';
savePath6= 'D:\date\Output_5tel_ME\kernel-5_snr_10_k1.eps';
savePath='D:\date\Output_5tel_ME\kernel_5.mat';
end   
if params.star==1&&params.planet==2
folderPath = 'D:\date\Output_5tel_SJ';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_5tel_SJ\kernel-5_SNR.eps';
savePath2 = 'D:\date\Output_5tel_SJ\kernel-5_Star_signal.eps';
savePath3 = 'D:\date\Output_5tel_SJ\kernel-5_Planet_signal.eps';
savePath4 = 'D:\date\Output_5tel_SJ\kernel-5_snr_10.eps';
savePath5 = 'D:\date\Output_5tel_SJ\kernel-5_snr_10_k1.eps';
savePath6= 'D:\date\Output_5tel_SJ\kernel-5_snr_10_k1.eps';
savePath='D:\date\Output_5tel_SJ\kernel_5.mat';
end
if params.star==2&&params.planet==2
folderPath = 'D:\date\Output_5tel_MJ';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_5tel_MJ\kernel-5_SNR.eps';
savePath2 = 'D:\date\Output_5tel_MJ\kernel-5_Star_signal.eps';
savePath3 = 'D:\date\Output_5tel_MJ\kernel-5_Planet_signal.eps';
savePath4 = 'D:\date\Output_5tel_MJ\kernel-5_snr_10.eps';
savePath5 = 'D:\date\Output_5tel_MJ\kernel-5_snr_10_k1.eps';
savePath6= 'D:\date\Output_5tel_MJ\kernel-5_snr_10_k1.eps';
savePath='D:\date\Output_5tel_MJ\kernel_5.mat';
end
% 创建文件夹
if ~exist(folderPath, 'dir') % 检查目录是否存在
    mkdir(folderPath); % 如果目录不存在，创建它
end
% 打印提示信息
disp(['文件夹已创建: ', folderPath]);

save(savePath,'max_snr','efficiency','Z25','Z34','zsnr25','zsnr34','Ip25','Ip34');
fprintf('数据保存路径为: %s\n', savePath);

figure(1);
surf(x_plot,y_plot,zsnr25);
shading flat
view([0,0,-1]);
xlabel('Angular position(100mas)')
ylabel('Angular position(100mas)')
zlabel('SNR')
title('SNR for the kernel-5 configuration K1 at different locations in the sky plane')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath1);
fprintf('图片1保存路径为: %s\n', savePath1);


figure(2);
surf(x_plot,y_plot,Ip_25);
shading flat
view([0,0,-1]);
xlabel('Angular position(100mas)')
ylabel('Angular position(100mas)')
zlabel('Planet signal')
title('Planet signal for the kernel-5 configuration K1 at different locations in the sky plane')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath2);
fprintf('图片1保存路径为: %s\n', savePath2);



figure(3);
surf(x_plot,y_plot,zsnr34);
shading flat
view([0,0,-1]);
xlabel('Angular position(100mas)')
ylabel('Angular position(100mas)')
zlabel('SNR')
title('SNR for the kernel-5 configuration k2 at different locations in the sky plane')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath3);
fprintf('图片1保存路径为: %s\n', savePath3);

figure(4);
surf(x_plot,y_plot,Ip_34);
shading flat
view([0,0,-1]);
xlabel('Angular position(100mas)')
ylabel('Angular position(100mas)')
zlabel('Planet signal')
title('Planet signal for the kernel-5 configuration k2 at different locations in the sky plane')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath4);
fprintf('图片1保存路径为: %s\n', savePath4);

figure(5);
plot(alphasn258,betasn258,'*b')
title('Locations where SNR>10 for the kernel-5 configuration k1')
xlabel('Angular position(100mas) ')
ylabel('Angular position (100mas)')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath5);
fprintf('图片5保存路径为: %s\n', savePath5);



figure(4);
plot(alphasn346,betasn346,'*b')
title('Locations where SNR>10 for the kernel-5 configuration k2')
xlabel('Angular position(100mas) ')
ylabel('Angular position (100mas)')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath6);
fprintf('图片6保存路径为: %s\n', savePath5);

