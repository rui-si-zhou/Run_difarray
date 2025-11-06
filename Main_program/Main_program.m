clearvars -except Bp1 Bp2 Bp3 Bp4 qe NB s rk tt

loadPath_Is="D:\Program Files\Polyspace\R2020b\bin\sunspot\Is.mat";
loadPath_Params='D:\Program Files\Polyspace\R2020b\bin\params.mat';
load(loadPath_Is)
Bp1=Date1;
Bp2=Date2;
Bp3=Date3;
Bp4=Date4;
% 主程序 - 加载参数文件
load(loadPath_Params, 'params');
% 现在可以直接使用 params 结构体中的所有参数
% 获取所有字段名称
fields = fieldnames(params);

% 遍历每个字段并将其展开为变量
for i = 1:numel(fields)
    % 为每个字段生成一个独立的变量
    eval([fields{i} ' = params.' fields{i} ';']);
end
n_e=0;




pixel_planet=D_star_planet/Distance;%x,y轴单位

%定义望远镜n组的参数，基线长度B和方向参数theta
Q=1;%x,y和天球坐标的对应，pixel_scale


x1=NB/2;y1=LB/2;
x2=-NB/2;y2=LB/2;
x3=-NB/2;y3=-LB/2;
x4=NB/2;y4=-LB/2;
Dposition_telescope=0;
per=2;%7等星7~12um流量大概为2 photon/s/m2/A
flux0=a1*NK*4*pi*rk.^2;
wave=a2;%A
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

%恒星参数

kNh=2*(Nh/1)+1;
Vs1=zeros(kNh);
Vs2=zeros(kNh);
Vs3=zeros(kNh);
Vs4=zeros(kNh);
pixelscal=Rstar/(Distance*Nh);

%黑子参数
dposition=0.5;
initial_position=(-10:dposition:10);
sizeofspot=10;%1单位大小的黑子和恒星的面积之比为 0.1*0.1/4*Nh*Nh
Tsunspot=1/2;
vspotx=0.01;%x方向的速度为：1/2000恒星半径/s
vspoty=0.01;%x方向的速度为：1/2000恒星半径/s
spot_time=100;
ks=1;%黑子光强变化系数
%黑子随着太阳自转的变化
wt=14.713/(24*60*60);%太阳赤道自转角速度 单位：度/秒
thetai=0;


%行星参数
Isp=1e-3;%行星恒星光强比的1/2次方


kT=1;%(EspotperEsun(2992,Tem,7,12));


x_plot=-2:0.01:2;
y_plot=-2:0.01:2;
% pixelscal=lambda/(NB*Nhalf);
nx=length(x_plot);
nn=(nx).^2;
Istar=zeros(1,nn);
alphasn=zeros(1,100);
betasn=zeros(1,100);
%alpha1和beta1表示行星距离恒星的角距单位为角秒，alpha、beta是行星初始位置
kk=0;
ksnr=0;
zsn1=zeros(1,11);

Vp1=zeros(1,nn);Vp2=zeros(1,nn);Vp3=zeros(1,nn);Vp4=zeros(1,nn);
numdt=1;

Isave = zeros(1,nn );
Isave1=zeros(1,nn );
Isave2=zeros(1,nn );
Vsave=zeros(1, nn);
Istar1=zeros(1, nn);
Istar2=zeros(1, nn);
Istar3=zeros(1,nn);
Istar4=zeros(1,nn);
Iplanet=zeros(1,nn);
snrk=zeros(1,nn);
snoise=zeros(1,nn);
alphasn60=zeros(1,100);
betasn60=zeros(1,100);
alphasn180=zeros(1,100);
betasn180=zeros(1,100);

i_lambda=0;
for lambda=Lambda_range
    i_lambda=i_lambda+1;
    plambda=plam(i_lambda);
    I_planet=I0_planet(i_lambda);
    
    Is1=Bp1{1,i_lambda};
    Is2=Bp2{1,i_lambda};
    Is3=Bp3{1,i_lambda};   
    Is4=Bp4{1,i_lambda};   
   
   
for ndt=spot_time
    dt=ndt*10;
for kdet=Dposition_telescope
    
detopd=kdet/1000*lambda;
dk=detopd/lambda*NB*1/2;
dd=-dk+(dk+dk)*rand(8,1);

dx1=dk;dy1=0;
dx2=0;dy2=0;
dx3=0;dy3=0;
dx4=0;dy4=0;

x11=x1+dx1;
x22=x2+dx2;
x33=x3+dx3;
x44=x4+dx4;

y11=y1+dy1;
y22=y2+dy2;
y33=y3+dy3;
y44=y4+dy4;

%改成圆形
% for detlambda=1:ndlam
%     lambda=7*10.^-6+0.5*10.^-6*detlambda;
klam=1/lambda;%宽波段波长的叠加sum（1/lambda）


%     kkk=detlambda;
    Is=1;
    Ip=Is*Isp; 
   
%     ksp=200;
% Istar12=zeros(1,ksp);
% Istar34=zeros(1,ksp);
% %此处计算恒星产生的泊松误差
% for number=1:ksp
   
%     Istar1=0;Istar2=0;Istar3=0;Istar4=0;
%     ws1=0;ws2=0;ws3=0;ws4=0;
  


end
end
%%a=1;


I11=sum(sum(Is1));
I22=sum(sum(Is2));
I33=sum(sum(Is3));
I44=sum(sum(Is4));

number=0;
kk1=0;

%%%计算行星处在天空平面不同位置时的信号强度和相位等
kk=0;
for alphaL=x_plot*NB/11
   for betaL=y_plot*NB/11
        number=1+number;
        alphap=alphaL*pixel_planet;
        betap=betaL*pixel_planet;
         [phi1,phi2,phi3,phi4]=phiss4(alphap,betap,x11,y11,x22,y22,x33,y33,x44,y44,klam);
%         phi1=(2.*pi.*(pixelscal*alpha1.*(x1+dx1)+pixelscal*beta1.*(y1+dy1))*klam);
%         phi2=(2.*pi.*(pixelscal*alpha1.*(x2+dx2)+pixelscal*beta1.*(y2+dy2))*klam);
%         phi3=(2.*pi.*(pixelscal*alpha1.*(x3+dx3)+pixelscal*beta1.*(y3+dy3))*klam);
%         phi4=(2.*pi.*(pixelscal*alpha1.*(x4+dx4)+pixelscal*beta1.*(y4+dy4))*klam);
        %if beta1<round(sqrt((RR+1).^2-(alpha1).^2))&&beta1>round(sqrt((RR-1).^2-(alpha1).^2)) || -1*beta1<round(sqrt((RR+1).^2-(alpha1).^2))&&-1*beta1>round(sqrt((RR-1).^2-(alpha1).^2))  
        Vp1(1,number)=(cos(phi1)+1i.*sin(phi1));%x,y不应该这么加baseline，lambada和;望远镜本身有指向
        Vp2(1,number)=(cos(phi2)+1i.*sin(phi2));
        Vp3(1,number)=(cos(phi3)+1i.*sin(phi3));
        Vp4(1,number)=(cos(phi4)+1i.*sin(phi4));  
%         V1=V10*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V2=V20*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V3=V30*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V4=V40*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         [V,W,I1,I2,I3,I4]=combiner(Vp1(1,number)+V11,Vp2(1,number)+V22,Vp3(1,number)+V33,Vp4(1,number)+V44,U);
%         [Vs,Ws,Is1,Is2,Is3,Is4]=combiner(V11,V22,V33,V44,U);
        [Vp,Wp,Ip1,Ip2,Ip3,Ip4]=combiner(Vp1(1,number),Vp2(1,number),Vp3(1,number),Vp4(1,number),U);%U不应该放在循环里面，应该是确定的值 设置最低阈值优化U10.^-3
              
%         Isave(1,number)=(I3-I4)*plambda;%+Isave(1,number);
        Iplanet(1,number)=(Ip3-Ip4)*I_planet+Iplanet(1,number);%+Iplanet(1,number);        
%         Isave1(1,number)=I3*plambda;%+Isave1(1,number);
%         Isave2(1,number)=I4*plambda;%+Isave2(1,number);  
        Istar1(1,number)=I11*plambda+Istar1(1,number);
        Istar2(1,number)=I22*plambda+Istar2(1,number);
        Istar3(1,number)=I33*plambda+Istar3(1,number);
        Istar4(1,number)=I44*plambda+Istar4(1,number);%+Istar(1,number); 
        Istar=Istar3(1,number)-Istar4(1,number);
        snoise(1,number)=abs(Istar3(1,number)+Istar4(1,number))+abs(Iplanet(1,number))+abs(Istar3(1,number)-Istar4(1,number)).^2+n_e*tt*10*10;
        snrk(1,number)=abs(Iplanet(1,number))/sqrt(snoise(1,number));
%%%判断信噪比大于设定阈值的位置，储存在alphasn、betasn目前没有将这个值输出
        if snrk(1,number)>=10
            kk=kk+1;
            alphasn60(1,kk)=alphaL;
            betasn60(1,kk)=betaL;
        end   

%          if snrk(1,number)>=180
%             kk1=kk1+1;
%             alphasn180(1,kk1)=alphaL;
%             betasn180(1,kk1)=betaL;
%         end
    end
end

end





% Imax2=max(Iplanet);
% locs1= find(Iplanet==Imax2); (50690,110038)(-73,90）（75，-162）

% [X,Y]=meshgrid(-n:n);
% Z=reshape(Isave,n*2+1,n*2+1);
% % Z1=reshape(Isave1,n*2+1,n*2+1);
% % Z2=reshape(Isave2,n*2+1,n*2+1);
% zs1=reshape(Istar1,n*2+1,n*2+1);
% zs2=reshape(Istar2,n*2+1,n*2+1);
% zs3=reshape(Istar3,n*2+1,n*2+1);
% zs4=reshape(Istar4,n*2+1,n*2+1);
zp=reshape(Iplanet,nx,nx);
zstar=reshape(Istar3-Istar4,nx,nx);
zsnr=reshape(snrk,nx,nx);

detect_times=4;
max_snr=max(max(zsnr));
efficiency=kk/number;
time=ceil(1/efficiency)*detect_times*tt;
fprintf('最大信噪比为: %s\n', max_snr);
fprintf('探测效率为: %s\n', efficiency);

if params.star==1&&params.planet==1
% 指定新建文件夹的路径
folderPath = 'D:\date\Output_4tel_SE';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_4tel_SE\kernel-4_SNR.eps';
savePath2 = 'D:\date\Output_4tel_SE\kernel-4_Star_signal.eps';
savePath3 = 'D:\date\Output_4tel_SE\kernel-4_Planet_signal.eps';
savePath4 = 'D:\date\Output_4tel_SE\kernel-4_snr_10.eps';
savePath='D:\date\Output_4tel_SE\kernel_4.mat';
end
if params.star==2&&params.planet==1
folderPath = 'D:\date\Output_4tel_ME';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_4tel_ME\kernel-4_SNR.eps';
savePath2 = 'D:\date\Output_4tel_ME\kernel-4_Star_signal.eps';
savePath3 = 'D:\date\Output_4tel_ME\kernel-4_Planet_signal.eps';
savePath4 = 'D:\date\Output_4tel_ME\kernel-4_snr_10.eps';
savePath='D:\date\Output_4tel_ME\kernel_4.mat';
end   
if params.star==1&&params.planet==2
folderPath = 'D:\date\Output_4tel_SJ';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_4tel_SJ\kernel-4_SNR.eps';
savePath2 = 'D:\date\Output_4tel_SJ\kernel-4_Star_signal.eps';
savePath3 = 'D:\date\Output_4tel_SJ\kernel-4_Planet_signal.eps';
savePath4 = 'D:\date\Output_4tel_SJ\kernel-4_snr_10.eps';
savePath='D:\date\Output_4tel_SJ\kernel_4.mat';
end
if params.star==2&&params.planet==2
folderPath = 'D:\date\Output_4tel_SJ';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_4tel_SJ\kernel-4_SNR.eps';
savePath2 = 'D:\date\Output_4tel_SJ\kernel-4_Star_signal.eps';
savePath3 = 'D:\date\Output_4tel_SJ\kernel-4_Planet_signal.eps';
savePath4 = 'D:\date\Output_4tel_SJ\kernel-4_snr_10.eps';
savePath='D:\date\Output_4tel_SJ\kernel_4.mat';
end
% 创建文件夹
if ~exist(folderPath, 'dir') % 检查目录是否存在
    mkdir(folderPath); % 如果目录不存在，创建它
end

% 打印提示信息
disp(['文件夹已创建: ', folderPath]);


save(savePath,'max_snr','efficiency','zp','zstar','zsnr');
fprintf('数据保存路径为: %s\n', savePath);


figure (1)
surf(x_plot,y_plot,zsnr)
shading flat
view([0,0,-1]);
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel('SNR')
title('SNR for the kernel-4 configuration at different locations in the sky plane')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath1);
fprintf('图片1保存路径为: %s\n', savePath1);

figure(2)
surf(x_plot,y_plot,zstar)
shading flat
view([0,0,-1]);
title('Star signal for the kernel-4 configuration at different locations in the sky plane')
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel(' Istar')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath2);
fprintf('图片2保存路径为: %s\n', savePath2);



figure(3)
surf(x_plot,y_plot,zp)
shading flat
view([0,0,-1]);
title('Planet signal for the kernel-4 configuration at different locations in the sky plane')
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel(' Iplanet')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath3);
fprintf('图片3保存路径为: %s\n', savePath3);

figure(4)
plot(alphasn60,betasn60,'*')
title('Locations where SNR>10 for the kernel-4 configuration')
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
colorbar
saveas(gcf, savePath4);
fprintf('图片4保存路径为: %s\n', savePath4);