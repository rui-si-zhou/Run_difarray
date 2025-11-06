clearvars -except Bp1 Bp2 Bp3 Bp4
%定义接收屏的大小范围
%[x,y]=meshgrid(0.1.*m);
load("Is.mat")
Bp1=Date1;
Bp2=Date2;
Bp3=Date3;
Bp4=Date4;
% S1=load("Vs1.mat");
% S2=load("Vs2.mat");
% S3=load("Vs3.mat");
% S4=load("Vs4.mat");
% B1=struct2cell(S1);
% B2=struct2cell(S2);
% B3=struct2cell(S3);
% B4=struct2cell(S4);
% Bp1=B1{1,1};
% Bp2=B2{1,1};
% Bp4=B3{1,1};
% Bp5=B4{1,1};

x=0;
y=0;
%定义光源的属性
Rstar=6.963e8;%恒星的半径单位m
rmin=1;%宜居带内边界的位置1AU
rmax=1;%宜居带外边界的位置2AU
dist_us=10*206264*149597870*1000;%10pc附近的恒星，单位化为m


%microns

Distance=10*206264*149597870*1000; %units m;
D_star_planet=149597870*1000;
%定义望远镜n组的参数，基线长度B和方向参数theta
Q=1;%x,y和天球坐标的对应，pixel_scale
L=20;%L.sintheta L>15需要分辨离恒星1AU的行星


NK=4;qe=0.01;
Tb=0.59;%望远镜的 a scale factor.
s=1;%基线长度之比
NB=20;
%NB=Tb*lambda/((rmin+rmax)/2/dist_us);%基线长度的设置
LB=s.*NB;
rk=200;%定义望远镜半径,单位厘米四个望远镜口径一样，rk=A(面积单位cm2）*dt（s）*dlambda*通光效率
x1=NB/2;y1=LB/2;
x2=-NB/2;y2=LB/2;
x3=-NB/2;y3=-LB/2;
x4=NB/2;y4=-LB/2;
Dposition_telescope=0;


%光强和波长参数
% nlambda=7;
% lambda=nlambda*10.^-6;%microns
maxlam=12*10.^-6;
minlam=7*10.^-6;
tt=5000;%sec
ndlam=10;%宽波段取值
Nhalf=200;
Npsf=60;
per=2;%7等星7~12um流量大概为2 photon/s/m2/A
a1=textread('D:\pythonProject\flux5772.txt'); 
a2=textread('D:\pythonProject\wave5772.txt');
flux0=a1*NK*4*pi*rk.^2;
wave=a2;%A

h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
flux=flux0*erg.*a2*1e-10/(h*c);
dlam=(maxlam-minlam)*1e10;
flux_dwave=round((78571-70152)/6);%0.5um的间距分隔波长；

sumflux=zeros(1,6);
for k=1:6
sumflux(k)=sum(flux(70152+(k-1)*flux_dwave:70152+(k)*flux_dwave),1)*dlam/(78571-70152);
end

plam=sumflux*tt*qe;
%plambda=plam(maxlam,minlam,NK,tt,rk,qe,per);%流量的计算问题；
%plambda=NK*50*tt*(rk.^2)*pi/4*5000*qe;
%plambda=2.5*2.5*1*NK*50*tt*(rk.^2)*pi/4*5000*qe; %photon/s/m2/nm

ksize=0;
Lambda_range=7:12;

%导入行星流量 10pc处的地球样本
M=csvread('D:\Users\Ruisi\Desktop\paper\earth_emission_final_unit.csv',1,0);
Flux_planet=M(:,4);%(387_7um,476_8um,546_9um,601_10um,647_11um,685_12um,717_13um)unit:photons/(s.cm.^-2.sr.A）
k=[387 467 546 601 647 685 717];
I0_planet=zeros(1,6);
for k_fplanet=1:6
    n_Flux=Flux_planet(k(k_fplanet):k(k_fplanet+1));
    I0_planet(k_fplanet)=(sum(n_Flux)/length(n_Flux))*4*pi*rk.^2*tt*1e4*qe;%unit:photons
end


%恒星参数
dNh=0.01;%分辨率
Nh=10;
kNh=2*(Nh/dNh)+1;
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
%U矩阵
U=1/2*transpose([0,0,sqrt(2),sqrt(2);sqrt(2),sqrt(2),0,0; 1 -1 1i -1i;1i -1i 1 -1]);
%作图
n=Nhalf;
RR=n-1;
k=[-n:n];
xplot=4.*k/n;
yplot=4.*k/n;

%行星参数
% Isp=1e-3;%行星恒星光强比的1/2次方
pixel_planet=D_star_planet/Distance;

Temp=5785;%(500:500:5500);

num_datesize=length(Temp);


sizes=zeros(1,num_datesize);
snoise=zeros(1,num_datesize);
snrs=zeros(1,num_datesize);
space=zeros(1,num_datesize);Iplanet_list=zeros(1,num_datesize);
Istar_list=zeros(1,num_datesize);
Noise_list=zeros(1,num_datesize);
Istar4_list=zeros(1,num_datesize);
kposition=zeros(1,num_datesize);

k_flux=zeros(1,num_datesize);
n_kT=0;

% Vs1=Vs10;Vs2=Vs20;Vs3=Vs30;Vs4=Vs40;
    

ksize=ksize+1;
num=0;

% pixelscal=lambda/(NB*Nhalf);
numberof=2.*Nhalf+1;
nn=(numberof).^2;


x_plot=-1.5:0.01:1.5;
y_plot=-1.5:0.01:1.5;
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
alphasn60=zeros(1,100);
betasn60=zeros(1,100);
alphasn180=zeros(1,100);
betasn180=zeros(1,100);

for nlambda=Lambda_range
    plambda=plam(nlambda-6);
    I_planet=I0_planet(nlambda-6);
    
    Is1=Bp1{1,nlambda-6};
    Is2=Bp2{1,nlambda-6};
    Is3=Bp3{1,nlambda-6};
    Is4=Bp4{1,nlambda-6};
   
    
   lambda=9e-6;%nlambda*10.^-6;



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
%     Ip=Is*Isp; 
   
%     ksp=200;
% Istar12=zeros(1,ksp);
% Istar34=zeros(1,ksp);
% %此处计算恒星产生的泊松误差
% for number=1:ksp
   
%     Istar1=0;Istar2=0;Istar3=0;Istar4=0;
%     ws1=0;ws2=0;ws3=0;ws4=0;






%%a=1;
I11=sum(sum(Is1));
I22=sum(sum(Is2));
I33=sum(sum(Is3));
I44=sum(sum(Is4));
% I33-I44

% V1=Vs1;
% V2=Vs2;
% V3=Vs3;
% V4=Vs4;
% U=1/2*transpose([0,0,sqrt(2),sqrt(2);sqrt(2),sqrt(2),0,0; 1 -1 1i -1i;1i -1i 1 -1]);
% [V,W,Istar1,Istar2,Istar3,Istar4]=combiner(V1,V2,V3,V4,U);
% Istar1=1/4*(norm(ws1/(2*Nh+1).^2)).^2;
% Istar2=1/4*(norm(ws2/(2*Nh+1).^2)).^2;
% Istar3=1/4*(norm(ws3/(2*Nh+1).^2)).^2;
% Istar4=1/4*(norm(ws4/(2*Nh+1).^2)).^2;
% Istar12(1,number)=(Istar1-Istar2);
% Istar34(1,number)=(Istar3-Istar4);
% end
% Istarpo12=rms(Istar12)-abs(mean(Istar12));
% Istarpo34=rms(Istar34)-abs(mean(Istar34));

% U=transpose([0,0,1/sqrt(2),1/sqrt(2);   1/sqrt(2),1/sqrt(2),0,0;   1/2 1/2 1/2 1/2;-1/6, 14^(1/2)/6 - 1/2, -5/6, - 14^(1/2)/6 - 1/2]);



number=0;
kk1=0;
for alphaL=x_plot
   for betaL=y_plot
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
        snoise(1,number)=abs(Istar3(1,number)+Istar4(1,number))+abs(Iplanet(1,number))+abs(Istar3(1,number)-Istar4(1,number)).^2;
        snrk(1,number)=abs(Iplanet(1,number))/sqrt(snoise(1,number));
        if snrk(1,number)>=10
            kk=kk+1;
            alphasn60(1,kk)=alphaL;
            betasn60(1,kk)=betaL;
        end   

         if snrk(1,number)>=3
            kk1=kk1+1;
            alphasn180(1,kk1)=alphaL;
            betasn180(1,kk1)=betaL;
        end
    end
end

end
end
efficiency=kk/number
efficiency1=kk1/number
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
% zp=reshape(Iplanet,n*2+1,n*2+1);
% zstar=reshape(Istar3-Istar4,n*2+1,n*2+1);
% zsnr=reshape(snrk,n*2+1,n*2+1);


% Temp(1,ksize)=Tem;
% Lx=round((positionx-initial_position(1))/dposition+1);
% Ly=round((positiony-initial_position(1))/dposition+1);
% Temp(1,ksize)=Tem;
sizes(1,ksize)=sizeofspot;
snrs(1,ksize)=snrk(1);

T=EspotperEsun(5785,3000,7,12);
% Tem
% num
% snrs(ksize)
 Iplanet_list(1,ksize)=Iplanet(1);
 Istar_list(1,ksize)=Istar(1);
 Noise_list(1,ksize)=abs(Istar(1))+sqrt(abs(Iplanet(1)));
%  Noise_list(Lx,Ly)=abs(Istar(1))+sqrt(abs(Iplanet(1)));

tsnrs=transpose(snrs);
tTem=transpose(Temp);

% exceldata=[transpose(sizes),transpose(snrs),transpose(space)];
% [m,n]=size(exceldata);
% data_cell=mat2cell(exceldata,ones(m,1),ones(n,1));
% tiltle={'size','snr','space'};
% results=[tiltle;data_cell];
% s=xlswrite('spotsize.xls',results);
zp=reshape(Iplanet,nx,nx);
zstar=reshape(Istar3-Istar4,nx,nx);
zsnr=reshape(snrk,nx,nx);

max_snr=max(max(zsnr))
%  efficiency(n_rk)=kk/number;
% time(n_rk)=ceil(1/efficiency(n_rk))*detect_times*tt;


figure (1)
surf(x_plot,y_plot,zsnr)
shading flat
view([0,0,-1]);
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel('SNR')
set(gca,'linewidth',1,'fontsize',15,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');

figure(2)
surf(x_plot,y_plot,zstar)
shading flat
view([0,0,-1]);
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel(' Istar')
set(gca,'linewidth',1,'fontsize',15,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');



figure(3)
surf(x_plot,y_plot,zp)
shading flat
view([0,0,-1]);
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel(' Iplanet')
set(gca,'linewidth',1,'fontsize',15,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');

figure(4)
plot(alphasn60,betasn60,'*')
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')


figure(5)
plot(alphasn180,betasn180,'*')
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
