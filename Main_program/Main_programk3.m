clearvars -except Bp1 Bp2 Bp3
%定义接收屏的大小范围
%[x,y]=meshgrid(0.1.*m);
[Bp1,Bp2,Bp3]=load_date3();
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
L=100;%L.sintheta L>15需要分辨离恒星1AU的行星


NK=3;qe=0.04;
NB=10.4;
rk=sqrt(4/3)*350;%定义望远镜口径,四个望远镜口径一样，rk=A(面积单位cm2）*dt（s）*dlambda*通光效率
thetak3=[0,2*pi/3,4*pi/3];
x1=0.577*NB*cos(thetak3(1));y1=0.577*NB*sin(thetak3(1));
x2=0.577*NB*cos(thetak3(2));y2=0.577*NB*sin(thetak3(2));
x3=0.577*NB*cos(thetak3(3));y3=0.577*NB*sin(thetak3(3));
Dposition_telescope=0;


%光强和波长参数
% nlambda=7;
% lambda=nlambda*10.^-6;%microns
maxlam=15*10.^-6;
minlam=6*10.^-6;
tt=0000;%sec
ndlam=10;%宽波段取值
Nhalf=200;
Npsf=60;
%7等星7~12um流量大概为2 photon/s/m2/A
a1=textread('D:\pythonProject\flux5772.txt');  %#ok<DTXTRD>
a2=textread('D:\pythonProject\wave5772.txt'); %#ok<DTXTRD>
flux0=a1*NK*4*pi*rk.^2;
wave=a2;%A

h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
flux=flux0*erg.*a2*1e-10/(h*c);
dlam=(maxlam-minlam)*1e10;

d_flux_wave=round((78571-70152)/5);%1um波段的数据数
Lambda_range=7:12; %实际为min~max+1微米，波段宽度为1um
n0_lambda=5;     %用于波段计数，使得最短波长为第一个计数    
nk_lambda=length(Lambda_range);
sumflux=zeros(1,nk_lambda);

%将流量参数分波段计数
for k=1:nk_lambda
sumflux(k)=sum(flux(70152+(k-2)*d_flux_wave:1:70152+(k-1)*d_flux_wave),1)*dlam/(nk_lambda*d_flux_wave);
end

%流量的计算
plam=4*4/3*1.25e-10*erg*9e-6/(h*c)*175.^2*pi*qe*tt/9;





ksize=0;



%恒星参数
dNh=1;%分辨率
Nh=10;
kNh=2*(Nh/dNh)+1;
Vs1=zeros(kNh);
Vs2=zeros(kNh);
Vs3=zeros(kNh);

pixelscal=Rstar/(Distance*Nh);


%U矩阵
U=1/sqrt(3)*transpose([1,1,1;1,cos(2/3*pi)+1i*sin(2/3*pi),cos(4/3*pi)+1i*sin(4/3*pi);1,cos(4/3*pi)+1i*sin(4/3*pi),cos(2/3*pi)+1i*sin(2/3*pi)]);
%作图
n=Nhalf;
RR=n-1;
% nn=(n*2+1).^2;
% k=[-n:n];

%行星参数
Ip=sqrt(1e-7);%行星恒星光强比的1/2次方


Temp=3000;%(500:500:5500);

I11=0;I22=0;I33=0;  
% Vs1=Vs10;Vs2=Vs20;Vs3=Vs30;Vs4=Vs40;
    

ksize=ksize+1;
num=0;

% pixelscal=lambda/(NB*Nhalf);
numberof=2.*Nhalf+1;
nn=(numberof).^2;
Istar=zeros(1,nn);
alphasn=zeros(1,100);
betasn=zeros(1,100);
%alpha1和beta1表示行星距离恒星的角距单位为角秒，alpha、beta是行星初始位置
kk=0;
ksnr=0;
zsn1=zeros(1,11);

Vp1=zeros(1,nn);Vp2=zeros(1,nn);Vp3=zeros(1,nn);
numdt=1;

 x_plot=-1.5:0.01:1.5;%行星所处位置的范围；
 y_plot=-1.5:0.01:1.5;

nx=length(x_plot);
nn=nx.^2;
Isave = zeros(1,nn );
Isave1=zeros(1,nn );
Isave2=zeros(1,nn );
Vsave=zeros(1, nn);
Istar1=zeros(1, nn);
Istar2=zeros(1, nn);
Istar3=zeros(1,nn);

Iplanet=zeros(1,nn);
snrk=zeros(1,nn);
snoise=zeros(1,nn);
alphasn60=zeros(1,100);
betasn60=zeros(1,100);
alphasn180=zeros(1,100);
betasn180=zeros(1,100);

for nlambda=Lambda_range
    pixel_planet=nlambda*10.^-6/NB;
    

    Is1=Bp1{1,nlambda-n0_lambda};
    Is2=Bp2{1,nlambda-n0_lambda};
    Is3=Bp3{1,nlambda-n0_lambda};

      
   lambda=nlambda*10.^-6;
   plambda=plam;%(nlambda-n0_lambda);
   klam=1/lambda;
%%%望远镜抖动误差模块，暂时没有用；
   
for kdet=0   
    
    
    detopd=kdet/1000*lambda;
    dk=detopd/lambda*NB*1/2;
    dd=-dk+(dk+dk)*rand(8,1);

    dx1=dk;dy1=0;
    dx2=0;dy2=0;
    dx3=0;dy3=0;
 

    x11=x1+dx1;
    x22=x2+dx2;
    x33=x3+dx3;


    y11=y1+dy1;
    y22=y2+dy2;
    y33=y3+dy3;
   
end


%%%计算恒星信号
I11=sum(sum(Is1));
I22=sum(sum(Is2));
I33=sum(sum(Is3));




number=0;
kk1=0;
kk=0;
%%%计算行星处在天空平面不同位置时的信号强度和相位等
for alphaL=x_plot
   for betaL=y_plot
        number=1+number;
        alphap=alphaL*pixel_planet;
        betap=betaL*pixel_planet;
         [phi1,phi2,phi3]=phiss3(alphap,betap,x11,y11,x22,y22,x33,y33,klam);
        Vp1(1,number)=Ip*(cos(phi1)+1i.*sin(phi1));
        Vp2(1,number)=Ip*(cos(phi2)+1i.*sin(phi2));
        Vp3(1,number)=Ip*(cos(phi3)+1i.*sin(phi3));
        

        [Vp,Wp,Ip1,Ip2,Ip3]=combiner3(Vp1(1,number),Vp2(1,number),Vp3(1,number),U);%U不应该放在循环里面，应该是确定的值 设置最低阈值优化U10.^-3
              
        Iplanet(1,number)=(Ip2-Ip3)*plambda+Iplanet(1,number);%+Iplanet(1,number);        
        Istar1(1,number)=I11*plambda+Istar1(1,number);
        Istar2(1,number)=I22*plambda+Istar2(1,number);
        Istar3(1,number)=I33*plambda+Istar3(1,number);
        Istar=Istar2(1,number)-Istar3(1,number);
        snoise(1,number)=abs(abs(Iplanet(1,number))+abs(Istar2(1,number)-Istar3(1,number)));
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
efficiency=kk/number
snrk(1); 
snoise(1);
Istar(1);
Iplanet(1);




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
zstar=reshape(Istar2-Istar3,nx,nx);
zsnr=reshape(snrk,nx,nx);
max_snr=max(max(zsnr));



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



figure(3)
surf(x_plot,y_plot,zp)
shading flat
view([0,0,-1]);
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel(' Iplanet')

