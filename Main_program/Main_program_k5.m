clearvars -except Bp1 Bp2 Bp3 Bp4 Bp5
%定义接收屏的大小范围
%[x,y]=meshgrid(0.1.*m);
[Bp1,Bp2,Bp3,Bp4,Bp5]=load_date5();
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


NK=5;qe=0.01;
s=1;%基线长度之比
NB=20;
LB=s.*NB;
rk=sqrt(4/5)*200;%定义望远镜口径,四个望远镜口径一样，rk=A(面积单位cm2）*dt（s）*dlambda*通光效率
thetak5=[0,2/5*pi,4/5*pi,6/5*pi,8/5*pi];
x1=0.851*NB*cos(thetak5(1));y1=0.851*NB*sin(thetak5(1));
x2=0.851*NB*cos(thetak5(2));y2=0.851*NB*sin(thetak5(2));
x3=0.851*NB*cos(thetak5(3));y3=0.851*NB*sin(thetak5(3));
x4=0.851*NB*cos(thetak5(4));y4=0.851*NB*sin(thetak5(4));
x5=0.851*NB*cos(thetak5(5));y5=0.851*NB*sin(thetak5(5));


%光强和波长参数
% nlambda=7;
% lambda=nlambda*10.^-6;%microns
maxlam=12*10.^-6;
minlam=7*10.^-6;
tt=5000;%sec
ndlam=10;%宽波段取值
Nhalf=200;
Npsf=60;
%7等星7~12um流量大概为2 photon/s/m2/A
flux0=a1*NK*4*pi*rk.^2;
wave=a2;%A
n_1 = find(abs(wave - minlam*1e10) < 1);
n_2 = find(abs(wave - maxlam*1e10) < 2);
h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
flux=flux0*erg.*a2*1e-10/(h*c);
dlam=(maxlam-minlam)*1e10;
%if wave>=7um & wave<=12um

flux_dwave=round((n_2-n_1)/6);%0.5um的间距分隔波长；

sumflux=zeros(1,6);
for k=1:6
sumflux(k)=sum(flux(n_1+(k-1)*flux_dwave:n_1+(k)*flux_dwave),1)*dlam/(n_2-n_1);
end

plambda=sumflux*tt*qe;

% plam=4*1.25e-10*erg*9e-6/(h*c)*200.^2*pi*qe*tt/9;%20pc转化为10pc

% 
% n_noise=0.5;
% 
% I_planet=1.2771e-17*erg*9e-6/(h*c)*175.^2*pi*qe*tt;

% I_p0=3.16e-15*erg*9e-6/(h*c)*50.^2*pi*qe*1000*2;

I_p0=1.2771e-17*erg*9e-6/(h*c)*50.^2*pi*qe*800*8;%10pc
SNR=I_p0/sqrt(I_p0);

%  
ksize=0;

%行星流量
M=csvread('D:\Users\Ruisi\Desktop\paper\earth_emission_final_unit.csv',1,0);
Flux_planet=M(:,4);%(387_7um,476_8um,546_9um,601_10um,647_11um,685_12um,717_13um)unit:photons/(s.cm.^-2.sr.A）
k=[387 467 546 601 647 685 717];
I0_planet=zeros(1,6);
for k_fplanet=1:6
    n_Flux=Flux_planet(k(k_fplanet):k(k_fplanet+1));
    I0_planet(k_fplanet)=(sum(n_Flux)/length(n_Flux))*4*pi*rk.^2*tt*1e4*qe;%unit:photons
end

%恒星参数
dNh=1;%分辨率
Nh=10;
kNh=2*(Nh/dNh)+1;
Vs1=zeros(kNh);
Vs2=zeros(kNh);
Vs3=zeros(kNh);
Vs4=zeros(kNh);
Vs5=zeros(kNh);
pixelscal=Rstar/(Distance*Nh);


%U矩阵
U=1/sqrt(5)*transpose([1,1,1,1,1;
    1,cos(2/5*pi*1i)+1i*sin(2/5*pi*1i), cos(4/5*pi*1i)+1i*sin(4/5*pi*1i), cos(6/5*pi*1i)+1i*sin(6/5*pi*1i), cos(8/5*pi*1i)+1i*sin(8/5*pi*1i);
    1,cos(4/5*pi*1i)+1i*sin(4/5*pi*1i), cos(8/5*pi*1i)+1i*sin(8/5*pi*1i), cos(2/5*pi*1i)+1i*sin(2/5*pi*1i), cos(6/5*pi*1i)+1i*sin(6/5*pi*1i);
    1,cos(6/5*pi*1i)+1i*sin(6/5*pi*1i), cos(2/5*pi*1i)+1i*sin(2/5*pi*1i), cos(8/5*pi*1i)+1i*sin(8/5*pi*1i), cos(4/5*pi*1i)+1i*sin(4/5*pi*1i);
    1,cos(8/5*pi*1i)+1i*sin(8/5*pi*1i), cos(6/5*pi*1i)+1i*sin(6/5*pi*1i), cos(4/5*pi*1i)+1i*sin(4/5*pi*1i), cos(2/5*pi*1i)+1i*sin(2/5*pi*1i);]);
%作图
n=Nhalf;
RR=n-1;
% nn=(n*2+1).^2;
% k=[-n:n];

%行星参数
Ip=1e-3;%行星恒星光强比的1/2次方


Temp=3000;%(500:500:5500);

I11=0;I22=0;I33=0;I44=0;I55=0;   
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

Vp1=zeros(1,nn);Vp2=zeros(1,nn);Vp3=zeros(1,nn);Vp4=zeros(1,nn);Vp5=zeros(1,nn);
numdt=1;


for nlambda=Lambda_range
    
    pixel_planet=nlambda*10.^-6/NB;
    
    Is1=Bp1{1,nlambda-6};
    Is2=Bp2{1,nlambda-6};
    Is3=Bp3{1,nlambda-6};
    Is4=Bp4{1,nlambda-6};
    Is5=Bp5{1,nlambda-6};
     I_planet=I0_planet(nlambda-n0_lambda);
   lambda=nlambda*10.^-6;
%    klam=1/lambda;
     klam=1/(9*1e-6);
%%%望远镜抖动误差模块，暂时没有用；
   
for kdet=0    
    
    detopd=kdet/1000*lambda;
    dk=detopd/lambda*NB*1/2;
    dd=-dk+(dk+dk)*rand(8,1);

    dx1=dk;dy1=0;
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
end


%%%计算恒星信号
I11=sum(sum(Is1))+I11;
I22=sum(sum(Is2))+I22;
I33=sum(sum(Is3))+I33;
I44=sum(sum(Is4))+I44;
I55=sum(sum(Is5))+I55;

 x_plot=-2:0.01:2;%行星所处位置的范围；
 y_plot=-2:0.01:2;

nx=length(x_plot);
nn=nx.^2;
Isave = zeros(1,nn );
Isave1=zeros(1,nn );
Isave2=zeros(1,nn );
Vsave=zeros(1, nn);
Istar1=zeros(1, nn);
Istar2=zeros(1, nn);
Istar3=zeros(1,nn);
Istar4=zeros(1,nn);
Istar5=zeros(1,nn);

Iplanet=zeros(1,nn);
snrk=zeros(1,nn);
snoise=zeros(1,nn);
alphasn60=zeros(1,100);
betasn60=zeros(1,100);
alphasn180=zeros(1,100);
betasn180=zeros(1,100);

number=0;
kk1=0;

%%%计算行星处在天空平面不同位置时的信号强度和相位等
for alphaL=x_plot
   for betaL=y_plot
        number=1+number;
        alphap=alphaL*pixel_planet;
        betap=betaL*pixel_planet;
         [phi1,phi2,phi3,phi4,phi5]=phiss5(alphap,betap,x11,y11,x22,y22,x33,y33,x44,y44,x55,y55,klam);
%         Vp1(1,number)=Ip*(cos(phi1)+1i.*sin(phi1))+Vp1(1,number);
%         Vp2(1,number)=Ip*(cos(phi2)+1i.*sin(phi2))+Vp2(1,number);
%         Vp3(1,number)=Ip*(cos(phi3)+1i.*sin(phi3))+Vp3(1,number);
%         Vp4(1,number)=Ip*(cos(phi4)+1i.*sin(phi4))+Vp4(1,number);  
%         Vp5(1,number)=Ip*(cos(phi5)+1i.*sin(phi5))+Vp5(1,number);  

         w1=(cos(phi1)+1i*sin(phi1))+(cos(phi2)+1i.*sin(phi2))+(cos(phi3)+1i.*sin(phi3))+(cos(phi4)+1i.*sin(phi4))+...
            (cos(phi5)+1i.*sin(phi5));%x,y不应该这么加baseline，lambada和;望远镜本身有指向
        w2=(cos(phi1)+1i*sin(phi1))+...
          +(cos(phi2+2/5*pi)+1i.*sin(phi2+2/5*pi))+...
           +(cos(phi3+4/5*pi)+1i.*sin(phi3+4/5*pi))+...
           +(cos(phi4+6/5*pi)+1i.*sin(phi4+6/5*pi))+...
           +(cos(phi5+8/5*pi)+1i.*sin(phi5+8/5*pi));
        w3=(cos(phi1)+1i*sin(phi1))+...
            +(cos(phi2+4/5*pi)+1i.*sin(phi2+4/5*pi))+...
            +(cos(phi3+8/5*pi)+1i.*sin(phi3+8/5*pi))+...
            +(cos(phi4+2/5*pi)+1i.*sin(phi4+2/5*pi))+...
            +(cos(phi5+6/5*pi)+1i.*sin(phi5+6/5*pi));
        w4=(cos(phi1)+1i*sin(phi1))+...
            +(cos(phi2+6/5*pi)+1i.*sin(phi2+6/5*pi))+...
            +(cos(phi3+2/5*pi)+1i.*sin(phi3+2/5*pi))+...
            +(cos(phi4+8/5*pi)+1i.*sin(phi4+8/5*pi))+...
            +(cos(phi5+4/5*pi)+1i.*sin(phi5+4/5*pi));  
        w5=(cos(phi1)+1i*sin(phi1))+...
            (cos(phi2+8/5*pi)+1i.*sin(phi2+8/5*pi))+...
            (cos(phi3+6/5*pi)+1i.*sin(phi3+6/5*pi))+...
           (cos(phi4+4/5*pi)+1i.*sin(phi4+4/5*pi))+...
           (cos(phi5+2/5*pi)+1i.*sin(phi5+2/5*pi));
       Ip1=1/5*(norm(w1)).^2;
       Ip2=1/5*(norm(w2)).^2;
       Ip3=1/5*(norm(w3)).^2;
       Ip4=1/5*(norm(w4)).^2;
       Ip5=1/5*(norm(w5)).^2;
       % [Vp,Wp,Ip1,Ip2,Ip3,Ip4,Ip5]=combiner5(Vp1(1,number),Vp2(1,number),Vp3(1,number),Vp4(1,number),Vp5(1,number),U);%U不应该放在循环里面，应该是确定的值 设置最低阈值优化U10.^-3
              
        Iplanet(1,number)=(Ip3-Ip4)*I_planet;%+Iplanet(1,number);        
        Istar1(1,number)=I11*plambda;
        Istar2(1,number)=I22*plambda;
        Istar3(1,number)=I33*plambda;
        Istar4(1,number)=I44*plambda;%+Istar(1,number);
        Istar5(1,number)=I55*plambda;
        Istar=Istar3(1,number)-Istar4(1,number);
        snoise(1,number)=abs(Iplanet(1,number))+abs(Istar3(1,number)-Istar4(1,number)).^2+abs(Istar3(1,number)+Istar4(1,number));
        snrk(1,number)=abs(Iplanet(1,number))/sqrt(snoise(1,number));

%%%判断信噪比大于设定阈值的位置，储存在alphasn、betasn目前没有将这个值输出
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

efficiency=kk/number;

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
zstar=reshape(Istar3-Istar4,nx,nx);
zsnr=reshape(snrk,nx,nx);
max_snr=max(max(zsnr))
efficiency=kk/number
efficiency1=kk1/number


figure (1)
surf(x_plot,y_plot,zsnr)
shading flat
view([0,0,-1]);
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')
zlabel('SNR')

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

figure(4)
plot(alphasn60,betasn60,'*')
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')

figure(5)
plot(alphasn180,betasn180,'*')
xlabel('Angular position \lambda/B')
ylabel('Angular position \lambda/B')