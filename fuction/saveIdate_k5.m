clearvars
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


a1=textread('D:\pythonProject\flux2992.txt'); 
a2=textread('D:\pythonProject\wave2992.txt');
flux0=a1*NK*pi*rk.^2;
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


ksize=0;
Lambda_range=7:12;

%导入行星流量 10pc处的地球样本
M=csvread('D:\Users\Ruisi\Desktop\paper\earth_emission_final_unit.csv',1,0);
Flux_planet=M(:,4);%(387_7um,476_8um,546_9um,601_10um,647_11um,685_12um,717_13um)unit:photons/(s.cm.^-2.sr.A）
k=[387 467 546 601 647 685 717];
I0_planet=zeros(1,6);
for k_fplanet=1:6
    n_Flux=Flux_planet(k(k_fplanet):k(k_fplanet+1));
    I0_planet(k_fplanet)=(sum(n_Flux)/length(n_Flux))*pi*NK*rk.^2*tt*1e4*qe;%unit:photons
end




number=0;

numberof=2.*Nh+1;
numN=(numberof).^2;

Date=cell(1,4);
kNh=2*(Nh)+1;
Vs1=zeros(kNh);
Vs2=zeros(kNh);
Vs3=zeros(kNh);
Vs4=zeros(kNh);
alphasn=zeros(1,100);
betasn=zeros(1,100);
%alpha1和beta1表示行星距离恒星的角距单位为角秒，alpha、beta是行星初始位置
kk=0;
ksnr=0;
zsn1=zeros(1,11);
V11=0;V22=0;V33=0;V44=0;
Tsunspot=1/2;
Isun=1/(kNh)*1/5;
Is0=Isun;
num_date=0;
Date1 = cell(1,6);
Date2 = cell(1,6);
Date3 = cell(1,6);
Date4 = cell(1,6);
Date5 = cell(1,6);
Is=1;
max_R=Nh^2;
pixelscal=Rstar/(Distance*Nh);
%%%计算恒星圆面不同位置的光强和相位，并存储数据
for lambda=Lambda_range
    Vs1=zeros(kNh);Vs2=zeros(kNh);
    Vs3=zeros(kNh);Vs4=zeros(kNh);Vs5=zeros(kNh);
    
    Is1=zeros(kNh);Is2=zeros(kNh);
    Is3=zeros(kNh);Is4=zeros(kNh);Is5=zeros(kNh);
    num_date=num_date+1;
 

kdet=0;    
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
%改成圆形
% for detlambda=1:ndlam
%     lambda=7*10.^-6+0.5*10.^-6*detlambda;
klam=1/lambda;%宽波段波长的叠加sum（1/lambda）

  
    ksp=200;
   datenum=0;

for alphass=-Nh:Nh
for betass=-Nh:Nh  
   Nx=round((alphass)+Nh+1);
   Ny=round((betass)+Nh+1);
  alphas=pixelscal*alphass;
  betas=pixelscal*betass;
   if (alphass^2+betass^2)<=max_R 
  phis1=2.*pi.*(alphas.*(x1+dx1)+betas.*(y1+dy1))*klam;
  phis2=2.*pi.*(alphas.*(x2+dx2)+betas.*(y2+dy2))*klam;
  phis3=2.*pi.*(alphas.*(x3+dx3)+betas.*(y3+dy3))*klam;
  phis4=2.*pi.*(alphas.*(x4+dx4)+betas.*(y4+dy4))*klam;
  phis5=2.*pi.*(alphas.*(x5+dx5)+betas.*(y5+dy5))*klam;
%把alpha beta历遍一个圆面，看消零剩下的光子，之后看行星信号的相涨相消，通过变化基线长度、方向等价变换行星位置，恒星光在变化过程中不变，行星光会变化；
 Vs1(Nx,Ny)=Is.*(cos(phis1)+1i*sin(phis1));%x,y不应该这么加baseline，lambada和;望远镜本身有指向
 Vs2(Nx,Ny)=Is.*(cos(phis2)+1i*sin(phis2));
 Vs3(Nx,Ny)=Is.*(cos(phis3)+1i*sin(phis3));
 Vs4(Nx,Ny)=Is.*(cos(phis4)+1i*sin(phis4));
 Vs5(Nx,Ny)=Is.*(cos(phis5)+1i*sin(phis5));
 ps1=cos(phis1)+1i*sin(phis1);%x,y不应该这么加baseline，lambada和;望远镜本身有指向
 ps2=cos(phis2)+1i*sin(phis2);
 ps3=cos(phis3)+1i*sin(phis3);
 ps4=cos(phis4)+1i*sin(phis4);
 ps5=cos(phis5)+1i*sin(phis5);

Is1=Isun.*(norm((ps1)+(ps2)+(ps3)+(ps4)+(ps5))).^2;
%Vs10=Is.*(cos(phis1+0.1)+1i.*sin(phis1+0.1))+Vs10;%x,y不应该这么加baseline，lambada和;望远镜本身有指向
Is2=Isun.*(norm((ps1)+(cos(2/5*pi*1i)+1i*sin(2/5*pi*1i))*(ps2)+(cos(4/5*pi*1i)+1i*sin(4/5*pi*1i))*(ps3)+(cos(6/5*pi*1i)+1i*sin(6/5*pi*1i))*(ps4)+(cos(8/5*pi*1i)+1i*sin(8/5*pi*1i))*(ps5)));
Is3=Isun.*(norm((ps1)+(cos(4/5*pi*1i)+1i*sin(4/5*pi*1i))*(ps2)+(cos(8/5*pi*1i)+1i*sin(8/5*pi*1i))*(ps3)+(cos(2/5*pi*1i)+1i*sin(2/5*pi*1i))*(ps4)+(cos(6/5*pi*1i)+1i*sin(6/5*pi*1i))*(ps5)));
Is4=Isun.*(norm((ps1)+(cos(6/5*pi*1i)+1i*sin(6/5*pi*1i))*(ps2)+(cos(2/5*pi*1i)+1i*sin(2/5*pi*1i))*(ps3)+(cos(8/5*pi*1i)+1i*sin(8/5*pi*1i))*(ps4)+(cos(4/5*pi*1i)+1i*sin(4/5*pi*1i))*(ps5)));
Is5=Isun.*(norm((ps1)+(cos(8/5*pi*1i)+1i*sin(8/5*pi*1i))*(ps2)+(cos(6/5*pi*1i)+1i*sin(6/5*pi*1i))*(ps3)+(cos(4/5*pi*1i)+1i*sin(4/5*pi*1i))*(ps4)+(cos(2/5*pi*1i)+1i*sin(2/5*pi*1i))*(ps5)));
    end
end
end
Date1{num_date}=Is1;
Date2{num_date}=Is2;
Date3{num_date}=Is3;
Date4{num_date}=Is4;
Date5{num_date}=Is5;
end
save("D:\Program Files\Polyspace\R2020b\bin\sunspot\Is.mat","Date1","Date2","Date3","Date4","Date5")