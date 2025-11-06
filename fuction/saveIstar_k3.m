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

thetak3=[0,2*pi/3,4*pi/3];
x1=0.577*NB*cos(thetak3(1));y1=0.577*NB*sin(thetak3(1));
x2=0.577*NB*cos(thetak3(2));y2=0.577*NB*sin(thetak3(2));
x3=0.577*NB*cos(thetak3(3));y3=0.577*NB*sin(thetak3(3));




per=2;%7等星7~12um流量大概为2 photon/s/m2/A
%此处读取文件目录应为保存目录
a1=textread('D:\pythonProject\flux5772.txt'); 
a2=textread('D:\pythonProject\wave5772.txt');
flux0=a1*NK*4*pi*rk.^2;
wave=a2;%A
h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
Lambda_range=minlam:det_lambda:maxlam;
flux=flux0*erg.*a2*1e-10/(h*c);
dlam=(maxlam-minlam)*1e10;
sumflux=sum(flux(70152:78571),1)*dlam/(78571-70152);
plambda=sumflux*tt*qe;

Isp=1e-3;%行星恒星光强比的1/2次方




ksize=0;
sizes=zeros(1,30);
snrs=zeros(1,30);
space=zeros(1,30);
% position=5;
black=zeros(1,17);
ddt=10;

numberof=2.*Nh+1;
nn=(numberof).^2;
Isave = zeros(1,nn );
Isave1=zeros(1,nn );
Isave2=zeros(1,nn );
Vsave=zeros(1, nn);
Istar=zeros(1,nn);
Iplanet=zeros(1,nn);
snrk=zeros(1,nn);
kNh=2*(Nh)+1;

alphasn=zeros(1,100);
betasn=zeros(1,100);
%alpha1和beta1表示行星距离恒星的角距单位为角秒，alpha、beta是行星初始位置
kk=0;
ksnr=0;
zsn1=zeros(1,11);
V11=0;V22=0;V33=0;
Vp1=zeros(1,nn);Vp2=zeros(1,nn);Vp3=zeros(1,nn);
Tsunspot=1/2;
Isun=1/(kNh);
Is0=Isun;
num_date=0;
Date1 = cell(1,6);
Date2 = cell(1,6);
Date3 = cell(1,6);



%%%计算恒星圆面不同位置的光强和相位，并存储数据
Vs1=zeros(kNh);Vs2=zeros(kNh);Vs3=zeros(kNh);
Is1=zeros(kNh);Is2=zeros(kNh);Is3=zeros(kNh);
max_R=Nh^2;
for lambda=Lambda_range

    num_date=num_date+1;
   pixelscal=Rstar/(Distance*Nh);

kdet=0;    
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


%改成圆形
% for detlambda=1:ndlam
%     lambda=7*10.^-6+0.5*10.^-6*detlambda;
klam=1/lambda;%宽波段波长的叠加sum（1/lambda）

    Is=1;
    Ip=Is*Isp; 
  
    ksp=200;
   datenum=0;
for alphass=-Nh:Nh
  for betass=-Nh:Nh 
    
   Nx=round((alphass)+Nh+1);
   Ny=round((betass)+Nh+1);
   alphas=pixelscal*alphass;
   betas=pixelscal*betass;
  if (alphass^2+betass^2)<=max_R           

% Is1=random('Poisson',sqrt(plambda)/(2*Nh+1).^2);
 
  [phis1,phis2,phis3]=phiss3(alphas,betas,x11,y11,x22,y22,x33,y33,klam);
%   if (Nx==9 && Ny==148)
      
  
%   Is0=Isun;%random('Poisson',Isun*1e5)/1e5; 
    Vs1(Nx,Ny)=Is0*(cos(phis1)+1i.*sin(phis1));
    Vs2(Nx,Ny)=Is0*(cos(phis2)+1i.*sin(phis2));
    Vs3(Nx,Ny)=Is0*(cos(phis3)+1i.*sin(phis3));
   
    [V,W,Is1(Nx,Ny),Is2(Nx,Ny),Is3(Nx,Ny)]=combiner3(Vs1(Nx,Ny),Vs2(Nx,Ny),Vs3(Nx,Ny),U);
  end
  end
  
end
Date1{num_date}=Is1;
Date2{num_date}=Is2;
Date3{num_date}=Is3;

end


%%%此处为数据存储的位置，一般在默认位置，如果找不到可以自定义文件存储目录
save("D:\Program Files\Polyspace\R2020b\bin\sunspot\Is.mat","Date1","Date2","Date3")

