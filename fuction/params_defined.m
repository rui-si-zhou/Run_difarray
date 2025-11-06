% 主程序 - 定义参数结构体
params = struct();
params.NK = input('请输入望远镜数目（2，3，4，5）：');%望远镜数目
params.star=input('请输入恒星光谱类型：1.Sun;2.M dwarf;');
params.planet=input('请输入行星类型：1.地球;2.木星');
params.Dist = 10 ;  % 目标源距离观测者参数，单位pc
params.Distance=params.Dist* 206264* 149597870 * 1000;%单位转化成m
params.D_s_p=1;%行星恒星距离，单位AU
params.D_star_planet=params.D_s_p*149597870 * 1000;%单位转化成m
params.Rstar = 6.963e8;  % 恒星半径，单位 m
params.qe = 0.01;%望远镜总透过率
params.NB = 11;%基线长度，单位m
if params.star==2
params.NB =262;%观测M矮星-地球系统的基线长度
params.D_star_planet=params.D_star_planet*0.0403;
params.Rstar=params.Rstar*0.15;
end
params.s = input('请输入望远镜基线长度比：');  % 基线长度之比
params.LB = params.s * params.NB;
params.wave=input('请输入波段范围：1.7-12um,2.自定义波段（0.3-12um区间)');

if params.wave==1
params.minlam = 7e-6;   % 最小波长，单位 m
params.maxlam = 12e-6;  % 最大波长，单位 m
else
        params.minlam =input('请输入最短波长单位(um),范围0.3-12um:')*1e-6;
        params.maxlam =input('请输入最长波长单位(um),范围0.3-12um(默认波段步长1um):')*1e-6;
end


params.det_lambda=1e-6; %波长维度的网格步长
params.tt =20000;  % 曝光时间，单位sec
params.Nh = 50;%恒星圆盘网格划分时，半径的网格数
params.Tem = 1000;  % 恒星活动温度
params.sizeofspot = 0;  % 恒星活动大小


if params.star==1
    % 读取整个文件
data = readmatrix('D:\pythonProject\spectrum_sun.txt');
% 提取第一列
firstColumn = data(:, 1);
SecondColumn = data(:, 2);
params.a1=firstColumn; %类太阳恒星光谱的位置，流量
params.a2=SecondColumn;%类太阳恒星光谱的位置，波长
end

if params.star==2
params.NB =262;%观测M矮星-地球系统的基线长度
data = readmatrix('D:\pythonProject\spectrum_proxima.txt');
% 提取第一列
firstColumn = data(:, 1);
SecondColumn = data(:, 2);
params.a1=firstColumn; %类太阳恒星光谱的位置，流量
params.a2=SecondColumn;%类太阳恒星光谱的位置，波长
params.D_star_planet=params.D_star_planet*0.0403;
params.Rstar=params.Rstar*0.15;
end


if params.planet==1
   if params.wave==1
    params.M=csvread('D:\pythonProject\Earth_288K_modtran_1002.csv',0,0);%类地行星光谱的位置。
   end
   if params.wave==2
       params.M=readmatrix('D:\pythonProject\earth_spec_0.1_7um');
   end
end

if params.planet==2
load('D:\pythonProject\Jupiter_wave_flux.mat');%类地行星光谱的位置。
params.M=matrix;
end
%合光矩阵
if params.NK==3
params.rk =200*sqrt(4/3);  % 望远镜口径，单位 cm
params.U=1/3*transpose([1,1,1;1,cos(2/3*pi)+1i*sin(2/3*pi),cos(4/3*pi)+1i*sin(4/3*pi);1,cos(4/3*pi)+1i*sin(4/3*pi),cos(2/3*pi)+1i*sin(2/3*pi)]);
end

if params.NK==4
params.rk =200;  % 望远镜口径，单位 cm
params.U=1/4*transpose([0,0,sqrt(2),sqrt(2);sqrt(2),sqrt(2),0,0; 1 -1 1i -1i;1i -1i 1 -1]);
end

if params.NK==5
params.rk =200*sqrt(4/5);  % 望远镜口径，单位 cm
params.U=1/5*transpose([1,1,1,1,1;
    1,cos(2/5*pi*1i)+1i*sin(2/5*pi*1i), cos(4/5*pi*1i)+1i*sin(4/5*pi*1i), cos(6/5*pi*1i)+1i*sin(6/5*pi*1i), cos(8/5*pi*1i)+1i*sin(8/5*pi*1i);
    1,cos(4/5*pi*1i)+1i*sin(4/5*pi*1i), cos(8/5*pi*1i)+1i*sin(8/5*pi*1i), cos(2/5*pi*1i)+1i*sin(2/5*pi*1i), cos(6/5*pi*1i)+1i*sin(6/5*pi*1i);
    1,cos(6/5*pi*1i)+1i*sin(6/5*pi*1i), cos(2/5*pi*1i)+1i*sin(2/5*pi*1i), cos(8/5*pi*1i)+1i*sin(8/5*pi*1i), cos(4/5*pi*1i)+1i*sin(4/5*pi*1i);
    1,cos(8/5*pi*1i)+1i*sin(8/5*pi*1i), cos(6/5*pi*1i)+1i*sin(6/5*pi*1i), cos(4/5*pi*1i)+1i*sin(4/5*pi*1i), cos(2/5*pi*1i)+1i*sin(2/5*pi*1i);]);
end
if params.NK==2
params.rk =200*sqrt(4/2);  % 望远镜口径，单位 cm
end

save('D:\Program Files\Polyspace\R2020b\bin\params.mat', 'params');
