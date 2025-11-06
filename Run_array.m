clear all
cd('D:\Program Files\Polyspace\R2020b\bin')
cd('fuction'); % 进入当前目录下的 "subfolder"
run('params_defined');
cd('..'); % 返回上一级目录

N_tele=params.NK;

if N_tele==4
    cd('fuction'); % 进入当前目录下的 "subfolder"
    run('starIdate_Main.m');%运行子程序，目录位置‘Myfolder/fuction/starIdate_Main.m'
    cd('..'); % 返回上一级目录
    cd('Main_program');%进入当前目录下的 "subfolder"
    run('Main_program.m');%运行子程序，目录位置‘Myfolder/Main_program/Main_program.m'
elseif N_tele==3%正三角形
    cd('fuction'); % 进入当前目录下的 "subfolder"
    run('saveIstar_k3.m');%运行子程序，目录位置‘Myfolder/fuction/saveIstar_k3.m'
    cd('..'); % 返回上一级目录
    cd('Main_program');%进入当前目录下的 "subfolder"
    run('Main_program_kernel_3');%运行子程序，目录位置‘Myfolder/Main_program/Main_program_kernel_3'   
%     run('D:\Program Files\Polyspace\R2020b\bin\fuction\saveIstar_k3.m');%Pre_program\saveIstar_k3的存储目录
%     run('D:\Program Files\Polyspace\R2020b\bin\Main_program\Main_program_kernel_3')%Main_program\Main__program_k3的存储目录
elseif N_tele==5
    cd('fuction'); % 进入当前目录下的 "subfolder"
    run('saveIdate_k5.m');%运行子程序，目录位置‘Myfolder/fuction/saveIdate_k5.m'
    cd('..'); % 返回上一级目录
    cd('Main_program');%进入当前目录下的 "subfolder"
    run('Main_program_kernel_5');%运行子程序，目录位置‘Myfolder/Main_program/Main_program_kernel_5'   
%     run('D:\Program Files\Polyspace\R2020b\bin\fuction\saveIdate_k5.m');%Pre_program\saveIstar_k5的存储目录
%     run('D:\Program Files\Polyspace\R2020b\bin\Main_program\Main_program_kernel_5')%Main_program\Main__program_k5的存储目录
elseif N_tele==2
    cd('Main_program');%进入当前目录下的 "subfolder"
    run('Main_program_k2');%运行子程序，目录位置‘Myfolder/Main_program/Main_program_k2'
%         run('D:\Program Files\Polyspace\R2020b\bin\Main_program\Main_program_k2')
end