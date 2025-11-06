function[Bp1,Bp2,Bp3,Bp4]=load_date()
S1=load("D:\Program Files\Polyspace\R2020b\bin\Is1.mat");
S2=load("D:\Program Files\Polyspace\R2020b\bin\Is2.mat");
S3=load("D:\Program Files\Polyspace\R2020b\bin\Is3.mat");
S4=load("D:\Program Files\Polyspace\R2020b\bin\Is4.mat");
B1=struct2cell(S1);
B2=struct2cell(S2);
B3=struct2cell(S3);
B4=struct2cell(S4);
Bp1=B1{1,1};
Bp2=B2{1,1};
Bp3=B3{1,1};
Bp4=B4{1,1};
end