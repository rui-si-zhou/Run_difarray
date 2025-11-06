function [phis1,phis2,phis3,phis4,phis5]=phiss5(alphas,betas,x11,y11,x22,y22,x33,y33,x44,y44,x55,y55,klam)
phis1=(2.*pi.*(alphas.*(x11)+betas.*(y11))*klam);
phis2=(2.*pi.*(alphas.*(x22)+betas.*(y22))*klam);
phis3=(2.*pi.*(alphas.*(x33)+betas.*(y33))*klam);
phis4=(2.*pi.*(alphas.*(x44)+betas.*(y44))*klam);
phis5=(2.*pi.*(alphas.*(x55)+betas.*(y55))*klam);
end


