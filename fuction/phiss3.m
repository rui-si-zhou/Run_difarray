function [phis1,phis2,phis3]=phiss3(alphas,betas,x11,y11,x22,y22,x33,y33,klam)
phis1=(2.*pi.*(alphas.*(x11)+betas.*(y11))*klam);
phis2=(2.*pi.*(alphas.*(x22)+betas.*(y22))*klam);
phis3=(2.*pi.*(alphas.*(x33)+betas.*(y33))*klam);
end


