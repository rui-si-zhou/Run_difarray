function Ispot=EspotperEsun(Tsun,Tspot,minwavelength,maxwavelength)
    function  emission = planck_formula(wavelength,temperature)
        c1=3.7414*10^8;
        c2=1.43879*10^4;
        emission = (c1./(wavelength().^5)).*(1./(exp(c2./wavelength./temperature)-1));
    end
% wavelength = 7:0.01:12;%um
% out_500 = planck_formula(wavelength,5780);
% out_800 = planck_formula(wavelength,3000);
Esun=integral(@(wavelength) planck_formula(wavelength,Tsun),minwavelength,maxwavelength);
Esunspot=integral(@(wavelength) planck_formula(wavelength,Tspot),minwavelength,maxwavelength);
Ispot=Esunspot/Esun;
% plot(wavelength,out_500);
% hold on;
% plot(wavelength,out_800);
% title('Blackbody spectral radiant emission curve:');
end
