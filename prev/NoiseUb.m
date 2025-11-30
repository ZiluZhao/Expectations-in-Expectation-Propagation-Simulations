function [xh, tauxh, mup, taup]=NoiseUb(mur, taur, pw, pmu, psigx)
[muxhn, tauxhn]=GaussianGMM(mur, taur, pw, pmu, psigx);
tauxh=tauxhn;
xh=muxhn;

fun = @(y, pw, pmu, psigx, tauv) 1./marp(y, pw, pmu, psigx, tauv).*(mbxh(y, pw, pmu, psigx, tauv)).^2;


CN=length(pw);
intl=zeros(CN, 1);
intr=zeros(CN, 1);

for cn=1:CN
    intl(cn)=pmu(cn)-6*sqrt(taur+psigx(cn));
    intr(cn)=pmu(cn)+6*sqrt(taur+psigx(cn));
end


inttotl=intl(1);
inttotr=intr(1);

for cn=2:CN
    [inttotl, inttotr]=intsec(inttotl, inttotr, intl(cn), intr(cn));
end

intN=length(inttotl);

sigB2=0;
for intn=1:intN
    inteaux = integral(@(y) fun(y, pw, pmu, psigx, taur), inttotl(intn), inttotr(intn));
    sigB2=sigB2+inteaux;
end


sigB1=0;
for idx=1:length(pw)
    sigB1=sigB1+pw(idx)*(psigx(idx)+abs(pmu(idx))^2);
end
sigB=sigB1-sigB2;

mnu=mur+taur/(taur-sigB)*(muxhn-mur);
taunu=tauxhn+( (sigB)/(taur-sigB) )^2*(muxhn-mur)^2;


taupn=taunu;
mupn=mnu;


taup=1*taupn;

mup=1*mupn;

end