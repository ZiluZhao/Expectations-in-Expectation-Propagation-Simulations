function xh=mbxh(y, pw, pmu, psigx, tauv)
    result=0;
    L=length(pw);
    for idx=1:L
        factor1=pw(idx);
        factor2=Gaussian(y, pmu(idx), tauv+psigx(idx));
        factor3=(psigx(idx).*y+tauv.*pmu(idx));
        denom=psigx(idx)+tauv;
        result=result+factor1.*factor2.*factor3./denom;
    end
    xh=result;

end