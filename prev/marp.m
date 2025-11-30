function result= marp(y, pw, pmu, psigx, tauv)
    L=length(pw);
    result=0;
    for idx=1:L
        result=result+pw(idx)*Gaussian(y, pmu(idx), tauv+psigx(idx));
    end
end