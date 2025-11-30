function [logpres, mures, taures]=prodGMM(logp1, mu1, tau1, logp2, mu2, tau2)
    M=length(logp1);
    N=length(logp2);

    L=M*N;

    logpres=zeros(L, 1);
    mures=zeros(L, 1);
    taures=zeros(L, 1);

    index=1;

    for m=1:M
        for n=1:N
            logpres(index)=logp1(m)+logp2(n)+logGaussian(0, mu1(m)-mu2(n), tau1(m)+tau2(n));
            taures(index)=(tau1(m)^(-1)+tau2(n)^(-1))^(-1);
            mures(index)=taures(index)*( mu1(m)/tau1(m) + mu2(n)/tau2(n) );
            index=index+1;
        end
    end
end