function logy=logMVGaussian(x, mu, C)
    e=eig(C);
    N=length(x);
    logy1=-N/2*log(2*pi)-1/2*sum(log(e));
    logy2=-1/2*(x-mu)'*C^(-1)*(x-mu);
    logy=logy1+logy2;
end