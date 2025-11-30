function [logZ, mu3, C3]=MVGRL(mu1, C1, A, mu2, C2)
    logZ=logMVGaussian(mu2, A*mu1, A*C1*A'+C2);
    C3=(C1^(-1)+A'*C2^(-1)*A)^(-1);
    mu3=C3*(C1^(-1)*mu1+A'*C2^(-1)*mu2);
end