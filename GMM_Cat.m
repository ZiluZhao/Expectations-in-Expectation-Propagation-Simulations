
%w is 1D array, mu and tau are 2D arrays, each column contains parameters of
%a vector GMM component
function [logw, mu, tau]=GMM_Cat(logw1, mu1, tau1, logw2, mu2, tau2)
    [N1, M1]=size(mu1);
    [N2, M2]=size(mu2);


    M=M1*M2;
    N=N1+N2;
    logw=zeros(M, 1);
    mu=zeros(N, M);
    tau=zeros(N, M);

    m=1;
    for m1=1:M1
        for m2=1:M2
            logw(m)=logw1(m1)+logw2(m2);
            mu(:, m)=[mu1(:, m1); mu2(:, m2)];
            tau(:, m)=[tau1(:, m1); tau2(:, m2)];
            m=m+1;
        end
    end
end