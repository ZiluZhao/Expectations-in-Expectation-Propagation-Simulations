function [muxh, tauxh]=algoCWCUBP(y, A, sigv, wx, mux, sigx)
    [M, N]=size(A);

    muxh=zeros(N, 1);
    tauxh=zeros(N, 1);


    lmux=zeros(N, 1);
    lsigx=zeros(N, 1);
    for n=1:N
        lmux(n)=wx{n}'*mux{n};
        lsigx(n)=wx{n}'*(sigx{n}+mux{n}.*conj(mux{n}))-abs(lmux(n))^2;
    end


    for n=1:N
        Ab=[A(:, 1:n-1), A(:, n+1: N)];
        muxb=[lmux(1:n-1); lmux(n+1:N)];
        sigxb=[lsigx(1:n-1); lsigx(n+1:N)];
        Cxb=diag(sigxb);
        Cv=sigv*eye(M);

        an=A(:, n);
        taur=(an'*(Ab*Cxb*Ab'+Cv)^(-1)*an)^(-1);
        mur=taur*(an'*(Ab*Cxb*Ab'+Cv)^(-1)*(y-Ab*muxb));

        [muxh(n), tauxh(n)]=GaussianGMM(mur, taur, wx{n}, mux{n}, sigx{n});



    end
end