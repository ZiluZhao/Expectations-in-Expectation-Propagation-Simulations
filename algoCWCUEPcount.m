function [muxh, tauxh, reset]=algoCWCUEPcount(y, A, sigv, wx, mux, sigx, ITERMAX)
    [M, N]=size(A);

    muxh=zeros(N, 1);
    tauxh=zeros(N, 1);

    mur=zeros(N, 1);
    taur=zeros(N, 1);


    %% initialization
    mup=zeros(N, 1);
    taup=ones(N, 1);

    reset=0;
    for iter=1:ITERMAX
        for n=1:N
            Ab=[A(:, 1:n-1), A(:, n+1: N)];
            muxb=[mup(1:n-1); mup(n+1:N)];
            sigxb=[taup(1:n-1); taup(n+1:N)];
            Cxb=diag(sigxb);
            Cv=sigv*eye(M);
    
            an=A(:, n);
            taur(n)=(an'*(Ab*Cxb*Ab'+Cv)^(-1)*an)^(-1);
            mur(n)=taur(n)*(an'*(Ab*Cxb*Ab'+Cv)^(-1)*(y-Ab*muxb));
    
            [muxh(n), tauxh(n)]=GaussianGMM(mur(n), taur(n), wx{n}, mux{n}, sigx{n});
        end
        for n=1:N
            [mup(n), taup(n), resetD]=GaussianDivKLDcount(muxh(n), tauxh(n), mur(n), taur(n));
            if iter>ITERMAX-5
                if resetD==1
                    reset=1;
                end
            end
        end

    end
end