function [muxh, tauxh, reset]=algoCWCUEP2count(y, A, sigv, wx, mux, sigx, ITERMAX)
    [M, N]=size(A);

    muxh=zeros(N, 1);
    tauxh=zeros(N, 1);

    mur=zeros(N, 1);
    taur=zeros(N, 1);

    % lmux=zeros(N, 1);
    % lsigx=zeros(N, 1);
    % for n=1:N
    %     lmux(n)=wx{n}'*mux{n};
    %     lsigx(n)=wx{n}'*(sigx{n}+mux{n}.*conj(mux{n}))-abs(lmux(n))^2;
    % end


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

            muptemp=mup;
            tauptemp=taup;

            [muptemp(n), tauptemp(n)]=GaussianDivTrue(muxh(n), tauxh(n), mur(n), taur(n));

            is_valid=testValid(y, A, sigv, wx, mux, sigx, muptemp, tauptemp);

            if is_valid==1
                mup(n)=muptemp(n);
                taup(n)=tauptemp(n);
            else
                mup(n)=0;
                taup(n)=10^8;
                if iter>ITERMAX-5
                    reset=1;
                end
            end
        


        end

    end
end