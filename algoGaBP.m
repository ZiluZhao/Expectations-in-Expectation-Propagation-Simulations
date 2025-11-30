function [muxh, tauxh]=algoGaBP(y, A, sigv, wxp, muxp, sigxp, ITERMAX)
    [M, N]=size(A);
    %% Initialization
    mux=zeros(M, N);
    taux=100*ones(M, N);

    muptot=zeros(M, 1);
    tauptot=zeros(M, 1);

    mup=zeros(N, M);
    taup=zeros(N, M);

    gammartot=zeros(N, 1);
    nurtot=zeros(N, 1);

    gammar=zeros(M, N);
    nur=zeros(M, N);

    taur=zeros(M, N);
    mur=zeros(M, N);

    taurtot=zeros(N, 1);
    murtot=zeros(N, 1);

    muxh=zeros(N, 1);
    tauxh=zeros(N, 1);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for iter=1:ITERMAX
        %% \Delta^{y\to x}_{m, n} till message r
        for m=1:M
            for n=1:N
                muptot(m)=muptot(m)+A(m, n)*mux(m, n);
                tauptot(m)=tauptot(m)+abs(A(m, n))^2*taux(m, n);
            end
        end

        for m=1:M
            for n=1:N
                mup(n, m)=muptot(m)-A(m, n)*mux(m, n);
                taup(n, m)=tauptot(m)-abs(A(m, n))^2*taux(m, n);
            end
        end



        for n=1:N
            for m=1:M
                gammartot(n)=gammartot(n)+(abs(A(m, n))^2)/(sigv+taup(n, m));
                nurtot(n)=nurtot(n)+( conj(A(m, n))*(y(m)-mup(n, m)) )/( sigv+taup(n, m) );
            end
        end

        for n=1:N
            for m=1:M
                gammar(m, n)=gammartot(n)-(abs(A(m, n))^2)/(sigv+taup(n, m));
                nur(m, n)=nurtot(n)-( conj(A(m, n))*(y(m)-mup(n, m)) )/( sigv+taup(n, m) );
            end
        end

        for n=1:N
            for m=1:M
                taur(m, n)=gammar(m, n)^(-1);
                mur(m, n)=taur(m, n)*nur(m, n);
            end
        end

        %% Estimate the message \Delta^{y\leftarrow x}_{m, n} from prior to likelihood mux, taux, 
        for n=1:N
            for m=1:M
                [mux(m, n), taux(m, n)]=GaussianGMM(mur(m, n), taur(m, n), wxp{n}, muxp{n}, sigxp{n});
            end
        end

    end

    for n=1:N
        taurtot(n)=gammartot(n)^(-1);
        murtot(n)=taurtot(n)*nurtot(n);
    end



    for n=1:N
        [muxh(n), tauxh(n)]=GaussianGMM(murtot(n), taurtot(n), wxp{n}, muxp{n}, sigxp{n});
    end
    



end
