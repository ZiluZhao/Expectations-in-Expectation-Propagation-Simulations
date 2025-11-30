function is_valid=testValid(y, A, sigv, wx, mux, sigx, muptemp, tauptemp)
    [M, N]=size(A);
    taur=zeros(N, 1);
    is_valid=1;
    Cxh=(A'*sigv^(-1)*A+diag(tauptemp.^(-1)))^(-1);
    e=eig(Cxh);
    if min(e)<0
        is_valid=0;
        return;
    end
    for n=1:N
        Ab=[A(:, 1:n-1), A(:, n+1: N)];
        muxb=[muptemp(1:n-1); muptemp(n+1:N)];
        sigxb=[tauptemp(1:n-1); tauptemp(n+1:N)];
        Cxb=diag(sigxb);
        Cv=sigv*eye(M);

        an=A(:, n);
        taur(n)=(an'*(Ab*Cxb*Ab'+Cv)^(-1)*an)^(-1);
        if 1/taur(n)+1/max(sigx{n})<0
            is_valid=0;
            return;
        end
    end
end