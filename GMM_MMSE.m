function [muxh, tauxh]=GMM_MMSE(y, A, sigv, wxlist, muxlist, sigxlist)
    [M, N]=size(A);
    logWxlist=log(wxlist{1});
    Muxlist=muxlist{1}.';
    Sigxlist=sigxlist{1}.';


    


    for n=2:N
        [logWxlist, Muxlist, Sigxlist]=GMM_Cat(logWxlist, Muxlist, Sigxlist, log(wxlist{n}), muxlist{n}.', sigxlist{n}.');
    end

    GMM_N=length(logWxlist);
    logwxhlist=zeros(GMM_N, 1);
    muxhlist=zeros(N, GMM_N);
    rxhlist=zeros(N, GMM_N);

    for cn=1:GMM_N
        [logAuxW, auxmu, auxC]=MVGRL(Muxlist(:, cn), diag(Sigxlist(:, cn)), A, y, sigv*eye(M));
        logwxhlist(cn)=logAuxW+logWxlist(cn);
        muxhlist(:, cn)=auxmu;
        rxhlist(:, cn)=diag(auxC)+auxmu.*conj(auxmu);
    end
    wxhlist=log2plist(logwxhlist);

    muxh=muxhlist*wxhlist;
    tauxh=rxhlist*wxhlist-muxh.*conj(muxh);
end