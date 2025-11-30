function [muh, tauh]=GaussianGMM(mur, taur, wlist, mulist, siglist)
    GMM_N=length(wlist);

    logphlist=zeros(GMM_N, 1);
    muhlist=zeros(GMM_N, 1);
    tauhlist=zeros(GMM_N, 1);
    for cn=1:GMM_N
        logphlist(cn)=log(wlist(cn))+logGaussian(0, mur-mulist(cn), taur+siglist(cn));
    end
    phlist=log2plist(logphlist);

    for cn=1:GMM_N
        tauhlist(cn)=(siglist(cn)*taur)/(siglist(cn)+taur);
        muhlist(cn)=(siglist(cn)*mur + taur*mulist(cn))/(siglist(cn)+taur);
    end

    muh=0;
    rh=0;
    for cn=1:GMM_N
        muh=muh+phlist(cn)*muhlist(cn);
        rh=rh+phlist(cn)*( tauhlist(cn)+abs(muhlist(cn))^2 );
    end
    tauh=rh- abs(muh)^2;
end