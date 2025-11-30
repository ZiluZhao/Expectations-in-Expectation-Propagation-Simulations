function [mup, taup]=GaussianDivTrue(muxh, tauxh, mur, taur)
    taup=(1/tauxh-1/taur)^(-1);
    mup=taup*(muxh/tauxh-mur/taur);
end