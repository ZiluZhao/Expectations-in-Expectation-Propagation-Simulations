function cumMSE=getCumMSE(cumMSEori, muxh, x)
    diff=muxh-x;
    cumMSE=cumMSEori+diff'*diff;
end