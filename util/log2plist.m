function plist=log2plist(loglist)
    maxlog=max(loglist);
    reg_loglist=loglist-maxlog;
    un_plist=exp(reg_loglist);
    NORMALIZATION=sum(un_plist);
    plist=un_plist/NORMALIZATION;
end