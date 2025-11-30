function y=Gaussian(x, mu, tau)
    logz=-1/2*log(2*pi*tau);
    logy=logz-(x-mu).^2/(2*tau);
    y=exp(logy);


    %y=1/(sqrt(2*pi*tau))*exp(-(x-mu).^2/(2*tau));
end