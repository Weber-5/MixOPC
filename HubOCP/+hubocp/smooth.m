function y=smooth(op,x,a,b,epsilon)
%SMOOTH Smooth scalar/elementwise continuations, including Fischer-Burmeister.
% Supply positive epsilon. For 'fb' impose y=0 and x>=0, a>=0. At a solution
% x.*a=epsilon^2. Always re-evaluate with the original hard model afterwards.
validateattributes(epsilon,{'double'},{'scalar','positive','finite'});
mag=@(v)sqrt(v.^2+epsilon^2);
switch string(op)
    case "abs", y=mag(x);
    case "max", y=(x+a+mag(x-a))/2;
    case "min", y=(x+a-mag(x-a))/2;
    case "clip",y=(a+b+mag(x-a)-mag(x-b))/2;
    case "fb",y=sqrt(x.^2+a.^2+2*epsilon^2)-x-a;
    otherwise,error('hubocp:Smooth','Unknown operation %s.',op);
end
end
