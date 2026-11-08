function [e,a,inclination,RAAN,AOP,T_anomaly,Tp]=orbitelem(r,v)
% Classical orbital elements from the state vector (r [m], v [m/s]).
% Circular or equatorial orbits (modified 2026-10): the undefined
% angle is set to 0 and the position is measured from the node (argument of
% latitude) or from the x axis (true longitude) instead.
mu=398600*10^9;
i=[1 0 0];
j=[0 1 0];
k=[0 0 1];
h=cross(r,v);
e=(1/mu)*(((dot(v,v)-(mu/sqrt(dot(r,r))))*r)-dot(r,v)*v);
n=cross(k,h);
rmag=norm(r); emag=norm(e); nmag=norm(n);
circular = emag < 1e-9;
equatorial = nmag < 1e-9*norm(h);
inclination=acosd(dot(k,h)/sqrt(dot(h,h)));
if equatorial
    RAAN=0;                                         % no ascending node
else
    RAAN=acosd(dot(i,n)/nmag);
    if n(1,2)<0   % node in the 3rd/4th quadrant (n_J < 0) (modified 2026-10)
        RAAN=360-RAAN;
    end
end
if circular
    AOP=0;                                          % no perigee
elseif equatorial
    AOP=atan2d(e(2),e(1));                          % longitude of perigee
    if h(3)<0, AOP=-AOP; end                        % retrograde: measured the other way
    AOP=mod(AOP,360);
else
    AOP=acosd(max(-1,min(1,dot(e,n)/(nmag*emag))));
    if e(1,3)<0
        AOP=360-AOP;
    end
end
if ~circular                                        % true anomaly
    T_anomaly=acosd(max(-1,min(1,dot(e,r)/(rmag*emag))));
    if dot(r,v)<0
        T_anomaly=360-T_anomaly;
    end
elseif ~equatorial                                  % argument of latitude
    T_anomaly=acosd(max(-1,min(1,dot(n,r)/(nmag*rmag))));
    if r(3)<0, T_anomaly=360-T_anomaly; end
else                                                % true longitude
    T_anomaly=atan2d(r(2),r(1));
    if h(3)<0, T_anomaly=-T_anomaly; end
    T_anomaly=mod(T_anomaly,360);
end
evector=e;
e=sqrt(dot(e,e));
hvector=h;
h=sqrt(dot(h,h));
nvector=n;
n=sqrt(dot(n,n));
a=(h^2)/(mu*(1-e^2));
Tp=2*pi*sqrt((a^3)/mu);
end