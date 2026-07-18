function g=gravity(gamao,gamaw,ToE,ToW,TwE,TwW,Z,BCE,BCW,ndx)
for i=1:ndx
        if BCE(i)==100
            goe(i)=ToE(i)*gamao*(Z(i+1)-Z(i));
            gwe(i)=TwE(i)*gamaw*(Z(i+1)-Z(i));
        else
            goe(i)=0;
            gwe(i)=0;
        end
        if BCW(i)==100
            gow(i)=ToW(i)*gamao*(Z(i-1)-Z(i));
            gww(i)=TwW(i)*gamaw*(Z(i-1)-Z(i));
        else
            gow(i)=0;
            gww(i)=0;
        end
        g(i,1)=goe(i)+gow(i);
        g(i,2)=gwe(i)+gww(i);
end
end