function Pc=capillary_pressure(sWr,sOr,ndx,ndy,sw)
Pc=zeros(ndx,ndy,2);
for i=1:ndx
    for j=1:ndy
        if 0.2<= sw(i,j)&& sw(i,j)<0.3
            Pc(i,j,2)=-250;
            Pc(i,j,1)=-250*(sw(i,j)-0.2)+70;
        elseif 0.3<= sw(i,j)&& sw(i,j)<0.35
                       Pc(i,j,2)=-300;
            Pc(i,j,1)=-300*(sw(i,j)-0.3)+45; 
        elseif 0.35<= sw(i,j) && sw(i,j)<0.4
                        Pc(i,j,2)=-280;
            Pc(i,j,1)=-280*(sw(i,j)-0.35)+30;
        elseif 0.4<= sw(i,j)&& sw(i,j)<0.45
                        Pc(i,j,2)=-80;
            Pc(i,j,1)=-80*(sw(i,j)-0.4)+16;
        elseif 0.45<= sw(i,j)&& sw(i,j)<0.5
                        Pc(i,j,2)=-100;
            Pc(i,j,1)=-100*(sw(i,j)-0.45)+12;
        elseif 0.5<= sw(i,j)&& sw(i,j)<0.6
                        Pc(i,j,2)=-30;
            Pc(i,j,1)=-30*(sw(i,j)-0.5)+7;
        elseif 0.6<= sw(i,j)&& sw(i,j)<0.8
                        Pc(i,j,2)=-10;
            Pc(i,j,1)=-10*(sw(i,j)-0.6)+4;
        elseif 0.8<= sw(i,j)&& sw(i,j)<0.85
                        Pc(i,j,2)=-4;
            Pc(i,j,1)=-4*(sw(i,j)-0.8)+2;
        elseif sw(i,j)<0.2
                        Pc(i,j,2)=-250;
            Pc(i,j,1)=70;
        elseif sw(i,j)>=0.85
                              Pc(i,j,2)=0;
            Pc(i,j,1)=0;      
        end
    end
end