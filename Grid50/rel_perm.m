function kr=rel_perm(sWr,sOr,ndx,ndy,sw)
kr=zeros(ndx,ndy,2);
for i=1:ndx
    for j=1:ndy
        if 0.2<= sw(i,j)&& sw(i,j)<0.3
            kr(i,j,2)=0.003*(sw(i,j)-0.2)+0;
            kr(i,j,1)=-1.87*(sw(i,j)-0.2)+1;
        elseif 0.3<= sw(i,j)&& sw(i,j)<0.35
            kr(i,j,2)=0.042*(sw(i,j)-0.3)+0.0003;
            kr(i,j,1)=-3.24*(sw(i,j)-0.3)+0.813; 
        elseif 0.35<= sw(i,j) && sw(i,j)<0.4
            kr(i,j,2)=0.112*(sw(i,j)-0.35)+0.0024;
            kr(i,j,1)=-2.78*(sw(i,j)-0.35)+0.651;
        elseif 0.4<= sw(i,j)&& sw(i,j)<0.45
            kr(i,j,2)=0.22*(sw(i,j)-0.4)+0.008;
            kr(i,j,1)=-2.36*(sw(i,j)-0.4)+0.512;
        elseif 0.45<= sw(i,j)&& sw(i,j)<0.5
            kr(i,j,2)=0.36*(sw(i,j)-0.45)+0.019;
            kr(i,j,1)=-1.96*(sw(i,j)-0.45)+0.394;
        elseif 0.5<= sw(i,j)&& sw(i,j)<0.6
            kr(i,j,2)=0.647*(sw(i,j)-0.5)+0.037;
            kr(i,j,1)=-1.44*(sw(i,j)-0.5)+0.296;
        elseif 0.6<= sw(i,j)&& sw(i,j)<0.8
            kr(i,j,2)=0.7995*(sw(i,j)-0.6)+0.1017;
            kr(i,j,1)=-0.728*(sw(i,j)-0.6)+0.152;
        elseif 0.8<= sw(i,j)&& sw(i,j)<0.85
            kr(i,j,2)=1.168*(sw(i,j)-0.8)+0.2616;
            kr(i,j,1)=-.128*(sw(i,j)-0.8)+0.0064;
        elseif sw(i,j)<0.2
            kr(i,j,2)=0;
            kr(i,j,1)=1;
        elseif sw(i,j)>=0.85
            kr(i,j,2)=0.32;
            kr(i,j,1)=0;      
        end
    end
end