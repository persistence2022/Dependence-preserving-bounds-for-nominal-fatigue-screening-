function [X,Y,Z,Nnode]=lt_legacy_coordinates(Db,Dt,Edge,Hwt,Htrs,Htotal,Nseg,Xblade,Xgen,type)
switch type
    case 1
        Nnode=(Nseg+1)*Edge+(Edge+Edge)*Nseg+5;
        Htruss=Hwt-Htrs;
        Bb=Db*sin(pi/Edge);
        Dtrsb=Dt;
        Bt=Dtrsb*sin(pi/Edge);
        Alfa=acot((Bb-Bt)/(2*(Hwt-Htrs)));
        B(1)=Bb;
        B(2*Nseg+1)=Bt;
        if Db==Dt
            Theta=atan(Htruss/(Nseg*2)/B(1));
        else
            Para=(B(2*Nseg+1)/B(1))^(1/(Nseg));
            Theta=atan(((1-Para)*tan(Alfa))/(1+Para));
        end
        for i=1:2:2*Nseg-1
            B(i+1) = B(i)*((tan(Alfa)-tan(Theta))/(tan(Alfa)));
            B(i+2) = B(i)*((tan(Alfa)-tan(Theta))/(tan(Alfa)+tan(Theta)));
        end
        for i=1:2*Nseg+1
            D(i)=B(i)/sin(pi/Edge);
        end
        h = ones(2 * Nseg, 1);
        for i=1:2*Nseg
            if Bb-Bt~=0
                h(i) = (B(i)-B(i+1))/2*tan(Alfa);
            end
            if Bb-Bt<10^-5
                h(i) = B(1)*tan(Theta);
            end
        end
        H=ones(2*Nseg+1,1);
        H(1)=0;
        for i=2:2*Nseg+1
            H(i)=sum(h(1:(i-1)));
        end
        X=ones(Nnode,1);
        Y=ones(Nnode,1);
        Z=ones(Nnode,1);
        for m = 1:Nseg
            for k = 1:2
                j =k+(m-1)*2;
                for i = 1:Edge
                    X((m-1)*3*Edge+i+(k-1)*Edge)=D(j)/2*cos((i-1)*2*pi/Edge);
                    Y((m-1)*3*Edge+i+(k-1)*Edge)=D(j)/2*sin((i-1)*2*pi/Edge);
                    Z((m-1)*3*Edge+i+(k-1)*Edge)=H(j);
                end
            end
            for i=1:Edge-1
                X((m-1)*3*Edge+i+2*Edge) = X((m-1)*3*Edge+i+Edge)/2+ X((m-1)*3*Edge+1+i+Edge)/2;
                Y((m-1)*3*Edge+i+2*Edge) = Y((m-1)*3*Edge+i+Edge)/2+ Y((m-1)*3*Edge+1+i+Edge)/2;
                Z((m-1)*3*Edge+i+2*Edge) = Z((m-1)*3*Edge+i+Edge)/2+ Z((m-1)*3*Edge+1+i+Edge)/2;
            end
            X((m-1)*3*Edge+3*Edge) = X((m-1)*3*Edge+2*Edge)/2+ X((m-1)*3*Edge+Edge+1)/2;
            Y((m-1)*3*Edge+3*Edge) = Y((m-1)*3*Edge+2*Edge)/2+ Y((m-1)*3*Edge+Edge+1)/2;
            Z((m-1)*3*Edge+3*Edge) = Z((m-1)*3*Edge+2*Edge)/2+ Z((m-1)*3*Edge+Edge+1)/2;
        end
        for i =1: Edge
            j = Nseg*3*Edge+i;
            X(j)=D(end)/2*cos((i-1)*2*pi/Edge);
            Y(j)=D(end)/2*sin((i-1)*2*pi/Edge);
            Z(j)=H(end);
        end
        u=Nnode-5+1;
        X(u)=0; Y(u)=0; Z(u)=Htruss;
        X(u+1)=0; Y(u+1)=0; Z(u+1)=Hwt;
        X(u+2)=0; Y(u+2)=0; Z(u+2)=Htotal;
        X(u+3)=Xgen; Y(u+3)=0; Z(u+3)=Htotal;
        X(u+4)=Xblade; Y(u+4)=0; Z(u+4)=Htotal;
    case 2
        Nnode=(Nseg+1)*Edge+(Edge+Edge)*Nseg+5;
        Htruss=Hwt-Htrs;
        Bb=Db*sin(pi/Edge);
        Dtrsb=Dt;
        Bt=Dtrsb*sin(pi/Edge);
        Alfa=acot((Bb-Bt)/(2*(Hwt-Htrs)));
        B(1)=Bb;
        B(2*Nseg+1)=Bt;
        if Db==Dt
            Theta=atan(Htruss/(Nseg*2)/B(1));
        else
            Para=(B(2*Nseg+1)/B(1))^(1/(Nseg));
            Theta=atan(((1-Para)*tan(Alfa))/(1+Para));
        end
        for i=1:2:2*Nseg-1
            B(i+1) = B(i)*((tan(Alfa)-tan(Theta))/(tan(Alfa)));
            B(i+2) = B(i)*((tan(Alfa)-tan(Theta))/(tan(Alfa)+tan(Theta)));
        end
        for i=1:2*Nseg+1
            D(i)=B(i)/sin(pi/Edge);
        end
        h = ones(2 * Nseg, 1);
        for i=1:2*Nseg
            if Bb-Bt~=0
                h(i) = (B(i)-B(i+1))/2*tan(Alfa);
            end
            if Bb-Bt<10^-5
                h(i) = B(1)*tan(Theta);
            end
        end
        H=ones(2*Nseg+1,1);
        H(1)=0;
        for i=2:2*Nseg+1
            H(i)=sum(h(1:(i-1)));
        end
        X=ones(Nnode,1);
        Y=ones(Nnode,1);
        Z=ones(Nnode,1);
        for m = 1:Nseg
            for k = 1:2
                j =k+(m-1)*2;
                for i = 1:Edge
                    X((m-1)*3*Edge+i+(k-1)*Edge)=D(j)/2*cos((i-1)*2*pi/Edge);
                    Y((m-1)*3*Edge+i+(k-1)*Edge)=D(j)/2*sin((i-1)*2*pi/Edge);
                    Z((m-1)*3*Edge+i+(k-1)*Edge)=H(j);
                end
            end
            for i=1:Edge-1
                X((m-1)*3*Edge+i+2*Edge) = X((m-1)*3*Edge+i+Edge)/2+ X((m-1)*3*Edge+1+i+Edge)/2;
                Y((m-1)*3*Edge+i+2*Edge) = Y((m-1)*3*Edge+i+Edge)/2+ Y((m-1)*3*Edge+1+i+Edge)/2;
                Z((m-1)*3*Edge+i+2*Edge) = Z((m-1)*3*Edge+i+Edge)/2+ Z((m-1)*3*Edge+1+i+Edge)/2;
            end
            X((m-1)*3*Edge+3*Edge) = X((m-1)*3*Edge+2*Edge)/2+ X((m-1)*3*Edge+Edge+1)/2;
            Y((m-1)*3*Edge+3*Edge) = Y((m-1)*3*Edge+2*Edge)/2+ Y((m-1)*3*Edge+Edge+1)/2;
            Z((m-1)*3*Edge+3*Edge) = Z((m-1)*3*Edge+2*Edge)/2+ Z((m-1)*3*Edge+Edge+1)/2;
        end
        for i =1: Edge
            j = Nseg*3*Edge+i;
            X(j)=D(end)/2*cos((i-1)*2*pi/Edge);
            Y(j)=D(end)/2*sin((i-1)*2*pi/Edge);
            Z(j)=H(end);
        end
        u=Nnode-5+1;
        X(u)=0; Y(u)=0; Z(u)=Htruss;
        X(u+1)=0; Y(u+1)=0; Z(u+1)=Hwt;
        X(u+2)=0; Y(u+2)=0; Z(u+2)=Htotal;
        X(u+3)=Xgen; Y(u+3)=0; Z(u+3)=Htotal;
        X(u+4)=Xblade; Y(u+4)=0; Z(u+4)=Htotal;
    case 3
        Nnode=(Nseg+1)*Edge+(Edge+Edge)*Nseg+5;
        Htruss=Hwt-Htrs;
        Bb=Db*sin(pi/Edge);
        Dtrsb=Dt;
        Bt=Dtrsb*sin(pi/Edge);
        Alfa=acot((Bb-Bt)/(2*(Hwt-Htrs)));
        B(1)=Bb;
        B(2*Nseg+1)=Bt;
        if Db==Dt
            Theta=atan(Htruss/(Nseg*2)/B(1));
        else
            Para=(B(2*Nseg+1)/B(1))^(1/(Nseg));
            Theta=atan(((1-Para)*tan(Alfa))/(1+Para));
        end
        for i=1:2:2*Nseg-1
            B(i+1) = B(i)*((tan(Alfa)-tan(Theta))/(tan(Alfa)));
            B(i+2) = B(i)*((tan(Alfa)-tan(Theta))/(tan(Alfa)+tan(Theta)));
        end
        for i=1:2*Nseg+1
            D(i)=B(i)/sin(pi/Edge);
        end
        h = ones(2 * Nseg, 1);
        for i=1:2*Nseg
            if Bb-Bt~=0
                h(i) = (B(i)-B(i+1))/2*tan(Alfa);
            end
            if Bb-Bt<10^-5
                h(i) = B(1)*tan(Theta);
            end
        end
        H=ones(2*Nseg+1,1);
        H(1)=0;
        for i=2:2*Nseg+1
            H(i)=sum(h(1:(i-1)));
        end
        X=ones(Nnode,1);
        Y=ones(Nnode,1);
        Z=ones(Nnode,1);
        for m = 1:Nseg
            for k = 1:2
                j =k+(m-1)*2;
                for i = 1:Edge
                    X((m-1)*3*Edge+i+(k-1)*Edge)=D(j)/2*cos((i-1)*2*pi/Edge);
                    Y((m-1)*3*Edge+i+(k-1)*Edge)=D(j)/2*sin((i-1)*2*pi/Edge);
                    Z((m-1)*3*Edge+i+(k-1)*Edge)=H(j);
                end
            end
            for i=1:Edge-1
                X((m-1)*3*Edge+i+2*Edge) = X((m-1)*3*Edge+i+Edge)/2+ X((m-1)*3*Edge+1+i+Edge)/2;
                Y((m-1)*3*Edge+i+2*Edge) = Y((m-1)*3*Edge+i+Edge)/2+ Y((m-1)*3*Edge+1+i+Edge)/2;
                Z((m-1)*3*Edge+i+2*Edge) = Z((m-1)*3*Edge+i+Edge)/2+ Z((m-1)*3*Edge+1+i+Edge)/2;
            end
            X((m-1)*3*Edge+3*Edge) = X((m-1)*3*Edge+2*Edge)/2+ X((m-1)*3*Edge+Edge+1)/2;
            Y((m-1)*3*Edge+3*Edge) = Y((m-1)*3*Edge+2*Edge)/2+ Y((m-1)*3*Edge+Edge+1)/2;
            Z((m-1)*3*Edge+3*Edge) = Z((m-1)*3*Edge+2*Edge)/2+ Z((m-1)*3*Edge+Edge+1)/2;
        end
        for i =1: Edge
            j = Nseg*3*Edge+i;
            X(j)=D(end)/2*cos((i-1)*2*pi/Edge);
            Y(j)=D(end)/2*sin((i-1)*2*pi/Edge);
            Z(j)=H(end);
        end
        u=Nnode-5+1;
        X(u)=0; Y(u)=0; Z(u)=Htruss;
        X(u+1)=0; Y(u+1)=0; Z(u+1)=Hwt;
        X(u+2)=0; Y(u+2)=0; Z(u+2)=Htotal;
        X(u+3)=Xgen; Y(u+3)=0; Z(u+3)=Htotal;
        X(u+4)=Xblade; Y(u+4)=0; Z(u+4)=Htotal;
    case 4
        Nnode=2*(Nseg+1)*Edge-Edge+5;
        Htruss=Hwt-Htrs;
        Bb=Db*sin(pi/Edge);
        Dtrsb=Dt;
        Bt=Dtrsb*sin(pi/Edge);
        Alfa=acot((Bb-Bt)/(2*(Hwt-Htrs)));
        B=ones(Nseg+1,1); B(1)=Bb;B(Nseg+1)=Bt;
        if Db==Dt
            Theta=atan(Htruss/Nseg/B(1));
        else
            Theta=atan(((1-(B(Nseg+1)/B(1))^(1/Nseg))*tan(Alfa))/(1+(B(Nseg+1)/B(1))^(1/Nseg)));
        end
        for i=2:Nseg
            B(i)=B(1)*((tan(Alfa)-tan(Theta))/(tan(Alfa)+tan(Theta)))^(i-1);
        end
        for i=1:Nseg+1
            D(i)=B(i)/sin(pi/Edge);
        end
        h=ones(Nseg,1);
        for i=1:Nseg
            h(i)=(B(i)+B(i+1))/2*tan(Theta);
        end
        H=ones(Nseg+1,1);H(1)=0;
        for i=2:Nseg+1
            H(i)=sum(h(1:(i-1)));
        end
        X=ones(Nnode,1); Y=ones(Nnode,1); Z=ones(Nnode,1);
        for i=1:(Nseg+1)*Edge
            p=rem(i,Edge);
            if p==0
                SegNo=i/Edge;
            else
                SegNo=(i-p)/Edge+1;
            end
            X(i)=D(SegNo)/2*cos((p-1)*2*pi/Edge);Y(i)=D(SegNo)/2*sin((p-1)*2*pi/Edge);Z(i)=H(SegNo);
        end
        k = Edge;n = Nseg;X_bar = zeros(1,2*(n+1)*k);Y_bar = zeros(1,2*(n+1)*k);Z_bar = zeros(1,2*(n+1)*k);
        for i = 1:(n+1)*k
            X_bar(2*i-1) = X(i);
        end
        for i = 1:(n+1)
            for j = 1:k-1
                X_bar(2*k*(i-1)+2*j) = (X(k*(i-1)+j)+X(k*(i-1)+j+1))*0.5;
            end
        end
        for i = 1:(n+1)
            X_bar(2*k*i) = (X(k*i)+X(k*(i-1)+1))*0.5;
        end
        X_bar(2:2:2*k)=[];
        for i = 1:(n+1)*k
            Y_bar(2*i-1) = Y(i);
        end
        for i = 1:(n+1)
            for j = 1:k-1
                Y_bar(2*k*(i-1)+2*j) = (Y(k*(i-1)+j)+Y(k*(i-1)+j+1))*0.5;
            end
        end
        for i = 1:(n+1)
            Y_bar(2*k*i) = (Y(k*i)+Y(k*(i-1)+1))*0.5;
        end
        Y_bar(2:2:2*k)=[];
        for i = 1:(n+1)*k
            Z_bar(2*i-1) = Z(i);
        end
        for i = 1:(n+1)
            for j = 1:k-1
                Z_bar(2*k*(i-1)+2*j) = (Z(k*(i-1)+j)+Z(k*(i-1)+j+1))*0.5;
            end
        end
        for i = 1:(n+1)
            Z_bar(2*k*i) = (Z(k*i)+Z(k*(i-1)+1))*0.5;
        end
        Z_bar(2:2:2*k)=[];
        u=2*(Nseg+1)*Edge-Edge+1;
        X_bar(u)=0; Y_bar(u)=0; Z_bar(u)=Htruss;
        X_bar(u+1)=0; Y_bar(u+1)=0; Z_bar(u+1)=Hwt;
        X_bar(u+2)=0; Y_bar(u+2)=0; Z_bar(u+2)=Htotal;
        X_bar(u+3)=Xgen; Y_bar(u+3)=0; Z_bar(u+3)=Htotal;
        X_bar(u+4)=Xblade; Y_bar(u+4)=0; Z_bar(u+4)=Htotal;
        X=X_bar;Y=Y_bar;Z=Z_bar;
    case 5
        Nnode=(Nseg+1)*Edge+5;
        Htruss=Hwt-Htrs;
        Bb=Db*sin(pi/Edge);
        Dtrsb=Dt;
        Bt=Dtrsb*sin(pi/Edge);
        Alfa=acot((Bb-Bt)/(2*(Hwt-Htrs)));
        B=ones(Nseg+1,1);
        B(1)=Bb;
        B(Nseg+1)=Bt;
        if Db==Dt
            Theta=atan(Htruss/Nseg/B(1));
        else
            Para=(B(Nseg+1)/B(1))^(1/Nseg);
            Theta=atan(((1-Para)*tan(Alfa))/(1+Para));
        end
        for i=2:Nseg
            B(i)=B(1)*((tan(Alfa)-tan(Theta))/(tan(Alfa)+tan(Theta)))^(i-1);
        end
        for i=1:Nseg+1
            D(i)=B(i)/sin(pi/Edge);
        end
        h=ones(Nseg,1);
        for i=1:Nseg
            h(i)=(B(i)+B(i+1))/2*tan(Theta);
        end
        H=ones(Nseg+1,1);
        H(1)=0;
        for i=2:Nseg+1
            H(i)=sum(h(1:(i-1)));
        end
        X=ones(Nnode,1); Y=ones(Nnode,1); Z=ones(Nnode,1);
        for i=1:(Nseg+1)*Edge
            p=rem(i,Edge);
            if p==0
                SegNo=i/Edge;
            else
                SegNo=(i-p)/Edge+1;
            end
            X(i)=D(SegNo)/2*cos((p-1)*2*pi/Edge);
            Y(i)=D(SegNo)/2*sin((p-1)*2*pi/Edge);
            Z(i)=H(SegNo);
        end
        u=(Nseg+1)*Edge+1;
        X(u)=0; Y(u)=0; Z(u)=Htruss;
        X(u+1)=0; Y(u+1)=0; Z(u+1)=Hwt;
        X(u+2)=0; Y(u+2)=0; Z(u+2)=Htotal;
        X(u+3)=Xgen; Y(u+3)=0; Z(u+3)=Htotal;
        X(u+4)=Xblade; Y(u+4)=0; Z(u+4)=Htotal;
    case 6
        Nnode=(Nseg+1)*Edge+5;
        Htruss=Hwt-Htrs;
        Bb=Db*sin(pi/Edge);
        Dtrsb=Dt;
        Bt=Dtrsb*sin(pi/Edge);
        Alfa=acot((Bb-Bt)/(2*(Hwt-Htrs)));
        B=ones(Nseg+1,1);
        B(1)=Bb;
        B(Nseg+1)=Bt;
        if Db==Dt
            Theta=atan(Htruss/Nseg/B(1));
        else
            Para=(B(Nseg+1)/B(1))^(1/Nseg);
            Theta=atan(((1-Para)*tan(Alfa))/(1+Para));
        end
        for i=2:Nseg
            B(i)=B(1)*((tan(Alfa)-tan(Theta))/(tan(Alfa)+tan(Theta)))^(i-1);
        end
        for i=1:Nseg+1
            D(i)=B(i)/sin(pi/Edge);
        end
        h=ones(Nseg,1);
        for i=1:Nseg
            h(i)=(B(i)+B(i+1))/2*tan(Theta);
        end
        H=ones(Nseg+1,1);
        H(1)=0;
        for i=2:Nseg+1
            H(i)=sum(h(1:(i-1)));
        end
        X=ones(Nnode,1); Y=ones(Nnode,1); Z=ones(Nnode,1);
        for i=1:(Nseg+1)*Edge
            p=rem(i,Edge);
            if p==0
                SegNo=i/Edge;
            else
                SegNo=(i-p)/Edge+1;
            end
            X(i)=D(SegNo)/2*cos((p-1)*2*pi/Edge);
            Y(i)=D(SegNo)/2*sin((p-1)*2*pi/Edge);
            Z(i)=H(SegNo);
        end
        u=(Nseg+1)*Edge+1;
        X(u)=0; Y(u)=0; Z(u)=Htruss;
        X(u+1)=0; Y(u+1)=0; Z(u+1)=Hwt;
        X(u+2)=0; Y(u+2)=0; Z(u+2)=Htotal;
        X(u+3)=Xgen; Y(u+3)=0; Z(u+3)=Htotal;
        X(u+4)=Xblade; Y(u+4)=0; Z(u+4)=Htotal;
end
end
