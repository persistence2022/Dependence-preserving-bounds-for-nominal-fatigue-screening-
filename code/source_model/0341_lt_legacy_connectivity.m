function List_element=lt_legacy_connectivity(X,Y,Z,u,Nseg,Edge,count_element,type)
switch type
    case 1
        for m = 1:Nseg
            for i=1:Edge-1
                center_point =    2*Edge+1+(i-1)+3*Edge*(m-1);
                plane_point(1) =  center_point-2*Edge;
                plane_point(2) =  center_point-2*Edge+1;
                plane_point(3) =  center_point+Edge;
                plane_point(4) =  center_point+Edge+1;
                plane_point(5) =  center_point-Edge;
                plane_point(6) =  center_point-Edge+1;
                for j=1:length(plane_point)-2
                    count_element = count_element+1;
                    PointName1=num2str(center_point);
                    PointName2=num2str(plane_point(j));
                    PointA = str2num(PointName1); PointB = str2num(PointName2);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = 0.1;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
                for j=length(plane_point)-1:length(plane_point)
                    PointName1=num2str(center_point);
                    PointName2=num2str(plane_point(j));
                    count_element = count_element+1;
                    PointA = str2num(PointName1); PointB = str2num(PointName2);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = 0.2;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
                if m == Nseg
                    PointName5=num2str(plane_point(3));
                    PointName6=num2str(plane_point(4));
                    count_element = count_element+1;
                    PointA = str2num(PointName5); PointB = str2num(PointName6);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = 0.22;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
            end
            center_point   =  3*Edge+3*Edge*(m-1);
            plane_point(1) =  center_point-2*Edge;
            plane_point(2) =  center_point-3*Edge+1;
            plane_point(3) =  center_point+Edge;
            plane_point(4) =  center_point+1;
            plane_point(5) =  center_point-Edge;
            plane_point(6) =  center_point-2*Edge+1;
            for j=1:length(plane_point)-2
                PointName1=num2str(center_point);
                PointName2=num2str(plane_point(j));
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.1;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            for j=length(plane_point)-1:length(plane_point)
                PointName1=num2str(center_point);
                PointName2=num2str(plane_point(j));
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.2;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            if m ==Nseg
                PointName5=num2str(plane_point(3));
                PointName6=num2str(plane_point(4));
                count_element = count_element+1;
                PointA = str2num(PointName5); PointB = str2num(PointName6);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.22;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            for i=1:Edge
                PointName1=num2str(i+(m-1)*3*Edge);
                PointName2=num2str(i+m*3*Edge);
                PointName_c =num2str(i+(m-1)*3*Edge+Edge);
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName_c);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.3;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
                count_element = count_element+1;
                PointA = str2num(PointName_c); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.3;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
        end
        for i=u:u+3
            PointName1=num2str(i);
            PointName2=num2str(i+1);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = 0.4;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
    case 2
        for m = 1:Nseg
            for i=1:Edge-1
                center_point =    2*Edge+1+(i-1)+3*Edge*(m-1);
                plane_point(1) =  center_point-2*Edge;
                plane_point(2) =  center_point-2*Edge+1;
                plane_point(3) =  center_point+Edge;
                plane_point(4) =  center_point+Edge+1;
                for j=1:length(plane_point)
                    count_element = count_element+1;
                    List_element(count_element,1) = 0.1;
                    List_element(count_element,2) = count_element;
                    PointName1=num2str(center_point);
                    PointName2=num2str(plane_point(j));
                    PointA = str2num(PointName1); PointB = str2num(PointName2);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
                if m == Nseg
                    PointName5=num2str(plane_point(3));
                    PointName6=num2str(plane_point(4));
                    count_element = count_element+1;
                    PointA = str2num(PointName5); PointB = str2num(PointName6);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = 0.22;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
            end
            center_point   =  3*Edge+3*Edge*(m-1);
            plane_point(1) =  center_point-2*Edge;
            plane_point(2) =  center_point-3*Edge+1;
            plane_point(3) =  center_point+Edge;
            plane_point(4) =  center_point+1;
            for j=1:length(plane_point)
                count_element = count_element+1;
                List_element(count_element,1) = 0.1;
                List_element(count_element,2) = count_element;
                PointName1=num2str(center_point);
                PointName2=num2str(plane_point(j));
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            if m ==Nseg
                PointName5=num2str(plane_point(3));
                PointName6=num2str(plane_point(4));
                count_element = count_element+1;
                PointA = str2num(PointName5); PointB = str2num(PointName6);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.22;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            for i=1:Edge
                PointName1=num2str(i+(m-1)*3*Edge);
                PointName2=num2str(i+m*3*Edge);
                PointName_c =num2str(i+(m-1)*3*Edge+Edge);
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName_c);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.3;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
                count_element = count_element+1;
                PointA = str2num(PointName_c); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.3;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
        end
        for i=u:u+3
            PointName1=num2str(i);
            PointName2=num2str(i+1);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = 0.4;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
    case 3
        for m = 1:Nseg
            for i=1:Edge-1
                center_point =    2*Edge+1+(i-1)+3*Edge*(m-1);
                plane_point(1) =  center_point-2*Edge;
                plane_point(2) =  center_point-2*Edge+1;
                plane_point(3) =  center_point+Edge;
                plane_point(4) =  center_point+Edge+1;
                for j=1:length(plane_point)
                    count_element = count_element+1;
                    List_element(count_element,1) = 0.1;
                    List_element(count_element,2) = count_element;
                    PointName1=num2str(center_point);
                    PointName2=num2str(plane_point(j));
                    PointA = str2num(PointName1); PointB = str2num(PointName2);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
                PointName3=num2str(plane_point(3));
                PointName4=num2str(plane_point(4));
                count_element = count_element+1;
                PointA = str2num(PointName3); PointB = str2num(PointName4);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.2;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            center_point   =  3*Edge+3*Edge*(m-1);
            plane_point(1) =  center_point-2*Edge;
            plane_point(2) =  center_point-3*Edge+1;
            plane_point(3) =  center_point+Edge;
            plane_point(4) =  center_point+1;
            for j=1:length(plane_point)
                PointName1=num2str(center_point);
                PointName2=num2str(plane_point(j));
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.1;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            PointName3=num2str(plane_point(3));
            PointName4=num2str(plane_point(4));
            count_element = count_element+1;
            PointA = str2num(PointName3); PointB = str2num(PointName4);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = 0.2;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
            for i=1:Edge
                PointName1=num2str(i+(m-1)*3*Edge);
                PointName2=num2str(i+m*3*Edge);
                PointName_c =num2str(i+(m-1)*3*Edge+Edge);
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName_c);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.3;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
                count_element = count_element+1;
                PointA = str2num(PointName_c); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = 0.3;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
        end
        for i=u:u+3
            PointName1=num2str(i);
            PointName2=num2str(i+1);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = 0.4;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
    case 4
        bar_type = 0.3;
        count_element = 0;
        List_element = [1 2 3 4 5];
        for i=1:Edge
            PointName1=num2str(i);
            PointName2=num2str(2*i+Edge-1);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
        bar_type = 0.3;
        for i=Edge+1:2:2*(Nseg+1)*Edge-3*Edge
            PointName1=num2str(i);
            PointName2=num2str(i+2*Edge);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
        bar_type = 0.2;
        for i=Edge+1:2*(Nseg+1)*Edge-Edge
            if rem(i-Edge,2*Edge)==0
                PointName1=num2str(i);
                PointName2=num2str(i-2*Edge+1);
            else
                PointName1=num2str(i);
                PointName2=num2str(i+1);
            end
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
        bar_type = 0.1;
        for i=1:Edge
            if i==1
                PointName3=num2str(i);
                PointName4=num2str(i+Edge+1);
                PointName5=num2str(i+3*Edge-1);
                count_element = count_element+1;
                PointA = str2num(PointName3); PointB = str2num(PointName4);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
                count_element = count_element+1;
                PointA = str2num(PointName3); PointB = str2num(PointName5);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            else
                PointName6=num2str(i);
                PointName7=num2str(2*i+Edge-2);
                PointName8=num2str(2*i+Edge);
                count_element = count_element+1;
                PointA = str2num(PointName6); PointB = str2num(PointName7);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
                count_element = count_element+1;
                PointA = str2num(PointName6); PointB = str2num(PointName8);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
        end
        for i=2:Nseg
            for i_kk=Edge+1+2*Edge*(i-2)
                PointName1=num2str(i_kk);
                PointName2=num2str(Edge+1+2*Edge*(i-1)+1);
                PointName3=num2str(Edge+1+2*Edge*(i-1)+2*Edge-1);
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName3);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
            for  j=i_kk+2:2:(Edge+1+2*Edge*(i-2)+2*Edge-1)
                PointName1=num2str(j);
                PointName2=num2str(j+2*Edge+1);
                PointName3=num2str(j+2*Edge-1);
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName3);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
        end
        bar_type = 0.4;
        u=2*(Nseg+1)*Edge-Edge+1;
        for i=u:u+3
            PointName1=num2str(i);
            PointName2=num2str(i+1);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
    case 5
        bar_type = 0.3;
        count_element = 0;
        List_element = [1 2 3 4 5];
        for i=1:Nseg*Edge
            PointName1=num2str(i);
            PointName2=num2str(i+Edge);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
        bar_type = 0.2;
        for i=Edge+1:(Nseg+1)*Edge
            if rem(i,Edge)==0
                PointName1=num2str(i);
                PointName2=num2str(i-Edge+1);
            else
                PointName1=num2str(i);
                PointName2=num2str(i+1);
            end
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
        bar_type = 0.1;
        for i=1:Nseg*Edge
            p=rem(i,Edge);
            if p==0
                PointName1=num2str(i);
                PointName2=num2str(i+1);
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            else
                PointName1=num2str(i);
                PointName2=num2str(i+Edge+1);
                count_element = count_element+1;
                PointA = str2num(PointName1); PointB = str2num(PointName2);
                L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                List_element(count_element,3) = L;
                List_element(count_element,1) = bar_type;
                List_element(count_element,2) = count_element;
                List_element(count_element,4) = PointA;
                List_element(count_element,5) = PointB;
            end
        end
        bar_type = 0.4;
        u=(Nseg+1)*Edge+1;
        for i=u:u+3
            PointName1=num2str(i);
            PointName2=num2str(i+1);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
    case 6
        X_bar=X;
        Y_bar=Y;
        Z_bar=Z;
        bar_type = 0.3;
        count_element = 0;
        List_element = [1 2 3 4 5];
        for i=1:Nseg*Edge
            PointName1=num2str(i);
            PointName2=num2str(i+Edge);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
        bar_type = 0.2;
        for i=Edge+1:(Nseg+1)*Edge
            if rem(i,Edge)==0
                PointName1=num2str(i);
                PointName2=num2str(i-Edge+1);
            else
                PointName1=num2str(i);
                PointName2=num2str(i+1);
            end
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = bar_type;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
        bar_type = 0.1;
        for i=1:Edge:Nseg*Edge
            p=rem(i,Edge);
            if p==0
                SegNo=i/Edge;
            else
                SegNo=(i-p)/Edge+1;
            end
            if mod(SegNo,2)==0
                for j=(SegNo-1)*Edge+2:2:(SegNo-1)*Edge+Edge
                    PointName1=num2str(j);
                    if j+Edge+1>SegNo*Edge+Edge
                        PointName2=num2str(j+1);
                    else
                        PointName2=num2str(j+Edge+1);
                    end
                    PointName3=num2str(j+Edge-1);
                    count_element = count_element+1;
                    PointA = str2num(PointName1); PointB = str2num(PointName2);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = bar_type;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                    count_element = count_element+1;
                    PointA = str2num(PointName1); PointB = str2num(PointName3);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = bar_type;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
            else
                for j=(SegNo-1)*Edge+1:2:(SegNo-1)*Edge+Edge-1
                    PointName1=num2str(j);
                    if j+Edge-1<SegNo*Edge+1
                        PointName2=num2str(j+2*Edge-1);
                    else
                        PointName2=num2str(j+Edge-1);
                    end
                    PointName3=num2str(j+Edge+1);
                    count_element = count_element+1;
                    PointA = str2num(PointName1); PointB = str2num(PointName2);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = bar_type;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                    count_element = count_element+1;
                    PointA = str2num(PointName1); PointB = str2num(PointName3);
                    L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
                    List_element(count_element,3) = L;
                    List_element(count_element,1) = bar_type;
                    List_element(count_element,2) = count_element;
                    List_element(count_element,4) = PointA;
                    List_element(count_element,5) = PointB;
                end
            end
        end
        bar_type = 0.4;
        u=(Nseg+1)*Edge+1;
        for i=u:u+3
            PointName1=num2str(i);
            PointName2=num2str(i+1);
            count_element = count_element+1;
            PointA = str2num(PointName1); PointB = str2num(PointName2);
            L = sqrt((X(PointA)-X(PointB))^2+(Y(PointA)-Y(PointB))^2+(Z(PointA)-Z(PointB))^2);
            List_element(count_element,3) = L;
            List_element(count_element,1) = 0.4;
            List_element(count_element,2) = count_element;
            List_element(count_element,4) = PointA;
            List_element(count_element,5) = PointB;
        end
end
end
