load("AirfoilAF300.mat","ChordsLin","ChordsHyp","LIftDragArr","XCoords","Ycoords")
Lift=LIftDragArr(1,:);
Drag=LIftDragArr(2,:);
%cHyp=ChordsLin*10^(-3);
cLin=ChordsHyp;
span=0.2;
x_tc_max=0.214;
tc_max=0.12;
E=2000000000;
[maxTeStress,maxLeStress,maxTCStress,centiStress,tipDeflection,maxPrincipalStress]=StructAnal(Drag,Lift,cLin,span,x_tc_max,tc_max,Twists,E)
x=linspace(0,span,21);
plot(x,maxPrincipalStress)
title('Graph of maximum principal stress against length from transition of blade',FontSize=14)
xlabel('Spanwise distance from transition (m)',FontSize=14)
ylabel('Maximum principal stress (Pa)',FontSize=14)