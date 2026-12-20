function [maxTeStress,maxLeStress,maxTCStress,centiStress,tipDeflection,maxPrincipalStress] = ...
         StructAnal(Drag,Lift,c,span,tcmaxpos,tcmax,twist,E)
    % E : Young's modulus [Pa] (e.g. 70e9 for aluminium, 69e9 for CFRP)

    N   = length(c);
    rho = 1.225;
    omega = 100;
    dx  = span/N;

    My          = zeros(1,N);
    Mz          = zeros(1,N);
    centiStress = zeros(1,N);

    [Cy,~,A0,Iyunit,Izunit,Iyzunit] = momentsOfArea();

    A      = A0   .* sqrt(c);
    IyArr  = Iyunit  .* (c.^4);
    IzArr  = Izunit  .* (c.^4);
    IyzArr = Iyzunit .* (c.^4);

    % Distances from neutral axis to key points
    TEy =  c*(1-Cy);   TEz = zeros(1,N);
    LEy = -c*Cy;       LEz = zeros(1,N);   % LE is ahead of NA → negative y
    tcy =  tcmaxpos.*c;
    tcz =  (tcmax.*c)/2;

    % ------------------------------------------------------------------ %
    %  Bending moments and centrifugal stress (root-to-tip integration)  %
    % ------------------------------------------------------------------ %
    for i = 1:N
        centiStress(i) = rho * sum(A(i:N)) * dx * omega^2 * i * dx / A(i);
        My(i) = sum(Lift(i:N)) * dx;   % <-- fixed: store into array element
        Mz(i) = sum(Drag(i:N)) * dx;   % <-- fixed: store into array element
    end

    % ------------------------------------------------------------------ %
    %  Bending stresses (unsymmetric section, Iyy-Izz-Iyz formulation)  %
    % ------------------------------------------------------------------ %
    denom = IyArr.*IzArr - IyzArr.^2;

    maxTeStress = TEz.*(My.*IzArr + Mz.*IyzArr)./denom ...
                - TEy.*(Mz.*IyArr + My.*IyzArr)./denom;

    maxLeStress = LEz.*(My.*IzArr + Mz.*IyzArr)./denom ...
                - LEy.*(Mz.*IyArr + My.*IyzArr)./denom;

    maxTCStress = tcz.*(My.*IzArr + Mz.*IyzArr)./denom ...
                - tcy.*(Mz.*IyArr + My.*IyzArr)./denom;

    % ------------------------------------------------------------------ %
    %  Tip deflection via double integration (Euler-Bernoulli)           %
    %                                                                     %
    %  Coupled curvatures for unsymmetric cross-section:                 %
    %    kappa_z = d²w/dx² = (My·Iz - Mz·Iyz) / (Iy·Iz - Iyz²)         %
    %    kappa_y = d²v/dx² = (Mz·Iy - My·Iyz) / (Iy·Iz - Iyz²)         %
    %                                                                     %
    %  Boundary conditions: fixed root → w(0)=0, w'(0)=0                %
    % ------------------------------------------------------------------ %
    kappa_z = (My.*IzArr  - Mz.*IyzArr) ./ (E .* denom);   % vertical curvature
    kappa_y = (Mz.*IyArr  - My.*IyzArr) ./ (E .* denom);   % horizontal curvature

    % First integration → slope; second → deflection
    slope_z      = cumsum(kappa_z) * dx;
    deflection_z = cumsum(slope_z) * dx;   % vertical (lift-wise)

    slope_y      = cumsum(kappa_y) * dx;
    deflection_y = cumsum(slope_y) * dx;   % horizontal (drag-wise)

    % Total tip deflection magnitude
    tipDeflection = sqrt(deflection_z(end)^2 + deflection_y(end)^2);

    % ------------------------------------------------------------------ %
    %  Maximum Principal Stress                                           %
    %  Total normal stress = bending stress + centrifugal (axial) stress %
    %  With no shear term: principal stress = total normal stress        %
    %  Take the largest magnitude across TE, LE, and TC at each station  %
    % ------------------------------------------------------------------ %
    totalTeStress = maxTeStress + centiStress;
    totalLeStress = maxLeStress + centiStress;
    totalTCStress = maxTCStress + centiStress;

    maxPrincipalStress = max(abs([totalTeStress; totalLeStress; totalTCStress]), [], 1);

    fprintf('Tip deflection (vertical)   : %.4f m\n', deflection_z(end));
    fprintf('Tip deflection (horizontal) : %.4f m\n', deflection_y(end));
    fprintf('Tip deflection (total)      : %.4f m\n', tipDeflection);
end