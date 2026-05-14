clear; clc;
format long e

% *******************************************************************
% **************************** Input ********************************
% *******************************************************************

alpha_list = [1.04, 1.02, 1.00, 0.98, 0.96];

tbe = 0.00723;
cla = 0.4E-3;
kcr = 0.8;
krc = 0.5;
lr  = 0.004;

L = [ ...
    0.012444, ...
    0.030535, ...
    0.111438, ...
    0.301368, ...
    1.136307, ...
    3.013683, ...
    1/lr];

Betas = [ ...
    tbe*0.0328, ...
    tbe*0.219, ...
    tbe*0.196, ...
    tbe*0.395, ...
    tbe*0.115, ...
    tbe*0.042, ...
    kcr*krc];

Lambda_U = cla;

Target = 5;
step   = 0.001;

RampCoeff = 0.1;

use_average_reactivity = true;

AllSolutions = cell(numel(alpha_list),1);
ElapsedTimes = zeros(numel(alpha_list),1);


% *******************************************************************
% **************************** Solver *******************************
% *******************************************************************

for ia = 1:numel(alpha_list)

    alpha_f = alpha_list(ia);

    fprintf('\nRunning alpha = %.2f\n', alpha_f);

    L_f   = L.^alpha_f;
    LAM_f = Lambda_U.^alpha_f;

    n0 = 1;
    C0 = (n0/LAM_f)*Betas./L_f;

    tic

    Solution_n = Ramp_original_multi_alpha( ...
        Target,L_f,LAM_f,Betas,step,RampCoeff,tbe, ...
        alpha_f,n0,C0,use_average_reactivity);

    ElapsedTimes(ia) = toc;
    AllSolutions{ia} = Solution_n;

    fprintf('alpha = %.2f completed in %.16e s\n', ...
        alpha_f,ElapsedTimes(ia));

    fprintf('Final row:\n');
    disp(Solution_n(end,:))

    alpha_tag = sprintf('%0.2f',alpha_f);
    alpha_tag = strrep(alpha_tag,'.','p');

    filename = sprintf('resultado_no_optimizado_alpha_%s.txt',alpha_tag);

    write_solution_txt(filename,Solution_n);

    fprintf('Solution written to %s\n', filename);

end


% *******************************************************************
% **************************** Summary ******************************
% *******************************************************************

fprintf('\n\nSummary of execution times\n');
fprintf('alpha        elapsed_time_s        n_final\n');

for ia = 1:numel(alpha_list)
    R = AllSolutions{ia};

    fprintf('%.2f      %.16e      %.16e\n', ...
        alpha_list(ia),ElapsedTimes(ia),R(end,2));
end


% *******************************************************************
% *************************** Functions *****************************
% *******************************************************************

function R = Ramp_original_multi_alpha( ...
    Target,L_f,LAM_f,Betas,h,RampCoeff,tbe, ...
    alpha_f,n0,C0,use_average_reactivity)

    Vec_sol = [];
    Nsteps = round(Target/h);

    if abs(Nsteps*h - Target) > 100*eps(max(1,Target))
        warning('Target/h is not an integer. Using Nsteps = round(Target/h).')
    end

    for m = 1:Nsteps

        if use_average_reactivity
            rho = RampCoeff*tbe*(m - 0.5)*h;
        else
            rho = RampCoeff*tbe*m*h;
        end

        P   = Poly_Coeff(L_f,LAM_f,rho,Betas);
        H   = Poly_Coeff_H(L_f,LAM_f,rho,Betas,C0);
        Q   = Poly_Coeff_Q(L_f);
        P_d = Poly_Coeff_d(P);

        n_f = Solution(n0,P,P_d,Q,H,h,alpha_f);

        C_f = Solution_C( ...
            n0,P,P_d,Q,H,h,alpha_f,L_f,Betas,LAM_f,C0);

        n0 = n_f;
        C0 = C_f;

        Vec_sol = [Vec_sol; m*h, n_f, C0];

    end

    R = real_if_close(Vec_sol);
end


function write_solution_txt(filename,R)

    [nrows,ncols] = size(R);
    K = ncols - 2;

    fid = fopen(filename,'w');

    if fid == -1
        error('Could not open file %s for writing.', filename);
    end

    cleaner = onCleanup(@() fclose(fid));

    fprintf(fid,'t n');

    for k = 1:K
        fprintf(fid,' C%d',k);
    end

    fprintf(fid,'\n');

    fmt = [repmat('%.16e ',1,ncols-1), '%.16e\n'];

    for row = 1:nrows
        fprintf(fid,fmt,R(row,:));
    end
end


function P1 = Poly_Coeff(L_f,LAM_f,rho,Betas)

    C_P = [];
    bet_tot = sum(Betas);
    u = (rho-bet_tot)/LAM_f;

    C_P(1:3) = [ ...
        1, ...
        Suma(1,L_f)-u, ...
        Suma(2,L_f)-u*Suma(1,L_f)-(1/LAM_f)*dot(L_f,Betas)];

    for i = 3:size(L_f,2)

        s1 = 0;

        for j = 1:size(L_f,2)
            s1 = s1 + L_f(j)*Betas(j)*Sumai(j,i-2,L_f);
        end

        C_P(i+1) = ...
            Suma(i,L_f) ...
            - u*Suma(i-1,L_f) ...
            - (1/LAM_f)*s1;
    end

    s2 = 0;

    for k = 1:size(L_f,2)
        s2 = s2 + ...
            L_f(k)*Betas(k)*Sumai(k,size(L_f,2)-1,L_f);
    end

    C_P(size(L_f,2)+2) = ...
        -u*Suma(size(L_f,2),L_f) - (1/LAM_f)*s2;

    P1 = C_P;
end


function P_d = Poly_Coeff_d(P)

    exponents = size(P,2)-1:-1:1;
    P_d(1:size(P,2)-1) = P(1:size(P,2)-1).*exponents;
end


function H1 = Poly_Coeff_H(L_f,LAM_f,rho,Betas,C0)

    C_H = [];
    C_H(1) = dot(L_f,C0);

    for j = 2:size(L_f,2)

        s2 = 0;

        for i = 1:size(L_f,2)
            s2 = s2 + L_f(i)*C0(i)*Sumai(i,j-1,L_f);
        end

        C_H(j) = s2;
    end

    H1 = C_H;
end


function Q1 = Poly_Coeff_Q(L_f)

    C_Q = [];
    C_Q(1) = 1;

    for j = 1:size(L_f,2)
        C_Q(j+1) = Suma(j,L_f);
    end

    Q1 = C_Q;
end


function S1i = Sumai(i,m,L)

    COPY = L;
    COPY(i) = [];
    S1i = Suma(m,COPY);
end


function S1 = Suma(m,L)

    COMB = nchoosek(L,m);
    Vec = prod(COMB,2);
    S1 = sum(Vec);
end


function Sol_C = Solution_C(n0,P,P_d,Q,H,t,alpha_f,L_f,Betas,LAM_f,C0)

    r_P = roots(P);
    Solution_C = [];

    for j = 1:size(Betas,2)

        s1 = 0;

        for k = 1:size(r_P,1)

            Num = n0*polyval(Q,r_P(k)) + polyval(H,r_P(k));
            Quot = polyval(P_d,r_P(k))*(r_P(k)+L_f(j));

            diff = ...
                ml(r_P(k)*(t^alpha_f),alpha_f) ...
                - ml(-L_f(j)*(t^alpha_f),alpha_f);

            s1 = s1 + Num*diff/Quot;
        end

        Solution_C(j) = ...
            Betas(j)*(s1/LAM_f) ...
            + C0(j)*ml(-L_f(j)*(t^alpha_f),alpha_f);
    end

    Sol_C = real_if_close(Solution_C);
end


function Sol = Solution(n0,P,P_d,Q,H,t,alpha_f)

    r_P = roots(P);
    s1 = 0;

    for k = 1:size(r_P,1)

        Num = n0*polyval(Q,r_P(k)) + polyval(H,r_P(k));
        Quot = polyval(P_d,r_P(k));

        Mittag = ml(r_P(k)*(t^alpha_f),alpha_f);

        s1 = s1 + Num*Mittag/Quot;
    end

    Sol = real_if_close(s1);
end


function A = real_if_close(A)

    scale = max(1,max(abs(A(:))));

    if max(abs(imag(A(:)))) < 1e-10*scale
        A = real(A);
    end
end