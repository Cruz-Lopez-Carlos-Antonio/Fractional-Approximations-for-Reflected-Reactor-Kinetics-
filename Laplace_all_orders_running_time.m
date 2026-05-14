clear; clc;
format long e

% *******************************************************************
% **************************** Input ********************************
% *******************************************************************

% Fractional orders to evaluate
alpha_list = [1.04, 1.02, 1.00, 0.98, 0.96];

% Data consistent with Pade case
tbe = 0.00723;
cla = 0.4E-3;
krc = 0.5;
kcr = 0.8;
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

% Time data
Target = 5;
step   = 0.001;

% Ramp coefficient:
% rho(t) = RampCoeff*tbe*t
RampCoeff = 0.1;

% Use averaged reactivity over each interval
use_average_reactivity = true;

% Store all results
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

    Solution_n = Ramp_fast_multi_alpha( ...
        Target,L_f,LAM_f,Betas,step,RampCoeff,tbe, ...
        alpha_f,n0,C0,use_average_reactivity);

    ElapsedTimes(ia) = toc;
    AllSolutions{ia} = Solution_n;

    fprintf('alpha = %.2f completed in %.16e s\n', ...
        alpha_f,ElapsedTimes(ia));

    fprintf('Final row:\n');
    disp(Solution_n(end,:))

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
% Optional: write each solution to txt
% *******************************************************************
%{
for ia = 1:numel(alpha_list)
    filename = sprintf('resultado_optimizado_alpha_%.2f.txt',alpha_list(ia));
    filename = strrep(filename,'.','p');
    filename = strrep(filename,'ptxt','.txt');
    write_solution_txt(filename,AllSolutions{ia});
    fprintf('Solution written to %s\n', filename);
end
%}


% *******************************************************************
% *************************** Functions *****************************
% *******************************************************************

function R = Ramp_fast_multi_alpha( ...
    Target,L_f,LAM_f,Betas,h,RampCoeff,tbe, ...
    alpha_f,n0,C0,use_average_reactivity)
% Fast piecewise-constant ramp solver.
%
% If use_average_reactivity = true:
%
%   rho_m = RampCoeff*tbe*(m - 1/2)*h
%
% If use_average_reactivity = false:
%
%   rho_m = RampCoeff*tbe*m*h
%
% Output:
%   R = [t, n(t), C1(t), ..., CK(t)].

    K = numel(L_f);
    Nsteps = round(Target/h);

    if abs(Nsteps*h - Target) > 100*eps(max(1,Target))
        warning('Target/h is not an integer. Using Nsteps = round(Target/h).')
    end

    state = [n0; C0(:)];
    R = zeros(Nsteps,K+2);

    Static = PrecomputeStaticPolynomials(L_f);

    for m = 1:Nsteps

        t = m*h;

        if use_average_reactivity
            rho = RampCoeff*tbe*(m - 0.5)*h;
        else
            rho = RampCoeff*tbe*t;
        end

        T = BuildTransitionMatrix_fast( ...
            L_f(:).',LAM_f,rho,Betas(:).',h,alpha_f,Static);

        state = T*state;

        R(m,:) = [t, state.'];
    end

    R = real_if_close(R);
end


function Static = PrecomputeStaticPolynomials(L_f)
% Precomputes polynomial objects that do not depend on rho.

    K = numel(L_f);

    Q = poly(-L_f);

    Qi_coeff = cell(K,1);
    S_excl = zeros(K,K-1);

    for i = 1:K
        idx = true(1,K);
        idx(i) = false;

        Qi = poly(-L_f(idx));

        Qi_coeff{i} = Qi;
        S_excl(i,:) = Qi(2:end);
    end

    Static.Q = Q;
    Static.S = Q(2:end);
    Static.Qi_coeff = Qi_coeff;
    Static.S_excl = S_excl;
end


function T = BuildTransitionMatrix_fast(L_f,LAM_f,rho,Betas,h,alpha_f,Static)
% Constructs the one-step transition matrix for fixed local rho.

    K = numel(L_f);

    P = Poly_Coeff_fast_precomputed(L_f,LAM_f,rho,Betas,Static);

    p = roots(P);
    p = p(:);

    Pd   = polyder(P);
    Pd_p = polyval(Pd,p);

    Q_p = polyval(Static.Q,p);

    Qi_p = zeros(numel(p),K);
    for i = 1:K
        Qi_p(:,i) = polyval(Static.Qi_coeff{i},p);
    end

    th_alpha = h^alpha_f;

    ML_p = ML_E_alpha_1(p*th_alpha,alpha_f);
    ML_l = ML_E_alpha_1(-L_f(:)*th_alpha,alpha_f);

    Bn = Q_p(:)./Pd_p(:);

    BC = zeros(numel(p),K);
    for i = 1:K
        BC(:,i) = L_f(i)*Qi_p(:,i)./Pd_p(:);
    end

    T = zeros(K+1,K+1);

    T(1,1) = sum(ML_p(:).*Bn(:));

    for ell = 1:K
        T(1,ell+1) = sum(ML_p(:).*BC(:,ell));
    end

    for i = 1:K

        kernel_i = ML_difference_kernel( ...
            p,L_f(i),th_alpha,alpha_f,ML_p,ML_l(i));

        T(i+1,1) = (Betas(i)/LAM_f)*sum(kernel_i(:).*Bn(:));

        for ell = 1:K
            T(i+1,ell+1) = ...
                (Betas(i)/LAM_f)*sum(kernel_i(:).*BC(:,ell));
        end

        T(i+1,i+1) = T(i+1,i+1) + ML_l(i);
    end

    T = real_if_close(T);
end


function P = Poly_Coeff_fast_precomputed(L_f,LAM_f,rho,Betas,Static)
% Coefficients of P_f(x), ordered as MATLAB expects:
%
%   P = [1, a1, a2, ..., a_{K+1}].

    K = numel(L_f);

    beta_tot = sum(Betas);
    u = (rho-beta_tot)/LAM_f;

    S = Static.S;
    S_excl = Static.S_excl;

    P = zeros(1,K+2);
    P(1) = 1;

    P(2) = S(1) - u;

    P(3) = S(2) - u*S(1) - (1/LAM_f)*dot(L_f,Betas);

    for r = 3:K
        aux = dot(L_f(:).*Betas(:),S_excl(:,r-2));
        P(r+1) = S(r) - u*S(r-1) - (1/LAM_f)*aux;
    end

    aux = dot(L_f(:).*Betas(:),S_excl(:,K-1));
    P(K+2) = -u*S(K) - (1/LAM_f)*aux;
end


function y = ML_E_alpha_1(z,alpha_f)
% Evaluates E_{alpha,1}(z).
% Requires ml(z,alpha_f).

    if abs(alpha_f - 1) < 1e-14
        y = exp(z);
    else
        y = zeros(size(z));

        for k = 1:numel(z)
            y(k) = ml(z(k),alpha_f);
        end
    end

    y = real_if_close(y);
end


function kernel = ML_difference_kernel(p,lambda_i,th_alpha,alpha_f,ML_p,ML_l_i)
% Computes:
%
%   [E_{alpha,1}(p h^alpha) - E_{alpha,1}(-lambda_i h^alpha)]
%   -----------------------------------------------------------
%                         p + lambda_i

    denom = p(:) + lambda_i;
    kernel = (ML_p(:) - ML_l_i)./denom;

    bad = abs(denom) < 1e-12*max(1,abs(lambda_i));

    if any(bad)
        if abs(alpha_f - 1) < 1e-14
            kernel(bad) = th_alpha*exp(-lambda_i*th_alpha);
        else
            eps_fd = 1e-7*max(1,abs(lambda_i));
            p0 = -lambda_i;

            fp = ML_E_alpha_1((p0+eps_fd)*th_alpha,alpha_f);
            fm = ML_E_alpha_1((p0-eps_fd)*th_alpha,alpha_f);

            kernel(bad) = (fp-fm)/(2*eps_fd);
        end
    end

    kernel = real_if_close(kernel);
end


function write_solution_txt(filename,R)
% Writes the solution matrix to a plain text file.
% Columns:
%   t, n, C1, C2, ..., CK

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


function A = real_if_close(A)
% Removes negligible imaginary roundoff from conjugate-root arithmetic.

    scale = max(1,max(abs(A(:))));

    if max(abs(imag(A(:)))) < 1e-10*scale
        A = real(A);
    end
end