% =========================================================================
%  PROJETO PENDULO INVERTIDO - GRUPO 03
%  Modelagem, Estabilidade, Resposta em Frequencia (Bode) e Resposta no Tempo
% =========================================================================
clear; clc; close all;

%% ========================================================================
%  PARTE 1 - DADOS
%% ========================================================================

% ---- 1.1 Motor CC (Grupo 03) ---------------------------------------------
K_t = 0.060;               % Constante de torque                      [N*m/A]
K_e = K_t;                 % Constante de f.c.e.m. (no SI, K_e = K_t)   [V*s/rad]
R_a = 3.8;                 % Resistencia de armadura                  [ohm]
L_a = 2.5e-3;              % Indutancia de armadura (2,5 mH)          [H]
J_r = 1.2e-5;              % Inercia efetiva no eixo do motor         [kg*m^2]

% ---- 1.2 Parte mecanica (carrinho e haste) --------------------------------
M_c = 1.20;                % Massa do carrinho                        [kg]
m_p = 0.20;                % Massa da haste                           [kg]
l  = 0.45;                 % Distancia do pivo ao centro de massa     [m]   (L = 2*l)
I_p = (1/3)*m_p*l^2;       % Inercia da haste em torno do CM          [kg*m^2]
I_p_tabela = 0.0135;       % Valor de I_p dado na tabela do Grupo 03 (so para conferir)
g  = 9.81;                 % Gravidade                                [m/s^2]

% ---- 1.3 Atritos e transmissao ---------------------------------------------
b_c = 0.20;                % Atrito viscoso do carrinho               [N*s/m]
b_p = 0.0035;              % Atrito viscoso no pivo da haste          [N*m*s/rad]
r  = 0.016;                % Raio do pinhao                           [m]
N  = 4.0;                  % Razao de reducao                         [-]

% ---- 1.4 Configuracao das analises ----------------------------------------
t_imp_cima = 1.5;          % Janela do impulso (pendulo para cima)      [s]
dt         = 0.001;        % Passo de tempo das respostas               [s]
t_baixo    = 0;            % Janela (pendulo para baixo) [s]; 0 = automatica (>= 40 s e 1,2*t_s)
w_min      = 0.1;          % Menor frequencia do Bode                   [rad/s]
w_max      = 1e4;          % Maior frequencia do Bode                   [rad/s]
n_w        = 2000;         % Numero de pontos do Bode

% ---- 1.5 Validacao extra com o modelo NAO linear (opcional) ----------------
validar_nao_linear = true; % true: compara linear x nao linear (pendulo para baixo)
V_val   = 1;               % Degrau de tensao aplicado na validacao [V]
t_val   = 10;              % Duracao da validacao                   [s]

%% ========================================================================
%  PARTE 2 - CALCULOS
%% ========================================================================

% ---- 2.1 Verificacao dos dados ---------------------------------------------
if abs(I_p - I_p_tabela) > 1e-6
    warning('I_p calculado (%.6g) difere do valor da tabela (%.6g).', I_p, I_p_tabela);
end

% ---- 2.2 Parametros equivalentes (motor + transmissao refletidos no carrinho)
M_ref = J_r*(N/r)^2;       % Inercia do rotor refletida no carrinho     [kg]
M_eq  = M_c + m_p + M_ref; % Massa equivalente (carrinho + haste + rotor)
I_eq  = I_p + m_p*l^2;     % Inercia da haste em torno do pivo
K_f   = (N*K_t)/r;         % Corrente -> forca no carrinho              [N/A]
K_v   = (N*K_e)/r;         % Velocidade do carrinho -> f.c.e.m.          [V*s/m]
Delta = M_eq*I_eq - (m_p*l)^2; % Determinante da matriz de massa

par = struct('M_eq',M_eq,'I_eq',I_eq,'m_p',m_p,'l',l,'g',g,'K_f',K_f,'K_v',K_v, ...
             'b_c',b_c,'b_p',b_p,'R_a',R_a,'L_a',L_a);

% ---- 2.3 Funcoes de transferencia G(s) = Theta(s)/V(s) ---------------------
% (L_a*s + R_a)*(M_eq*s + b_c) + K_f*K_v
P_eletromec = conv([L_a, R_a], [M_eq, b_c]) + [0, 0, K_f*K_v];
% (L_a*s + R_a)*(m_p*l)^2*s^3
P_acopl   = conv([L_a, R_a], [(m_p*l)^2, 0, 0, 0]);

% --- Pendulo para CIMA (instavel) ---
num_cima = [-K_f*m_p*l, 0];
den_cima = conv(P_eletromec, [I_eq, b_p, -m_p*g*l]) - P_acopl;
G_cima   = tf(num_cima, den_cima);

% --- Pendulo para BAIXO (estavel), theta = pi + phi: saida phi ---
num_baixo = [K_f*m_p*l, 0];
den_baixo = conv(P_eletromec, [I_eq, b_p, +m_p*g*l]) - P_acopl;
G_baixo   = tf(num_baixo, den_baixo);

% ---- 2.4 Espaco de estados (estados: [x; dx; phi; dphi; i_a]) ---------------
[A_cima,  B_cima,  C_ss, D_ss] = monta_ss(+1, par);   % s = +1: haste para cima
[A_baixo, B_baixo, ~,    ~   ] = monta_ss(-1, par);   % s = -1: haste para baixo

% Conferencia: G(jw) pelo espaco de estados deve coincidir com G(jw) da tf
w = logspace(log10(w_min), log10(w_max), n_w);
Gss_baixo = squeeze(freqresp(ss(A_baixo, B_baixo, C_ss(2,:), 0), w)); Gss_baixo = Gss_baixo(:).';
Gtf_baixo = squeeze(freqresp(G_baixo, w));                            Gtf_baixo = Gtf_baixo(:).';
Gss_cima  = squeeze(freqresp(ss(A_cima, B_cima, C_ss(2,:), 0), w));  Gss_cima  = Gss_cima(:).';
Gtf_cima  = squeeze(freqresp(G_cima, w));                             Gtf_cima  = Gtf_cima(:).';
erro_baixo = max(abs(Gss_baixo - Gtf_baixo)./abs(Gtf_baixo));
erro_cima  = max(abs(Gss_cima  - Gtf_cima )./abs(Gtf_cima ));

% ---- 2.5 Polos e estabilidade -----------------------------------------------
polos_cima  = pole(G_cima);
polos_baixo = pole(G_baixo);
n_inst_cima  = sum(real(polos_cima)  >  1e-9);   % polos no semiplano direito
n_inst_baixo = sum(real(polos_baixo) >  1e-9);

% ---- 2.6 Resposta ao impulso unitario - pendulo para CIMA --------------------
t_cima = 0:dt:t_imp_cima;
[theta_imp_cima, t1] = impulse(G_cima, t_cima);

% ---- 2.7 Metricas do modo dominante - pendulo para BAIXO ----------------------
p_dom = polos_baixo(imag(polos_baixo) > 1e-9);
tem_par = ~isempty(p_dom);
if tem_par
    [~, k_dom] = min(abs(real(p_dom))./abs(p_dom));
    p_dom  = p_dom(k_dom);
    sigma  = -real(p_dom);          % taxa de decaimento
    w_d     = imag(p_dom);           % frequencia natural amortecida
    w_n     = abs(p_dom);            % frequencia natural
    zeta   = sigma/w_n;              % amortecimento equivalente
    M_p   = exp(-pi*zeta/sqrt(1 - zeta^2))*100;   % sobressinal (2a ordem)
    t_s = 4/sigma;                              % tempo de acomodacao 2 %
else
    w_n = NaN; w_d = NaN; zeta = NaN; sigma = NaN; M_p = NaN; t_s = NaN;
end

if t_baixo <= 0
    if tem_par, t_baixo = max(40, 1.2*t_s); else, t_baixo = 40; end
end
t_b = 0:5*dt:t_baixo;
[phi_degrau,  t_d] = step(G_baixo, t_b);
[phi_impulso, t_i] = impulse(G_baixo, t_b);

% ---- 2.8 Resposta em frequencia (Bode) - pendulo para BAIXO --------------------
[mag, phase] = bode(G_baixo, w);
mag_dB    = 20*log10(squeeze(mag));
phase_deg = squeeze(phase);

polos_reais = sort(abs(real(polos_baixo(abs(imag(polos_baixo)) <= 1e-9))), 'ascend');
if tem_par
    banda   = (w >= w_n/2) & (w <= 2*w_n);
    [pico_dB, i_pico] = max(mag_dB(banda));
    idx_banda = find(banda);
    w_r = w(idx_banda(i_pico));          % frequencia de ressonancia (pico do modulo)
else
    w_r = NaN; pico_dB = NaN;
end
if numel(polos_reais) >= 2
    w_c = polos_reais(1);                % polo eletromecanico do carrinho
    w_e = polos_reais(end);              % polo eletrico (~ R_a/L_a)
else
    w_c = NaN; w_e = NaN;
end

% ---- 2.9 modelo nao linear x linear (pendulo para baixo) ------
if validar_nao_linear
    Vfun  = @(t) V_val;                          % degrau de V_val volts em t = 0
    t_nl  = linspace(0, t_val, 2000);            % grade uniforme de tempo
    opc   = odeset('RelTol',1e-9, 'AbsTol',1e-11, 'MaxStep',t_val/1000);
    x0_nl = [0; 0; pi; 0; 0];                    % repouso com a haste para baixo (theta = pi)
    [~, X_nl] = ode45(@(t,x) dinamica_nao_linear(t,x,par,Vfun), t_nl, x0_nl, opc);
    phi_nl  = X_nl(:,3) - pi;                    % desvio angular phi = theta - pi
    phi_lin = step(V_val*G_baixo, t_nl);         % mesma entrada no modelo linear
    erro_nl = max(abs(phi_nl(:) - phi_lin(:)))/max(abs(phi_lin));
end

%% ========================================================================
%  PARTE 3 - Resumo e graficos
%% ========================================================================

% ---- 3.1 Parametros equivalentes e funcoes de transferencia ---------------------
fprintf('\n=== PARAMETROS EQUIVALENTES (GRUPO 03) ===\n');
fprintf('I_p = %.6g kg*m^2 | M_ref = %.4g kg | M_eq = %.4g kg | I_eq = %.4g kg*m^2\n', I_p, M_ref, M_eq, I_eq);
fprintf('K_f = %.4g N/A | K_v = %.4g V*s/m | Delta = %.4g\n', K_f, K_v, Delta);
fprintf('\nG_cima(s) = Theta/V (coeficientes em potencias decrescentes de s):\n');
fprintf('  num = '); disp(num_cima); fprintf('  den = '); disp(den_cima);
fprintf('G_baixo(s) = Phi/V:\n');
fprintf('  num = '); disp(num_baixo); fprintf('  den = '); disp(den_baixo);
fprintf('Erro relativo max. (espaco de estados x tf): cima = %.2e | baixo = %.2e\n', erro_cima, erro_baixo);

% ---- 3.2 polos ---------------------------------------------------
fprintf('\n=== POLOS: PENDULO PARA CIMA ===\n');   disp(polos_cima);
if n_inst_cima > 0
    fprintf('INSTAVEL: %d polo(s) no semiplano direito.\n', n_inst_cima);
else
    fprintf('Sem polos no semiplano direito.\n');
end
fprintf('\n=== POLOS: PENDULO PARA BAIXO ===\n');  disp(polos_baixo);
if n_inst_baixo == 0
    fprintf('ESTAVEL: todos os polos no semiplano esquerdo (par complexo pouco amortecido).\n');
else
    fprintf('Ha %d polo(s) no semiplano direito.\n', n_inst_baixo);
end

% ---- 3.3 Metricas do modo dominante (pendulo para baixo) -------------------------
fprintf('\n=== METRICAS DO MODO DOMINANTE (PENDULO PARA BAIXO) ===\n');
fprintf('Frequencia natural (w_n):       %.4f rad/s\n', w_n);
fprintf('Frequencia amortecida (w_d):    %.4f rad/s\n', w_d);
fprintf('Amortecimento eq. (zeta):      %.4f\n', zeta);
fprintf('Tempo de acomodacao (2%%):      %.2f s\n', t_s);
fprintf('Sobressinal teorico (2a ord):  %.2f %%\n', M_p);
fprintf('Pico maximo ao degrau (1 V):   %.4f rad (%.2f graus)\n', max(abs(phi_degrau)),  max(abs(phi_degrau))*180/pi);
fprintf('Pico maximo ao impulso:        %.4f rad (%.2f graus)\n', max(abs(phi_impulso)), max(abs(phi_impulso))*180/pi);
fprintf('Valor ao fim da janela (degrau, t = %.0f s): %.4f rad\n', t_d(end), phi_degrau(end));
fprintf('\nFrequencias marcadas no Bode:\n');
fprintf('  w_r (ressonancia)            = %.4g rad/s (pico de %.2f dB)\n', w_r, pico_dB);
fprintf('  w_c (polo eletromecanico)    = %.4g rad/s\n', w_c);
fprintf('  w_e (polo eletrico, ~R_a/L_a)  = %.4g rad/s  (R_a/L_a = %.4g)\n', w_e, R_a/L_a);
fprintf('\nImpulso (pendulo para cima): theta(%.1f s) = %.4g rad  -> diverge (modelo linear)\n', t1(end), theta_imp_cima(end));
if validar_nao_linear
    fprintf('Validacao nao linear x linear (degrau de %.2g V): erro relativo max = %.2e\n', V_val, erro_nl);
end

% ---- 3.4 Topico 2: impulso unitario - pendulo para CIMA ----------------------------
figure('Name', 'Topico 2 - Impulso Unitario (Pendulo para Cima)', 'Color', 'w');
plot(t1, theta_imp_cima*180/pi, 'r-', 'LineWidth', 1.8);
grid on;
title('Resposta ao Impulso Unitario - Pendulo para Cima (\theta = 0)');
xlabel('Tempo (s)');
ylabel('Angulo \theta (graus)');

% ---- 3.5 Estabilidade: mapa de polos e zeros ---------------------------------------
figure('Name', 'Estabilidade - Polos e Zeros', 'Color', 'w');
subplot(1,2,1);
plot(real(polos_cima), imag(polos_cima), 'rx', 'MarkerSize', 10, 'LineWidth', 2); hold on;
plot(real(zero(G_cima)), imag(zero(G_cima)), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
xline(0, 'k:'); yline(0, 'k:'); grid on;
title('Pendulo para CIMA'); xlabel('Real (1/s)'); ylabel('Imaginario (1/s)');
legend('Polos', 'Zero', 'Location', 'best');
subplot(1,2,2);
plot(real(polos_baixo), imag(polos_baixo), 'bx', 'MarkerSize', 10, 'LineWidth', 2); hold on;
plot(real(zero(G_baixo)), imag(zero(G_baixo)), 'bo', 'MarkerSize', 8, 'LineWidth', 1.5);
xline(0, 'k:'); yline(0, 'k:'); grid on;
title('Pendulo para BAIXO'); xlabel('Real (1/s)'); ylabel('Imaginario (1/s)');
legend('Polos', 'Zero', 'Location', 'best');

% ---- 3.6 Topico 4: diagrama de Bode - pendulo para BAIXO -----------------------------
figure('Name', 'Topico 4 - Diagrama de Bode (Pendulo para Baixo)', 'Color', 'w');
subplot(2,1,1);
semilogx(w, mag_dB, 'b-', 'LineWidth', 1.8); grid on; hold on;
xline(w_r, 'r--', sprintf('\\omega_r \\approx %.3g rad/s', w_r), 'LabelVerticalAlignment', 'bottom');
xline(w_c, 'g--', sprintf('\\omega_c \\approx %.3g rad/s', w_c), 'LabelVerticalAlignment', 'bottom');
xline(w_e, 'm--', sprintf('\\omega_e \\approx %.4g rad/s', w_e), 'LabelVerticalAlignment', 'bottom');
title('Diagrama de Bode: \Phi(j\omega) / V_a(j\omega) - Pendulo para Baixo');
ylabel('Magnitude (dB)');
subplot(2,1,2);
semilogx(w, phase_deg, 'b-', 'LineWidth', 1.8); grid on; hold on;
xline(w_r, 'r--'); xline(w_c, 'g--'); xline(w_e, 'm--');
xlabel('Frequencia \omega (rad/s)');
ylabel('Fase (graus)');

% ---- 3.7 Topico 5: resposta no tempo - pendulo para BAIXO -----------------------------
figure('Name', 'Topico 5 - Resposta no Tempo (Pendulo para Baixo)', 'Color', 'w');
subplot(2,1,1);
plot(t_d, phi_degrau*180/pi, 'b-', 'LineWidth', 1.5); grid on;
title('Resposta ao Degrau Unitario (1 V) - Pendulo para Baixo');
ylabel('Angulo \phi (graus)');
subplot(2,1,2);
plot(t_i, phi_impulso*180/pi, 'k-', 'LineWidth', 1.5); grid on;
title('Resposta ao Impulso Unitario - Pendulo para Baixo');
xlabel('Tempo (s)');
ylabel('Angulo \phi (graus)');

% ---- 3.8 Validacao extra: nao linear x linear ---------------------------------------------
if validar_nao_linear
    figure('Name', 'Validacao - Nao linear x Linear (Pendulo para Baixo)', 'Color', 'w');
    plot(t_nl, phi_nl*180/pi, 'b-', 'LineWidth', 1.6); hold on;
    plot(t_nl, phi_lin*180/pi, 'r--', 'LineWidth', 1.6); grid on;
    title(sprintf('Degrau de %.2g V: modelo nao linear x linearizado', V_val));
    xlabel('Tempo (s)'); ylabel('Angulo \phi (graus)');
    legend('Nao linear', 'Linear', 'Location', 'best');
end

%% ========================================================================
%  FUNCOES LOCAIS
%% ========================================================================

function [A, B, C, D] = monta_ss(s, par)
% Espaco de estados linearizado, estados [x; dx; phi; dphi; i_a], entrada V.
    [M_eq, I_eq, m_p, l, g, K_f, K_v, b_c, b_p, R_a, L_a] = deal(par.M_eq, par.I_eq, par.m_p, par.l, par.g, par.K_f, par.K_v, par.b_c, par.b_p, par.R_a, par.L_a);
    Delta = M_eq*I_eq - (m_p*l)^2;
    A = zeros(5,5);
    A(1,2) = 1;
    A(3,4) = 1;
    A(2,2) = -I_eq*b_c/Delta;
    A(2,3) = -(m_p*l)^2*g/Delta;
    A(2,4) =  s*m_p*l*b_p/Delta;
    A(2,5) =  I_eq*K_f/Delta;
    A(4,2) =  s*m_p*l*b_c/Delta;
    A(4,3) =  s*M_eq*m_p*g*l/Delta;
    A(4,4) = -M_eq*b_p/Delta;
    A(4,5) = -s*m_p*l*K_f/Delta;
    A(5,2) = -K_v/L_a;
    A(5,5) = -R_a/L_a;
    B = [0; 0; 0; 0; 1/L_a];
    C = [1 0 0 0 0;      % saida 1: x
         0 0 1 0 0];     % saida 2: phi (ou theta, no pendulo para cima)
    D = [0; 0];
end

function dx = dinamica_nao_linear(t, x, par, Vfun)
% Modelo NAO linear completo. Estados: [x; dx; theta; dtheta; i_a].
    [M_eq, I_eq, m_p, l, g, K_f, K_v, b_c, b_p, R_a, L_a] = deal(par.M_eq, par.I_eq, par.m_p, par.l, par.g, par.K_f, par.K_v, par.b_c, par.b_p, par.R_a, par.L_a);
    x_dot = x(2);  theta = x(3);  theta_dot = x(4);  i_a = x(5);
    M   = [ M_eq,                 m_p*l*cos(theta);
            m_p*l*cos(theta),    I_eq              ];
    rhs = [ K_f*i_a - b_c*x_dot + m_p*l*sin(theta)*theta_dot^2;
            m_p*g*l*sin(theta) - b_p*theta_dot           ];
    acel = M\rhs;                                       % [x''; theta'']
    di_a  = (Vfun(t) - R_a*i_a - K_v*x_dot)/L_a;     % circuito de armadura
    dx  = [x_dot; acel(1); theta_dot; acel(2); di_a];
end