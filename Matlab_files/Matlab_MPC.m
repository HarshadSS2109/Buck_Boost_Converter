%% mpc_init.m  -  run BEFORE simulating the Simulink model
% Builds all matrices for the MPC inside the MATLAB Function block
% (offset-free MPC, augmented incremental model, Hildreth QP solver).
% Result: struct P (block parameter) and Ts (block sample time).

clear P

%% Plant parameters
Vin = 12;  L = 1.8e-3;  RL = 0.1;  C = 47e-6;  fsw = 50e3;   % converter
Ra = 3.9;  La = 1e-3;   k = 0.069; J = 1e-5;   b = 1e-5;     % motor

%% Operating point (linearisation point) at 3000 rpm
w0  = 3000*2*pi/60;
ia0 = b*w0/k;
v0  = k*w0 + Ra*ia0;
D0  = fzero(@(D) D*Vin - (1-D)*v0 - RL*ia0/(1-D), v0/(Vin+v0));
iL0 = ia0/(1-D0);

%% Linearised model, x = [iL; v; ia; w], u = d
A = [-RL/L,     -(1-D0)/L,  0,       0;
     (1-D0)/C,   0,        -1/C,     0;
     0,          1/La,     -Ra/La,  -k/La;
     0,          0,         k/J,    -b/J];
B = [(Vin+v0)/L; -iL0/C; 0; 0];

Ts  = 100e-6;                                   % 100 us (every 5 PWM periods)
sd  = c2d(ss(A, B, eye(4), zeros(4,1)), Ts);
Ad  = sd.A;  Bd = sd.B;

%% MPC settings (tuning knobs)
Np    = 80;        % prediction horizon
Nc    = 4;         % control horizon
rw    = 0.1;       % weight on duty changes (bigger = smoother/slower)
ws    = 400;       % speed scaling [rad/s] (speed is normalised by ws)
umin  = 0.05;  umax  = 0.80;    % duty limits
dumin = -0.02; dumax = 0.02;    % duty change per sample
Imax  = 3;         % inductor current limit [A]
Ncon  = 10;        % number of predicted steps on which Imax is enforced

%% Augmented model: xe = [dx(k); w(k)/ws; iL(k)]
Cw = [0 0 0 1/ws];
Ci = [1 0 0 0];
Ae = [Ad,      zeros(4,2);
      Cw*Ad,   1, 0;
      Ci*Ad,   0, 1];
Be = [Bd; Cw*Bd; Ci*Bd];
Cwe = [zeros(1,4) 1 0];
Cie = [zeros(1,4) 0 1];

%% Prediction matrices  Y = F*xe + Phi*dU
Fw = zeros(Np,6);  Fi = zeros(Np,6);
hw = zeros(Np,1);  hi = zeros(Np,1);
Apow = eye(6);
for j = 1:Np
    hw(j) = Cwe*Apow*Be;           % C*A^(j-1)*B
    hi(j) = Cie*Apow*Be;
    Apow  = Ae*Apow;               % A^j
    Fw(j,:) = Cwe*Apow;
    Fi(j,:) = Cie*Apow;
end
Phiw = zeros(Np,Nc);  Phii = zeros(Np,Nc);
for j = 1:Np
    for i = 1:min(j,Nc)
        Phiw(j,i) = hw(j-i+1);
        Phii(j,i) = hi(j-i+1);
    end
end

%% QP:  min 0.5*dU'*E*dU + dU'*Fq   s.t.  M*dU <= gamma
E    = 2*(Phiw.'*Phiw + rw*eye(Nc));
Einv = inv(E);
Lt   = tril(ones(Nc));
M    = [eye(Nc); -eye(Nc); Lt; -Lt; Phii(1:Ncon,:)];

%% Pack everything the block needs (all sizes fixed)
P.Fw     = Fw;
P.Phiw2T = 2*Phiw.';                                    % Nc x Np
P.Fic    = Fi(1:Ncon,:);
P.Einv   = Einv;
P.M      = M;
P.H      = M*Einv*M.';
P.EinvMt = Einv*M.';
P.onesNp = ones(Np,1);
P.gdu    = [dumax*ones(Nc,1); -dumin*ones(Nc,1)];       % rate limits
P.gu     = [umax*ones(Nc,1);  -umin*ones(Nc,1)];        % duty limits
P.su     = [ones(Nc,1); -ones(Nc,1)];                   % u_prev shift
P.Imax   = Imax;
P.ws     = ws;
P.umin   = umin;
P.umax   = umax;

fprintf('MPC ready: Ts = %g us, D0 = %.3f, v0 = %.2f V\n', Ts*1e6, D0, v0);