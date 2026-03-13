% Rocky_5_closed_loop_poles.m
%
% 1) Symbolically calculates closed loop transfer function of PI disturbannce
% rejection control system for Rocky. 
% No motor model (M =1). With motor model (1st order TF)
%
% 2) Specify location of (target)poles based on desired reponse. The number of
% poles = denominator polynomial of closed loop TF
%
% 3) Extract the closed loop denomiator poly and set = polynomial of target
% poles
%
% 4) Solve for Ki, Kp, Ji, Jp, Ci to match coefficients of polynomials. In general,
% this will be underdefined and will not be able to place poles in exact
% locations. In this case (5th order), the control constants can be found exactly 
%
% 5) Plot impulse response to see closed-loop behavior. 
%
% based on code by SG. last modified 3/8/22 CL

clear all; 
close all;

syms s a b l g Kp Ki Jp Ji Ci   % define symbolic variables

Hvtheta = -s/l/(s^2-g/l);       % TF from velocity to angle of pendulum

K = Kp + Ki/s;                  % TF of the PI angle controller
M = a*b/(s+a);                  % TF of motor (1st order model) 
% M = 1;                        % TF without motor

J = Jp + Ji/s + Ci/s^2;         % TF of controller around motor-combined PI of x and v
Mfb = M/(1+M*J);                % Black's formula to get tf for motor with PI feedback control 

% closed loop transfer function from disturbance d(t)totheta(t)
% Hcloop = 1/(1-Hvtheta*M*K)    % use this for no motor feedback
% with motor feedback
Hcloop = 1/(1-Hvtheta*Mfb*K);    % use this for motor with feedback

pretty(simplify(Hcloop));       % to display the total transfer function

% Substitute parameters and solve
% system parameters
g = 9.81;
l = 0.4797;        %effective length 
a = 18.5559;       %nominal motor parameters
b = 0.0023;        %nominal motor parameters
q = 2.7437;        %angular frequency wd

Hcloop_sub = subs(Hcloop); % sub parameter values into Hcloop

% specify locations of the target poles,
% choose # based on order of Htot denominator
% e.g., want some oscillations, want fast decay, etc. 

% p1 = -1 + 2*pi*i    % dominant pole pair
% p2 = -1 - 2*pi*i    % dominant pole pair 
% p3 = -10
% p4 = -8
% p5 = -8.

sigma_fit = 0.1194; % Decay Rate from measured pendulum data
omega_fit = 4.5206; % Damped frequency from measured pendulum data

p1 = -a/5 + 0.2*omega_fit*i; % Dominant pole pair
p2 = -a/5 - 0.2*omega_fit*i; % Dominant pole pair 
p3 = -a/5;
p4 = -10;                       
p5 = -12;                        

% target characteristic polynomial
% if motor model (TF) is added, order of polynomial will increases
% tgt_char_poly = (s-p1)*(s-p2)*(s-p3)

% check polynomial-expand to fifth order 
tgt_char_poly = (s-p1)*(s-p2)*(s-p3)*(s-p4)*(s-p5);
exp_tgt_char_poly = expand(tgt_char_poly);

% get the denominator from Hcloop_sub
[n d] = numden(Hcloop_sub);

% find the coefficients of the denominator polynomial TF
coeffs_denom = coeffs(d, s);

% divide though the coefficient of the highest power term
coeffs_denom = coeffs(d, s)/(coeffs_denom(end));
% num_coeff_denom = length(coeffs_denom)

% find coefficients of the target charecteristic polynomial
coeffs_tgt = coeffs(tgt_char_poly, s);
% num_coeff_tgt = length(coeffs_tgt)

% for check. reorder the coefficients to match the denomimator polynomial
for ii = 1:length(coeffs_denom)
    reord_coeffs_tgt(ii) = coeffs_tgt(length(coeffs_tgt) + 1 - ii);
end
% check roots of target polynomial-should be same as selected poles
roots_target = vpa(roots(reord_coeffs_tgt),4);

% solve the system of equations setting the coefficients of the
% polynomial in the target to the actual polynomials
solutions = solve(coeffs_denom(1:5) == coeffs_tgt(1:5), Jp, Ji,  Kp, Ki, Ci);

% display the solutions as double precision numbers
Kp = double(solutions.Kp);
Ki = double(solutions.Ki);
Ji = double(solutions.Ji);
Jp = double(solutions.Jp);
Ci = double(solutions.Ci);

%write out denominator polynomial 
aaa = vpa(subs(coeffs_denom),4);

% reorder coefficients for the check polynomial 
for ii = 1:length(coeffs_denom)
    chk_coeffs_denom(ii) = coeffs_denom(length(coeffs_denom) + 1 - ii);
end

% check poles should be same as chosen input poles 
check_closed_loop_poles = vpa (roots(subs(chk_coeffs_denom)), 4);

% write out target polynomial 
% bbb = vpa( expand( (s-check_closed_loop_poles(1))*(s-check_closed_loop_poles(2)) ...
%     *(s-check_closed_loop_poles(3))*(s-check_closed_loop_poles(4)) ...
%     *(s-check_closed_loop_poles(5)) ) )

% Plot impulse and step responses of closed-loop system
    TFstring = char(subs(Hcloop));
    % Define 's' as transfer function variable
    s = tf('s');
    % Evaluate the expression
    eval(['TFH = ',TFstring]);
    figure (1)
    impulse(TFH);   %plot the impulse reponse
    figure(2)
    step(TFH)       %plot the step response

%Plot poles
cl_poles = pole(TFH);
figure(3)
plot(real(cl_poles), imag(cl_poles), 'rx', 'markersize', 10, 'linewidth', 2)
hold on
axis([-16 -0.01 -1 1]);
xline(0, 'k--')
yline(0, 'k--')
xlabel('Re(p) (sec^{-1})')
ylabel('Im(p) (rad/sec)')
title('Closed Loop Pole Locations')
grid on

coeffs_denom_ordered = fliplr(double(subs(coeffs_denom)));
fixed_sum = -coeffs_denom_ordered(2);  % s^4 coefficient (5 poles)
avg_pole = fixed_sum / 5; % -5.0478
disp("avg_pole"); disp(avg_pole) % we used this value to inform our pole locations

%display values for easy troubleshooting
disp("kp is"); disp(Kp);
disp("ki is"); disp(Ki);
disp("Ji is"); disp(Ji);
disp("Jp is"); disp(Jp);
disp("Ci is"); disp(Ci);
disp("avg_pole is"); disp(avg_pole)