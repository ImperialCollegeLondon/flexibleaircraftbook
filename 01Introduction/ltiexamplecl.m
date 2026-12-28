%[text] # Example 1.1 - Flapped Airfoil with vertical displacements
%[text] Flapped airfoil with steady aerodynamic model to demonstrate the three representations of LTI systems. 
%[text] This is a modification of the example in Palacios & Cesnik to include three different feedback gains between the plunge rate and the flap input.
%[text] Written by Rafa Palacios ([r.palacios@imperial.ac.uk](mailto:r.palacios@imperial.ac.uk))
%[text] Latest update: December 2026
close all, clear

% Define coefficients
mu_a_overV=2;  % (\mu_a)/(V)
mu_b=1;
omega_h=4;

% Compute state-space matrices;
A=[[0 1]; [-omega_h^2 -mu_a_overV]];
B=[0; -mu_b];
C=[0 1];     % Output is vertical velocity (plunge rate).
D=0;

% Build state-space system
sys1=ss(A,B,C,D);

% Plot open-loop response
figure(1)
bode(sys1), hold on
figure(2)
impulse(sys1, 4*2*pi/omega_h), hold on

% Loop through different gains
for K=[0.5 2 10]

    % Add feedback
    sys2=K;
    
    sys=feedback(sys1,sys2,+1);

    tf(sys)  % Output transfer function
    figure(1)
    bode(sys), hold on % Compute the frequency-response function 

    figure(2)
    impulse(sys, 4*2*pi/omega_h), hold on  % Compute impulse response for roughly 4 cycles
end
%[text] Plot the frequency response function for the open-loop system and three feedback gains in log scale. Input is the commanded flap deflection and output is the plunge rate $\dot{h}$.
figure (1), legend('Open Loop','K=0.5','K=2','K=10','FontSize',16)
%[text] Plot the impulse response for the open-loop system and three feedback gains. Input is the commanded flap deflection and output is the plunge rate $\dot{h}$.
figure (2), legend('Open Loop','K=0.5','K=2','K=10','FontSize',16)
%[text] Plot eigenvalues of the open and closed-loop systems for varying velocity 
mu_vals=0:0.4:2;
ev_ol=zeros(2,length(mu_vals));
ev_cl=zeros(2,length(mu_vals));
for idx=1:length(mu_vals)
    A_v=[0 1; -omega_h^2 -mu_vals(idx)];
    ev_ol(:,idx)=eig(A_v);
    ev_cl(:,idx)=eig(A_v+B*C);  % Positive feedback with K=1
end
figure(3)
plot(real(ev_ol(:)),imag(ev_ol(:)),'ko'), hold on  % Circles for open-loop
plot(real(ev_cl(:)),imag(ev_cl(:)),'bx')           % Crosses for closed-loop
grid on
xlabel('Re(\lambda)'), ylabel('Im(\lambda)')
legend('Open-loop','Closed-loop (K=1)')


%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline","rightPanelPercent":13.4}
%---
