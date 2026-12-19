%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local Function CRB Estimator %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [CRB_tau_single, CRB_D_omega_single, CRB_tau_joint, CRB_D_omega_joint] = run_crb(Tg, g, snr_lin, Ev)

J_tt = (1 / (2 * Tg^2)) + 2 * (g^2) * (Tg^2);
J_ww = (Tg^2) / 2;
J_tw = -g * (Tg^2);

CRB_tau_single = 1 / (snr_lin * Ev * J_tt);
CRB_D_omega_single  = 1 / (snr_lin * Ev * J_ww);

det_J = J_tt * J_ww - J_tw^2;
CRB_tau_joint  = (J_ww / det_J) / (snr_lin * Ev);
CRB_D_omega_joint = (J_tt / det_J) / (snr_lin * Ev);

end
