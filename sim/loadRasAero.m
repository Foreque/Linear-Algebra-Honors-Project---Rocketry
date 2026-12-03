function ras = loadRasAero()
% LOADRASAERO  Read both RasAero II exports once; return the drag tables and RasAero's atmosphere.
dataDir = fullfile(fileparts(mfilename('fullpath')), '..', 'data'); % data/ folder, found from this file's location
d = 0.079248;                                             % reference diameter [m]; must match d in simFlight
S = (pi*(d^2))/4;                                         % reference area [m^2]

A_aero = readtable(fullfile(dataDir, "Z2_CD-Mach_Curve_UNMEASURED.CSV"), "VariableNamingRule","preserve"); % aero export
A0 = A_aero(A_aero.Alpha == 0 & A_aero.Mach <= 2.5, :);   % zero angle of attack, Mach range the sim reaches
ras.M_tab     = A0.Mach';                                 % Mach points (row vector)
ras.Cd_tab    = A0.("CD Power-Off")';                     % coast drag; also the truth curve for extraction
ras.Cd_on_tab = A0.("CD Power-On")';                      % boost drag

FS = readtable(fullfile(dataDir, "Z2_FullFlightData.CSV"), "VariableNamingRule","preserve"); % flight sim
[~, iApo] = max(FS.("Altitude (ft)"));                    % row of apogee
t_r   = FS.("Time (sec)");                                % RasAero time stamps [s]
k_r   = find(t_r > 0.3 & (1:height(FS))' < iApo - 200);   % skip liftoff and the last ~2 s before apogee
V_r   = FS.("Velocity (ft/sec)")(k_r-1) * 0.3048;         % speed [m/s] from the PREVIOUS row (RasAero's row offset)
h_r   = FS.("Altitude (ft)")(k_r-1) * 0.3048;             % altitude [m], previous row
M_r   = FS.("Mach Number")(k_r);                          % Mach, this row
D_r   = FS.("Drag (lb)")(k_r) * 4.4482216;                % drag [N], this row
Cd_r  = FS.CD(k_r);                                       % drag coefficient, this row
rho_r = 2*D_r ./ (V_r.^2 * S .* Cd_r);                    % density from D = ½ρV²S·Cd [kg/m^3]
c_r   = V_r ./ M_r;                                       % speed of sound from M = V/c [m/s]
[p_rho, ~, mu] = polyfit(h_r, log(rho_r), 3);             % cubic LS fit of ln(ρ) vs altitude; mu = [mean; std]
p_c   = polyfit((h_r - mu(1))/mu(2), c_r, 2);             % quadratic LS fit of c vs the same scaled altitude
ras.rho = @(zq) exp(polyval(p_rho, zq, [], mu));          % RasAero density at altitude zq [m]
ras.c   = @(zq) polyval(p_c, (zq - mu(1))/mu(2));         % RasAero speed of sound at altitude zq [m]
end