
function w0 = static_initial_conditions(p)
% Initial methanol concentration distribution

w0 = zeros(p.N, 1);

switch p.layering

    case 'methanol_top'

        z_interface = p.phi_E * p.H;
        w0(p.z >= z_interface) = 1;

    case 'methanol_bottom'

        z_interface = p.phi_M * p.H;
        w0(p.z < z_interface) = 1;

    otherwise

        error('Invalid initial layering configuration.');

end

end