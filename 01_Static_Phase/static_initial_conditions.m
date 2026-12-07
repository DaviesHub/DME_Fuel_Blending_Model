function w0 = static_initial_conditions(p, configuration)

    % Default configuration
    if nargin < 2
        configuration = 'methanol_bottom';
    end

    z = p.z(:);

    % Methanol and ethanol layer heights
    h_M = 0.25 * p.H;
    h_E = 0.75 * p.H;

    w0 = zeros(size(z));
    tol = 1e-10;

    switch configuration

        case 'methanol bottom'

            % Methanol below, ethanol above
            w0(z < h_M - tol) = 1;
            w0(abs(p.z - h_M) <= tol) = 0.5;

        case 'methanol top'

            % Ethanol below, methanol above
            w0(z >= h_E + tol) = 1;
            w0(abs(p.z - h_E) <= tol) = 0.5;

        otherwise

            error('Unknown layer configuration.');

    end

end