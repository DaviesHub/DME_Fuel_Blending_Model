function w0 = static_initial_conditions(p, configuration)

    % Default configuration
    if nargin < 2
        configuration = 'methanol_bottom';
    end

    z = p.z(:);

    % Methanol and ethanol layer heights
    h_M = p.h_M;
    h_E = p.h_E;

    % Initialize concentation vector
    w0 = zeros(size(z));

    tol = 1e-10;

    switch configuration

        case 'methanol bottom'

            % Methanol below, ethanol above
            w0(z < h_M) = 1;
            w0(abs(z - h_M) <= tol) = 0.5;

        case 'methanol top'

            % Ethanol below, methanol above
            w0(z >= h_E) = 1;
            w0(abs(z - h_E) <= tol) = 0.5;

        otherwise

            error('Unknown layer configuration.');

    end

end