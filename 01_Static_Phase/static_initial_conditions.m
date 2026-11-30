function w0 = static_initial_conditions(p, configuration)

    % Default configuration
    if nargin < 2
        configuration = 'methanol_top';
    end

    z = p.z(:);

    % Methanol and ethanol layer heights
    h_M = 0.25 * p.H;
    h_E = 0.75 * p.H;

    w0 = zeros(size(z));

    switch configuration

        case 'methanol_top'

            % Ethanol below, methanol above
            w0(z >= h_E) = 1;

        case 'methanol_bottom'

            % Methanol below, ethanol above
            w0(z < h_M) = 1;

        otherwise

            error('Unknown layer configuration.');

    end

end