function qcl_verify_linkfast()
% Quantum Causality Lab — S4-01: independent execution of linkFAST.m
% This file is original test code; it does not include GPL source files.
% Requirement: addpath(genpath(pwd)) after extracting the academic baseline
% and QETLAB in the MATLAB Online Current Folder.
%
if exist('linkFAST','file') ~= 2
    error('linkFAST.m not found. Extract switch_simulation and use addpath(genpath(pwd)).');
end
if exist('PermuteSystems','file') ~= 2
    error('PermuteSystems.m not found. Extract QETLAB and use addpath(genpath(pwd)).');
end
if exist('opt_args','file') ~= 2
    error('opt_args.m not found. Add the full QETLAB directory to your path.');
end

fprintf('=== QCL Sprint 4: original MATLAB linkFAST cross-check ===\n');
fprintf('linkFAST path: %s\n', which('linkFAST'));
fprintf('PermuteSystems path: %s\n', which('PermuteSystems'));

case_dims = [2 2; 3 3; 2 3];
max_error = 0;
num_tests = 0;
tolerance = 1e-10;

for c = 1:size(case_dims, 1)
    din = case_dims(c, 1);
    dout = case_dims(c, 2);

    if c == 1
        % Qubit amplitude damping (non-unital CPTP map).
        gamma = 0.3;
        kraus = { [1 0; 0 sqrt(1-gamma)], ...
                  [0 sqrt(gamma); 0 0] };
    elseif c == 2
        % Qutrit channel with three Kraus operators.
        k1 = diag([1 sqrt(0.8) sqrt(0.6)]);
        k2 = zeros(3); k2(1,2) = sqrt(0.2);
        k3 = zeros(3); k3(2,3) = sqrt(0.4);
        kraus = {k1, k2, k3};
    else
        % CPTP qubit-to-qutrit channel; non-square Kraus matrices.
        k1 = [1 0; 0 sqrt(0.7); 0 0];
        k2 = [0 0; 0 0; 0 sqrt(0.3)];
        kraus = {k1, k2};
    end

    completeness = zeros(din);
    J = zeros(din*dout);
    omega = reshape(eye(din), [], 1); % |Omega> = sum_i |ii>
    for j = 1:numel(kraus)
        K = kraus{j};
        completeness = completeness + K' * K;
        v = kron(eye(din), K) * omega; % unnormalized input x output Choi
        J = J + v * v';
    end
    assert(norm(completeness - eye(din), 'fro') < tolerance, ...
        'Kraus completeness check failed');

    local_max = 0;
    for k = 1:8
        % Eight physical complex states with nonzero off-diagonal entries.
        ix = (1:din).';
        psi = ix + 1i*(k*ix + 1)./(k + ix + 2);
        psi = psi / norm(psi);
        rho = 0.8*(psi*psi') + 0.2*eye(din)/din;

        % Run the ORIGINAL MATLAB academic routine.
        actual = linkFAST(rho, J, [din dout]);

        % Independent Kraus-rule computation (no linkFAST internals used).
        expected = zeros(dout);
        for j = 1:numel(kraus)
            K = kraus{j};
            expected = expected + K*rho*K';
        end

        err = norm(actual - expected, 'fro');
        if ~isfinite(err) || err > tolerance
            error('FAIL on case %d (%d -> %d), sample %d: error=%.3g', ...
                  c, din, dout, k, err);
        end
        local_max = max(local_max, err);
        max_error = max(max_error, err);
        num_tests = num_tests + 1;
    end
    fprintf('PASS %d -> %d | 8 states | max Frobenius error = %.3e\n', ...
            din, dout, local_max);
end

fprintf('=== PASS: %d/%d tests, global max error = %.3e ===\n', ...
        num_tests, num_tests, max_error);
fprintf('S4-01 executed original linkFAST.m; this checks the state-to-channel scope.\n');
end