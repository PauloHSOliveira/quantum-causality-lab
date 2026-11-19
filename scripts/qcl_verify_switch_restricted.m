function qcl_verify_switch_restricted()
% QCL S4-01B — Independent restricted-switch cross-check in MATLAB Online.
%
% Scope: fixed target input |0>, control input |+>, target output discarded.
% Compares a process tensor linked using the ORIGINAL linkFAST.m against
% direct Kraus simulation of the coherent quantum switch.
% NOT a full control+target Choi test and NOT an FO/QC-CC SDP.
%
% Dependencies: linkFAST.m (mtcq/switch_simulation), QETLAB (MaxEntangled,
% PermuteSystems, PartialTrace), plus QETLAB helper functions.
% Run addpath(genpath(pwd)) after extracting both archives.

required = {'linkFAST', 'MaxEntangled', 'PermuteSystems', 'PartialTrace'};
for t = 1:numel(required)
    if exist(required{t}, 'file') ~= 2
        error('Required function not found: %s. Run addpath(genpath(pwd)).', required{t});
    end
end

fprintf('=== QCL S4-01B: restricted quantum-switch cross-check ===\n');
fprintf('Academic linkFAST: %s\n', which('linkFAST'));
fprintf('QETLAB: %s\n', which('MaxEntangled'));

d = 2;
tol = 1e-10;
ket0 = [1; 0];
ket1 = [0; 1];
ketplus = (ket0 + ket1) / sqrt(2);
phi = sqrt(d) * MaxEntangled(d); % Unnormalized |Omega> in d x d.
assert(norm(phi - reshape(eye(d), [], 1)) < tol);

% Mathematical process tensor for the switch with fixed target input,
% constructed on Ai Ao Bi Bo targetOut controlOut.
% |0>_control: A then B. |1>_control: B then A.
v0 = kron(kron(kron(ket0, phi), phi), ket0) / sqrt(2);
v1 = kron(kron(kron(ket0, phi), phi), ket1) / sqrt(2);
v1 = PermuteSystems(v1, [3 4 1 2 5 6], [d d d d d 2]);
v = v0 + v1;
% Trace away targetOut, keep Ai Ao Bi Bo controlOut.
W = PartialTrace(v * v', 2, [d^4 d 2]);
assert(all(size(W) == [d^4*2, d^4*2]));
assert(norm(W - W', 'fro') < tol);
assert(min(eig((W + W')/2)) > -tol);
assert(abs(trace(W) - d^2) < tol);

I = eye(2);
X = [0 1; 1 0];
Y = [0 -1i; 1i 0];
Z = diag([1 -1]);
H = [1 1; 1 -1] / sqrt(2);
S = diag([1 1i]);
R = diag([1 exp(1i*0.37)]);
gamma = 0.27;
AD = {diag([1 sqrt(1-gamma)]), [0 sqrt(gamma); 0 0]};
DEP = {I/2, X/2, Y/2, Z/2};
channels = {{I}, {H}, {Z}, {S}, AD, DEP, {R*H}, {H*R}};
names = {'I', 'H', 'Z', 'S', 'AD(0.27)', 'D', 'R*H', 'H*R'};

% Pairs include noncommuting unitaries, amplitude damping, depolarizing,
% and a genuinely complex control off-diagonal element.
pairs = [5 7; 7 4; 5 6; 6 5; 2 4; 3 7; 8 2; 4 8];
report_cases = repmat(struct('a','', 'b','', 'frobenius_error',0, ...
    'control_coherence_re',0, 'control_coherence_im',0), size(pairs,1), 1);
maxerr = 0;
complex_cases = 0;

for n = 1:size(pairs, 1)
    ia = pairs(n,1);
    ib = pairs(n,2);
    KA = channels{ia};
    KB = channels{ib};
    JA = local_choi(KA, d);
    JB = local_choi(KB, d);

    % Original academic code, NOT reimplemented here.
    actual = linkFAST(kron(JA, JB), W, [d^4 2]);

    % Independent calculation using coherent-control Kraus operators.
    rhoCT = kron(ketplus * ketplus', ket0 * ket0');
    evolved = zeros(2*d, 2*d);
    P0 = ket0 * ket0';
    P1 = ket1 * ket1';
    for i = 1:numel(KA)
        for j = 1:numel(KB)
            K = kron(P0, KB{j}*KA{i}) + kron(P1, KA{i}*KB{j});
            evolved = evolved + K * rhoCT * K';
        end
    end
    % Independent target partial trace; do not call QETLAB here.
    expected = zeros(2);
    for u = 1:2
        for vctrl = 1:2
            ru = (u-1)*d + (1:d);
            rv = (vctrl-1)*d + (1:d);
            expected(u,vctrl) = trace(evolved(ru,rv));
        end
    end

    err = norm(actual - expected, 'fro');
    if ~isfinite(err) || err > tol
        error('FAIL pair %d (%s,%s): error = %.6e', ...
            n, names{ia}, names{ib}, err);
    end
    assert(norm(actual - actual', 'fro') < tol);
    assert(abs(trace(actual) - 1) < tol);
    assert(min(eig((actual + actual')/2)) > -tol);
    if abs(imag(actual(1,2))) > 1e-8
        complex_cases = complex_cases + 1;
    end
    maxerr = max(maxerr, err);
    report_cases(n).a = names{ia};
    report_cases(n).b = names{ib};
    report_cases(n).frobenius_error = err;
    report_cases(n).control_coherence_re = real(actual(1,2));
    report_cases(n).control_coherence_im = imag(actual(1,2));
    fprintf('PASS %d/8  %-9s / %-9s  error=%.3e  coh=%+.5f%+.5fi\n', ...
        n, names{ia}, names{ib}, err, real(actual(1,2)), imag(actual(1,2)));
end
assert(complex_cases >= 2, 'Expected nontrivial imaginary interference in at least two cases');
fprintf('=== PASS: 8/8 restricted-switch cases, max Frobenius error %.3e ===\n', maxerr);
fprintf('Complex interference cases: %d\n', complex_cases);
fprintf('Scope: fixed target |0>, control |+>, target discarded. NO FO SDP.\n');

% Save reproducible numeric evidence, if MATLAB Drive is writable.
report = struct();
report.schema_version = 'QCL-S4-SWITCH-RESTRICTED-1';
report.scope = 'RESTRICTED_SWITCH_FIXED_TARGET_AND_DISCARDED_TARGET_OUTPUT';
report.result = 'PASS';
report.test_count = size(pairs,1);
report.max_frobenius_error = maxerr;
report.complex_interference_cases = complex_cases;
report.linkfast_path = which('linkFAST');
report.matlab_version = version;
report.cases = report_cases;
report.timestamp = datestr(now, 31);
output = 'qcl_switch_restricted_matlab_report.json';
[fid, msg] = fopen(output, 'w');
if fid < 0
    warning('Report not saved: %s', msg);
else
    fprintf(fid, '%s\n', jsonencode(report));
    fclose(fid);
    fprintf('Report saved: %s\n', output);
end
end

function J = local_choi(Ks, d)
% Input-first, output-second, UNNORMALIZED Choi.
omega = reshape(eye(d), [], 1);
J = zeros(d*d);
complete = zeros(d);
for t = 1:numel(Ks)
    K = Ks{t};
    assert(all(size(K) == [d d]));
    complete = complete + K' * K;
    v = kron(eye(d), K) * omega;
    J = J + v * v';
end
assert(norm(complete-eye(d), 'fro') < 1e-10, 'Invalid Kraus list');
end