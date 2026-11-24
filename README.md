# Quantum Causality Lab — Scientific Core

**Version:** `0.4.25a1` — interval reconstruction and guarded ABAB dual certificate verification.
**Contrato científico:** `QCL-MATH-001/v0.2.1`.
**Estado:** Sprints 4.4–4.7: benchmarks de dois slots e separação adaptativo/paralelo; Sprints 4.8–4.10: capacidade de quatro slots, ligações estruturadas e eliminação exata de prefixos. **Sprint 4.11:** teorema de simetrização SU(2) para a viabilidade FO universal exata com ruído despolarizante fixo e switch CT coerente; bloco PSD terminal 4096×4096 passa para seis setores de dimensões 168, 360, 300, 140, 36, 4 (268.736 variáveis em vez de 16.777.216), com 42 testes locais PASS. **Sprint 4.12:** base Schur completa de dez spins validada; ligação e adjunto em seis setores para quatro slots com referência independente física; restrições causais reduzidas validadas para 1–2 slots e SDP sintético comparativo de 1 slot preparado. 41 testes locais PASS; conic solve precisa rodar no Mac. **O operador causal reduzido FO4 e os SDPs de calibração estão implementados; ainda não há SDP QCS-01 nem conclusão FO/MIX/QC-CC.**

## Research status — Sprint 4.25 (2026-11-24)

S4.24 Mac: 29 tests passed; intensive 6000-step ABAB search with eight orbit representatives at eta=lambda=1/2 returned a positive raw numerical margin 0.02700562743218643 (normalized 0.06869627236660876), independently replayed numerically. This is not a rigorous certificate.

S4.25 adds a separate guarded verification path: exact indexed quaternion lifts, rational-radical CG construction, interval Choi/switch and causal adjoint reconstruction, and six verified positive congruences with a common dyadic shift. All proof acceptance inequalities use Arb outward-rounded bounds; float eigenvectors only propose a congruence. A successful verification would exclude ABAB at the fixed noise point, assuming the established exact reduction. Other orders, MIX and QC-CC remain open. New interval tests and full witness verification are pending on Mac; no certificate is yet claimed. [Sprint 4.25](docs/SPRINT-4.25-BALL-CERTIFICATION.md). QCS-01 UNKNOWN.

## Research status — Sprint 4.24 (2026-11-24)

S4.23 Mac: 22 tests passed. Three 100-step ABAB eight-pair experiments, eta=lambda=1/2, produced max (switch, causal) residuals (0.204904, 2.872396), (0.738106, 0.279319), and (0.341286, 1.648172). No separation or causal witness for the target.

S4.24 adds an augmented-Lagrangian method for the causal equalities with inner Frank–Wolfe on the PSD weighted-trace slice, adaptive rho, numerical separation estimates, verified S4.23 warm starts, and independent replay of initial/final iterates and best dual direction. The controlled first experiment uses eight pairs, five outer rounds, and 20 inner steps per round. New tests and execution remain pending on the Mac. [Sprint 4.24](docs/SPRINT-4.24-AUGMENTED-LAGRANGIAN.md). QCS-01 UNKNOWN.

## Research status — Sprint 4.23 (2026-11-24)

S4.22 Mac validation: 16/16 tests across S4.21–4.22; intensive ABAB search completed 1,600 iterations, eight cuts, 77 eligible orbit pairs in 70.16 s, with best numerical margin 0 and independent numerical recomputation. This is inconclusive.

S4.23 uses Frank–Wolfe residual minimization on the weighted-trace PSD slice, full matrix equalities per selected orbit, optional causal-stage scaling and bounded kernel caching. Signed numerical lower estimates and primal residuals are recorded; SHA-bound iterates permit separate recomputation. No rigorous infeasibility or exact feasibility claim, no conic solver. New tests and runtime experiment pending on Mac. [Sprint 4.23](docs/SPRINT-4.23-TRACE-SLICE-FW.md). QCS-01 UNKNOWN.

## Research status — Sprint 4.22 (2026-11-24)

Sprint 4.21 Mac validation: 8/8 tests passed. ABAB one-cut relaxation canonicalized with SCS without solving: A shape 581193×268736, 898116 nonzeros, sampled peak 659.59 MiB, total 50.42 s. No full switch SDP or feasibility result.

Sprint 4.22 implements bounded adaptive necessary scalar cuts and projected subgradient ascent on the trace-normalized spectral dual margin. The largest spectral block is 360×360; no full equality matrix or conic solve. A positive numerical margin is only a candidate requiring rigorous coefficient/eigenvalue bounds; a nonpositive margin does not establish feasibility. JSON and SHA-bound NPZ multipliers support a separate no-optimizer recomputation. New tests pending on the Mac. [Sprint 4.22](docs/SPRINT-4.22-ADAPTIVE-DUAL-SEARCH.md). QCS-01 UNKNOWN.

## Research status — Sprint 4.21

The official first QCS noise point is eta=lambda=1/2. For covariant FO combs, simultaneous A5 conjugation reduces the full 60x60 product grid to 77 exact pair orbits (Burnside + exact Q(sqrt5) partition). The existing frozen 35x35 basis proves the continuous equality equivalence under the established hypotheses. The streamed joint causal/switch operator avoids the ~39.5 GiB dense real equality matrix. A bounded conic model imposes six PSD blocks, all causal stages and up to eight necessary scalar cuts. Optional guarded canonicalization does not solve the relaxation. No complete conic SDP or feasibility certificate; FO/MIX/QC-CC remain UNKNOWN. Independent numerical orbit count confirmed; full-checkout regression and canonicalization pending on Mac. [Sprint 4.21](docs/SPRINT-4.21-A5-ORBIT-FEASIBILITY.md).

## Research status — Sprints 4.17–4.20 (2026-11-21)

The repo now contains: [4.17 physical switch/FO4 link](docs/SPRINT-4.17-SWITCH-FO4-LINK.md), [4.18 lazy affine per-pair equality + adjoint](docs/SPRINT-4.18-AFFINE-FO4-EQUALITY.md), [4.19 frozen 35×35 exact equality basis gate](docs/SPRINT-4.19-UNIVERSAL-EQUALITY-BASIS.md), and [4.20 six independent fixed-order feasibility specifications](docs/SPRINT-4.20-SIX-ORDER-FO-FEASIBILITY.md). **All six QCS-01 FO feasibility instances are UNKNOWN: no 1,225-pair conic solver or primal/dual feasibility certificate exists. MIX/QC-CC remain unimplemented.** The candidate one-pair diagnostics do not prove FO impossibility. New implementation tests were run locally (26 passed; one full-checkout basis integration test requires the original basis source).

External Mac/Colab reports after S4.15/S4.16 implementation: Clarabel FO4 stopped at a 6,144 MiB sampled-RSS threshold; SCS-indirect FO4 reached solver start but stopped at 600 s (peak sampled 1,562.44 MiB). Neither yielded a solver witness. Independently, the analytic S4.14 calibration witness attains 16 with numerical causal residual ~9.42e-16. **This is a calibration, NOT QCS-01.**

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest \
  tests/test_qcs01_switch_fo4.py tests/test_qcs01_fo4_pair_operator.py \
  tests/test_qcs01_universal_switch_basis.py tests/test_qcs01_fo4_six_orders.py -q
OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_universal_basis_gate.py
OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_six_orders.py
```

## Historical status — Sprint 4.16

A Sprint 4.16 introduz um runner **SCS de sistema linear indireto**, protegido por duas flags de autorização, watchdog de RAM e tempo, checkpoints e verificador independente. A canonicalização FO4 com SCS foi validada no Mac (`581192×268736`, 864272 não nulos, pico amostrado 648,45 MiB); FO1/FO2 tiveram validação numérica de SCS e Clarabel, mas **a solução FO4 por SCS ainda não foi executada**. Os 42 testes novos mais 34 de regressão passaram localmente (76/76). [Procedimento da Sprint 4.16](docs/SPRINT-4-FO4-SCS-INDIRECT-EXPERIMENT.md). **QCS-01 UNKNOWN.**

## Sprint 4.15 — Guarded Clarabel solver

A Sprint 4.13 implementou o mapa causal SU(2) de quatro slots; a 4.14 validou um objetivo não constante com ótimo analítico 16 e a canonicalização FO4 no Colab, **sem executar o solver**.

A Sprint 4.15 adicionou um runner de **solução FO4 isolada e explicitamente autorizada**. O padrão não inicia solver; os dois argumentos `--allow-fo4-solve --acknowledge-high-memory-risk` são obrigatórios. A execução possui watchdog de RSS/tempo, checkpoints, testemunhas NPZ com hash SHA-256 e verificação independente de causalidade/PSD/objetivo. **34 testes solver-free PASS; nenhum solver FO4 executado nesta sprint.**

Veja [procedimento, limites de recursos e reprodução](docs/SPRINT-4-FO4-GUARDED-CLARABEL-SOLVE.md). **FO/MIX/QC-CC/QCS-01 permanecem UNKNOWN.**

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_guarded_solver.py -q
OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_guarded_solver.py --output evidence/colab-fo4-guarded-preflight.json
OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_guarded_solver.py evidence/colab-fo4-guarded-preflight.json
```

O Quantum Causality Lab investiga recursos necessários para simular processos quânticos com controle da ordem causal. Nesta versão, o escopo é um núcleo de canais executável e verificável; não é uma implementação de QC-CC geral nem uma prova sobre tempo ou causalidade fundamental.


### Hotfix 0.4.6a2 — status do solver Clarabel

O Clarabel pode retornar `primal=optimal` e `dual=optimal_inaccurate`. Isso não basta para rejeitar ou aceitar uma solução: a execução agora aceita esses dois status **somente quando** as matrizes primal e dual passarem no verificador independente de PSD, três causalidades, gap e objetivo analítico com tolerância `2e-6`. O relatório distingue `NUMERIC_VALIDATED_CVXPY_CONIC_SOLVER_INACCURATE; NOT_QCS01`. Continua não sendo certificado rigoroso. A execução real após o hotfix ainda está pendente no Mac.

## Sprint 4.12 — Schur de dez spins, link FO4 reduzido e SDP de calibração (0.4.12a1)

A **base unitária completa de Clebsch–Gordan para dez spins** foi implementada e testada em NumPy. A ligação de quatro canais Choi e seu adjunto Hilbert–Schmidt atuam agora **diretamente sobre os seis blocos** (dimensões 168, 360, 300, 140, 36, 4), sem materializar a matriz terminal `4096×4096`.

- [Equações, testes físicos, recursos, limitações e comandos](docs/SPRINT-4-FO4-SU2-REDUCED-LINK-AND-CONIC.md).
- `src/qclab/qcs01_su2_reduced.py`: base física SU(2) (fundamental/antifundamental), lift/extração pequena, PSD blocado, link/adjunto de quatro slots e duas estratégias FO realizáveis, com controle coerente e com saída despolarizada.
- `src/qclab/qcs01_su2_reduced_sdp.py`: **primeiro SDP de calibração SU(2)**, um slot com controle+alvo CT: comparação de um objetivo sintético invariante entre cone FO completo e três blocos reduzidos `8×8,12×12,4×4`. Solver conic externo ainda **não executado**.
- `scripts/run_qcs01_su2_reduced.py` / `verify_qcs01_su2_reduced.py`: testes de seis ordens, base de dez spins, link, adjunção e auditoria com hashes SHA-256.
- `scripts/run_qcs01_su2_reduced_sdp.py` / `verify_qcs01_su2_reduced_sdp.py`: canonicalização/solve CVXPY+Clarabel opcionais, testemunhas numéricas e verificador independente sem solver.
- `tests/test_qcs01_su2_reduced.py`: **41 testes locais aprovados** sem CVXPY; no Mac o teste conic integrado é opt-in.

**Resultados locais:** gram CG dez-spin ~`1,27e-14`, erro máximo das seis ordens FO coerentes ~`4,44e-15`, erro HS do adjunto ~`1,79e-15`, RSS cumulativo ~`204 MiB` (ambiente isolado). São métricas da rede tensorial, **não** de otimização de 4 slots.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_qcs01_su2_reduced.py -q
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_reduced.py --output evidence/qcs01-su2-reduced-link-local.json
.venv312/bin/python scripts/verify_qcs01_su2_reduced.py evidence/qcs01-su2-reduced-link-local.json
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_reduced_sdp.py --solver CLARABEL --dry-run --output evidence/qcs01-su2-fo1-capacity-local.json
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_reduced_sdp.py --solver CLARABEL --output evidence/qcs01-su2-fo1-conic-clarabel-local.json
.venv312/bin/python scripts/verify_qcs01_su2_reduced_sdp.py evidence/qcs01-su2-fo1-conic-clarabel-local.json
```

**Escopo científico:** a ligação FO4 está implementada no comutante; o operador causal FO4 e seu SDP reduzido completo ainda não estão. **0/1225 pares QCS-01 resolvidos; QCS-01 UNKNOWN.**

## Sprint 4.11 — redução por simetria SU(2) de FO universal exato (0.4.11a1)

A família contínua de canais qubit `(1−eta) Ad_U + eta D` (ruído despolarizante **fixo** por caixa) e o alvo de switch CT são covariantes sob conjugação simultânea de `U,V` por `G∈SU(2)`. O comb FO transformado preserva causalidade e PSD; a integral de Haar permite restringir a um processo **invariante** sem alterar a resposta de **viabilidade exata universal** de cada ordem FO.

- [Prova, fórmulas de covariância, multiplicidades e limites](docs/SPRINT-4-FO4-SU2-COVARIANCE.md).
- `src/qclab/qcs01_su2_covariance.py`: Choi/Kraus, quantum switch covariante, SU(2) e pseudo-realidade de qubit, multiplicidades de spin, referência Clebsch–Gordan pequena.
- `scripts/run_qcs01_su2_covariance.py` e `scripts/verify_qcs01_su2_covariance.py`: ensaios determinísticos, SHA-256 de fontes, relatório de erros e verificação sem solver.
- `tests/test_qcs01_su2_covariance.py`: 42 testes locais aprovados.
- [Inventário simbólico de setores](evidence/qcs01-su2-covariance-symbolic-reference.json).

**Redução exata de parâmetros de processo covariantes:** `4096×4096 → [168,360,300,140,36,4]`; `16.777.216 → 268.736` parâmetros Hermitianos reais (**98,3982%**). O cone reduzido **ainda não foi conectado às igualdades causais nem aos 1.225 testes**. A base congelada de 35 rotações não é assumida invariante: para igualdade exata, é necessária a extensão à família contínua via certificado de base; para **minimax aproximado somente na malha finita**, a simetria não está justificada. **QCS-01 permanece UNKNOWN**.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_qcs01_su2_covariance.py -q
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_covariance.py --output evidence/qcs01-su2-covariance-local.json
.venv312/bin/python scripts/verify_qcs01_su2_covariance.py evidence/qcs01-su2-covariance-local.json
```

## Sprint 4.10 — eliminação exata de prefixos FO4 e adjunto de causalidade (0.4.10a1)

Demonstramos por identidades de traço parcial que uma **única matriz terminal PSD** W, com quatro prefixos recuperados por traços parciais normalizados, é **exatamente equivalente** às cinco variáveis do comb determinístico FO completo, **sem restringir memória quântica**.

- [Prova de equivalência, mapa causal A, adjunto A*, limites e reprodução](docs/SPRINT-4-FO4-TERMINAL-ELIMINATION.md).
- `src/qclab/qcs01_fo4_terminal_elimination.py`: operador linear de causalidade (em instâncias densas pequenas), reconstrução exata dos prefixos, adjunto complexo e gate de tamanho do terminal.
- `scripts/run_qcs01_fo4_terminal_elimination.py` / `scripts/verify_qcs01_fo4_terminal_elimination.py`: cinco instâncias pequenas, verificação solver-free de identidade de adjunção, testes de causalidade e rejeição de evidência adulterada, SHA-256 de código.
- `tests/test_qcs01_fo4_terminal_elimination.py`: **38 testes locais PASS, 1 teste de integração com o código de capacidade antigo ignorado apenas no ambiente isolado**.
- [Referência simbólica congelada](evidence/qcs01-fo4-terminal-elimination-symbolic-reference.json).

**Redução real, por ordem FO CT de quatro slots:** `17.056.832 → 16.777.216` variáveis Hermitianas reais (−279.616; **−1,6393%**). O bloco PSD dominante continua **4096×4096**; as 1.118.480 entradas brutas de causalidade continuam necessárias. **Gate BLOCKED**. Nenhum SDP/canonicalização do QCS-01 foi executado, e nem MIX nem QC-CC foram implementados.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_qcs01_fo4_terminal_elimination.py -q
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_fo4_terminal_elimination.py --max-hilbert-dim 256 --ram-budget-gib 8 --output evidence/qcs01-fo4-terminal-elimination-local.json
.venv312/bin/python scripts/verify_qcs01_fo4_terminal_elimination.py evidence/qcs01-fo4-terminal-elimination-local.json
```

## Sprint 4.9 — ligação estruturada FO4 e adjunto (0.4.9a1)

Implementação de uma **subfamília física de circuitos FO com memória qubit**, preservando coerentemente o qubit de controle nos quatro slots, e um **kernel de adjunto do link linear completo** que permite consulta por entrada sem alocar o terminal 4096×4096.

- [Modelo, equações do forward/adjunto, limitações e instruções de reprodução](docs/SPRINT-4-FO4-STRUCTURED-LINK.md).
- `src/qclab/qcs01_fo4_structured_link.py`: contração tensorial Choi de quatro slots; cinco canais CPTP locais 16×16; controle CT por memória; linearidade por slot; kernel adjunto, gate de intermediários.
- `scripts/run_qcs01_fo4_structured_link.py` e `scripts/verify_qcs01_fo4_structured_link.py`: benchmarks das seis ordens AABB/ABAB/ABBA/BAAB/BABA/BBAA, erros contra circuito unitário independente, adjunção Hilbert–Schmidt, hashes de fonte, RSS e bloqueio de falsas conclusões.
- `tests/test_qcs01_fo4_structured_link.py`: 30 testes locais PASS (simulações de canais unitários e ruidosos, identidades complexas e testes adversariais).

**Atenção à validade científica:** `FourSlotMemoryCircuit` **não parametriza o cone completo FO**, e um adjunto de acesso preguiçoso **não é um solver SDP matrix-free**. O experimento não aplica os 1.225 pares da base, não canonicaliza nenhum SDP e **não resolve QCS-01**.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_qcs01_fo4_structured_link.py -q
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_fo4_structured_link.py --output evidence/qcs01-fo4-structured-link-local.json
.venv312/bin/python scripts/verify_qcs01_fo4_structured_link.py evidence/qcs01-fo4-structured-link-local.json
```

## Sprint 4.8 — preflight FO do QCS-01 com quatro slots (0.4.8a1)

O escopo volta ao **quantum switch com controle e alvo preservados**, quatro consultas físicas com tipos **AABB, ABAB, ABBA, BAAB, BABA e BBAA**, e base exata de **35×35 pares congelados**.

- [Formulação, dimensões, limites e próximos portões](docs/SPRINT-4-FO4-SIX-ORDERS-PREFLIGHT.md).
- `src/qclab/qcs01_fo4_preflight.py`: inventário simbólico independente, rótulos físicos e ligação de quatro Chois de qubit para testes de multilinearidade; nenhuma alocação do comb CT terminal denso.
- `scripts/run_qcs01_fo4_preflight.py` / `scripts/verify_qcs01_fo4_preflight.py`: relatório reproduzível com hashes SHA-256, capacidade e revisão fail-closed, sem CVXPY.
- `tests/test_qcs01_fo4_preflight.py`: 23 testes locais aprovados, 1 integração com o módulo antigo `fo_capacity` ignorada no ambiente isolado; a integração deverá rodar no checkout completo.
- [Transcrição do resultado externo da Sprint 4.7](evidence/fo-two-slot-noisy-separation-console-user-run.json), **somente console**, sem os bytes da testemunha completa.

**Por ordem FO:** cinco blocos PSD de dimensões `[8,32,128,512,4096]`, **17.056.832 parâmetros Hermitianos reais**, **1.118.480 igualdades causais brutas** e **313.600 entradas de igualdade para 1.225 pares**. Os valores brutos dos cinco blocos ocupariam cerca de **260,27 MiB**, mas canonicalização e solver não foram medidos nessa escala. **Gate BLOCKED nas seis ordens**. Bloqueio de execução é **diferente de inviabilidade matemática**.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_qcs01_fo4_preflight.py -q
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_fo4_preflight.py --ram-budget-gib 8 --output evidence/qcs01-fo4-six-orders-preflight-local.json
.venv312/bin/python scripts/verify_qcs01_fo4_preflight.py evidence/qcs01-fo4-six-orders-preflight-local.json
```

**FO = união das seis ordens, MIX = envoltório convexo, QC-CC = modelo histórico distinto. Nenhuma dessas classes foi resolvida para QCS-01.**

## Sprint 4.7 — separação causal sequencial vs paralelo (0.4.7a1)

Para **duas consultas à mesma caixa qubit ruidosa**, foi construída uma instância CPTP **dependente da entrada, com coerência e não comutatividade operacional**, na qual uma estratégia sequencial adaptativa é rigorosamente superior à **melhor** estratégia paralela quântica (incluindo emaranhamento e POVMs conjuntas).

- [Prova e comandos](docs/SPRINT-4-FO-TWO-SLOT-NOISY-SEPARATION.md)
- [Certificado exato](evidence/fo-two-slot-noisy-separation-exact-certificate.json)
- `src/qclab/fo_two_slot_noisy_separation.py`: benchmark racional, certificado dual paralelo **no cone Hermitiano completo**, continuidade em norma diamante e SDPs primal/dual sequencial e paralelo.
- `scripts/run_fo_two_slot_noisy_separation.py` / `scripts/verify_fo_two_slot_noisy_separation.py`: quatro problemas conic reais, verificador de resultados e hashes de fonte.
- `tests/test_fo_two_slot_noisy_separation.py`: 23 testes novos. Integrado aos benchmarks prévios: **87 testes locais aprovados** neste ambiente sem CVXPY. No Mac, teste conic explícito no runner e não na suíte de testes, salvo `QCL_RUN_CONIC_IN_TESTS=1`.

**Intervalo certificado, independente do solver:**

```text
p_seq(known policy on noisy channels) = 13428173 / 16777216 ≈ 0.80038148
p_parallel^*(same noisy channels) <= 101 / 128 = 0.78906250
p_sequential^* - p_parallel^* >= 189901 / 16777216 ≈ 0.01131898
```

**Essa separação já é provada para a tarefa declarada**, mas as **quatro execuções CVXPY/Clarabel** permanecem pendentes no Mac. O ganho provado decorre de adaptação clássica robusta, não de vantagem de ordem indefinida nem da necessidade de coerência quântica. **QCS-01 continua em aberto.**

## Sprint 4.6 — canais unitários não substitutivos (0.4.6a1)

Esta etapa verifica que o comb de dois slots pode **preservar e reutilizar coerentemente o estado de entrada**, ao contrário dos canais de substituição. As hipóteses são `Id` e `Rz(pi/3)` e **ambos os usos consultam o mesmo canal desconhecido**.

- [Documentação matemática e comandos](docs/SPRINT-4-FO-TWO-SLOT-UNITARY-SDP.md).
- [Referência analítica e causal, sem execução cônica](evidence/fo-two-slot-unitary-analytic-reference.json).
- `src/qclab/fo_two_slot_unitary_sdp.py`: construção física do comb causal, objetivo de ligação Choi complexo, primal/dual Hermitianos e limite geométrico Bures.
- `scripts/run_fo_two_slot_unitary_sdp.py` / `scripts/verify_fo_two_slot_unitary_sdp.py`: canonicalização e verificação solver-free de PSD, causalidade e gaps.
- `tests/test_fo_two_slot_unitary_sdp.py`: 25 testes novos. Três suítes de dois slots: 61 testes locais aprovados.

**Ótimo exato da tarefa**: `(2+sqrt(3))/4 ≈ 0.933012701892`; uma consulta = `0.75`; duas consultas paralelas com entrada Bell também atingem o ótimo. Portanto **não foi encontrada vantagem adaptativa sobre todo protocolo paralelo**. A identidade comuta com a rotação: o par **não** contém dois canais não comutativos. QCS-01 continua `UNKNOWN`.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_unitary_sdp.py --solver CLARABEL --dry-run --output evidence/fo-two-slot-unitary-capacity-local.json
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_unitary_sdp.py --solver CLARABEL --output evidence/fo-two-slot-unitary-clarabel-local.json
.venv312/bin/python scripts/verify_fo_two_slot_unitary_sdp.py evidence/fo-two-slot-unitary-clarabel-local.json
```

**Execução conic SDP real ainda pendente em Mac externo**; o resultado ótimo analítico é independente do solver.

## Sprint 4.5 — comb de dois slots não comutativos (0.4.5a1)

O solver CVXPY/Clarabel mantém **três restrições causais**, um processo final 32×32 Hermitiano geral e o dual completo. As duas consultas usam o **mesmo canal de substituição desconhecido**, com estados de saída não comutativos.

- [Derivação completa, prova de ótimo de Helstrom e execução no Mac](docs/SPRINT-4-FO-TWO-SLOT-NONCOMMUTING-SDP.md)
- [Referência numérica analítica independente do solver](evidence/fo-two-slot-noncommuting-analytic-reference.json)
- `src/qclab/fo_two_slot_noncommuting_sdp.py`: problema Choi, estratégia causal de memória quântica e testemunhas primal/dual analíticas, inclusive transposição correta para matrizes complexas.
- `tests/test_fo_two_slot_noncommuting_sdp.py`: 20 testes locais aprovados, incluindo testes adversariais.
- `scripts/run_fo_two_slot_noncommuting_sdp.py` e `scripts/verify_fo_two_slot_noncommuting_sdp.py`: canonicalização `--dry-run`, execução conic real e verificação independente sem solver.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_fo_two_slot_noncommuting_sdp.py -q
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_noncommuting_sdp.py --solver CLARABEL --dry-run --output evidence/fo-two-slot-noncommuting-capacity-local.json
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_noncommuting_sdp.py --solver CLARABEL --output evidence/fo-two-slot-noncommuting-clarabel-local.json
.venv312/bin/python scripts/verify_fo_two_slot_noncommuting_sdp.py evidence/fo-two-slot-noncommuting-clarabel-local.json
```

**Teorema analítico da tarefa restrita:** ótimo com duas consultas = `1/2 + ||ρ0⊗ρ0−ρ1⊗ρ1||_1/4 ≈ 0.806941402693`; POVM diagonal na base computacional = `0.695`. A diferença **não é vantagem de ordem indefinida**. A execução CVXPY/Clarabel desta nova instância **ainda não foi realizada**.

## Sprint 4 — comb causal de dois slots (0.4.4a1)

- [Formulação primal/dual, certificado de 15/16 e instruções de capacidade](docs/SPRINT-4-FO-TWO-SLOT-CAUSAL-SDP.md).
- `src/qclab/fo_two_slot_sdp.py`: três blocos PSD Hermitianos de 32×32, 8×8 e 2×2, três igualdades causais e dual completo.
- `scripts/run_fo_two_slot_sdp.py`: canonicalização `--dry-run` e execução real CVXPY/Clarabel no Mac.
- `scripts/verify_fo_two_slot_sdp.py`: reconstrução e verificação independente sem solver.
- `tests/test_fo_two_slot_sdp.py`: 16 testes locais aprovados.
- [Certificado racional exato](evidence/fo-two-slot-exact-certificate.json): `primal = dual = 15/16`, `gap=0`, benchmark de segunda entrada fixa `7/8`.

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_sdp.py \
  --solver CLARABEL --dry-run --output evidence/fo-two-slot-capacity-local.json
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_sdp.py \
  --solver CLARABEL --output evidence/fo-two-slot-clarabel-local.json
.venv312/bin/python scripts/verify_fo_two_slot_sdp.py evidence/fo-two-slot-clarabel-local.json
```

**Escopo:** discriminação de dois canais clássicos com comb quântico geral e ordem A→B, não quantum switch nem QCS-01. A execução cônica de dois slots ainda precisa ser validada externamente.

## Sprint 4 — primeiro comb quântico causal (0.4.3a1)

- [Formulação primal/dual, certificado racional e passos para execução externa](docs/SPRINT-4-ONE-SLOT-CAUSAL-SDP.md)
- `src/qclab/fo_one_slot_sdp.py`: comb FO de um slot, matrizes PSD 16×16 e 4×4, duas igualdades causais, dual explícito, benchmark racional exato = `3/4`.
- `scripts/run_fo_one_slot_sdp.py` e `scripts/verify_fo_one_slot_sdp.py`: solver conic CVXPY/Clarabel e verificador independente sem chamadas ao solver.
- `tests/test_fo_one_slot_sdp.py`: validação cruzada por ligação de Choi, certificado primal/dual racional, corrupção de PSD/causalidade/objetivos, falha fechada.

```bash
OPENBLAS_NUM_THREADS=1 python scripts/run_fo_one_slot_sdp.py --solver CLARABEL
python scripts/verify_fo_one_slot_sdp.py evidence/fo-one-slot-clarabel-local.json
```

**A execução Clarabel do comb de um slot já foi reportada no Mac; consulte `docs/SPRINT-4-ONE-SLOT-CAUSAL-SDP.md`.** Os testes locais validaram analiticamente o ponto ótimo e a interface sem instalar solver. Os resultados do SDP POVM anterior já foram obtidos e auditados externamente, sem confundi-los com este novo problema.

## Sprint 4 — piloto de POVM quântico (0.4.2a1)

- [Demonstração, testemunhas e limites](docs/SPRINT-4-QUANTUM-PSD-PILOT.md).
- `src/qclab/quantum_tester_sdp.py`: SDP primal/dual de discriminação de canais de substituição, com medições Hermitianas 2×2 e 4×4.
- `src/qclab/quantum_cutting_plane.py`: otimização numérica por cortes PSD + LPs HiGHS (não é solver cônico nem certificado rigoroso).
- `scripts/run_quantum_tester_sdp.py`: gera evidência, mede tempo/RSS e guarda testemunhas.
- `scripts/verify_quantum_tester_sdp.py`: refaz PSD e gap do JSON sem chamar solver.
- [Evidência numérica e certificado exato](evidence/fo-quantum-povm-pilot.json).

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/run_quantum_tester_sdp.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/verify_quantum_tester_sdp.py
# Backend cônico real, quando estiver instalado:
python scripts/run_quantum_tester_sdp.py --backend cvxpy --solver CLARABEL
```

O SDP de POVM **não é um comb FO completo** e **não é o quantum switch**. O backend CVXPY/Clarabel foi executado posteriormente no Mac do operador e auditado; ver evidência `evidence/fo-quantum-povm-cvxpy-local.json` publicada no GitHub. A execução do novo comb permanece pendente. A comparação original `linkFAST.m`/switch restrito já foi reportada em MATLAB Online com 32/32 testes aprovados (documentação Sprint 4).

## Sprint 4 — piloto com solver HiGHS (restrição PSD diagonal)

- [Derivação, números e limites do piloto](docs/SPRINT-4-REDUCED-LP-PILOT.md)
- `src/qclab/fo_reduced_lp.py`: comb causal clássico de 1–2 slots como LP (caso especial de um SDP com matrizes diagonais).
- `scripts/run_fo_reduced_lp.py`: executa HiGHS, extrai vetores primal e dual e serializa frações exatas.
- `scripts/verify_fo_reduced_lp_pilot.py`: reconstitui o problema e certifica todas as igualdades/inequações com `Fraction`, **sem chamar o solver**.
- [Certificados e medições](evidence/fo-reduced-lp-pilot.json): probabilidade ótima **3/4** (1 slot), **15/16** (2 slots adaptativos) e **7/8** (2 slots com segunda entrada fixa).

```bash
PYTHONPATH=src python scripts/run_fo_reduced_lp.py
PYTHONPATH=src python scripts/verify_fo_reduced_lp_pilot.py
```

**O piloto não resolve um SDP quântico geral, não usa o quantum switch como alvo e não remove o bloqueio do gate de capacidade FO de quatro slots.**

## Sprint 3 — Certificação exata de problemas pequenos

**Verificação local:** 101 testes aprovados. GitHub Actions desativado operacionalmente por limite de minutos.

- `src/qclab/certification.py`: verificadores PSD por menores principais racionais, dual de metade da norma diamante, primal correspondente e Farkas com adjunto calculado. Limitado a matrizes reais simétricas pequenas; não é um solver geral.
- `src/qclab/sdp_optional.py`: solucionador CVXPY opcional, sempre marcado `UNVERIFIED_NUMERIC`. Não foi executado nesta entrega.
- `scripts/run_sprint3.py`: serializa testemunhas sintéticas.
- `scripts/verify_sprint3_certificate.py`: revalida testemunhas serializadas e hashes sem chamar o gerador.
- `docs/SPRINT-3-STATUS.md`: derivação completa, escopos e pendências.

Resultado analítico do exemplo: `½||I-[(1-θ)I+θD]||⋄=3/40000` para `θ=1/10000`, primal=dual exatos. Exemplo de quatro slots em **ordem fixa**, NÃO o quantum switch: erro em base `≤1/10000`, cota condicional por `κ` `≤3969/10000`.

```bash
python scripts/verify_sprint2_certificate.py
python scripts/run_sprint3.py
python scripts/verify_sprint3_certificate.py
```

A Sprint 3 **não** executa um SDP QC-CC ou QCS-01, nem substitui a validação MATLAB/Octave.

## Estrutura

| Módulo | Contrato implementado |
|---|---|
| `src/qclab/channels.py` | Choi não normalizada (`input⊗output`), Kraus, CPTP, link product, quantum switch, fixture adaptativa limitada |
| `src/qclab/representations.py` | PTM na ordem `(I,X,Y,Z)`, esfera de Bloch, canais não unitais, rotação eixo–ângulo, coordenadas hermitianas |
| `src/qclab/tensors.py` | Operadores com rótulos/dimensões físicas, permutações e traço parcial sem inferência silenciosa |
| `src/qclab/superchannels.py` | Supercanal serial de um slot e switch de canal desconhecido com segundo canal **conhecido** por dilatação de Stinespring controlada |
| `src/qclab/distances.py` | Referência analítica de distância diamante e backend numérico **opcional e não certificado** |
| `src/qclab/exact.py` | Campo exato `Q(sqrt(5))`, grupo icosaédrico e 60 rotações |
| `src/qclab/basis.py` | Seleção congelada de 35 rotações, transformação exata, fator de reconstrução κ e coeficientes por caracteres do grupo |
| `src/qclab/certificates.py` | Menores modulares não nulos; posto 35 certificado com limite superior teórico |
| `src/qclab/validation.py` | Fixture didática de Farkas; **não** verifica certificados QC-CC |
| `scripts/run_sprint0.py` | Auditoria matemática do protótipo icosaédrico |
| `scripts/run_sprint1.py` | Fixture determinística PTM/Bloch e caso de Stinespring conhecido |
| `scripts/run_sprint2.py` | Seleção, certificados e auditoria da Sprint 2 |
| `scripts/verify_sprint2_certificate.py` | Verificação independente do gerador de provas serializadas |
| `docs/specs-v0.2.1/` | Documentos normativos científicos, de engenharia e visualização |
| `evidence/` | Resultados reproduzíveis e hashes de origem; diferenciar evidência de prova |

## Execução local

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python -m pytest
python scripts/run_sprint0.py
python scripts/run_sprint1.py
python scripts/run_sprint2.py
python scripts/verify_sprint2_certificate.py
python scripts/estimate_sdp_memory.py
```

Apenas para uma **estimativa numérica** de norma diamante, não para certificação matemática:

```bash
python -m pip install -e '.[sdp]'
```

Esta fase **não exige GitHub Actions**. A execução local é a referência operacional enquanto não houver minutos disponíveis.

## Sprint 2 — resumo científico

A versão fixa a base `QCL-A5-BASIS-35-v1` (35 das 60 rotações), com SHA-256 da seleção, certificados modulares, transformação exata das 60 amostras, e demonstra uma **cota superior rigorosa** `κ₀ < 63` para a base selecionada, válida para `η<1`. O condicionamento da representação bruta e a cota algébrica κ são quantidades distintas. Não é prova de simulabilidade ou impossibilidade do quantum switch com duas caixas desconhecidas.

- [Sprint 2 — prova e certificado](docs/SPRINT-2-PROOF.md)
- [Sprint 2 — status, resultados e limitações](docs/SPRINT-2-STATUS.md)
- [Manifesto e hash da seleção](evidence/basis-35-manifest.json)
- [Certificado exato e matriz de reconstrução](evidence/basis-35-exact-certificate.json)
- [Cota rigorosa de κ₀](evidence/kappa0-rigorous-bound.json)
- [Diagnóstico numérico de condicionamento](evidence/sprint2-conditioning.json)

## Evidências e escopo

- [Sprint 1 — status e limites](docs/SPRINT-1-STATUS.md)
- [Sprint 0 — pendências P0 preservadas](docs/SPRINT-0-STATUS.md)
- [API e convenções científicas](docs/SPRINT-1-API.md)
- [Audit Sprint 1](evidence/sprint1-audit.json)
- [Fixture de Bloch para futura visualização V2](evidence/bloch-scene-fixture.json)
- [Certificado de coprimalidade modular](evidence/sprint0-denominator-check.json)
- [Referência acadêmica e GPL](docs/BASELINE-AND-LICENSE.md)

**Distinção importante:** a simulação do switch quando uma caixa-preta é **conhecida** permite controlar sua dilatação. Isso **não** resolve o problema QCS-01 de duas caixas-pretas desconhecidas. Nenhum SDP universal QC-CC foi executado ou declarado como certificado.


## Sprint 4 — FO/ABAB (piloto parcial)

- Fonte acadêmica `linkFAST.m` fixada por commit, comparações **independentes em Python** sobre sua fórmula. MATLAB/Octave original **não executado** neste ambiente.
- Recursão causal FO para 1–4 slots, com fixtures positivas, negativas e verificador numérico independente.
- Primeiro alvo de **quantum switch coerente** para quatro pares icosaédricos, confrontado com uma candidata FO/ABAB sem memória. Diagnóstico Frobenius **não** é erro diamante.
- Inventário explícito do modelo FO de quatro slots e *capacity gate* `BLOCKED`; `expected_solver_ram` e `estimated_canonicalization_ram` permanecem `null` até medição.
- Nenhum SDP FO real otimizado ou certificado dual FO; a Sprint 4 **não está concluída**.

Ver `docs/SPRINT-4-STATUS.md`, `docs/SPRINT-4-FO-FORMULATION.md` e `evidence/sprint4-pilot-audit.json`.

Execução offline: `PYTHONPATH=src python scripts/run_sprint4.py` e `PYTHONPATH=src python scripts/verify_sprint4_audit.py`.

Para limitar oversubscription de bibliotecas BLAS durante os testes do comb: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest`.
