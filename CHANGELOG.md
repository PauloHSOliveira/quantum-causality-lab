## 0.4.25a1 — Guarded ball-arithmetic verification of the ABAB candidate (2026-11-24)

- S4.24 Mac: 29 tests passed; positive numerical dual margin 0.02700562743218643, normalized 0.06869627236660876, verified numerically on eight ABAB orbit pairs at eta=lambda=1/2.
- Added optional python-flint dependency, interval coefficient reconstruction from exact quaternion and rational-radical CG data, rational causal adjoint, and rigorous positivity acceptance via interval congruence and outward-rounded margin.
- Added monitored, no-optimization replay of original SHA-bound S4.24 report and NPZ. Scope intentionally restricted to the reported unbalanced eight-pair ABAB candidate.
- Eleven parameterized regression cases added; new tests and full interval verification not yet run. No rigorous result claimed at publication. QCS-01 UNKNOWN.

## 0.4.24a1 — Augmented Lagrangian for FO4 causal equalities (2026-11-24)

- S4.23 Mac: 22 tests passed, three verified 100-step runs showed a causal/switch tradeoff; no positive margin.
- Implemented full causal multiplier updates, adaptive penalty, exact quadratic inner Frank–Wolfe line search, and unweighted residual diagnostics.
- Optional verified S4.23 warm start; SHA-bound initial/final iterates and best numerical dual direction with no-search verification.
- Seven new tests added; full checkout integration and actual optimization pending on Mac. Inexact inner solves and floating-point bounds remain heuristic. QCS-01 UNKNOWN.

## 0.4.23a1 — Trace-slice Frank–Wolfe residual search (2026-11-24)

- S4.22 Mac: 16 regression tests passed; 1,600-iteration intensive scalar-cut search concluded in 70.16 s with no positive margin.
- Replaced the search heuristic in a separate experimental module with Frank–Wolfe on the trace-normalized PSD slice, exact quadratic line search, full orbit matrix residuals and optional stage scaling.
- Bounded shared-control kernel cache; signed numerical separation estimates, primal residual audit and SHA-bound candidate replay without rerunning optimization.
- Six new tests added; full checkout regression and runtime validation pending. No rigorous certificate. QCS-01 UNKNOWN.

## 0.4.22a1 — Adaptive scalar cuts and trace-normalized spectral dual search (2026-11-24)

- S4.21 Mac validation: eight tests passed; one-cut ABAB relaxation canonicalized without solve (581193×268736, 898116 nonzeros, sampled peak 659.59 MiB, 50.42 s).
- Adaptive residual-direction scalar cuts, projected subgradient search on a weighted-trace PSD spectral margin, bounded iteration/scan counts and soft time limit; no conic solver.
- SHA-bound dual multipliers with independent numerical margin recomputation; rigorous certificate explicitly false even if the numerical margin is positive.
- Eight new tests added; full integration and experiment pending on Mac. FO/MIX/QC-CC and QCS-01 UNKNOWN.

## 0.4.21a2 — Orbit-system test import hotfix (2026-11-24)

- Corrected the regression suite's causal-module import to qclab.qcs01_su2_fo4_causal. No production operator or mathematical constraint changed.
- Mac preflight confirmed 77 exact A5 orbits covering all 1,225 frozen-basis pairs. The two-pair physical candidate probe reported causal residual 9.42e-16 and maximum switch Frobenius residual 2.099106952968335; this rejects only that candidate, not the ABAB order.
- Full regression and guarded cut canonicalization remain pending. QCS-01 UNKNOWN.

## 0.4.21a1 — A5 orbit equality compression and bounded conic cuts (2026-11-24)

- Exact diagonal A5 conjugation partition: 77 orbits, with representative and conjugator for each of the 3,600 pairs. Conditional equivalence to the continuous exact equality using SU(2) covariance and the existing certified 35x35 basis.
- Full lazy joint causal/switch residual and adjoint; streamed single-pair kernels; no dense full equality matrix or numerical coefficient dropping.
- Official initial noise point eta=lambda=1/2; ABAB default. Explicit opt-in bounded conic cut assembly and isolated canonicalization under sampled RSS/time monitoring. No solve.
- Eight new regression tests for orbit coverage, covariance, adjoints, cut identities, DCP model and safety gates. Independent numerical count verified; full Mac regression and canonicalization pending. QCS-01 UNKNOWN.

## 0.4.20a2 — SO(3)→SU(2) Y-dominant lift hotfix (2026-11-24)

- Fixed Y-dominant diagonal quaternion reconstruction in Sprint 4.17, preserving U=wI-i(x X+y Y+z Z).
- Added tests for each 180-degree principal axis, near-180-degree Y-dominant rotations, random rotations, and reconstruction of all 35 frozen icosahedral rotations in the full checkout.
- Original Mac failures were the q=[.1,.3,.4,.2] and frozen SO(3) basis conversion cases. Independently checked 2,008 rotation reconstruction samples locally (maximum Frobenius error approximately 1.35e-15); complete Mac test suite requires rerun.
- No QCS-01 feasibility solve or certificate. QCS-01 UNKNOWN.

## 0.4.20a1 — Six independent QCS-01 FO4 feasibility specifications (2026-11-21)

- Six mathematical FO order systems: Schur-sector PSD, full FO4 causality and 35×35 exact switch equalities; lazy one-pair candidate probe only.
- No 1,225-pair conic SDP constructed or solved; no universal FO feasibility/infeasibility claims. MIX/QC-CC remain unimplemented.

## 0.4.19a1 — Frozen 35×35 exact equality basis gate (2026-11-21)

- Existing A5 basis and Q(sqrt5) rank evidence preserved; optional exact recomputation gate; no replacement with an arbitrary interpolation grid.
- Independent bilinear Choi quantum switch and TP doubled-channel linear-recovery checks. Conditional universal exact equality equivalence, not approximate minimax.

## 0.4.18a1 — Per-pair affine switch equality operator (2026-11-21)

- Matrix-free FO4 output, affine target, Hermitian Choi residual and Hilbert–Schmidt adjoint; pointwise oracle only, no 1,225-pair SDP.

## 0.4.17a1 — Physical four-slot FO/switch link (2026-11-21)

- SU2 lift from frozen SO3 rotations, four-slot physical A1/A2/B1/B2 binding and independent Kraus-switch target with preserved CT.
- Single-candidate diagnostics only; no FO nonrealizability inferred.

### Post-implementation runtime notes (Sprints 4.15–4.16)

- Clarabel FO4 worker reached SOLVER_STARTED and was stopped at sampled RSS 6,239.94 MiB, elapsed 109.63 s.
- SCS-indirect FO4 worker reached SOLVER_STARTED and timed out at 600.08 s with peak sampled RSS 1,562.44 MiB. No solver witness on either attempt.
- Independent physical S4.14 FO4 calibration witness numerically attained objective 16 within ~1.8e-14 and causal residual <1e-15. The known analytic calibration optimum is not the QCS-01 switch problem.

## 0.4.16a1 — Guarded FO4 SCS indirect calibration runner (2026-11-21)

- Mac FO1/FO2 SCS and Clarabel both passed numerical witness verification; FO4 SCS canonicalization succeeded: A 581192×268736, 864272 nonzeros, sampled peak 648.45 MiB, without solve.
- Added a separate explicitly authorized FO4 SCS-indirect runner using use_indirect=True, configurable iteration/tolerance limits, process-isolated RSS/time watchdog, checkpoints and SCS diagnostics.
- Added a no-solver verifier requiring SHA-256-bound NPZ witness, causal/PSD/objective checks, and explicit numerical-only provenance.
- 42 new solver-free tests and 34 previous Clarabel tests passed locally (76 total). No FO4 SCS solve has been executed. QCS-01 UNKNOWN.

## 0.4.15a1 — Guarded FO4 Clarabel calibration runner (2026-11-20)

- Two-flag opt-in process-isolated FO4 solver; default is capacity-only, no worker.
- Sampling watchdog for RSS and wall time, exclusive lock, thread caps, progress checkpoints and structured termination status.
- Expected Clarabel canonical A shape 581192×268736 and 864272 nonzeros checked before any solve.
- SHA-256-bound NPZ physical witness plus no-solver verification of the six spin blocks, causal/PSD residuals and objective, without claiming rigorous dual optimality.
- 34 solver-free tests passed locally (including mock worker timeout and forged-evidence rejection). **No FO4 solver has run in this sprint. QCS-01 UNKNOWN.**

## 0.4.14a1 — FO4 nonconstant objective and guarded canonicalization (2026-11-20)

- FO2 Clarabel optimal ~16; Colab FO4 canonicalization succeeded without solving (100 s, sampled RSS ~505 MiB).

## 0.4.13a1 — Sparse SU(2) FO4 causal operator and FO2 calibration (2026-11-20)

- Full FO4 reduced causal/adjoint maps, sparse CSR inventory, FO2 Clarabel numerical validation.

## 0.4.12a1 — Schur 10-spin, ligação/adjunto FO4 reduzidos e SDP sintético de um slot (2026-11-20)

- Base completa de Clebsch–Gordan dos dez spins fundamentais/antifundamentais com dois controles triviais, mantendo seis blocos PSD de 168, 360, 300, 140, 36 e 4 e 268.736 parâmetros.
- Link físico quatro-slot e adjunto Hilbert–Schmidt em todos os setores SU(2), sem alocar terminal de 4096×4096. Comparações independentes de circuitos CT com controle coerente em todas as ordens e sob ruído Kraus.
- Mapas causais reduzidos e respectivos adjuntos verificados no cone completo em instâncias de um e dois slots; adjunto usa **traço** de irrep, não média.
- Comparação cônica reduzida × irrestrita para um slot CT com objetivo sintético SU(2)-invariante implementada em CVXPY, com validação independente de PSD, causalidade e ótimos; **execução do solver pendente no Mac**.
- 41 testes locais PASS, validação Gram dez-spin ~1.27e-14, forward ~4.44e-15, adjunto ~1.79e-15; benchmark ~204 MiB RSS cumulativo neste ambiente sem solver.
- Conclusões limitadas: causalidade reduzida de quatro slots e 1.225 igualdades simultâneas ainda não implementadas; FO/MIX/QC-CC/QCS-01 UNKNOWN.

## 0.4.11a1 — Sprint 4.11: redução de viabilidade FO exata universal por covariância SU(2) (2026-11-19)

- Teorema de twirling de SU(2) para família contínua de canais qubit unitários com ruído despolarizante fixo e alvo switch CT, preservando a classe de combs de cada ordem FO.
- Representação física no terminal: 10 spins qubit e dois controles não rotacionados; pseudo-realidade SU(2), Schur–Weyl e multiplicidades exatas [42,90,75,35,9,1].
- PSD covariante em seis blocos [168,360,300,140,36,4]; 268.736 parâmetros em vez de 16.777.216 (98,3982%). Nenhuma redução por truncamento.
- Testes de covariância do canal, switch, ligação Choi e causalidade FO, com referências CG em 2/4/6 spins; 42 testes locais aprovados.
- Verificador sem solver, hashes de arquivos, rejeição de resultados falsos e gate contra alocação CT densa.
- A seleção particular de 35 rotações não foi declarada invariante, e a redução não se estende automaticamente ao minimax aproximado sobre malha finita.
- **Sem implementação das restrições causais/de ligação no novo cone, sem SDP resolvido e sem conclusão sobre FO/MIX/QC-CC/QCS-01.**

## 0.4.10a1 — QCS-01 FO4: eliminação exata de prefixos por traços parciais (2026-11-19)

- Redução algebricamente exata do comb FO de quatro slots para uma única variável terminal PSD, recuperando cada prefixo por traços parciais normalizados; prova bidirecional e positividade derivada.
- Operador causal linear `A(W)`, restrições afins e adjunto complexo Hilbert–Schmidt `A*(Y)` com multipliers de todos os cinco níveis.
- Economia por ordem FO: 279.616 parâmetros reais (1,6393%), mantendo obrigatoriamente o PSD 4096×4096 e o gate computacional BLOCKED.
- Cinco benchmarks densos pequenos (até dimensão 256), incluindo P=F=4 para dois slots e P=F=1 para quatro slots; fontes SHA-256 e verificador sem solver.
- 38 testes locais aprovados, 1 integração ignorada no ambiente isolado; nenhum solver FO4 CT ou 1.225 pares de base executado.
- Registro de execução externa da Sprint 4.9 (seis ordens e adjunto numérico validados com erros ~1e-15), sem confundir a subfamília física com o cone FO geral.
- FO, MIX, QC-CC e QCS-01 seguem UNKNOWN.

## 0.4.9a1 — QCS-01 FO4: rede tensorial com memória e kernel adjunto (2026-11-19)

- Cinco mapas CPTP pequenos (16×16) constroem uma subfamília física de combs de quatro slots, com memória qubit que preserva coerentemente controle e alvo externo CT.
- Forward de ligação de quatro Chois em seis ordens físicas com até 256 elementos complexos em cada intermediário planejado; sem formar o terminal denso 4096×4096.
- Adjunto Hilbert–Schmidt da ligação completa representado como kernel consultável por entrada, mais contração independente com combs fatorados; testes com operadores complexos e não Hermitianos.
- 30 testes locais aprovados: canais unitários não comutativos, canais ruidosos, linearidade multilinear, controle coerente, gate de memória, verificador independente e detecção de adulteração de fontes.
- Integração com preflight da base de 35×35 e relatório com métricas RSS/tracemalloc; **zero pares da base avaliados**, **nenhum SDP de quatro slots resolvido**.
- QCS-01 FO/MIX/QC-CC permanece UNKNOWN.

## 0.4.8a1 — QCS-01 FO de quatro slots: seis ordens e preflight fail-closed (2026-11-19)

- Inventário independente para cada uma das seis ordens fixas de quatro consultas, P=F=4 (controle e alvo).
- Contagem simbólica do comb Hermitiano completo: cinco blocos PSD [8,32,128,512,4096]; 17.056.832 variáveis reais; 1.432.080 entradas brutas de causalidade+igualdade em base 35×35.
- Rótulos físicos A1/A2/B1/B2 preservados; a repetição das caixas acontece somente na ligação Choi; testes de multilinearidade em cada slot.
- Manifesto de 35 rotações pinado por índices completos e hashes declarados; verificador solver-free reconstitui e valida relatório e hashes de fonte.
- Capacidade bloqueada nas seis ordens por teto de variáveis e memória não medida; nenhuma canonicalização CVXPY nem conclusão de viabilidade QCS-01.
- Registro explícito da execução externa da Sprint 4.7 como resumo de **console reportado**, não arquivo de witness original.
- 23 testes locais de preflight aprovados, 1 integração com módulo anterior ignorada no ambiente isolado (a repetir no Mac).

## 0.4.7a1 — Sprint 4.7: vantagem sequencial robusta sobre todos os protocolos paralelos (2026-11-19)

- Instância sintética de dois canais qubit ruidosos, dependentes da entrada e não comutativos, com mesma caixa consultada duas vezes.
- Ótimo global do tester paralelo **para canais clássicos-base** certificado com dual PSD racional Hermitiano completo: 25/32.
- Política sequencial explícita no canal clássico-base: 205/256; após mistura quântica eps=1/256: 13428173/16777216.
- Argumento de continuidade da norma diamante prova diferença positiva entre a melhor estratégia sequencial e a melhor paralela na **mesma instância quântica**: pelo menos 189901/16777216 (~1,13 ponto percentual).
- Quatro SDPs CVXPY opcionais (sequencial/parallel primal e dual); validação de testemunhas, tempo/RSS, gate de canonicalização.
- 23 testes novos e 87 testes locais integrados passaram sem solver. Execução Clarabel no Mac pendente.
- Sem alegação de originalidade de fenômeno ou prova de QCS-01.

## 0.4.6a2 — Corrigir status numérico do dual Clarabel (2026-11-19)

- Aceitar `optimal_inaccurate` **apenas** quando houver testemunhas primal/dual reconstruídas e validação independente de PSD, causalidade, gap e ótimo analítico; tolerância `2e-6` mantida.
- Preservar status primal/dual e sinalizar resultado com precisão reduzida no JSON; rejeitar status `infeasible`, `unbounded`, witnesses ausentes ou resíduos fora da tolerância.
- Verificador JSON agora confere coerência entre classificação científica e status do solver. Três testes de regressão novos; 64/64 testes locais nos três benchmarks de dois slots.
- CVXPY/Clarabel não disponível para execução neste ambiente; aguarda repetição no Mac do operador.

## 0.4.6a1 — Sprint 4.6: dois usos de canal unitário não substitutivo (2026-11-19)

- Implementado SDP causal de dois slots, primal e dual Hermitianos completos, para canal desconhecido Id ou Rz(pi/3).
- Referência analítica rigorosa da tarefa: `p*=(2+sqrt(3))/4`; construção explícita de comb sequencial que atinge o limite.
- Estratégia paralela com entrada Bell também ótima, sem vantagem adaptativa demonstrada; estratégia paralela produto específica subótima.
- 25 testes novos; 61 testes locais de dois slots aprovados.
- Execução CVXPY/Clarabel externa para esta nova instância pendente. Não é QCS-01.

## 0.4.5a1 — Sprint 4.5: canais não comutativos no comb causal de dois slots (2026-11-19)

- Discriminação de dois canais qubit de substituição não comutativos, duas consultas à mesma caixa.
- Solver CVXPY/Clarabel com W=32x32 Hermitiano geral, causalidade de dois slots e dual explícito; ainda aguardando execução no Mac.
- Construção primal/dual baseada em Helstrom: ótimo analítico ≈0.806941402693; referência diagonal na base computacional 0.695.
- Validado numericamente sem solver: causalidade zero, gap zero dentro da precisão numérica, seis blocos/slacks PSD; suporte a testemunhas complexas.
- 20 testes da Sprint 4.5 + 16 testes da Sprint 4.4 passaram localmente. Não é quantum switch nem QCS-01.

## 0.4.4a1 — Sprint 4: SDP causal completo de dois slots (2026-11-19)

- Processo FO com ordem A→B, três variáveis PSD Hermitianas e três equações de normalização causal.
- Testemunhas primal e dual racionais exatas com ótimo 15/16 e gap zero; ganho clássico de adaptação 1/16 sobre segunda entrada fixa.
- Runner CVXPY/Clarabel com modo de apenas canonicalização, registro de memória e verificador independente.
- 16 testes locais aprovados. Execução conic SDP de dois slots no Mac ainda pendente.
- Não é QC-CC, nem simulação do quantum switch, nem solução de QCS-01.

## 0.4.3a1 — Sprint 4: primeiro comb quântico causal de um slot

- SDP primal e dual genuínos com PSD Hermitiano completo e normalização causal explícita para 1 slot (16×16, 4×4); teste em canais de substituição.
- Certificado primal/dual racional **exato** para ótimo 3/4, com prova PSD composicional (sem afirmar verificações de menores de 16×16).
- Scripts CVXPY/Clarabel e verificação numérica independente sem solver; coleta de canonicalização e pico acumulado de RSS. Execução externa ainda pendente.
- Testes de adulteração e validação cruzada via contração independente de Choi. QCS-01 permanece UNKNOWN.

## 0.4.2a1 — Sprint 4, teste quântico PSD restrito (2026-11-19)

- Construído SDP primal/dual de discriminação de canais de substituição por POVMs Hermitianos completos, 1 e 2 consultas, sem simulação do switch.
- Implementado backend numérico por cortes espectrais PSD com LPs HiGHS, além de opção CVXPY/Clarabel/SCS não executada neste ambiente.
- Certificado racional primal e dual exatos da medição coerente de 1 slot (`3/4`) contra POVM diagonal (`13/20`), vantagem exata `1/10`.
- 2 consultas: ótimo numérico de Helstrom `0.8069414027` e melhor diagonal `0.695`; testemunhas numéricas verificadas, sem prova intervalar.
- Auditoria de cones PSD, gaps, tempos de execução e memória cumulativa; guardas contra adulteração. O gate 4-slot segue bloqueado.

## 0.4.1a1 — Sprint 4, LP executável para restrição PSD diagonal (2026-11-19)

- Piloto causal de 1–2 slots com `scipy.optimize.linprog`/HiGHS e matrizes PSD restritas à diagonal.
- Testemunhas primal/dual extraídas do solver, racionalizadas e validadas exatamente; enumeração independente de políticas determinísticas.
- Ótimos certificados: 1 slot = `3/4`; 2 slots adaptativos = `15/16`; sem adaptação = `7/8` (ganho `1/16`).
- Medições reais de tempo/RSS do LP, sem extrapolação para SDP quântico de 4 slots.
- Testes de corrupção dos certificados e de integração com o validador numérico de combs existentes.
- FO/ABAB quantum switch, SDP quântico completo e QC-CC continuam pendentes.

## 0.4.0a1 — Sprint 4, primeiro marco FO (2026-11-18)

- Estudado upstream `linkFAST.m` (commit/blob fixos); 24 fixtures independentes da fórmula de ligação. Execução MATLAB/Octave original PENDENTE por falta de runtime/QETLAB.
- Recursão FO com normalização por traço, seis ordens de tipos, validador numérico separado e testes de corrupção.
- Modelo de capacidade para ABAB com 5 cones PSD; `n_psd_blocks`, `n_real_scalar_variables`, `n_equalities` preenchidos para o modelo de igualdade; RAM solver/canonicalização `null`, execução fail-closed.
- Quatro pares da base icosaédrica comparando a candidata FO/ABAB com o quantum switch real em Choi 16×16. Apenas diagnóstico, sem otimização ou prova QCS-01.
- Testes locais expandidos; GitHub Actions não utilizado.

## 0.3.0a1 — Sprint 3 (2026-11-18)

- Instância SDP de distância diamante com certificados primal/dual exatos e coincidência de objetivos (`3/40000`).
- Verificador de inviabilidade por Farkas sobre cone PSD `S_+^2`, com adjunto recomputado e margem estrita `−2`.
- Família sintética FO de quatro slots; certificado dual uniforme `δ ≤ 1/10000`, 25 testes racionais e propagação condicional `κ²δ ≤ 3969/10000`.
- Verificador de artefato independente do gerador (usa núcleo comum de aritmética exata); testes negativos para certificados alterados.
- CVXPY opcional, sem execução de solver neste ambiente. Sem resultados QCS-01 ou QC-CC.
- A comparação MATLAB/Octave, o gate de capacidade e a transcrição integral QC-CC continuam bloqueios explícitos.


## 0.2.0a1 — Sprint 2 (2026-11-18)

- Congelada a seleção de 35 rotações, SHA-256 reprodutível e menor modular não nulo em F11/F101.
- Implementada eliminação exata em Q(√5), inversão e verificação das 6.000 coordenadas.
- Implementado limite rigoroso de κ₀ < 63 por frame do A5 e intervalos racionais.
- Comparadas seleção greedy exata/modular e seleção RRQR congelada; registrados diagnósticos de condicionamento.
- Incluído verificador separado que valida o certificado serializado sem chamar a geração da inversa.
- Esclarecidos ângulo espacial SO(3), PTM apenas qubit, orçamento de consultas da dilatação Stinespring conhecida.
- Nenhum solver QC-CC implementado; limites e pendências herdadas preservados.

# Changelog

## 0.1.0a1 — Sprint 1, núcleo científico de canais

- PTM/Bloch para qubits, inclusive canais não unitais, transformações de estados e rotação SU(2) eixo–ângulo.
- Operadores rotulados, permutações e traços parciais explícitos.
- Simulação exata do quantum switch com um canal conhecido via dilatação de Stinespring controlada; caso de dois desconhecidos permanece aberto.
- API para supercanal serial CPTP e conversões Choi/Kraus nomeadas.
- Referência analítica para distância diamante e estimador CVXPY opcional, sempre não certificado.
- Novos testes de limites, fase global, Kraus gauge, referência/qutrit e erros de dimensão.
- Sprint 0: verificação explícita de coprimalidade modular e reclassificação de multilinearidade QC-CC como PARCIAL.
- Fixture JSON para a futura V2 (Bloch); sem introduzir interface WebGL.
- Sem mudança nas convenções matemáticas v0.2.1; nenhum QC-CC SDP executado.

## 0.0.1 — Sprint 0, protótipo inicial

- 60 rotações icosaédricas exatas, posto 35 certificado modularmente, Choi e switch de referência, 39 testes.
