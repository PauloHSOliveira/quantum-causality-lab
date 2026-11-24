## Sprint 4.25 — ABAB dual candidate rigorous verification (2026-11-24)

S4.24 intensive Mac run found raw numerical separation 0.02700562743218643 and passed numerical replay. S4.25 implements the independent ball-arithmetic reconstruction and positive congruence verification for that witness. Full interval proof and performance are pending execution. A successful proof excludes only universal ABAB at eta=lambda=1/2, conditional on the established SU(2)/causal reduction, not MIX or QC-CC. See [Sprint 4.25](SPRINT-4.25-BALL-CERTIFICATION.md).

## Sprint 4.24 — Augmented Lagrangian for causal constraints (2026-11-24)

S4.23 passed 22 Mac tests and three numerically verified 100-step experiments, with no exact witness or separation. S4.24 adds adaptive causal multipliers and penalties, inner FW, verified warm starts, raw residual diagnostics and separate numerical replay. First controlled comparison: eight pairs, up to 100 inner steps. New tests and runtime validation pending. No rigorous certificate. See [Sprint 4.24](SPRINT-4.24-AUGMENTED-LAGRANGIAN.md).

## Sprint 4.23 — Matrix-free trace-slice residual minimization (2026-11-24)

S4.22 intensive search completed with zero best margin. S4.23 now provides a separate numerical Frank–Wolfe algorithm using all matrix equations for each selected orbit. Candidate PSD trace normalization is maintained, while causal and switch equations enter the residual objective. Signed dual estimates and primal residuals are retained. No conic solver or rigorous bound. Mac tests pending. See [Sprint 4.23](SPRINT-4.23-TRACE-SLICE-FW.md).

## Sprint 4.22 — Bounded adaptive scalar-cut and numerical dual search (2026-11-24)

S4.21 Mac: 8 tests passed, one-cut canonicalization passed (659.59 MiB sampled RSS). The new solver-free spectral heuristic searches for a positive dual separation margin on the weighted trace PSD slice, with all causal equality multipliers and adaptive scalar cuts. A rigorous positive margin would exclude ABAB at eta=lambda=1/2, but numerical candidates are NOT certificates. No full SDP solve, no FO/QC-CC classification. Tests pending on Mac. See [Sprint 4.22](SPRINT-4.22-ADAPTIVE-DUAL-SEARCH.md).

## Sprint 4.21 — Exact A5 orbit system and first bounded FO conic assembly (2026-11-24)

77 orbit representatives replace the full exact equality grid for SU(2)-covariant FO combs, conditional on the certified basis. Full streamed operator and adjoint implemented; the bounded CVXPY model enforces PSD/causal constraints with up to eight scalar necessary cuts. Full conic formulation/solve, dual evidence, and actual FO/QC-CC classification remain pending. Tests from S4.17–S4.20 passed on the user's Mac after hotfix (33/33). New S4.21 tests require full checkout. See [Sprint 4.21](SPRINT-4.21-A5-ORBIT-FEASIBILITY.md).

## Sprint 4.17–4.20 — QCS-01 switch equality foundations (2026-11-21)

- S4.17: physical four-slot reduced link versus Kraus-switch target, independent A1/A2/B1/B2 positions.
- S4.18: lazy 16×16 Choi equality and HS adjoint for one order and one channel pair.
- S4.19: frozen A5 35×35 exact-basis certificate gate plus independent bilinear switch Choi reference. Exact universal equivalence applies conditionally to the full 1,225 equalities for fixed eta,lambda<1.
- S4.20: six **separate mathematical** FO4 PSD/causal/basis-equality problems specified; per-pair lazy oracles, but **full grid conic systems NOT instantiated** and feasibility **NOT SOLVED**.
- Actual S4.15 Clarabel FO4 terminated by RSS watchdog; S4.16 SCS-indirect FO4 terminated by 600 s watchdog. No FO4 conic witness. Analytic calibration objective 16 remains known, unrelated to solving QCS-01.
- FO/MIX/QC-CC QCS-01 all UNKNOWN. MIX and QC-CC not built.

# Quantum Causality Lab — Sprint 4: primeiro marco FO (v0.4.0a1)

## Sprint 4.15 — guarded Clarabel FO4 calibration implemented (2026-11-20)

Status: process-isolated solution runner and independent no-solver witness verifier prepared and tested locally (34 PASS). **Clarabel FO4 has NOT been executed.** Default is no solve; optional opt-in requires available RAM, sampled RSS/time watchdog and separate Colab runtime execution. Canonical FO4 was previously built in Colab without solve (100.34 seconds, sampled RSS 504.69 MiB). Numeric witnesses, if found, are calibration-only: no 35×35 switch constraints, no rigorous dual certificate, and QCS-01 remains UNKNOWN. Details: [Sprint 4.15](SPRINT-4-FO4-GUARDED-CLARABEL-SOLVE.md).
**Status: PARCIAL / BLOQUEADO PARA SDP COMPLETO.** Nenhum SDP FO/ABAB foi resolvido, nenhum certificado dual FO foi produzido, nenhum resultado de inviabilidade QCS-01 foi obtido. O runtime de desenvolvimento inicial não possuía CVXPY/Clarabel nem MATLAB/Octave; execuções externas posteriores do MATLAB Online e CVXPY/Clarabel em macOS estão documentadas abaixo. O SDP FO/ABAB de quatro slots não foi resolvido. GitHub Actions não foi utilizado.

## Sprint 4.5 — comb Hermitiano com canais não comutativos

**Execução externa do Clarabel reportada e validada numericamente.** Duas consultas ao mesmo canal de substituição não comutativo; benchmark Helstrom 0.806941402693; comb W 32×32, W2 8×8, W1 2×2 e dual completo. Construção analítica primal/dual passa verificações numéricas sem solver, com 20 testes novos aprovados. Operador reportou primal=0.8069414025775411, dual=0.8069414001061529, `valid_numeric=true` e verificador solver-free PASS. Este resultado não implica simulabilidade ou impossibilidade do QCS-01.

## Sprint 4.6 — benchmark unitário input-dependent (2026-11-19)

**Execução externa Clarabel reportada e validada numericamente (v0.4.6a2).** Canais unitários qubit Id/Rz(pi/3) consultados duas vezes; ótimo analítico de discriminação = `(2+sqrt(3))/4`, alcançado por comb sequencial e paralelo Bell. Causalidade e Choi complexa testadas localmente; 25 testes novos, 61 testes nos benchmarks de dois slots aprovados. Primal=0.9330126930633803, dual=0.9330127036302456, status dual `optimal_inaccurate`, validação independente PASS. Matriz dual cônica exata não registrada. Nenhuma conclusão sobre QC-CC/QCS-01.

## Sprint 4.7 — separação sequencial/paralelo com canais ruidosos (2026-11-19)

**Certificado racional exato novo no laboratório:** para canais qubit construídos como mistura (1-eps) de canais clássicos por medição/preparação e eps identidade (eps=1/256), uma política sequencial de duas consultas supera qualquer protocolo paralelo quântico com duas consultas por pelo menos 189901/16777216 (~0.01132). Limite paralelo vem de uma testemunha dual Hermitiana completa para o modelo-base e continuidade em norma diamante. Quatro SDPs implementados, testes locais 87/87 PASS. **Execução Clarabel reportada no Mac:** os quatro SDPs retornaram `optimal`, validadores numericamente PASS; ótimo sequencial primal≈0.8003814579 e paralelo primal≈0.7810025161, diferença observada≈0.0193789418. A transcrição somente do console está em `evidence/fo-two-slot-noisy-separation-console-user-run.json`; os bytes do witness completo não foram recebidos ou re-hasheados nesta etapa. A diferença é robustez de vantagem adaptativa clássica, não simulação do switch; QCS-01 permanece UNKNOWN.

## Sprint 4.8 — QCS-01 FO de quatro slots: seis ordens e gate (2026-11-19)

**Preflight simbólico implementado, sem solver e sem conclusão de viabilidade.** As seis ordens AABB/ABAB/ABBA/BAAB/BABA/BBAA preservam slots físicos distintos e interfaces CT P=4/F=4. Para cada ordem a contagem é de 17.056.832 parâmetros Hermitianos reais e terminal PSD 4096×4096, com 1.225 pares de testes de igualdade contados, mas não instanciados. O gate bloqueia todas as seis execuções por capacidade e RAM de solver não medida. Verificador offline passa com zero chamadas a solver. 23 testes locais PASS, 1 teste de integração ignorado apenas no ambiente isolado. [Documentação](SPRINT-4-FO4-SIX-ORDERS-PREFLIGHT.md). **FO/MIX/QC-CC para QCS-01 continuam UNKNOWN**.

## Sprint 4.9 — circuito FO4 estruturado com memória qubit (2026-11-19)

**Implementado e validado em ambiente local:** contração de quatro slots com representação de circuito CPTP fatorado (cinco mapas 16×16) e adjunto de ligação Hilbert–Schmidt com acesso por entrada, preservando os quatro portos físicos e a coerência do controle em um fio de memória. Para as seis ordens, o forward concordou com uma Choi CT independente; maior erro Frobenius local ~1.27e-16, maior erro de adjunto ~1.41e-15. 30 testes locais PASS incluindo adulteração de relatórios. **Não é parametrização geral do cone FO; nenhum SDP ou 1.225 pares de base resolvidos; QCS-01 permanece UNKNOWN.** [Documentação](SPRINT-4-FO4-STRUCTURED-LINK.md).

**Sprint 4.8, confirmação externa no Mac:** 24/24 testes PASS, seis gates BLOCKED e verificador simbólico PASS sem chamadas ao solver. Gate computacional não é declaração de inviabilidade matemática.

## Sprint 4.10 — eliminação exata dos prefixos FO4 (2026-11-19)

**Teorema estrutural documentado:** um comb FO determinístico de quatro slots é exatamente equivalente a uma variável terminal W PSD cujos quatro prefixos são suas marginais normalizadas via traços parciais. As restrições de causalidade afins e seu adjunto complexo foram implementados e verificados em cinco problemas pequenos. Elimina 279.616 parâmetros Hermitianos reais por ordem, mas mantém o bloco terminal 4096×4096, equivalências de entrada/saída CT e bloqueio computacional. **38 testes locais PASS, 1 integração do código original ignorada no ambiente isolado.** Não foi executado SDP FO4 completo e FO/MIX/QC-CC/QCS-01 permanecem UNKNOWN. [Prova detalhada](SPRINT-4-FO4-TERMINAL-ELIMINATION.md).

**Sprint 4.9, confirmação externa reportada no Mac:** seis ordens AABB/ABAB/ABBA/BAAB/BABA/BBAA, máximo erro forward 1.2655029631150122e-16, máximo erro adjunto 1.9860273225978185e-15, tempo 0.042810667 s, pico RSS cumulativo 33.90625 MiB, verificador solver-free PASS. O operador enviou a saída do runner/verificador, **não enviou nesta mensagem o resultado de pytest nem o arquivo binário/JSON integral**. A representação testada ainda é uma subfamília de circuitos FO.

## Sprint 4.11 — simetria SU(2) na viabilidade exata universal FO4 (2026-11-19)

**Redução estrutural por teorema de simetrização:** para o problema exato universal com canais unitários qubit ruidosos por despolarização fixa e switch CT preservado, cada ordem FO admite um representante covariante sempre que admite um simulador. A representação de 10 spins qubit e dois controles triviais reduz o bloco PSD 4096×4096 a seis blocos 168/360/300/140/36/4, eliminando 98,3982% dos parâmetros Hermitianos reais da matriz terminal. Referências Clebsch–Gordan pequenas e covariância de canais, switch, link e causalidade validadas localmente; **42 testes PASS e verificador sem solver PASS.** Documento: [SPRINT-4-FO4-SU2-COVARIANCE.md](SPRINT-4-FO4-SU2-COVARIANCE.md). **O SDP reduzido, as igualdades da base 35² e as restrições causais reduzidas não foram construídos; minimax aproximado na malha finita não está coberto pela simetria; QCS-01 FO/MIX/QC-CC continuam UNKNOWN.**

## Sprint 4.12 — estrutura Schur dez spins e ligação FO4 reduzida (2026-11-20)

**Verificação local concluída, 41 testes PASS sem CVXPY.** A base SU(2) completa para dez spins foi construída e testada (Gram Frobenius ~1.27e-14); link e adjunto de quatro slots foram avaliados em todos os seis setores PSD de dimensões 168/360/300/140/36/4, com erro físico máximo de ~4.44e-15 e erro HS máximo ~1.79e-15 nas seis ordens. O runner/verificador solver-free passou sem materializar o processo terminal 4096×4096; pico RSS cumulativo ~204 MiB em runtime de testes isolado. Foi implementado **SDP de calibração de um slot CT** para comparar cone FO irrestrito e cone comutante, com objetivo linear sintético invariante. **Esse solver cônico ainda deve rodar no Mac; não foi executado aqui.** Causalidade de quatro slots reduzida, condições universais de ligação e 1.225 pares ainda pendentes. FO/MIX/QC-CC/QCS-01 seguem UNKNOWN. [Documentação](SPRINT-4-FO4-SU2-REDUCED-LINK-AND-CONIC.md).

**Contrato:** QCL-MATH-001/v0.2.1. Referência primária do baseline `mtcq/switch_simulation`, commit [`35804bc5a3a7d522d4f02becd8a9cba081078261`](https://github.com/mtcq/switch_simulation/tree/35804bc5a3a7d522d4f02becd8a9cba081078261), arquivo `SDP/linkFAST.m`, Git blob SHA-1 `ed0887674f01882b6c83f8532e13b9f53ac50ddf`.

## S4-01 — Cross-check independente com a fórmula MATLAB

- Lemos o arquivo acadêmico no commit fixado. A função `linkFAST.m` calcula somente **estado A ligado a canal B**, e utiliza `PermuteSystems(...)`, dependência externa QETLAB que não está contida na rotina.
- Implementamos duas derivações próprias: `Tr_in[(Aᵀ⊗I)J_B]` com índices explícitos, e uma reexpressão da linha de vetorização `kron(conj(A(:)'),I)` em ordem coluna-major.
- Testamos **24 exemplos complexos não diagonais**: 8 cada para 2→2, 3→3 e 2→3, comparando com aplicação de Kraus e `apply_choi` local. O caso não Hermitiano é rejeitado pelo validador da reexpressão, pois A representa estado/operador Hermitiano no teste.
- **EXECUTADO externamente (relato do operador, MATLAB Online):** `qcl_verify_linkfast.m` chamou o `linkFAST.m` original localizado em `/MATLAB Drive/switch_simulation-Zenodo/SDP/linkFAST.m`, com `QETLAB-1.0`. Resultado informado: **24/24 PASS** (8 casos complexos por dimensão 2→2, 3→3, 2→3); maior erro de Frobenius **1.241e-16**, comparado à regra independente de Kraus; tolerância **1e-10**. Evidência textual: `evidence/linkfast-matlab-online-user-run.json`. O script de teste independente está em `scripts/qcl_verify_linkfast.m`.
- **Ressalva de proveniência:** o arquivo executado veio do pacote `switch_simulation-Zenodo`, e não foi confirmado bit a bit contra o blob Git `ed0887674f01882b6c83f8532e13b9f53ac50ddf`. O resultado prova compatibilidade numérica **no caso estado→canal**, não equivalência multi-slot nem validação de FO/QC-CC. O runner `scripts/run_linkfast_octave.py` ainda não foi executado neste ambiente. **S0-P0-09 continua parcial em seu escopo amplo.**
- O código acadêmico é GPL-3.0; **nenhuma cópia de fonte GPL** é incluída no novo repositório.

### S4-01B — Quantum switch restrito executado no MATLAB Online

- O operador executou `scripts/qcl_verify_switch_restricted.m` no MATLAB Online **R2026b Update 2**, usando a função `linkFAST.m` acadêmica e QETLAB.
- **8/8 PASS**, erro máximo de Frobenius **1.1274368112207335e-16** (tolerância `1e-10`), incluindo **4 casos com interferência imaginária não nula** na matriz reduzida do controle.
- Comparação: tensor de processo do *quantum switch* com entrada-alvo `|0⟩`, controle `|+⟩` e saída do alvo descartada, versus simulação por Kraus e traço parcial independente. Evidência estruturada em `evidence/switch-restricted-matlab-online-user-run.json`.
- O operador também reportou `Mesmo código de referência: true`, após `webread` da revisão Git fixa e `strcmp` com normalização CRLF→LF do código local Zenodo. A correspondência textual **não** é um hash criptográfico dos bytes locais.
- **S4-01A + S4-01B: 32/32 testes reportados PASS.** Esse resultado valida as convenções no escopo restrito, **não** o comb FO completo nem o QCS-01. Não foi resolvido nenhum SDP do problema principal.

## S4-02a — Piloto de solver executado em comb clássico de 1–2 slots (v0.4.1a1)

Foi implementado um comb de ordem fixa **A→B**, restringindo os operadores PSD a matrizes **diagonais**, o que reduz o problema a um LP resolúvel por `scipy.optimize.linprog`/HiGHS. Os vetores primal e dual foram extraídos do solver, convertidos em frações e verificados **exatamente** por `scripts/verify_fo_reduced_lp_pilot.py`, que não chama solver. Os operadores diagonais também foram validados numericamente pelo verificador de recorrência causal FO.

- 1 slot: **10 variáveis, 5 igualdades**, ótimo certificado `3/4`;
- 2 slots adaptativos: **42 variáveis, 21 igualdades**, ótimo certificado `15/16`;
- 2 slots com segunda entrada fixa (0 ou 1): **22 variáveis, 13 igualdades**, ótimo certificado `7/8`;
- vantagem de adaptação nessa tarefa clássica: **`1/16`**.
- **131/131 testes locais PASS** na suíte completa, conforme `evidence/fo-reduced-lp-suite-pytest.xml`.
- Tempos e pico cumulativo de RSS do processo estão em `evidence/fo-reduced-lp-pilot.json`; não medem RAM exclusiva de um solver SDP nem predizem canonicalização de quatro slots.

**Alcance limitado:** este é um **LP clássico, com cone PSD diagonal** e alvo de discriminação de canais. Não é um SDP FO quântico geral, não tem quantum switch como alvo e não prova nada sobre QCS-01. **S0-P0-06 e o gate de capacidade FO de quatro slots permanecem BLOQUEADOS**. Detalhes: `docs/SPRINT-4-REDUCED-LP-PILOT.md`.

## S4-02 — Portão de capacidade de um comb FO, quatro slots

`src/qclab/fo_capacity.py` contabiliza o modelo com PSDs explícitas `W₁,W₂,W₃,W₄,W_F`, fatores `P,I₁,O₁,I₂,O₂,I₃,O₃,I₄,O₄,F` e dimensões externas `P=F=4`, slot `I=O=2`.

| Variável | Resultado |
|---|---:|
| Blocos PSD por ordem | 5 |
| Dimensões dos blocos | 8, 32, 128, 512, 4096 |
| Parâmetros reais Hermitianos | 17.056.832 |
| Equações de recursão causal + normalização (entradas Hermitianas brutas) | 1.118.480 |
| Equações brutas extras em 1.225 pares para Choi 16×16 | 313.600 |
| Equações brutas totais, caso 1.225 pares com igualdade exata | 1.432.080 |
| Memória de armazenamento simples dos cinco PSDs complex128 | ≈260,27 MiB |
| RAM de canonicalização real | **desconhecida** |
| RAM do solver real | **desconhecida** |

**Atenção:** contagens para o **modelo FO declarado de igualdade de Choi**, não para a variante aproximada com norma diamante. Não estimam igualdade linearmente independente, dados `A`, slack, adjuntos, implementação CVXPY, duplicações de cones ou RAM efetiva; contagens para MIX/QC-CC são diferentes. Não confundir `260 MiB` com custo total do solver. O *gate* falha intencionalmente quando a canonicalização ou o solver não foram medidos, ou quando o teto de parâmetros é ultrapassado. S0-P0-06 **não** está encerrado.

## S4-03 — Núcleo causal FO e alvo quantum switch verdadeiro

- `src/qclab/fo_comb.py`: seis ordens de tipos AABB, etiquetas físicas distintas `A1/A2/B1/B2`, recursão de comb FO com PSDs e igualdades de traço parcial.
- Instâncias positivas sem memória para 1 e 2 slots, comparando inserção via `einsum` (W process tensor) com composição de canais por Kraus/Choi. Há ainda um **smoke test com 4 slots de qubit, mas dimensões externas P=F=1** para permitir materializar W=256×256. Esse smoke test **não é QCS-01**.
- `src/qclab/fo_problem.py` gera quatro pares icosaédricos em `η=λ=1/2` com alvo **quantum switch coerente CT→CT**. A candidata FO real é ABAB sem memória, descartando o controle inicial e preparando `|0⟩` no final. Isto é estratégia admissível porém muito restrita, **não o conjunto FO inteiro**.
- As distâncias Frobenius dos operadores de Choi são **diagnóstico numérico**, não erro diamante e não otimizadas. `half_diamond_error=null`, `solver.status=NOT_RUN`, `qcs01_viability=UNKNOWN` no JSON.
- **PENDENTE:** modelar a inserção do comb 4-slot com dimensões CT completas no backend de otimização; solver, extração primal-dual, verificador e SDP de viabilidade de verdade. **Não afirmar SDP resolvido.**

## S4-05 — Backend cônico real em instância POVM (executado externamente)

Em uma máquina macOS com Python 3.12, o operador executou `CVXPY/CLARABEL` para os problemas POVM quânticos de uma e duas consultas. O JSON reportado registra status primal/dual `optimal`, gaps numéricos `2,3913e-9` e `3,7746e-10`, e canonicalização `20×4` e `72×16`, respectivamente. O verificador reproduziu os resultados sem executar solver e todos os seis hashes de fonte foram conferidos contra o pacote v0.4.2a1.

- Fonte: `evidence/fo-quantum-povm-cvxpy-local.json`
- Auditoria: `evidence/fo-quantum-povm-cvxpy-audit.json`
- Status: **PASS NUMÉRICO / CONE SDP REAL** para a otimização de POVM.
- Ressalva: menores autovalores dos slacks duais aproximadamente `-4,63e-10` e `-3,07e-10`; **não são testemunhas duais rigorosamente factíveis**. A RAM é pico acumulado do processo; nenhuma conclusão de capacidade de quatro slots.
- **Escopo:** POVM de discriminação de canais de substituição, não um comb FO geral nem o QCS-01.

## S4-06 — SDP causal de um slot com Clarabel (relato externo)

- O operador executou com CVXPY/Clarabel o comb causal de um slot (`P,I,O,F` qubits), restrições explícitas `Tr_F W = W1 ⊗ I_O` e `Tr_I W1 = I_P`. Primal e dual `optimal`, `valid_numeric=true`.
- Primal `0.749999999785532`, dual `0.7499999999308107`, gap numérico `1.452786779765347e-10`; resíduos de causalidade `4.44e-16` e `1.17e-15`.
- Duas margens duais levemente negativas (`-4.22e-11` e `-3.86e-11`) impedem afirmar factibilidade dual **exata** a partir das matrizes numéricas. O ótimo `3/4` já possui certificado racional independente.
- Conificação observada: primal `700×272`, dual `564×68`; RSS cumulativo após `133.078125 MiB`, não estimativa isolada do custo do solver.
- Evidência: `evidence/fo-one-slot-clarabel-console-user-run.json`. **Somente saídas do terminal foram fornecidas, não o JSON completo contendo testemunhas e hashes.**
- **Não é QCS-01.** Próxima tarefa: comb causal de dois slots com verificação independente e gate de capacidade.

## S4-04 — Verificador numérico de combs

- `src/qclab/fo_validation.py`: verifica independentemente rótulos, positividade via `eigvalsh`, Hermiticidade e igualdades de traço causal para blocos externos numéricos. Testes incluem perturbações de normalização e não-Hermitianos.
- A aceitação é `valid_numeric` e **nunca** `VERIFIED_CERTIFICATE`; `certified_exact_psd=false`. Falta verificar primal e dual de um solver, com margens e intervalos.

## Estado final e dependências

| Etapa | Status | Próxima ação |
|---|---|---|
| S4-01 | **EXECUTADO / 32 DE 32 PASS (relatos externos)** | Identidade textual da versão Zenodo confirmada; FO/QC-CC completo não validado |
| S4-02 | PARCIAL / GATE BLOQUEADO | Instanciar piloto reduzido, medir RAM de canonicalização/solver; redimensionar 4-slot |
| S4-03 | PARCIAL | Compilar FO/ABAB como SDP com target switch e subset de base em backend apropriado |
| S4-04 | PARCIAL | Verificar witness do **SDP comb FO** e adjunto, com certificado independente |
| S4-05 POVM cônico | **NUMERIC_VALIDATED_EXTERNALLY** | Implementar comb FO de um slot com restrições causais explícitas |
| S4-06 comb causal de 1 slot | **NUMERIC_PASS_EXTERNALLY** | Obter arquivo JSON integral e formular 2 slots |
| QC-CC | FORA DO ESCOPO | Proposição 5 de Wechs continua P0, Sprint 5 |

### Evidência externa (MATLAB Online)

O operador enviou o log completo da execução estado→canal (24/24 PASS, erro máximo `1.241e-16`) e o JSON de execução do switch restrito (8/8 PASS, erro máximo `1.1274368112207335e-16`), preservados nos dois arquivos `evidence/*matlab-online-user-run.json` e `evidence/switch-restricted-matlab-online-user-run.json`. A comparação textual do `linkFAST.m` com a versão Git fixada retornou `true` após normalização das quebras de linha. Não houve conferência criptográfica dos bytes locais, nem execução de SDP.

### Reproduzir offline

```bash
python -m pip install -e '.[dev]'
python -m pytest
PYTHONPATH=src python scripts/run_sprint4.py
PYTHONPATH=src python scripts/verify_sprint4_audit.py
PYTHONPATH=src python scripts/run_linkfast_octave.py
```

### Reproduzir comparação MATLAB quando houver dependências

Obter separadamente o código acadêmico `mtcq/switch_simulation` no commit indicado e QETLAB compatível. Não distribuir/colar o código GPL no repositório do QCL. No ambiente com Octave:

```bash
PYTHONPATH=src python scripts/run_linkfast_octave.py \
  --baseline-dir /path/to/switch_simulation/SDP \
  --qetlab-dir /path/to/QETLAB
```

Uma execução bem-sucedida precisa retornar `VERIFIED_NUMERIC_AGAINST_EXECUTED_MATLAB` e o erro numérico. Ela **não** fornece por si só um certificado FO/QC-CC.

Arquivos: `evidence/sprint4-pilot-audit.json`, `evidence/fo-abab-capacity.json`, `evidence/sprint4-pytest.xml`.
