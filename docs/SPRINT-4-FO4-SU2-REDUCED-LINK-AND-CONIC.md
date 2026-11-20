# Sprint 4.12 — Schur SU(2), ligação FO4 integralmente reduzida e calibração cônica

**Versão:** `0.4.12a1` · **Contrato:** `QCL-MATH-001/v0.2.1` · **Problema original QCS-01:** `UNKNOWN`.

## Resultado implementado e limites

Implementação numérica completa do **espaço de comutante SU(2) dos dez fatores de spin** do operador terminal FO de quatro slots, sem formar a matriz terminal complexa `4096×4096`. Constrói uma base de Clebsch–Gordan real da representação física (fundamental e antifundamental) para `n=10`, com dois fatores externos de controle invariantes. Integra a representação ao **operador linear de ligação Choi de quatro slots** e ao seu adjunto Hilbert–Schmidt, para **todos os seis setores**, não apenas estratégias fatorizadas. Causalidade/adjunto em coordenadas reduzidas foram verificados para **um e dois slots**; a versão de quatro slots ainda não possui operador causal reduzido nem restrições `A(W)=b` integradas a solver.

Um **SDP CVXPY de um slot**, com objetivo linear sintético SU(2)-invariante, compara a representação reduzida contra uma otimização FO irrestrita equivalente. O código do SDP e seu verificador independente estão preparados; **o solve com CVXPY/Clarabel não foi executado neste ambiente e depende da execução no Mac**. Os testes locais não exigem CVXPY. Não há teste do quantum switch em 1.225 pares nem conclusão de viabilidade FO, MIX ou QC-CC.

## Parâmetros e prova de PSD

Para quatro slots CT, os alvos e as portas internas são dez fatores de qubit transformados sob a conjugação diagonal SU(2), enquanto o controle externo de entrada/saída permanece invariante (fator de dimensão 4). A equivalência da conjugada à fundamental segue `ε V* ε† = V` para SU(2). Seja `Q_j` a base CG **física** com forma `Q_j ∈ ℂ^{1024 × m_j × (2j+1)}`. O operador covariante tem decomposição unitária

\[
W = \bigoplus_{j=0}^{5} \left(X_j\otimes I_{2j+1}\right),\qquad X_j\in\mathsf H_{4m_j},\qquad W\succeq 0\iff X_j\succeq 0\ \forall j.
\]

A igualdade é em coordenadas de Schur; o código armazena `Q_j` sobre a dimensão de spin 1024 e os blocos `X_j`, **nunca** o operador físico completo sobre 4096.

| Spin j | Multiplicidade m_j | Bloco PSD X_j | Parâmetros reais Hermitianos |
|---|---:|---:|---:|
| 0 | 42 | 168×168 | 28.224 |
| 1 | 90 | 360×360 | 129.600 |
| 2 | 75 | 300×300 | 90.000 |
| 3 | 35 | 140×140 | 19.600 |
| 4 | 9 | 36×36 | 1.296 |
| 5 | 1 | 4×4 | 16 |
| **Total** | | | **268.736** |

O terminal irrestrito exige `4096² = 16.777.216` parâmetros reais Hermitianos. A redução no **subespaço covariante** é `98,3982086%`. Esta é uma redução da parametrização PSD, **não** uma comprovação de que um solver pode impor todas as igualdades causais com essa memória.

## Ligação Choi para os seis setores — sem W denso

Para cada par de Chois de caixas A/B e ordem física, o kernel calcula o tensor `G_j` sobre os índices da entrada/saída-alvo, e índices de multiplicidade `a,b`. A contração acumula o índice de irrep `m` em cada setor:

\[
G_j(p,q;a,b)=\sum_{m=1}^{2j+1}\sum_{x,x'} Q_j(p,x;a,m)\,J_{\rm slots}(x,x')\,\overline{Q_j(q,x';b,m)}.
\]

Os índices `p,q` designam apenas os qubits-alvo de `P,F`; os quatro canais estão nos oito qubits internos. Em código o produto de Choi é transposto para obedecer ao *link* na convenção `input⊗output`. `L(X)` contrai `G_j` com o bloco `X_j` e reinsere separadamente os dois controles externos. O adjunto computa `L*(Y)_j` pela contração complexa com `conj(G_j)`, satisfazendo

\[
\langle L(X),Y\rangle_{HS}=\sum_j\langle X_j,L^*(Y)_j\rangle_{HS}.
\]

Os testes usam operadores e multiplicadores **complexos não Hermitianos**, além dos testes físicos. Para `n=1,2` a ligação é comparada com um **link denso irrestrito independente**. Para `n=4`, em todas as seis ordens AABB/ABAB/ABBA/BAAB/BABA/BBAA, o resultado é comparado com uma Choi gerada diretamente pelo circuito CT coerente, não por outro caminho Schur.

### Testemunhas físicas explícitas

- **FO uniformemente despolarizante:** `W=I_4096/64`, sem nunca alocar essa matriz; todos os blocos reduzidos são `X_j=I_(4m_j)/64`. A saída externa é `I_16/4` para quaisquer canais CPTP usados nos slots.
- **FO com controle preservado:** a Choi processual é rank 1, composta por pares de Bell temporais entre `P.target -> I1`, `O1 -> I2`, `O2 -> I3`, `O3 -> I4`, `O4 -> F.target`, e pela Choi da identidade entre controle de entrada e saída. O vetor é invariante, portanto só o setor `j=0` é não nulo. Este comb implementa `Id_C ⊗ (U_4 U_3 U_2 U_1)` quando as caixas são unitárias; canais com amortecimento de amplitude e descoerência também foram comparados com um produto de Kraus **independente**.

**Essas testemunhas não realizam o quantum switch**, porque as consultas físicas são de uma única ordem fixa. Servem para conferir PSD, causalidade onde o espaço denso é seguro, preservação de controle e conexão da Choi.

## Adjunto causal reduzido e calibração de solver

Para layouts CT de um/dois slots, as matrizes físicas de dimensões 64 e 256 são pequenas o bastante para validação independente. Há lift `E`, extração `E†`, mapa causal `A∘E` e seu adjunto correto `E*∘A*`. A extração de coordenadas para W covariante usa **média sobre o índice de irrep**, enquanto o adjunto `E*` usa **traço sem normalização por `(2j+1)`**. Confundir média com traço violaria a identidade de adjunção.

No **SDP de um slot** (`P=F=4`), o modelo irrestrito contém uma variável Hermitiana PSD `W` 64×64 e as duas condições de causalidade; o modelo reduzido tem blocos PSD **8×8, 12×12 e 4×4**, com mesma função objetivo sintética. O objetivo é obtido de blocos Hermitianos fixados por seed 412 e é **SU(2)-invariante**, não um substituto da Choi do switch. A comparação é válida porque a simetrização dos combs preserva a viabilidade e o valor desse objetivo. Aceitamos `optimal_inaccurate` **somente com** matrizes primal e causais passando no verificador numérico com tolerância `2e-6` e diferença de ótimos até `2e-5`.

**Limite:** ter um SDP reduzido testado para **um slot** não constitui um SDP reduzido de quatro slots. Não há aqui montagem das cinco igualdades de causalidade em espaço CG dez-spin nem o sistema simultâneo dos 1.225 pares.

## Evidência local e capacidade

- **41 testes aprovados localmente** com NumPy/SciPy/pytest e sem CVXPY; teste de integração cônica é opt-in quando CVXPY está disponível (`QCL_RUN_CONIC_IN_TESTS=1`).
- Base física dez-spin: erro Frobenius de ortonormalidade `1,2714e-14`.
- Seis ordens: erro máximo da ligação física coerente `4,4424e-15`, erro máximo da adjunção complexa `1,7902e-15`.
- Benchmark local (ambiente isolado): ~`1,7 s` para seis ordens mais testes reduzidos; pico RSS cumulativo ~`204 MiB`; `tracemalloc` ~`92,6 MB`. **Estes números não estimam a RAM do solver de quatro slots**.
- `source_sha256` cobre os arquivos novos, convenções antigas e manifesto da base congelada. Os relatórios registrados no Mac carregarão hashes dos bytes reais daquele checkout.

## Comandos no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main

OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest \
  tests/test_qcs01_su2_reduced.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_reduced.py \
  --output evidence/qcs01-su2-reduced-link-local.json

.venv312/bin/python scripts/verify_qcs01_su2_reduced.py \
  evidence/qcs01-su2-reduced-link-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_reduced_sdp.py \
  --solver CLARABEL --dry-run \
  --output evidence/qcs01-su2-fo1-capacity-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_reduced_sdp.py \
  --solver CLARABEL \
  --output evidence/qcs01-su2-fo1-conic-clarabel-local.json

.venv312/bin/python scripts/verify_qcs01_su2_reduced_sdp.py \
  evidence/qcs01-su2-fo1-conic-clarabel-local.json
```

Esperado: 41 testes aprovados ou 40 aprovados e 1 skip (teste cônico opt-in) no checkout com CVXPY; `valid_numeric_su2_reduced_link=true`, seis ordens, `verifier_solver_calls=0`. Na comparação cônica, esperamos `valid_numeric=true` e os dois objetivos praticamente idênticos, **mas isso deve ser confirmado pelo solve real no Mac**.

## Portão seguinte

Sprint 4.13: formular o **operador causal A e seu adjunto em dez spins diretamente no comutante**, com verificação rigorosa dos espaços de cada igualdade e memoriais do solver antes de montar as 1.225 condições exatas. Se a invariância da malha discreta não for demonstrada, empregar a equivalência exata da base com a identidade universal para formular o problema corretamente. Depois distinguir FO (união de seis ordens), MIX (envoltório convexo) e QC-CC (históricos).

**QCS-01 permanece `UNKNOWN`.**
