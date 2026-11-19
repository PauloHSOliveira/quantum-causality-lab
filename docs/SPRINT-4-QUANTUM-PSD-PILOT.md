# Sprint 4 — primeiro piloto com coerência quântica e cones PSD Hermitianos

**Versão:** `0.4.2a1` · **Status:** **IMPLEMENTADO / VERIFICADO NO ESCOPO RESTRITO**. O SDP completo de FO/ABAB com quatro slots continua **PENDENTE**.

## Problema físico — canal de substituição, 1–2 consultas

Considere duas hipóteses equiprováveis sobre um canal qubit desconhecido: em `h∈{0,1}`, cada consulta ao mesmo canal devolve o estado `ρ_h`, independentemente da entrada (`Φ_h(X)=Tr(X)ρ_h`). Os estados não comutam:

\[
\rho_0=\begin{pmatrix}\frac45&0\\0&\frac15\end{pmatrix},\qquad
\rho_1=\begin{pmatrix}\frac12&\frac25\\\frac25&\frac12\end{pmatrix}.
\]

Um circuito de ordem fixa prepara uma entrada de cada consulta, guarda as saídas e faz uma **medição conjunta de dois resultados**. Com `n=1` ou `n=2` consultas, seu estado disponível é `σ_h=ρ_h^{⊗n}`, dimensão de saída `d=2^n`. A variável `M` é **um operador Hermitiano geral** (não apenas uma diagonal) para o primeiro resultado do POVM `{M,I−M}`. A estratégia não usa controle de ordem nem cobre todos os combs FO adaptativos, mesmo quando `n=2`.

## Primal, dual e benchmark de Helstrom

\[
\begin{split}
\mathrm{P}:\quad &\max_{0\preceq M\preceq I}\tfrac12\mathrm{Tr}(M\sigma_0)+\tfrac12\mathrm{Tr}((I-M)\sigma_1),\\
\mathrm{D}:\quad &\min_Y\mathrm{Tr}(Y),\quad Y\succeq\sigma_0/2,\quad Y\succeq\sigma_1/2.
\end{split}
\]

A identidade analítica independente de Helstrom fornece `P* = 1/2 + ||σ_0−σ_1||_1/4`. Para POVMs **diagonais na base computacional**, o valor restrito é `P_diag = 1/2 + Σ_i |(σ_0−σ_1)_{ii}|/4`. Esses benchmarks são independentes dos otimizadores e mostram uma vantagem estritamente quântica da medição não diagonal.

### Testemunha racional **exata**, 1 consulta

\[
M=\begin{pmatrix}\frac45&-\frac25\\-\frac25&\frac15\end{pmatrix},\qquad
Y=\begin{pmatrix}\frac9{20}&\frac1{10}\\\frac1{10}&\frac3{10}\end{pmatrix}.
\]

O verificador com `Fraction` confirma **todos os menores principais** de `M`, `I−M`, `Y−ρ₀/2`, `Y−ρ₁/2` não negativos. As funções objetivo coincidem exatamente em **`3/4`**, com gap **`0`**. O melhor POVM diagonal alcança apenas **`13/20`**, vantagem coerente rigorosa de **`1/10`**. Os certificados são do **SDP de discriminação binária**, não de QCS-01.

### Execução numérica de 1 e 2 consultas

O ambiente de execução original do piloto não tinha CVXPY, Clarabel nem SCS instalados; a execução externa posterior com CVXPY/Clarabel é documentada abaixo. Para evitar bloquear os experimentos, foi implementado um **método numérico de aproximação externa do cone PSD**: cada desigualdade `H≽0` é substituída temporariamente por cortes lineares `v*Hv≥0`. O **HiGHS** resolve LPs sucessivos; autovetores dos slacks com autovalor negativo geram novos cortes. Ao final, as testemunhas são reparadas numericamente (projeção de `M` sobre `[0,I]` e deslocamento de `Y` por `tI`), então PSD e dualidade são **reverificados independentemente**.

**Não se trata de canonicalização nem execução de um solver cônico SDP nativo.** É, porém, uma otimização **sobre efeitos Hermitianos completos** de um problema de discriminação quântica. Os resultados numéricos não são prova; as tolerâncias são declaradas. A testemunha racional de um slot é certificada independentemente do otimizador.

| Métrica | 1 consulta | 2 consultas |
|---|---:|---:|
| Dimensão Hermitiana `d` | 2 | 4 |
| Parâmetros reais, primal + dual | 8 | 32 |
| Restrições de cone PSD (duas por formulação) | 4 | 4 |
| Ótimo analítico de Helstrom | 0,7500000000 | 0,8069414027 |
| Melhor medição somente diagonal | 0,6500000000 | 0,6950000000 |
| Vantagem da coerência | 0,1000000000 | 0,1119414027 |
| Valor primal numérico (execução local) | 0,7499999869 | 0,8069413928 |
| Valor dual numérico (execução local) | 0,7500000276 | 0,8069415713 |
| Gap primal-dual numérico | 4,07×10⁻⁸ | 1,78×10⁻⁷ |
| LPs HiGHS executados | 54 | 220 |

Os tempos e RSS cumulativos do processo ficam armazenados em `evidence/fo-quantum-povm-pilot.json`. **A RAM de canonicalização CVXPY e a RAM de um solver cônico não foram medidas.** Não usar esses valores como estimativa do SDP FO de quatro slots.

## Execução externa de SDP cônico real — CVXPY + Clarabel

**Confirmada a partir do JSON fornecido pelo operador (Mac, Python 3.12):** as instâncias de uma e duas consultas foram executadas com `cvxpy/CLARABEL`, ambos os primal/dual com status `optimal`. O registro completo dos blocos PSD, matrizes Hermitianas de testemunhas, métricas e hashes está em [`evidence/fo-quantum-povm-cvxpy-local.json`](../evidence/fo-quantum-povm-cvxpy-local.json), com auditoria separada em [`evidence/fo-quantum-povm-cvxpy-audit.json`](../evidence/fo-quantum-povm-cvxpy-audit.json).

| Medida reportada | 1 consulta | 2 consultas |
|---|---:|---:|
| Valor primal | 0,749999997724779 | 0,8069414018031347 |
| Valor dual | 0,7500000001160527 | 0,8069414021805947 |
| Gap numérico | 2,3913×10⁻⁹ | 3,7746×10⁻¹⁰ |
| Matriz `A` conificada (primal e dual) | 20×4 | 72×16 |
| Canonicalização de primal + dual | 0,038235 s | 0,032505 s |
| Solver primal | 0,001892 s | 0,009104 s |
| Solver dual | 0,000137 s | 0,000812 s |
| `tracemalloc` pico da canonicalização | 1.123.010 bytes | 689.016 bytes |
| `ru_maxrss` acumulado após o caso | 108,27 MiB | 108,69 MiB |

O verificador **foi reexecutado independentemente** a partir do JSON reconstruído do relatório enviado pelo operador, com `verifier_solver_calls: 0` e `valid_numeric: true` para ambos os casos. Os **seis hashes SHA-256** dos arquivos de código correspondem ao pacote de fonte publicado v0.4.2a1. Os dados da execução propriamente dita continuam sendo **relato externo**, não solver executado neste ambiente.

**Cautelas:** a menor margem dual é `-4,63×10⁻¹⁰` (1 consulta) e `-3,07×10⁻¹⁰` (2 consultas), não constituindo factibilidade dual rigorosa. O campo `dual_upper` nomeia um valor objetivo **numérico**, não um limite superior certificado. `ru_maxrss` é *high-water mark* acumulado; `tracemalloc` não mede alocações nativas do solver. A frase genérica sobre HiGHS presente no campo `limitations` do relatório é herdada do template; o backend efetivamente executado nesses registros foi Clarabel.

**Classificação:** `NUMERIC_VALIDATED_WITH_CONIC_SOLVER` para o piloto POVM; `EXACT_RATIONAL_1SLOT` para a testemunha racional analítica; `UNKNOWN` para QCS-01. Ainda **não** temos comb FO de um slot com equações causais explícitas.

## Backend conic SDP opcional

Quando `cvxpy` + `clarabel` ou `scs` estiverem disponíveis, as mesmas matrizes e desigualdades são modeladas por variáveis `cp.Variable((d,d), hermitian=True)` e restrições `>>0` explícitas. O runner mede tempo de canonicalização, `tracemalloc` de Python, RSS cumulativo do processo, formato de `A` canonicalizado e tempos reportados pelo solver. **O backend foi executado posteriormente em máquina externa do operador**, como registrado acima, mas não foi executado no runtime inicial deste relatório. Não atribuir os resultados HiGHS à execução Clarabel.

```bash
python -m pip install -e '.[dev,sdp]'
PYTHONPATH=src python scripts/run_quantum_tester_sdp.py --backend cvxpy --solver CLARABEL \
  --output evidence/fo-quantum-povm-cvxpy-local.json
PYTHONPATH=src python scripts/verify_quantum_tester_sdp.py \
  evidence/fo-quantum-povm-cvxpy-local.json
```

Para reproduzir com o backend local disponível:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src \
  python scripts/run_quantum_tester_sdp.py --backend cutting_plane
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src \
  python scripts/verify_quantum_tester_sdp.py
python -m pytest tests/test_quantum_tester_sdp.py
```

Os arquivos JSON guardam matrizes primal e dual (partes real e imaginária), status de proveniência, diagnósticos PSD, gap, orçamento de variáveis e hashes de fonte. O verificador **não chama nenhum solver**. Testes negativos corrompem testemunhas e metadados.

## Limitações e critério do próximo marco

1. O piloto **não** otimiza os blocos causais `W₁,W₂,WF` de um comb FO geral. A causalidade é garantida construtivamente pelo circuito restrito (consultas em ordem conhecida e medição final). A expressão `n_equality_constraints=0` significa que a normalização do POVM foi eliminada pela parametrização `{M,I−M}`, não que combs gerais dispensam igualdades de causalidade.
2. Há **apenas um canal desconhecido** por hipótese, chamado 1 ou 2 vezes. Não há duas caixas A/B independentes como em QCS-01.
3. A vantagem da coerência é apenas entre POVMs diagonais e POVMs Hermitianos completos nesse cenário, **não** uma vantagem de ordem causal indefinida.
4. O piloto do LP diagonal da versão 0.4.1a1 tinha **outro problema físico**, com dois canais clássicos distintos e controle adaptativo. Seus números 75%/93,75% não são diretamente comparáveis aos deste piloto.
5. O **próximo marco** é executar o backend CVXPY cônico, depois otimizar um comb quântico geral de 1 slot com as equações `Tr_{out} W=I` e verificar primal/dual e memória efetiva. Somente depois escalar para 2 e 4 slots. O `capacity_gate` de FO/ABAB completo continua **BLOCKED**.

**Classificação científica:** `VERIFIED_EXACT_RATIONAL_1SLOT` para o certificado racional; `NUMERIC_NOT_CERTIFIED` para os resultados de otimização; `UNKNOWN` para QCS-01.
