# Sprint 4 — SDP causal de um slot, com testemunhas primal/dual e prova exata

**Versão:** 0.4.3a1. **Status:** formulação e testes locais implementados; **execução do solver CVXPY/Clarabel reportada posteriormente pelo operador** (ver resultados abaixo). Não interpretar as testemunhas analíticas como resultados de execução do solver.

## Contexto científico

A Sprint 4 demonstrou otimização de POVMs quânticas Hermitianas, mas sem variáveis de processo com equações causais. Este piloto é o primeiro a otimizar efetivamente um comb FO determinístico de **um slot**, com variáveis PSD de processo e causalidade **explicitamente imposta**. É um passo de validação de infraestrutura: **não** é o quantum switch, não são dois oráculos A/B desconhecidos, não é FO de quatro slots e não resolve QCS-01.

As portas em ordem física são `P(2),I(2),O(2),F(2)` e os operadores são Choi não normalizados com convenção `input ⊗ output`.

As duas hipóteses equiprováveis são canais de substituição `Φ_h(X)=Tr(X)ρ_h`, em que

```
ρ0 = [[4/5, 0], [0, 1/5]]
ρ1 = [[1/2, 2/5], [2/5, 1/2]]
```

O input externo é fixado em `|0⟩_P` para computar a pontuação de discriminação; a saída `F` codifica a resposta em sua base computacional. Apesar desse **objetivo restrito**, o conjunto viável inclui **todos os combs causais determinísticos de um slot, com input e output qubit**, não apenas uma POVM pré-definida.

## Primal de comb causal completo (um slot)

Definimos `W` Hermitiano de tamanho **16×16** no espaço `P I O F` e `W1` Hermitiano **4×4** no espaço `P I`:

```
max       <H, W>
subject   W ⪰ 0,
          W1 ⪰ 0,
          Tr_F W = W1 ⊗ I_O,
          Tr_I W1 = I_P.
```

O observável de recompensa é

```
H = 1/2 Σ_{h∈{0,1}} |0><0|_P ⊗ I_I ⊗ ρ_h^T_O ⊗ |h><h|_F.
```

Como as matrizes do teste são reais simétricas, `ρ_h^T = ρ_h`; para matrizes complexas a transposta explícita deve ser preservada. A recompensa é a probabilidade média de acertar a hipótese após uma utilização do canal.

A igualdade de Choi é a restrição de normalização causal da ordem `P→I→O→F`. O comb pode incluir memória quântica entre pré-processamento e pós-processamento, desde que satisfaça essas igualdades.

## Dual explícito

`X` é Hermitiano **8×8** em `P I O`; `Y` é Hermitiano **2×2** em `P`:

```
min       Tr Y
subject   X ⊗ I_F - H ⪰ 0,
          Y ⊗ I_I - Tr_O X ⪰ 0.
```

O primal tem **272 parâmetros Hermitianos reais** (256+16), **dois blocos PSD** e **68 entradas reais Hermitianas brutas** nas equações causais (64+4; não é posto independente). O dual tem **68 parâmetros Hermitianos reais** (64+4) e **dois blocos PSD**. O formato conificado efetivo é coletado pelo script no Mac; números de RAM do piloto POVM anterior não podem ser extrapolados.

## Certificado rigoroso independente do solver

Seja `M = [[4/5,-2/5],[-2/5,1/5]]`, o efeito ótimo de Helstrom. Seja `Y_H = [[9/20,1/10],[1/10,3/10]]` uma testemunha dual do problema de Helstrom com `Tr Y_H = 3/4`.

A testemunha primal analítica é

```
W1 = J_id(P,I)
J_post(O,F) = M^T ⊗ |0><0|_F + (I−M)^T ⊗ |1><1|_F
W = W1 ⊗ J_post
```

A testemunha dual analítica é

```
X = |0><0|_P ⊗ I_I ⊗ Y_H^T_O
Y = (3/4) |0><0|_P.
```

Todas as operações envolvidas são racionais. `src/qclab/fo_one_slot_sdp.py::exact_one_slot_comb_witness()` verifica exatamente a normalização causal, os objetivos primal/dual e a decomposição dos slacks sem chamar solver. A positividade de matrizes grandes (16×16) é demonstrada **composicionalmente**, via produtos tensoriais e blocos 2×2 racionais PSD, e não por uma falsa chamada ao verificador de menores de 16×16. O certificado fornece **ótimo exato = 3/4** e **gap = 0**, condicionado às relações e ao objetivo apresentados nesta formulação.

Existe também uma validação cruzada entre `apply_comb_to_slots` / `apply_choi` já existentes no projeto e a pontuação do novo processo: 68% de acerto sob hipótese 0, 82% sob hipótese 1, média 75%.

## Executar no Mac (CVXPY/Clarabel já instalados)

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_one_slot_sdp.py \
  --solver CLARABEL \
  --output evidence/fo-one-slot-clarabel-local.json

.venv312/bin/python scripts/verify_fo_one_slot_sdp.py \
  evidence/fo-one-slot-clarabel-local.json
```

**O primeiro script executa o SDP cônico real**, imprime o status, erro de causalidade, autovalores mínimos, gap, tempo e picos reportados de memória. O segundo reconstrói as testemunhas do JSON, verifica as duas restrições causais, quatro slacks PSD, objetivos, gap, certificado analítico e hashes de cinco fontes **sem chamar solver**.

Expectativa original, posteriormente confirmada numericamente em logs externos: `primal ≈ 0.75`, `dual ≈ 0.75`, diferenças < `2e-6`, `verifier_solver_calls = 0`. O controle de erros é numérico. A parte exata é comprovada separadamente pelo certificado racional independente.

Os resultados `optimal` sozinhos não serão suficientes; os slacks duais podem registrar pequenos autovalores negativos dentro das tolerâncias, o que não equivale a factibilidade rigorosa.

## Execução real com Clarabel no Mac — observada via logs do operador

**Execução externa informada em 2026-11-19, posterior à criação desta versão:** o operador executou `scripts/run_fo_one_slot_sdp.py` e `scripts/verify_fo_one_slot_sdp.py` em seu Mac. Ambos reportaram `valid_numeric=true`; o solver CVXPY/Clarabel retornou `optimal` para primal e dual. O resultado foi preservado em [`evidence/fo-one-slot-clarabel-console-user-run.json`](../evidence/fo-one-slot-clarabel-console-user-run.json).

| Métrica reportada | Valor |
|---|---:|
| Primal | 0,749999999785532 |
| Dual | 0,7499999999308107 |
| Gap numérico | 1,452786779765347e-10 |
| Erros causais (Frobenius, primeiro e final) | 4,441e-16 ; 1,174e-15 |
| Mínimo PSD `W` | +2,145e-10 |
| Mínimo PSD `W1` | +0,499999998875 |
| Mínimo PSD `dual_x` | -4,222e-11 |
| Mínimo PSD `dual_y` | -3,856e-11 |
| Matriz conificada primal | 700 × 272 |
| Matriz conificada dual | 564 × 68 |
| Tempo de canonicalização (ambos) | 0,059135 s |
| Tempo de resolução primal + dual | 0,058814 s |
| Pico cumulativo de RSS do processo antes → depois | 103,80 → 133,08 MiB |
| Verificador: chamadas ao solver | 0 |

**Proveniência:** foi fornecida a **saída do terminal**, mas ainda não o arquivo JSON completo com as testemunhas e hashes de código. Os números acima são evidência externa reportada, **não** verificação independente dos bytes de um arquivo completo neste runtime. O certificado racional exato de (3/4) já existia e é distinto desses resultados numéricos.

**Atenção:** os menores autovalores duais negativos são tolerados numericamente mas não demonstram factibilidade dual rigorosa; `ru_maxrss` é marca d'água cumulativa, não incremento de memória exclusivo do SDP. Este benchmark é um comb causal geral de **um** slot com objetivo de discriminação de **canais de substituição** — não um comb de quatro slots nem o problema QCS-01.

## Próxima decisão

Depois de receber e auditar o relatório real do Mac, repetir com dois slots **causais** e uma instância que gere ganho adaptativo quântico, mantendo custos observados, verificação independente, e o gate de capacidade antes de qualquer escala em direção aos quatro slots de QCS-01.
