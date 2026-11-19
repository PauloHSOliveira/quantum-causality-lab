# Quantum Causality Lab — SDP FO causal de dois slots

**Release experimental:** `0.4.4a1` · **Status local:** implementação e 16 testes aprovados; **CVXPY/Clarabel ainda não executado nesta máquina**. Próxima execução: Mac do operador. **Não resolve QCS-01.**

## Escopo e controles

O processo físico tem ordem **A→B**, dois slots quânticos com entrada/saída qubit, uma saída final clássica binária, e entrada externa trivial `dim(P)=1`. A matriz Choi do comb `W` é Hermitiana geral (32×32); `W2` é 8×8 e `W1` é 2×2. Todas as matrizes são otimizadas em cones PSD completos, **não** no subconjunto diagonal.

O objetivo discrimina duas hipóteses equiprováveis de **canais clássicos de medir/preparar**, embutidos como CPTP quânticos. As probabilidades exatas são as do experimento LP de dois slots da Sprint 4:

- `A_h(o1)` para h=0: (3/4,1/4); para h=1: (1/4,3/4), independente da entrada i1.
- `B_h(o2=1|i2)` para h=0: (1,3/4); para h=1: (1/4,0).

Cada `J_A`/`J_B` é diagonal em `input⊗output` e o funcional de êxito é `H = 1/2 Σ_h J_Ah^T ⊗ J_Bh^T ⊗ |h><h|`, Hermitiano 32×32. Para essas matrizes clássicas, a transposição não altera as entradas. Para canais complexos futuros, ela deverá ser aplicada explicitamente.

## Primal: comb Hermitiano geral

```
max Tr(H W)
s.t. W >= 0, W2 >= 0, W1 >= 0
     Tr_F(W) = W2 ⊗ I_O2
     Tr_I2(W2) = W1 ⊗ I_O1
     Tr_I1(W1) = 1
```

Ordem tensorial do processo `I1 O1 I2 O2 F`. A dimensão Hilbert total é 32, não 256 nem 4096; o piloto deliberadamente evita sistemas C/T externos e mantém P trivial. São **1092 parâmetros Hermitianos reais** e **273 entradas Hermitianas brutas de igualdade** (não necessariamente independentes). Há três variáveis PSD.

## Dual

`X2` atua em `I1 O1 I2 O2` (16×16), `X1` atua em `I1 O1` (4×4), `z` é escalar Hermitiano 1×1.

```
min z
s.t. X2 ⊗ I_F - H >= 0
     X1 ⊗ I_I2 - Tr_O2(X2) >= 0
     z I_I1 - Tr_O1(X1) >= 0
```

Há **273 parâmetros Hermitianos reais** no dual, e três restrições PSD. A atribuição `X2` pode ser diagonal ótima neste problema, mas o solver mantém `X2` e `X1` **Hermitianos gerais**.

## Certificado analítico exato, independente do solver

O comando `exact_certificate()` constrói uma estratégia adaptativa determinística como testemunha primal: usar `i1=0` e escolher `i2=0` quando `o1=0`, `i2=1` quando `o1=1`; depois escolher a hipótese mais provável dado `(o1,o2)`. Todos os elementos são racionais.

O dual escolhe a cada estado de histórico os máximos de payoff futuro (recursão Bellman). Os três slacks duais ficam diagonais não negativos, **logo PSD no cone Hermitiano irrestrito**. O primal é diagonal não negativo, satisfaz as três causalidades, e tem mesmo valor objetivo que o dual:

```
primal = 15/16 = 0.9375
dual   = 15/16 = 0.9375
gap    = 0 (exato)
```

Comparação independente por enumeração de políticas clássicas: com a segunda entrada **fixa**, o ótimo é `7/8 = 0.875`; a adaptação do segundo input melhora exatamente em `1/16 = 0.0625`. **Este ganho é de feedback clássico**. A prova dual mostra que **não há ganho adicional de coerência quântica** para os canais desfasados desta instância. O valor exato 15/16 não é uma descoberta nova; é um benchmark rigoroso para validar um solver de combs quânticos gerais.

A evidência racional exata está em `evidence/fo-two-slot-exact-certificate.json`. Não há certificado para QC-CC ou quantum switch nesta etapa.

## Execução no Mac (CVXPY + Clarabel já configurados)

Primeiro, **inspecione o tamanho conificado**; a opção `--dry-run` executa canonicalização mas não resolve:

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_sdp.py \
  --solver CLARABEL --dry-run \
  --output evidence/fo-two-slot-capacity-local.json
```

Inspecione `canonical_primal_A_shape`, `canonical_dual_A_shape`, memória e tempo antes de avançar. Se a capacidade for aceitável, resolva:

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_sdp.py \
  --solver CLARABEL \
  --output evidence/fo-two-slot-clarabel-local.json

.venv312/bin/python scripts/verify_fo_two_slot_sdp.py \
  evidence/fo-two-slot-clarabel-local.json
```

Esperado, **não observado ainda pelo solver conico**: `primal≈0.9375`, `dual≈0.9375`, três resíduos causais ≲2e-6, PSD dentro da tolerância numérica, `valid_numeric=true`, `verifier_solver_calls=0`. A saída do solver continua sendo **numérica**, mas o ótimo 15/16 está **provado independentemente**.

## Limitações e próximos critérios

- O modelo é **FO A→B de dois canais prometidos**, não a simulação universal de duas caixas A/B com consultas (2,2) no QCS-01.
- Há vantagem de adaptação **clássica**; não atribuir a diferença a ordem indefinida, mudança no tempo ou emergência causal.
- O processo `W` e o dual são otimizados sobre PSD Hermitiano completo; a **testemunha ótima específica** é diagonal. Isso é esperado quando os canais da tarefa são clássicos.
- `ru_maxrss` é pico acumulado do processo e não RAM isolada da solução; `tracemalloc` não conta todas as alocações nativas.
- O próximo experimento cientificamente mais discriminante deve manter a formulação causal de dois slots mas usar **canais realmente não comutativos**, comparando estratégias com e sem operações quânticas/coerência; só depois planejar expansão para quatro slots e o quantum switch.
