# Sprint 4.5 — Comb causal quântico de dois slots, canais de substituição não comutativos

**Status:** benchmark analítico e construção primal/dual de comb causal verificados numericamente sem solver; implementação CVXPY/Clarabel pronta, **execução conic ainda pendente no Mac**. Não é simulação do quantum switch, nem resultado sobre QCS-01.

## Tarefa e recursos

Discriminar duas hipóteses equiprováveis `h=0,1` com **duas consultas ao mesmo canal desconhecido** de substituição `Φ_h(X)=Tr(X)ρ_h`. Os estados qubit (Hermitianos e não comutativos) são:

```
ρ0 = [[4/5, 0], [0, 1/5]]
ρ1 = [[1/2, 2/5], [2/5, 1/2]]
```

O processo quântico de ordem fixa tem slots `(I1,O1),(I2,O2)` e decisão binária final `F`. Entrada externa `P` é trivial (`d_P=1`); todos os outros sistemas têm dimensão 2. O solver otimiza **todos os combs determinísticos de dois slots** (`W` Hermitiano PSD 32×32, `W2` 8×8, `W1` 2×2), não somente POVMs. Os dois slots recebem o **mesmo** canal `Φ_h`, mas a formulação de comb é linear em cada slot separadamente.

## Primal causal

```
max Tr(H W)
s.t. W,W2,W1 ⪰ 0
     Tr_F W = W2 ⊗ I_O2
     Tr_I2 W2 = W1 ⊗ I_O1
     Tr_I1 W1 = 1
```

A ordem global é `I1,O1,I2,O2,F`. Na convenção de Choi não normalizada (input⊗output), `J_h=I_I⊗ρ_h`, `Tr_O J_h=I_I`, e

```
H = 1/2 sum_{h=0,1} J_h^T ⊗ J_h^T ⊗ |h><h|_F.
```

A transposição de Choi é necessária em geral (aqui as densidades originais são reais). O teste `test_complex_hermitian_phase_twist_checks_transposes` cobre explicitamente entradas complexas.

## Dual causal

`X2` Hermitiano 16×16, `X1` Hermitiano 4×4 e `z` Hermitiano 1×1:

```
min z
s.t. X2 ⊗ I_F - H ⪰ 0
     X1 ⊗ I_I2 - Tr_O2 X2 ⪰ 0
     z I_I1 - Tr_O1 X1 ⪰ 0.
```

O modelo tem os mesmos tamanhos de variável da Sprint 4.4: **1.092 parâmetros Hermitianos reais no primal** e **273 no dual**. O solver pode usar toda a álgebra Hermitiana, não somente matrizes diagonais.

## Benchmark independente: Helstrom com duas cópias

Como cada caixa descarta completamente sua entrada, toda dependência da hipótese pode ser representada por duas cópias do estado de saída. Qualquer estratégia causal de duas consultas corresponde a uma operação CPTP independente de `h` aplicada a `ρ_h⊗ρ_h`, seguida de decisão. Pela monotonicidade da distância traço, não pode superar Helstrom sobre as duas cópias. Esse valor é atingível por comb causal: guardar `O1` numa memória quântica, produzir entrada arbitrária no segundo slot e fazer uma POVM conjunta em `O1O2` após obter `O2`.

O ótimo é, portanto, **analiticamente**, não por inferência do solver:

```
σh = ρh ⊗ ρh
p* = 1/2 + 1/4 ||σ0−σ1||_1 ≈ 0.8069414026930973.
```

Referência diagonal restrita **na base computacional**:

```
p_diagonal = 1/2 + 1/4 Σ_i |(σ0−σ1)ii| = 0.695.
Ganho relativamente a essa restrição: ≈ 0.111941402693.
```

**Não interpretar** isso como vantagem sobre todo protocolo clássico adaptativo, todos os protocolos com medições locais, nem como vantagem de ordem indefinida; é a comparação delimitada à POVM diagonal nessa base.

### Testemunhas analíticas

Se `Δ=σ0−σ1`, escreva `M=Π_+(Δ)` (efeito de Helstrom) e `Y=(σ0+σ1+|Δ|)/4`. As desigualdades `Y⪰σh/2` seguem da positividade de `|Δ|±Δ`. Então `Tr(Y)=p*`.

- Primal: fixar as entradas dos dois slots em `|0⟩`; preservar o output `O1` na memória; a Choi do processamento final é a POVM conjunta `M^T` ou `(I−M)^T` para saída `F=0/1`. Isso produz `Tr(HW)=p*`.
- Dual: `X2=I_I1⊗I_I2⊗Y^T` com a **reordenação física correta** para `I1 O1 I2 O2`, `X1=I_I1⊗(Tr_O2Y)^T` e `z=Tr Y`. As duas últimas desigualdades duais são igualdades e a primeira segue de `Y−σh/2⪰0`.

O código constrói essas matrizes com `numpy.linalg.eigh` e verifica as três causalidades e seis slacks PSD. O valor ótimo é fundamentado pela expressão analítica e pela prova de alcançabilidade, mas os **valores de matriz registrados são numéricos, não um certificado racional exato**. Isso é diferente do certificado racional 15/16 da Sprint 4.4.

## Reprodução no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main

OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_fo_two_slot_noncommuting_sdp.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_noncommuting_sdp.py \
  --solver CLARABEL --dry-run \
  --output evidence/fo-two-slot-noncommuting-capacity-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_noncommuting_sdp.py \
  --solver CLARABEL \
  --output evidence/fo-two-slot-noncommuting-clarabel-local.json

.venv312/bin/python scripts/verify_fo_two_slot_noncommuting_sdp.py \
  evidence/fo-two-slot-noncommuting-clarabel-local.json
```

O primeiro solver executa CVXPY conic SDP apenas quando `--dry-run` está ausente. O verificador reconstitui matrizes do JSON, confere SHA-256 do código, condições de causalidade, hermiticidade, PSD, gaps e valor de Helstrom, **sem chamar um solver**. O relatório inclui canonicalização, tempo e pico RSS cumulativo (não memória exclusiva).

**Expectativa (não observação):** primal e dual ≈ `0.806941402693`, gap dentro de `2e-6`, resíduos causais ≤ `2e-6`, `valid_numeric=true`, `verifier_solver_calls=0`. Pequenos autovalores negativos dentro da tolerância não são prova de factibilidade rigorosa.

**Gate científico:** esta Sprint valida o segundo comb com dependência quântica real e medição final coerente. A viabilidade/universalidade FO/MIX/QC-CC no QCS-01 continua `UNKNOWN`.
