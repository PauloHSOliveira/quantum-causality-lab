# Sprint 4.7 — separação certificada: sequencial vs paralelo para canais qubit ruidosos

**Versão:** 0.4.7a1 · **Status:** separação matemática rigorosa para a instância definida, verificada por aritmética racional. Os quatro SDPs CVXPY estão implementados, mas ainda **não foram executados no Mac**. QCS-01 continua UNKNOWN.

## Canais

O mesmo canal desconhecido é utilizado **duas vezes**, com hipóteses equiprováveis h=0 ou 1. Seja C_h um canal que mede a entrada i em Z e prepara a saída clássica o. A tabela fornece P_h(o=1|i):

| h | i=0 | i=1 |
|---|---:|---:|
| 0 | 1/16 | 5/16 |
| 1 | 7/16 | 13/16 |

Definimos canais quânticos CPTP:

\[
\Phi_h=(1-\varepsilon)C_h+\varepsilon\,\mathrm{Id},
\quad\varepsilon=1/256.
\]

Na convenção Choi não normalizada `input⊗output`:

\[
J_h=(1-\varepsilon)\operatorname{diag}_{i,o}P_h(o|i)
+\varepsilon |I\rangle\rangle\langle\langle I|.
\]

Os canais não são de substituição, preservam pequena componente de coerência e suas composições não comutam. No input |+>, cada saída tem coerência 1/512; as matrizes de saída das duas hipóteses também não comutam. **A vantagem apresentada não exige processamento quântico coerente; é derivada de uma política adaptativa clássica robusta sob perturbação quântica.**

## Prova matemática do limite paralelo global

No canal puramente clássico C_h, uma estratégia paralela com entradas quânticas arbitrárias, ancila, emaranhamento e POVM conjunta está limitada pelo SDP de tester paralelo. Há uma testemunha dual **racional exata** para o cone PSD Hermitiano irrestrito:

\[
X_{i_1 i_2 o_1 o_2}
=\tfrac12\max_{h\in\{0,1\}}P_h(o_1|i_1)P_h(o_2|i_2),
\quad z=25/32.
\]

As matrizes `X⊗I_F-H_par` e `z I_{I_1I_2}-Tr_{O_1O_2}X` são diagonais com entradas racionais não negativas, portanto satisfazem as duas restrições duais PSD completas. Um protocolo paralelo com entradas fixas i1=i2=0 e medição MAP atinge o valor: **ótimo paralelo quântico exato = 25/32 = 0,78125**.

Uma estratégia causal de dois slots, i1=1, escolha i2=o1 e decisão final f=o2, alcança **205/256 = 0,80078125** no canal C_h. A enumeração das oito políticas determinísticas confirma o ótimo clássico adaptativo, mas para nossa separação basta esta estratégia alcançável.

## Continuidade e separação que não depende do solver

Para cada h, `||Φ_h−C_h||_diamond <= 2ε`. Com duas consultas, a desigualdade triangular telescópica limita a diferença de estado final em norma traço por 4ε. Toda probabilidade média de acerto de uma estratégia fixa muda em no máximo 2ε. Assim:

\[
p_{\rm seq}^{*}(\Phi)\ge205/256-2/256=203/256,
\]

\[
p_{\rm par}^{*}(\Phi)\le25/32+2/256=101/128.
\]

Logo, **para todos os protocolos paralelos quânticos admissíveis com duas consultas e todas as estratégias sequenciais causais de duas consultas**:

\[
\boxed{p_{\rm seq}^{*}(\Phi)-p_{\rm par}^{*}(\Phi)\ge1/256>0.}
\]

O acerto da **política sequencial explícita** nos canais ruidosos pode ser calculado exatamente, sem solver:

\[
p_{\rm seq,policy}(\Phi)
=13428173/16777216\approx0.8003814816475.
\]

Combinando com o limite paralelo universal 101/128:

\[
\boxed{p_{\rm seq}^{*}(\Phi)-p_{\rm par}^{*}(\Phi)
\ge189901/16777216\approx0.0113189816475.}
\]

A prova usa racionais e o limite universal da norma diamante. Pequenos slacks PSD negativos de um solver não são usados como prova. O certificado serializado está em `evidence/fo-two-slot-noisy-separation-exact-certificate.json`.

## Dois SDPs quânticos irrestritos, primal e dual

O piloto implementa quatro problemas CVXPY (dois primais e dois duais):

| Classe | Primal PSD | Restrições causais/normalização | Dual PSD |
|---|---|---|---|
| Sequencial | W 32×32; W2 8×8; W1 2×2 | Tr_F W=W2⊗I2; Tr_I2 W2=W1⊗I2; Tr_I1 W1=1 | X2 16×16; X1 4×4; z 1×1 |
| Paralelo | T 32×32; rho 4×4 | Tr_F T=rho⊗I4; Tr rho=1 | X 16×16; z 1×1 |

Todos os operadores são Hermitianos gerais. O paralelo admite entrada emaranhada e medição conjunta (não apenas estratégias produto). A ordem dos tensores do paralelo é `I1,I2,O1,O2,F`; no sequencial é `I1,O1,I2,O2,F`. O código permuta todos os índices de Choi, incluindo bra/ket, e aplica transposição de ligação.

O verificador solver-free reconstrói primal, dual, PSD, causalidade, objetivos e gap de JSON, e valida SHA-256 dos três arquivos executáveis. Um status `optimal_inaccurate` apenas pode ser admitido se **todas as verificações numéricas passarem** na tolerância inalterada de 2e-6.

## Execução no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_fo_two_slot_noisy_separation.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_noisy_separation.py \
  --solver CLARABEL --dry-run \
  --output evidence/fo-two-slot-noisy-separation-capacity-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_noisy_separation.py \
  --solver CLARABEL \
  --output evidence/fo-two-slot-noisy-separation-clarabel-local.json

.venv312/bin/python scripts/verify_fo_two_slot_noisy_separation.py \
  evidence/fo-two-slot-noisy-separation-clarabel-local.json
```

O dry-run mede canonicalização dos quatro SDPs e pico RSS cumulativo antes de resolver. A execução numérica real ainda depende do Mac com CVXPY/Clarabel.

## Literatura e limites

Separações adaptativo/paralelo são fenômenos conhecidos: Harrow et al. `https://doi.org/10.1103/PhysRevA.81.032339` (2010); Bavaresco et al. `https://doi.org/10.1103/PhysRevLett.127.200504` (2021). **Este benchmark sintético não é alegação de novidade original.** Também não demonstra vantagem do quantum switch ou impossibilidade de QC-CC. QCS-01 permanece aberto.
