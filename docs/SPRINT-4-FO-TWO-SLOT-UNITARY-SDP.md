# Sprint 4.6 — SDP causal de dois slots com canais unitários não substitutivos

**Versão:** 0.4.6a1. **Estado:** construção analítica validada e 25 novos testes locais aprovados; solver CVXPY/CLARABEL ainda não executado para esta instância. **Não é quantum switch, QC-CC nem QCS-01.**

## Canais e tarefa

O mesmo canal desconhecido é consultado duas vezes, em ordem fixa. As hipóteses equiprováveis são:

\[
\Phi_0(X)=X,\qquad \Phi_1(X)=UXU^\dagger,\quad
U=\operatorname{diag}(e^{-i\pi/6},e^{i\pi/6})=R_z(\pi/3).
\]

Os canais preservam a entrada e sua coerência, diferentemente dos canais de substituição da Sprint 4.5. Porém, **a identidade comuta com a rotação**, portanto ainda não testamos dois unitários não comutativos.

O comb possui portas de qubit na ordem `I1,O1,I2,O2,F`, entrada externa trivial, Choi não normalizada com convenção `input⊗output`, e objetivo:

\[
H=\tfrac12\sum_{h=0}^1 J_{\Phi_h}^T\otimes J_{\Phi_h}^T\otimes |h\rangle\langle h|.
\]

A transposta dos dois Chois é essencial, pois são operadores complexos. As variáveis primal são `W` (32×32), `W2` (8×8), `W1` (2×2), todas Hermitianas PSD; o dual usa `X2` (16×16), `X1` (4×4), `z` (1×1).

## Equações causais e dual

Primal: maximizar `Tr(HW)` sujeito a

\[
W,W_2,W_1\succeq0,\quad
\operatorname{Tr}_F W=W_2\otimes I_{O2},\quad
\operatorname{Tr}_{I2} W_2=W_1\otimes I_{O1},\quad
\operatorname{Tr}_{I1}W_1=1.
\]

Dual: minimizar `z` sujeito a

\[
X_2\otimes I_F-H\succeq0,\quad
X_1\otimes I_{I2}-\operatorname{Tr}_{O2}X_2\succeq0,\quad
zI_{I1}-\operatorname{Tr}_{O1}X_1\succeq0.
\]

## Limite analítico e alcançabilidade

A diferença entre as fases próprias do unitário relativo é `θ=π/3`. A distância angular de Bures entre as hipóteses aumenta no máximo `θ/2` por consulta, mesmo com memória quântica e processamento intercalado. Pela desigualdade triangular, monotonicidade de CPTP e relação fidelidade/distância traço:

\[
p_{\mathrm{succ}}\le(1+\sin\theta)/2=(2+\sqrt3)/4\approx0.9330127018922193.
\]

Uma estratégia causal **sequencial** atinge o limite: preparar `|+⟩`, passar o estado pelas duas caixas em sequência e fazer a medição de Helstrom entre `|+⟩` e `U²|+⟩`. O código constrói seu Choi como `W1=|+⟩⟨+|`, `W2=W1⊗J_id`, `W=W2⊗J_medida` e confirma as três equações causais.

Uma estratégia **paralela emaranhada**, preparando o par de Bell `(|00⟩+|11⟩)/√2` e medindo conjuntamente as saídas, também atinge o limite. Consequentemente, **não há vantagem adaptativa sobre o melhor protocolo paralelo** para esta instância.

| Estratégia | Probabilidade |
|---|---:|
| Uma consulta | 0.750000000000 |
| Duas consultas paralelas, entradas produto `|+⟩|+⟩` | 0.830718913883 |
| Duas consultas sequenciais | 0.933012701892 |
| Duas consultas paralelas, entrada Bell | 0.933012701892 |
| Ótimo geral com duas consultas | `(2+√3)/4` |

O ganho sobre o produto paralelo escolhido não é vantagem sobre toda estratégia paralela. **O limite analítico está provado para a tarefa binária especificada; não foi obtida matriz dual exata do SDP**. Soluções Clarabel futuras serão numéricas.

## Hotfix 0.4.6a2: `optimal_inaccurate` do Clarabel

Na primeira execução no Mac, o teste conic retornou `primal=optimal`, `dual=optimal_inaccurate` e a versão 0.4.6a1 interrompeu **antes** de verificar autovalores e resíduos, por comparar os dois status estritamente com `optimal`. Essa é uma restrição excessiva de software, **não evidência de que o problema matemático seja inviável**.

A 0.4.6a2 permite `optimal_inaccurate` no primal e/ou dual **somente se** a reconstrução das matrizes passar a checagem `check_numeric`, incluindo os seis slacks/blocos PSD, três igualdades causais, Hermiticidade, gap, objetivo primal e dual próximos ao ótimo analítico com tolerância inalterada `2e-6`. A classificação é `NUMERIC_VALIDATED_CVXPY_CONIC_SOLVER_INACCURATE; NOT_QCS01` e o relatório preserva `primal_status`, `dual_status` e `solver_status_inaccurate`. Um witness que falhe continua levando a erro com os resíduos para diagnóstico, sem validação falsa.

O warning de CVXPY sobre `Constant` e nested list na canonicalização é não bloqueante nesta etapa e **não** foi silenciado. A execução externa com o patch ainda deve ser realizada e auditada.

## Executar no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_fo_two_slot_unitary_sdp.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_unitary_sdp.py \
  --solver CLARABEL --dry-run \
  --output evidence/fo-two-slot-unitary-capacity-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_fo_two_slot_unitary_sdp.py \
  --solver CLARABEL \
  --output evidence/fo-two-slot-unitary-clarabel-local.json

.venv312/bin/python scripts/verify_fo_two_slot_unitary_sdp.py \
  evidence/fo-two-slot-unitary-clarabel-local.json
```

Resultado esperado (não executado no Mac até a publicação): primal e dual próximos de 0.933012701892; três resíduos causais e seis verificações PSD dentro de `2e-6`; verificador sem solver (`verifier_solver_calls=0`). `ru_maxrss` mede pico acumulado do processo e não RAM exclusiva do solver.

**Próximo passo:** comparar canais não substitutivos *e* não comutativos, como rotações sobre eixos diferentes; depois instâncias ruidosas. O QCS-01 permanece `UNKNOWN`.
