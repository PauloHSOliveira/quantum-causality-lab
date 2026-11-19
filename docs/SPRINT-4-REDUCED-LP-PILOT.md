# Sprint 4 — Piloto de comb causal reduzido com solver executado

**Versão `0.4.1a1`. Estado:** validado em um subespaço diagonal. **Não** é um SDP quântico geral nem resolve QCS-01.

## Motivação e escopo

Como CVXPY/Clarabel não puderam ser instalados no ambiente atual, foi utilizado `scipy.optimize.linprog(method='highs')`, que resolve um problema linear **real**. Quando restringimos os blocos PSD de um comb a matrizes **diagonais na base computacional**, `W ⪰ 0` equivale a exigir elementos diagonais não negativos. Trata-se de um **LP de comb clássico**, ou de uma restrição comutativa de um SDP. **O dual verifica apenas esse cone restrito. Não certifica o cone PSD Hermitiano completo.**

O problema é distinguir com maior probabilidade possível duas hipóteses equiprováveis `h∈{0,1}`, dadas duas consultas sequenciais aos canais clássicos `A_h` e `B_h` (cada um com entrada/saída binária), na ordem fixa **A→B**. O modelo permite preparar a primeira entrada `i1`, escolher a segunda entrada `i2` após observar `o1` e emitir a decisão `f` após observar `o2`.

As tabelas **exatas racionais** são:

- `Pr_A(o1=0|h=0)=3/4`, `Pr_A(o1=0|h=1)=1/4`, independentes de `i1`.
- `Pr_B(o2=1|h=0,i2=0)=1`, `Pr_B(o2=1|h=0,i2=1)=3/4`.
- `Pr_B(o2=1|h=1,i2=0)=1/4`, `Pr_B(o2=1|h=1,i2=1)=0`.

## Formulação exata

Para dois slots, variáveis reais **não negativas** são os elementos diagonais dos níveis:

- `W1[i1]`, dimensão 2;
- `W2[i1,o1,i2]`, dimensão 8;
- `WF[i1,o1,i2,o2,f]`, dimensão 32.

As restrições de causalidade são

\[
\sum_{i_1}W_1(i_1)=1,\qquad
\sum_{i_2}W_2(i_1,o_1,i_2)=W_1(i_1),\qquad
\sum_f W_F(i_1,o_1,i_2,o_2,f)=W_2(i_1,o_1,i_2).
\]

Maximizamos a probabilidade de acerto

\[
p_{succ}=\frac12\sum_{h,i_1,o_1,i_2,o_2}
 P_A(o_1\mid h,i_1)P_B(o_2\mid h,i_2) W_F(i_1,o_1,i_2,o_2,h).
\]

No piloto de um slot, omitimos `B`, `W2`, `i2,o2`. As matrizes diagonais resultantes respeitam os rótulos físicos `P,I1,O1,I2,O2,F` do núcleo existente, tomando `dim(P)=1`, `dim(F)=2`. A primeira igualdade é `Tr_{I1}(W1)=I_P`, e as demais são precisamente as recorrências de traço causal na base diagonal.

Para uma LP de maximização `max c^T x` sujeita a `Ax=b, x≥0`, o dual é `min b^T y` sujeito a `A^T y−c≥0`. O verificador reconstrói `A,b,c` de forma determinística; converte `x,y` em `Fraction`; confirma **todas** as igualdades, não negatividade primal, slacks duais não negativos e **igualdade exata dos objetivos**. Assim, para a formulação LP restrita declarada, os números racionais registrados são certificados de otimalidade independentes do status do solver.

A enumeração independente de **todas as políticas determinísticas** (8 políticas de 1 slot; 128 de 2 slots adaptativos) reproduz os ótimos sem usar HiGHS nem suas testemunhas. Nos casos de segunda entrada fixa, a eliminação exata das colunas proibidas permite obter certificados duais com a mesma estrutura.

## Resultados reproduzíveis

| Problema | Variáveis diagonais | Igualdades causais | Ótimo racional certificado |
|---|---:|---:|---:|
| 1 slot (somente A) | 10 | 5 | `3/4` |
| 2 slots adaptativos A→B | 42 | 21 | `15/16` |
| 2 slots, entrada B fixa em 0 | 22 | 13 | `7/8` |
| 2 slots, entrada B fixa em 1 | 22 | 13 | `7/8` |

O ganho adaptativo exato é `15/16 − 7/8 = 1/16`. **A vantagem é específica desta discriminação clássica, não uma vantagem do quantum switch**.

O solver executou de fato, e seus vetores primal e dual foram extraídos, racionalizados e salvos em `evidence/fo-reduced-lp-pilot.json`. `scripts/verify_fo_reduced_lp_pilot.py` NÃO chama solver, mas reconstitui e valida os certificados, compara com a enumeração e insere o primal diagonal em nosso validador de combs quânticos (que nesse estágio oferece apenas uma checagem numérica complementar).

## Capacidade e limitações

O relatório armazena `n_variables`, `n_equalities`, número de não nulos e tempo de solução por instância. `ru_maxrss` fornece o **pico cumulativo de RSS do processo**, incluindo Python/SciPy/importações, não RAM exclusiva do solver; o incremento entre duas leituras pode subestimar picos já ocorridos. **Não extrapolar** para a canonicalização de PSD Hermitiano de 4 slots.

Ainda não foram resolvidos: (a) o SDP com blocos Hermitianos completos, (b) qualquer SDP com alvo quantum switch, (c) dual FO quântico, (d) FO completo de 4 slots ou QC-CC, (e) orçamento de RAM de canonicalização do modelo completo. O gate de capacidade FO continua **BLOQUEADO**. Nenhuma conclusão de impossibilidade para QCS-01 decorre deste experimento.

## Reprodução local

```bash
python -m pip install -e '.[dev]'
PYTHONPATH=src python scripts/run_fo_reduced_lp.py
PYTHONPATH=src python scripts/verify_fo_reduced_lp_pilot.py
python -m pytest tests/test_fo_reduced_lp.py
```

**Evidências:** `evidence/fo-reduced-lp-pilot.json`, `src/qclab/fo_reduced_lp.py`, `tests/test_fo_reduced_lp.py`.
