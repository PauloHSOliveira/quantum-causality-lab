# Sprint 4.10 — Eliminação exata dos prefixos do comb FO (quatro slots)

**Versão:** `0.4.10a1`. **Escopo:** uma ordem fixa FO determinística, com controle e alvo externos `P=F=C²⊗C²`, quatro slots qubit etiquetados. **Resultado:** reformulação *algebricamente equivalente* com somente a variável terminal PSD e um mapa linear de causalidade, incluindo adjunto correto. **Não reduz a dimensão da maior matriz PSD, não executa SDP nem resolve QCS-01**.

## 1. Motivação e hipótese

Uma ordem fixa `σ` dentre `AABB, ABAB, ABBA, BAAB, BABA, BBAA` determina a ordem física dos quatro slots independentes. Antes da inserção das caixas, os slots `A1/A2/B1/B2` são distintos e o mapa de ligação é multilinear. Apenas ao inserir os canais usamos `J_A1=J_A2` e `J_B1=J_B2`.

A formulação FO existente tem cinco variáveis PSD hermitianas: `W1` (8×8), `W2` (32×32), `W3` (128×128), `W4` (512×512) e `W` terminal (4096×4096). O terminal está no espaço de fatores

`P, I1, O1, I2, O2, I3, O3, I4, O4, F`.

Os prefixos Wk estão em `P,I1,O1,...,O(k-1),Ik`. Fixamos `d=dim(O_k)=2`, com Choi **não normalizada** `input⊗output` (QCL-MATH-001/v0.2.1).

## 2. Teorema de eliminação de prefixos — equivalência exata

Defina os mapas **lineares** que reconstruem os prefixos unicamente a partir do terminal `W`:

\[
R_4(W)=\frac{1}{d}\operatorname{Tr}_{O_4,F}W,\qquad
R_{k-1}(W)=\frac{1}{d}\operatorname{Tr}_{O_{k-1},I_k}R_k(W),\quad k=4,3,2.
\]

A variável **única** do problema reformulado é `W` Hermitiana PSD, sujeita a cinco níveis de igualdades afins:

\[
\begin{aligned}
\operatorname{Tr}_{F}W&=R_4(W)\otimes I_{O_4},\\
\operatorname{Tr}_{I_k}R_k(W)&=R_{k-1}(W)\otimes I_{O_{k-1}},\quad k=2,3,4,\\
\operatorname{Tr}_{I_1}R_1(W)&=I_P.
\end{aligned}
\]

**Prova, direção 1:** dado um comb FO válido `(W1,W2,W3,W4,W)`, tome o traço sobre `O4` na igualdade `Tr_F W = W4⊗I_O4`: resulta `W4 = Tr_{O4,F}(W)/d = R4(W)`. A mesma operação na igualdade `Tr_Ik Wk = W(k-1)⊗I_O(k-1)` recupera recursivamente `W(k-1)=R(k-1)(W)`. Portanto, o comb original gera `W` viável na formulação terminal.

**Prova, direção 2:** dado `W>=0` que satisfaz todas as cinco igualdades acima, defina `Wk=Rk(W)`. Os traços parciais de matrizes PSD são PSD; a divisão por `d>0` preserva PSD. Logo, todos `Wk>=0`, e as mesmas cinco igualdades são precisamente as condições causais originais. Assim, a reconstrução gera um comb válido. **A equivalência é exata para cada ordem FO e para qualquer dimensão finita com portas compatíveis**, independentemente de simetrias, Hamiltonianos ou capacidade de memória.

O resultado não é uma hipótese numérica: decorre de identidades de traço e positividade. Os testes apenas verificam a implementação e não substituem esta prova matemática.

## 3. Mapa linear A e adjunto complexo A*

Seja `A(W)` a sequência de lados esquerdos menos direitos das igualdades, exceto o termo constante da primeira normalização:

- `A0(W)=Tr_I1 R1(W)`, cujo alvo é `b0=I_P`;
- `Ak(W)=Tr_Ik Rk(W)-R(k-1)(W)⊗I_O(k-1)`, para `k=2..4`, alvo zero;
- `Afinal(W)=Tr_F W-R4(W)⊗I_O4`, alvo zero.

Todas essas funções são lineares em `W`; `A(W)=b` é uma igualdade afim. O adjunto Hilbert–Schmidt `A*` precisa preservar as permutações de eixos e a conjugação correta para operadores **complexos**. Seu cálculo implementa *reverse mode* sobre traços parciais: `(Tr_X)*Y = embed_X(Y⊗I_X)` e `(Rk)*` é a composição reversa de embeddings divididos por `d`. Os multiplicadores de todas as cinco igualdades contribuem; o código não descarta normalizações ou prefixos.

Para `W` e multiplicadores complexos arbitrários, foi testado

\[
\sum_j\operatorname{Tr}\big[(A_jW)^\dagger Y_j\big]
=\operatorname{Tr}\big[W^\dagger A^*(Y)\big].
\]

O adjunto do mapa causal `A*` **é distinto do adjunto da ligação Choi `L*`** implementado na Sprint 4.9. Um SDP terminal completo exigiria ambos, além da representação PSD e restrições do quantum switch em toda a base.

## 4. Capacidade: o que realmente economiza

| Recurso, uma ordem FO | Cinco blocos explícitos | Terminal único |
|---|---:|---:|
| Dimensões dos blocos PSD | 8, 32, 128, 512, 4096 | 4096 |
| Parâmetros Hermitianos reais | 17.056.832 | 16.777.216 |
| Variáveis eliminadas | — | **279.616 (1,6393%)** |
| Armazenamento bruto complex128 dos blocos | 272.909.312 bytes | 268.435.456 bytes |
| Maior dimensão PSD | 4096 | **4096 (inalterada)** |
| Entradas brutas das igualdades causais | 1.118.480 | **1.118.480 (inalteradas)** |

Essas quantidades **não são RAM do solver**, nem representam números independentes de equações. Eliminar quatro blocos PSD não prova diminuição do custo de canonicalização, pois o mesmo operador 4096×4096 continua necessário e os traços podem densificar a matriz de restrições. Portanto, **o gate permanece `BLOCKED` nas seis ordens, inclusive depois da equivalência**. A nova representação é uma simplificação algébrica, não uma solução prática de memória.

Um comb determinístico de quatro consultas deve ter `Tr W = d_P·d^4 = 64` no caso CT, independentemente da ordem. Isso decorre recursivamente das normalizações e está validado nos exemplos menores.

## 5. Testes realizados

- **38 testes locais aprovados; 1 teste de integração ignorado** porque `fo_capacity.py` não estava instalado na cópia isolada. No checkout completo, o teste deve confrontar as contagens com a implementação existente.
- Cinco casos densos seguros: um slot com `P=F=2`; dois slots com `P=F=2`; dois slots com `P=F=4` (interface CT real); três slots com `P=F=1`; quatro slots com `P=F=1`. Para o último, o terminal é **256×256**, não o QCS-01 CT de 4096×4096.
- Contrações de traço recuperam cada prefixo esperado de um circuito CPTP. A perturbação PSD não causal é rejeitada pelas igualdades.
- Testes da adjunção com matrices complexas e não Hermitianas, teste de matrizes-basis, linearidade em `W` e multiplicadores, inserção de identidades e eixos não contíguos.
- Bloqueio pré-alocação de 4096×4096, verificação solver-free de saída e SHA-256 das fontes, adversários que adulteram métricas, status QCS-01 ou simulam execução do solver.
- O runner reporta tempo e RSS cumulativo de **testes pequenos apenas**, e recusa qualquer limite de tamanho acima de 256 para execução densa.

## 6. Reproduzir no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main

OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest \
  tests/test_qcs01_fo4_terminal_elimination.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_fo4_terminal_elimination.py \
  --max-hilbert-dim 256 --ram-budget-gib 8 \
  --output evidence/qcs01-fo4-terminal-elimination-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/verify_qcs01_fo4_terminal_elimination.py \
  evidence/qcs01-fo4-terminal-elimination-local.json
```

Esperados: 39 testes no checkout completo (incluindo integração), `valid_symbolic_equivalence_audit=true`, `eliminated_real_prefix_variables=279616`, `largest_psd_dimension_reduced=false`, `gate=BLOCKED`, `verifier_solver_calls=0` e `qcs01_status=UNKNOWN`.

## 7. Decisão sobre os próximos passos

**Próximo bloqueio real:** reduzir o *maior* PSD sem restringir o conjunto de estratégias admissíveis, ou desenvolver algoritmo que opere implicitamente sobre o cone completo **com validação de dualidade/PSD e de memória efetiva**. Uma decomposição por simetrias só pode ser utilizada depois de provar que o grupo age no conjunto de restrições, no objetivo do switch e na base de teste de modo que a projeção preserve o ótimo (não apenas em exemplos). Descartar operadores com memória grande não é uma redução equivalente.

**FO é a união das seis ordens**, MIX é o envoltório convexo e QC-CC possui históricos causais próprios; o teorema aqui vale para **cada comb FO determinístico**, sem demonstrar nenhum resultado de MIX ou QC-CC. QCS-01 permanece **UNKNOWN**.
