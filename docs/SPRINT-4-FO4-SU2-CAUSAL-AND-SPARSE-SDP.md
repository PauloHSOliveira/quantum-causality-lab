# Quantum Causality Lab — Sprint 4.13: causalidade FO4 no comutante SU(2)

**Versão:** `0.4.13a1` · **Contrato:** `QCL-MATH-001/v0.2.1` · **Status:** `A_red` e `A_red*` de **quatro slots FO** implementados em coordenadas invariantes, verificados em circuitos e comparados com o modelo denso pequeno; operador esparso montado, **sem SDP completo de quatro slots resolvido**. FO, MIX, QC-CC e QCS-01 seguem `UNKNOWN`.

## 1. Escopo físico

- Entrada e saída externas: `P=C.in⊗T.in` e `F=C.out⊗T.out`, ambas de dimensão 4; o controle é preservado.
- Quatro portas independentes de qubit `I1,O1,...,I4,O4`, associadas, ao conectar as caixas, a uma das seis sequências `AABB`, `ABAB`, `ABBA`, `BAAB`, `BABA`, `BBAA`. A identificação das duas utilizações de cada caixa acontece **somente na ligação**.
- A conjugação simultânea `SU(2)` de **todos os sistemas-alvo** deixa os dois controles triviais. Adotamos a equivalência entre representação fundamental e conjugada por `ε` como na Sprint 4.11.
- A redução por média de Haar preserva **a viabilidade exata universal** para a família covariante de canais definida na especificação. **Não** foi provada para um problema aproximado formulado diretamente na malha arbitrária 35×35.

## 2. Teorema: traço parcial por caminhos de acoplamento

Na base de Clebsch–Gordan, o operador comutante no espaço de `n` spins assume `W_n=⊕_j (X_j ⊗ I_{d_j})`, `d_j=2j+1`. Os índices de multiplicidade correspondem a caminhos de acoplamento `α=(j_1,...,j_n)`. A entrada com `n=10`, dois controles triviais, tem seis blocos `168,360,300,140,36,4`, perfazendo **268.736 parâmetros Hermitianos reais**.

Ao rastrear **o último spin**, apenas as entradas cujos caminhos `α,β` têm o mesmo spin predecessor `j'` sobrevivem; a covariância impede elementos entre irreps distintos no espaço remanescente. O bloco de saída correspondente é

\[
(\mathrm{Tr}_{\mathrm{last}} X)_{j'}[\alpha',\beta']
=\sum_{j:\,j'\otimes \frac12\supset j}
\frac{2j+1}{2j'+1}\,X_j[(\alpha',j),(\beta',j)].
\]

O fator é imposto pelo traço: `Tr I_{d_j}=d_j`, enquanto `Tr I_{d_{j'}}=d_{j'}`. A fórmula vale também para elementos **não Hermitianos**, necessários à identidade de adjunção. Rastrear o controle final adiciona uma soma sobre seus índices iguais. Acrescentar um sistema com identidade é a operação inversa **como forma física de inserção**, sem o fator dimensional; não deve ser confundida com o adjunto na métrica euclidiana das coordenadas.

**Equivalência exata:** essas fórmulas são apenas as representações matriciais de traço parcial e produto tensorial por identidade no comutante. Nenhum subconjunto de operadores de memória foi imposto. O subespaço invariante é exatamente a restrição viável por twirling do problema universal exato, sob as hipóteses da Sprint 4.11.

## 3. Os cinco níveis causais reduzidos

Seja `X` o conjunto dos seis blocos terminais. Definimos `T9=Tr_F X` e

\[
R_4=\frac12\mathrm{Tr}_{O_4}T_9,\qquad
R_{k-1}=\frac12\mathrm{Tr}_{O_{k-1},I_k}R_k\quad(k=4,3,2).
\]

Em coordenadas de spin, os lados esquerdos lineares do comb FO determinístico são

\[
\begin{aligned}
A_0(X)&=\mathrm{Tr}_{I_1}R_1, & b_0 &= I_{C_\mathrm{in}}\otimes I_{T_\mathrm{in}},\\
A_k(X)&=\mathrm{Tr}_{I_k}R_k-R_{k-1}\otimes I_{O_{k-1}}, & b_k&=0\quad(k=2,3,4),\\
A_F(X)&=T_9-R_4\otimes I_{O_4}, & b_F&=0.
\end{aligned}
\]

No espaço `n=1` com um controle trivial, a igualdade `b0=I_{C_in}⊗I_{T_in}` é representada por **uma única matriz 2×2 identidade**; o fator `I_{T_in}` é a identidade irredutível e já está implícito. As restrições restantes pertencem respectivamente às decomposições de **3, 5, 7 e 9 spins** com o controle de entrada trivial.

| Restrição | Spins de alvo | Maior bloco da igualdade | Entradas Hermitianas reais brutas |
|---|---:|---:|---:|
| Inicial `A0` | 1 | 2 | 4 |
| `A2` | 3 | 4 | 20 |
| `A3` | 5 | 10 | 168 |
| `A4` | 7 | 28 | 1.716 |
| Final `AF` | 9 | 96 | 19.448 |
| **Total** | — | **96** | **21.356** |

Essas são **entradas Hermitianas reais**, não o posto independente da matriz de restrições e não equivalem ao número de variáveis canônicas do solver.

## 4. Adjunto `A_red*`

O código implementa o adjunto completo pela propagação reversa das equações acima, aplicando `Tr_last*` e `AppendIdentity*` em cada estágio. Cada multiplicador, inclusive o da primeira normalização e o da equação final, participa do adjunto. O teste complexo independente verifica

\[
\sum_s\langle A_s(X),Y_s\rangle_{\mathrm{F}}=
\langle X,A_{\mathrm{red}}^*(Y)\rangle_{\mathrm{F}},
\qquad\langle B,C\rangle_{\mathrm{F}}=\mathrm{Tr}(B^\dagger C),
\]

usando a **soma não ponderada** de produtos internos nas coordenadas dos blocos. Já o produto interno físico de operadores equivariantes contém pesos `d_j`. Essa diferença está documentada e é parte da API: **não aplicar silenciosamente o adjunto com outra métrica**.

## 5. Confronto com o modelo irrestrito

Em instâncias **CT de um e dois slots**, operadores Hermitianos arbitrários nos setores foram elevados numericamente à base física e comparados com a recorrência original `full_causal_linear_map` (Sprint 4.10). As cinco equações de FO4 foram verificadas sem construir `W` denso. Os testes também cobrem operadores complexos, seis ordens de conexão, duas testemunhas físicas FO4, perturbações positivas porém não causais e negatividade PSD.

- Testemunha completamente despolarizante: resíduo causal **zero** nos cinco níveis FO4; todos os blocos PSD positivos.
- Circuito FO com desvio coerente do controle: maior resíduo causal FO4 **9,42×10⁻¹⁶** e traço físico 64.
- Identidade de adjunção complexa: erro absoluto local **7,39×10⁻¹³**.
- Objetivo de calibração exata, quatro usos da identidade: maximizar `Tr(J_id,CT J_out)` tem ótimo **16**, por `Tr(J_out)=4`, `λmax(J_id,CT)=4`, e a testemunha bypass atinge 16. **Não é o objetivo do switch QCS-01**.
- A base 35×35 e a aplicação de ligação foram preservadas das Sprints anteriores; **zero das 1.225 igualdades de simulação foram impostas neste SDP**.

## 6. Operadores esparsos e capacidade

`elementary_maps` compila as identidades de traço/append em matrizes CSR no vetor de cada bloco. O mapa `A_red` opera com **268.736 variáveis Hermitianas reais** (seis blocos, máximo 360) e **21.356 entradas escalares reduzidas** nas equações. O inventário observado da montagem dos mapas elementares em ambiente local foi:

- **13 operadores elementares distintos**, **78 submatrizes CSR**;
- **105.048 coeficientes não nulos**, **1.649.368 bytes** em dados/índices CSR (aproximadamente 1,57 MiB);
- nenhum operador de processo **4096×4096** nem SDP FO4 canonicalizado;
- essa quantidade **não é estimativa da memória do Clarabel**: materialização afim, cópias CVXPY e fatoração do cone podem exigir muito mais.

Os operadores esparsos foram comparados aos traços diretos para vários tamanhos e seus adjuntos transpostos foram conferidos com o produto interno complexo.

## 7. Benchmark cônico separado

Um runner opcional implementa **a otimização real no cone PSD reduzido** para **um e dois slots**, com objetivo invariante e ótimo analítico 16. Em ambos os casos todas as restrições causais estão implementadas como expressões CVXPY esparsas. A execução do solver fica em um **novo processo Python por comando**; isso permite medir `ru_maxrss` sem o acúmulo dos dois problemas dentro do mesmo processo, como aconteceu na Sprint 4.12.

**Atenção:** o ambiente local usado para desenvolver esta sprint **não contém CVXPY/Clarabel**. Os testes Python locais validaram as matrizes esparsas, mas a avaliação de expressões CVXPY e a solução conica requerem execução no Mac. As duas verificações de expressões CVXPY são marcadas `skip` no ambiente isolado. O verificador não chama solver e recalcula o objetivo e as condições causais das testemunhas serializadas.

Para **quatro slots**, `--dry-run --n-slots 4` gera apenas inventário dos operadores CSR. Chamar `--n-slots 4` sem `--dry-run` **é bloqueado explicitamente**, até medirmos a canonicalização e RAM real do solver. Não apresentamos um `optimal` para esse problema.

### Reproduzir no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest \
  tests/test_qcs01_su2_fo4_causal.py \
  tests/test_qcs01_su2_fo4_sparse_sdp.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_fo4_causal.py \
  --output evidence/qcs01-su2-fo4-causal-local.json
.venv312/bin/python scripts/verify_qcs01_su2_fo4_causal.py \
  evidence/qcs01-su2-fo4-causal-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_fo4_causal_sdp.py \
  --n-slots 4 --dry-run \
  --output evidence/qcs01-su2-fo4-sparse-preflight-local.json
.venv312/bin/python scripts/verify_qcs01_su2_fo4_causal_sdp.py \
  evidence/qcs01-su2-fo4-sparse-preflight-local.json

# Cada comando abaixo executa em seu próprio processo Python
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_fo4_causal_sdp.py \
  --n-slots 2 --solver CLARABEL --dry-run \
  --output evidence/qcs01-su2-fo2-capacity-local.json

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_fo4_causal_sdp.py \
  --n-slots 2 --solver CLARABEL \
  --output evidence/qcs01-su2-fo2-conic-local.json
.venv312/bin/python scripts/verify_qcs01_su2_fo4_causal_sdp.py \
  evidence/qcs01-su2-fo2-conic-local.json
```

**Critérios de aceite:** testes de expressão CVXPY aprovados no Mac; preflight de quatro slots sem solver; SDP reduzido de dois slots com `optimal` ou `optimal_inaccurate` explicitamente declarado, witness numérico causal/PSD válido, objetivo próximo do limite exato 16; verificador solver-free válido. Não confundir aproximação numérica com prova de precisão dual rigorosa.

## 8. Próximo portão científico

O bloqueio de quatro slots permanece **a RAM real do solver e a construção conica completa para as restrições causais e de ligação no conjunto de 1.225 pares**, além de projetar o operador de ligação em toda a base sob a simetria universal. A representação física covariante de FO é agora explícita como operador linear e seu adjunto, mas **nenhum cone de MIX ou QC-CC** está definido neste novo modelo. Um SDP de igualdade para cada uma das seis ordens exige **a mesma variável por ordem para todos os pares**, com resultados independentes; MIX e QC-CC exigem formulações próprias.

**Resultado científico:** fundamentos algébricos e numéricos de um SDP FO4 *reduzido* implementados; nenhuma prova sobre a existência ou impossibilidade de simulação do quantum switch em QCS-01.
