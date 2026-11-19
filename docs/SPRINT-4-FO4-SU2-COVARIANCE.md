# Sprint 4.11 — Covariância SU(2) e redução exata da viabilidade FO universal

**Versão:** `0.4.11a1`. **Contrato:** QCL-MATH-001/v0.2.1. **Resultado:** redução algébrica da região de viabilidade exata universal de cada ordem FO, de um bloco PSD 4096×4096 para seis blocos de dimensões 168, 360, 300, 140, 36 e 4. **Não foi construído nem resolvido o SDP reduzido. QCS-01 permanece UNKNOWN.**

## Hipóteses matemáticas

As famílias de canais são qubit ruidosos por despolarização, com níveis fixos de ruído para cada caixa:

\[
\Phi_{\eta,U}=(1-\eta)\operatorname{Ad}_U+\eta\mathcal D,
\quad\mathcal D(\rho)=\operatorname{Tr}(\rho) I_2/2,
\quad U\in SU(2).
\]

O objetivo é o quantum switch *coerente*, com entrada/saída externas `P=(C,T)_in`, `F=(C,T)_out`, de dimensões 4/4. Existem quatro slots físicos distintos, de tipo AABB, ABAB, ABBA, BAAB, BABA ou BBAA em ordem fixa. Os dois usos de A (e de B) recebem o mesmo Choi **apenas na ligação dos canais**. Uma **única** estratégia FO deve reproduzir **exatamente** o switch para **todos** os pares de canais da família contínua, sem depender de U ou V.

**Não generalizar:** a presente prova não afirma equivalência para um conjunto arbitrário de 35×35 pontos, um modelo de ruído não covariante nem objetivos de erro aproximado somente naquela malha.

## Ação de conjugação do grupo

Para `G∈SU(2)`, a família é fechada sob `U→GUG†`, `V→GVG†`. Na convenção Choi não normalizada `input⊗output`,

\[
R_J(G)=G^*\otimes G,\qquad
J_{\Phi_{\eta,GUG^\dagger}}=R_J(G) J_{\Phi_{\eta,U}} R_J(G)^\dagger.
\]

Como a operação de switch utiliza ambas as caixas uma vez em cada ramo, a ação em seu Choi externo é

\[
R_{CT}(G)=(I_C\otimes G^*)_{P}\otimes(I_C\otimes G)_{F}.
\]

Em cada ordem FO fixa, o comb terminal está em `P,I1,O1,I2,O2,I3,O3,I4,O4,F`. A ação sobre o comb, dual à ação dos Chois ligados, é

\[
R_W(G)=(I_C\otimes G^*)_P\otimes
\bigotimes_{k=1}^4(G_{I_k}\otimes G^*_{O_k})
\otimes(I_C\otimes G)_F.
\]

As cinco condições de causalidade FO e o cone PSD são preservados por `W→R_W(G) W R_W(G)†`, devido à covariância do traço parcial, às identidades nos sistemas de saída e à conjugação unitária. A aplicação linear de ligação é equivariante:

\[
L_{R_J(G)\cdot J}(R_W(G) W R_W(G)^\dagger)
=R_{CT}(G)\,L_J(W)\,R_{CT}(G)^\dagger.
\]

Para quatro slots, a ação `R_J` é aplicada independentemente em cada Choi, antes de repetir as caixas. A covariância do quantum switch foi verificada também nos casos complexos não comutativos e ruidosos.

### Teorema de twirling

Se existir um comb FO da ordem fixada que simule o switch exatamente na família **contínua**, então

\[
\bar W=\int_{SU(2)}R_W(G) W R_W(G)^\dagger\,dG
\]

continua sendo um comb FO da **mesma ordem**, preserva a igualdade universal e é invariante sob o grupo. Isso segue da convexidade do cone de estratégias, invariância das normalizações, fechamento das famílias de canais, covariância do alvo e invariância da medida de Haar. A recíproca é imediata: um comb invariante é um comb FO comum. Portanto a restrição a combs covariantes **preserva a resposta de viabilidade exata universal** para cada uma das seis ordens separadamente.

A simulação de uma média **finita** de rotações feita nos testes é somente uma verificação de causalidade e não foi chamada de integral de Haar.

## Decomposição de Schur–Weyl

A representação `R_W` contém dez fatores de qubit rotacionados: oito portas dos quatro slots e os dois qubits de alvo externos. Cinco transformam como `G`, cinco como `G*`. Em SU(2), a matriz antissemétrica

\[
\epsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix}
\]

satisfaz `ε G* ε†=G`, demonstrando a equivalência unitária das representações fundamental e conjugada. Os dois qubits de controle externos não são rotacionados e fornecem um fator de multiplicidade 4. Assim a ação equivale a `I4⊗G^{⊗10}`.

Para `j=0,...,5`,

\[
d_j=2j+1,\qquad
m_j=\binom{10}{5-j}-\binom{10}{4-j}.
\]

A álgebra invariante é uma soma direta de blocos

\[
W\simeq\bigoplus_{j=0}^{5}(I_{2j+1}\otimes X_j),
\quad X_j\succeq0,\quad X_j\in\operatorname{Herm}(4m_j).
\]

| Spin | irrep `2j+1` | multiplicidade `m_j` | bloco PSD `4m_j` | variáveis reais |
|---|---:|---:|---:|---:|
| 0 | 1 | 42 | 168 | 28.224 |
| 1 | 3 | 90 | 360 | 129.600 |
| 2 | 5 | 75 | 300 | 90.000 |
| 3 | 7 | 35 | 140 | 19.600 |
| 4 | 9 | 9 | 36 | 1.296 |
| 5 | 11 | 1 | 4 | 16 |
| **Total** | | | | **268.736** |

Checagens exatas: `Σ_j (2j+1)(4m_j)=4096` e `Σ_j(4m_j)²=268736`. O cone terminal geral possui `4096²=16.777.216` variáveis reais, de modo que a redução no **número de parâmetros Hermitianos** é **98,3982086%**; a maior matriz PSD passa de **4096×4096 para 360×360**. O armazenamento bruto dos dados complex128 dos seis blocos seria 4.299.776 bytes, comparado aos 268.435.456 bytes do terminal original. **Isso não estima a RAM de um SDP**, pois os operadores lineares reduzidos, permutações e restrições não foram montados.

Referência: <https://andre-a-no.github.io/von_neumann_type_i/lecture_notes/04_symmetries/>, Proposição 4.13 e Teorema 4.14 (multiplicidades de spin e Schur–Weyl).

## A base de 35 rotações — condição crítica

O projeto tem uma base congelada `QCL-A5-BASIS-35-v1` que, sob suas hipóteses previamente certificadas, estende **igualdade exata** em 35² testes à família contínua de canais com duas cópias idênticas. A redução por SU(2) deve ser aplicada ao **problema universal equivalente**. A invariância da **seleção particular** de 35 rotações sob conjugação não foi demonstrada nesta Sprint; o runner verifica índices/hash do manifesto, mas não reexecuta seu certificado de posto.

Para uma **otimização aproximada apenas na malha finita**, uma rotação geral pode mover pontos para fora da malha. A twirl não preserva automaticamente esse objetivo. É preciso uma prova adicional de invariância/continuidade e fatores de condicionamento `κ` antes de usar a redução num minimax aproximado.

## Implementação, testes e reprodução

- `src/qclab/qcs01_su2_covariance.py`: ações de SU(2), Choi/Kraus ruidosos, switch, equações de covariância, multiplicidades e referência Clebsch–Gordan segura para 2/4/6 spins. **Não** instancia a base completa de 10 spins nem a matriz 4096×4096.
- `scripts/run_qcs01_su2_covariance.py`: relatório determinístico com verificações de covariância, referência da base e RSS.
- `scripts/verify_qcs01_su2_covariance.py`: reavalia cálculos, verifica SHA-256 das fontes e recusa alterações de resultados científicos.
- `tests/test_qcs01_su2_covariance.py`: **42/42 testes locais PASS**, incluindo verificações adversariais, física dos canais, controle coerente, causalidade FO e decomposição explícita de spins pequenos.

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main
OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_qcs01_su2_covariance.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_covariance.py \
  --output evidence/qcs01-su2-covariance-local.json

.venv312/bin/python scripts/verify_qcs01_su2_covariance.py \
  evidence/qcs01-su2-covariance-local.json
```

**Esperado:** seis blocos `[168,360,300,140,36,4]`, `valid_numeric_covariance=true`, `verifier_solver_calls=0` e `qcs01_status=UNKNOWN`. A execução no Mac ainda precisa confirmar os testes na instalação completa.

## Próximo portão — Sprint 4.12

Construir o embedding de Schur **exato** para as dez rotações-alvo (sem matriz densa CT), e os mapas reduzidos de restrições causais e de ligação com seus adjuntos. Testar primeiro instâncias pequenas e casos conhecidos antes de canonicalizar um SDP reduzido. Uma prova de equivalência deve acompanhar a transformação das restrições, e a memória deve ser medida, não inferida apenas pelos blocos PSD.

**Limite do resultado:** prova de existência de um representante covariante **caso haja solução FO universal exata**, e decomposição dos possíveis representantes covariantes. **Não** foi demonstrada a viabilidade/inviabilidade de FO, MIX ou QC-CC para QCS-01.
