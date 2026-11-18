# Quantum Causality Lab — Mathematical Conventions

**ID:** QCL-MATH-001  
**Versão:** 0.2.1  
**Data:** 18/11/2026  
**Status:** convenção de referência **definida para o projeto**; equivalência com cada arquivo do baseline acadêmico **ainda deve ser testada na Sprint 0**.  
**Escopo:** canais, matrizes de Choi, composição, *link product*, slots repetidos, QC-CC, conjugação, erros e certificação.

> **Regra vinculante:** nenhuma otimização poderá ser interpretada cientificamente sem registrar o `conventions_id` deste documento e os eixos rotulados de todas as matrizes. Esta é uma especificação matemática, não evidência de que o código já a implementa.

## 1. Hilbert e indexação

- Um qubit tem espaço \(\mathbb C^2\); a dimensão é indicada por \(d_X\). 
- Um canal \(\mathcal E:X\to Y\) tem entrada \(X\) e saída \(Y\). **Ordem canônica de Choi:** `X_in ⊗ Y_out` (entrada primeiro).
- Um slot tem **duas portas distintas** `A1.in`, `A1.out`, ainda que duas portas de slots diferentes recebam a mesma caixa-preta.
- Interface externa de QCS-01: `C.in`, `T.in` → `C.out`, `T.out`, com \(C,T\cong\mathbb C^2\). A ordem externa é `(C.in, T.in, C.out, T.out)`.
- Uma lista de rótulos físicos, a ordem de Kronecker e a ordem de cada eixo são armazenadas em metadados. Nenhuma inferência de eixo pela posição no array é aceita.
- Transposição simples \(\mathsf T\), adjunta \(\dagger\) e conjugação complexa \(*\) são operações diferentes. **Transposição parcial** \(\mathsf T_X\) afeta apenas o subsistema \(X\) rotulado.

## 2. Choi não normalizada e operações básicas

Fixamos:

\[
|\Omega_X\rangle=\sum_{i=0}^{d_X-1}|i\rangle_X|i\rangle_{X'},\quad
J_{\mathcal E}=({\rm id}_X\otimes\mathcal E)(|\Omega_X\rangle\langle\Omega_X|).
\]

Explicitamente, nas bases computacionais:

\[
(J_{\mathcal E})_{x y; x' y'}
=\langle y|\mathcal E(|x\rangle\langle x'|)|y'\rangle.
\]

- Canal CPTP: \(J_{\mathcal E}\succeq0\) e \(\operatorname{Tr}_{Y}J_{\mathcal E}=I_X\).
- \(\operatorname{Tr}J_{\mathcal E}=d_X\).
- Aplicação a estado: \(\mathcal E(\rho)=\operatorname{Tr}_{X}[(\rho^{\mathsf T}\otimes I_Y)J_{\mathcal E}]\).
- Identidade \(X\to X\): \(J_{{\rm id}}=|\Omega_X\rangle\langle\Omega_X|\).
- Despolarizante de qubit: \(\mathcal D(\rho)=\operatorname{Tr}(\rho)I_2/2\), \(J_{\mathcal D}=I_4/2\).
- Canal unitário: \(J_{\mathcal U}=|U\rangle\rangle\langle\langle U|\) com \(|U\rangle\rangle=(I\otimes U)|\Omega\rangle\).
- **Nenhum fator \(1/d\) será introduzido silenciosamente** ao ler bibliotecas que usam Choi normalizada. Conversão deve ser explícita e testada.

### 2.1 Estado ligado a um canal (*link* de um slot)

\[
\boxed{\operatorname{Link}_X(\rho_X,J_{\mathcal E}^{X Y})
=\operatorname{Tr}_{X}[(\rho_X^{\mathsf T}\otimes I_Y)J_{\mathcal E}^{X Y}]}.
\]

Essa fórmula coincide com a descrição do `SDP/linkFAST.m` do repositório `mtcq/switch_simulation` para uma entrada do tipo estado. **Foi verificada a forma textual da função, não a equivalência de todas as rotinas de quatro slots.**

### 2.2 Composição serial de dois canais

Para \(\mathcal E:X\to Y\) e \(\mathcal F:Y\to Z\), a composição do projeto será:

\[
\boxed{
J_{\mathcal F\circ\mathcal E}^{X Z}=
\operatorname{Tr}_{Y}\!\left[
\left((J_{\mathcal E}^{X Y})^{\mathsf T_Y}\otimes I_Z\right)
\left(I_X\otimes J_{\mathcal F}^{Y Z}\right)
\right].}
\]

O rótulo \(Y\) é identificado exclusivamente entre `E.out` e `F.in` e depois contraído. Em índices:

\[
\boxed{(J_{\mathcal F\circ\mathcal E})_{x z;x'z'}
=\sum_{y,y'}(J_{\mathcal E})_{x y;x'y'}(J_{\mathcal F})_{y z;y'z'}.}
\]

**Implementação de referência:** usar primeiro a fórmula por índices, independente da álgebra matricial otimizada; a implementação por transposição parcial deve reproduzir as mesmas entradas. A multiplicação dentro do traço parcial não precisa resultar em operador Hermitiano antes da contração. Todas as permutações devem ser documentadas.

### 2.3 Ligações mais gerais e *quantum combs*

- Um *comb* é um operador sobre as portas **externas e internas explicitamente rotuladas**. O produto de ligação com múltiplos canais é definido pela **contração dos índices das portas correspondentes** segundo a regra anterior, preservando as portas externas não ligadas.
- Para FO, as portas são ligadas na ordem fixa `σ`. Para MIX, aplica-se essa ligação a cada comb subnormalizado e somam-se as saídas. Para QC-CC, a operação é somada sobre históricos clássicos com suas restrições de normalização.
- O formato de entrada de uma implementação do *link product* é sempre `(operador, lista de eixos, mapa de portas ligadas)`; `Link(A,B)` sem rótulos é **proibido** em APIs públicas.
- A forma completa das igualdades PSD de cada histórico QC-CC deve ser transcrita com numeração de equação e página de Wechs et al. e submetida a fixtures de normalização antes de QCS-01. **Ainda não foi transcrita nem testada na v0.2.**

## 3. Repetição de caixas-pretas e multilinearidade

O orçamento \((2,2)\) é realizado por quatro **slots físicos distintos**, `A1`, `A2`, `B1`, `B2`. O mesmo canal desconhecido alimenta ambos os slots A e o mesmo segundo canal alimenta ambos os slots B:

\[
J_{A1}=J_{A2}=J_{\mathcal A_{\eta,U}},\qquad
J_{B1}=J_{B2}=J_{\mathcal B_{\lambda,V}}.
\]

O mapa antes dessa identificação é **multilinear** em seus quatro argumentos independentes, e linear no tensor:

\[
\mathcal L_{\mathcal C}(J_{A1}\otimes J_{A2}\otimes J_{B1}\otimes J_{B2}).
\]

Após impor \(J_{A1}=J_{A2}=J_A\), a saída é em geral **quadrática em \(J_A\)**; não testar linearidade em \(J_A\) após identificação.

**Teste vinculante QCL-MATH-ML-01:** para cada classe implementada (FO/MIX/QC-CC), para quatro slots independentes, fixar três entradas e verificar \(\mathcal L(\alpha J_0+\beta J_1)=\alpha\mathcal L(J_0)+\beta\mathcal L(J_1)\) no slot restante; repetir nos quatro slots. Coeficientes podem ser assinados, pois o teste é algébrico, não uma preparação física de canal. Depois testar separadamente a igualdade entre a saída dos slots identificados e a contração com \(J_A^{\otimes2}\otimes J_B^{\otimes2}\), em cada ordem e histórico.

**Padding para orçamento máximo:** uma estratégia com menos consultas pode receber slots adicionais que usam o canal sobre um estado descartável, descartam a saída e não afetam o alvo. É necessário demonstrar e testar que essa inserção não altera o processo externo para qualquer canal CPTP.

## 4. Quantum switch e troca de ramos

Convenção de operação direita-primeiro:

\[
W_{ij}=|0\rangle\langle0|_C\otimes B_jA_i+|1\rangle\langle1|_C\otimes A_iB_j.
\]

O ramo \(|0\rangle\) executa **A depois B**, e o ramo \(|1\rangle\) executa **B depois A**. Trocar A↔B corresponde a trocar os rótulos do controle por \(X_C\) antes e depois do processo; o comportamento medido é equivalente após a transformação coerente correspondente. O teste cobre estados do controle em superposição e entradas emaranhadas com uma referência externa.

## 5. Base de 35 e garantias sobre erros

Para \(0\le\eta<1\):

\[
\mathcal V_{\eta}^{(2)}=\mathrm{span}_{\mathbb R}\{J_{\eta,U}^{\otimes2}:U\in U(2)\},\quad\dim\mathcal V_{\eta}^{(2)}=35.
\]

A construção icosaédrica é **uma** base exata possível, não a única. O posto exato não garante condicionamento numérico favorável. Os coeficientes das rotações podem ser representados em \(\mathbb Q(\sqrt5)\) na transferência de Pauli; Choi computacional pode exigir \(\mathbb Q(\sqrt5,i)\).

Se \(\{E_i=J_{\eta,U_i}^{\otimes2}\}_{i=1}^{35}\) e \(\{F_j=J_{\lambda,V_j}^{\otimes2}\}_{j=1}^{35}\) são bases, e uma estratégia fixa \(\mathcal C\) coincide com o alvo em cada \(E_i\otimes F_j\), a igualdade vale em toda a família, por linearidade da ligação. **Essa conclusão é exata.**

Para **aproximação**, são necessários fatores de amplificação. Defina coeficientes reais \(\alpha_i(U)\), \(\beta_j(V)\) pelas expansões das duas famílias e:

\[
\kappa_{\eta}=\sup_U\sum_i|\alpha_i(U)|,\qquad
\kappa_{\lambda}=\sup_V\sum_j|\beta_j(V)|.
\]

Se uma **mesma** estratégia apresenta erro de metade da norma diamante limitado por \(\delta\) em todos os 1.225 pares, então:

\[
\boxed{
\sup_{U,V}\frac12\|\mathcal S_{U,V}-\mathcal C_{U,V}\|_\diamond
\le \kappa_\eta\kappa_\lambda\,\delta.}
\]

É uma consequência da expansão linear e desigualdade triangular para as **diferenças entre canais externos**, com coeficientes assinados; não é um certificado utilizável até fornecer cotas rigorosas dos \(\kappa\).

**Teorema de invariância dos coeficientes sob ruído fixo.** Para \(0\leq\eta<1\), defina \(t=1-\eta\) e, para \(J\) no espaço de operadores, \(L_t(J)=tJ+(1-t)\frac{\operatorname{Tr}J}{2}J_D\), com \(J_D=I_4/2\). Assim, \(L_t(J_U)=J_{\eta,U}\). \(L_t\) preserva \(J_D\) e multiplica por \(t\) o subespaço de traço zero, logo é invertível para \(t>0\). Como \(L_t^{\otimes2}\) mapeia simultaneamente cada vetor da base e qualquer vetor alvo da família, suas **coordenadas exatas** de reconstrução são invariantes em \(\eta\) para a mesma seleção de 35 rotações. Assim, \(\kappa_\eta=\kappa_0\), e só é necessário certificar rigorosamente \(\kappa_0\) uma vez. Isso não impede que a matriz de colunas brutas se torne mal condicionada quando \(t\to0\); erros de arredondamento podem crescer mesmo quando as coordenadas exatas não crescem. O ponto \(\eta=1\) é singular e usa base de dimensão 1. Esta desigualdade não torna a norma diamante linear. Sem limites sobre os \(\kappa\), pequeno erro nos pontos da base não certifica pequeno erro global.

## 6. Hierarquia de estratégias, primal e dual

\[
\mathrm{FO}\subseteq\mathrm{MIX}\subseteq\mathrm{QC\text{-}CC}.
\]

- FO é a **união** das seis ordens de tipo `AABB`, `ABAB`, `ABBA`, `BAAB`, `BABA`, `BBAA`; cada ordem individual é descrita por um comb convexo.
- MIX é o fecho convexo das estratégias de FO no domínio de orçamento especificado; pesos e operações podem depender dos parâmetros **conhecidos** \(\eta,\lambda\), mas não de \(U,V\).
- QC-CC permite dependência clássica dos próximos slots em resultados anteriores, com memória quântica, conforme o modelo da literatura.

**Direções lógicas (para a mesma instância/problema e orçamento):** viabilidade em FO ⇒ viabilidade em MIX ⇒ viabilidade em QC-CC. Inviabilidade em QC-CC ⇒ inviabilidade em MIX ⇒ inviabilidade em FO. Nenhuma outra implicação é automática.

Escreva qualquer SDP de viabilidade concretamente na forma:

\[
\boxed{\mathcal A(X)=b,\quad X\in K,}
\]

onde \(K\) é produto de cones PSD (e, conforme necessidade, cones auxiliares). Um certificado dual de **inviabilidade** pode assumir:

\[
\boxed{\mathcal A^*(y)\in K^*,\qquad \langle b,y\rangle<0.}
\]

Pois, se existisse \(X\in K\) com \(\mathcal A(X)=b\), teríamos \(\langle b,y\rangle=\langle X,\mathcal A^*(y)\rangle\ge0\), contradizendo a margem negativa. Todas as igualdades de causalidade, normalização e teste precisam estar incluídas em \(\mathcal A\); as condições de cone do dual dependem da representação escolhida. **Não** basta exigir que uma testemunha isolada \(W\) seja PSD.

| Classe | Variáveis primais (esquemáticas) | Objeto dual a validar | Escopo da conclusão |
|---|---|---|---|
| FO ordem \(\sigma\) | comb \(C_\sigma\succeq0\), igualdades causais | multiplicadores de \(\mathcal A_\sigma\) e \(\mathcal A_\sigma^*(y)\in K_\sigma^*\) | só ordem \(\sigma\) |
| ALL_FO | 6 problemas FO separados | 6 certificados independentes, se necessário | todas as ordens fixas |
| MIX | combs subnormalizados por ordem, cone produto PSD | dual da imagem da soma com mesmas igualdades | exclui FO e MIX |
| QC-CC | blocos PSD por histórico, normalização por ramificação | dual de todas as restrições por histórico | exclui FO, MIX e QC-CC |

Uma projeção de testemunha em setores \((\ell_A,\ell_B)\) é **exploratória**; para reinterpretá-la como certificado, revalidar todas as condições do cone dual. Status de solver `INFEASIBLE` sem certificado independente nunca equivale a prova.

## 7. Dimensão de tensores e risco de recursos

**Exemplo denso, sem reduções por simetria:** quatro slots de canais de qubit geram oito fatores de Hilbert de dimensão 2, logo a dimensão **do espaço de Hilbert** é \(2^8=256\); sua matriz de Choi/operador de processo é \(256\times256\), com \(65.536\) entradas complexas (≈ 1 MiB em `complex128`).

Incluindo explicitamente **controle e alvo na entrada e na saída** da transformação global, adicionam-se quatro fatores de dimensão 2: \(2^{12}=4096\); uma matriz densa \(4096\times4096\) tem \(16.777.216\) entradas complexas (≈ 256 MiB em `complex128`), **antes** de restrições e estruturas auxiliares. Essa é uma referência dimensional, **não** o tamanho confirmado das variáveis QC-CC; as variáveis por histórico podem ter dimensões diferentes, e a canonicalização do SDP pode consumir múltiplas vezes essa memória.

Com até duas chamadas a cada tipo, há **19 prefixos de tipo de consulta** admissíveis de comprimento 0 a 4 (quantidades 1, 2, 4, 6, 6). Esse número **não** determina a quantidade de blocos PSD de QC-CC, porque históricos instrumentais, identidade dos slots e sistemas auxiliares precisam ser descritos na formulação de Wechs. Com **quatro slots etiquetados distintos** \(A1,A2,B1,B2\), as permutações parciais de etiquetas somam \(1+4+12+24+24=65\) prefixos; não confundir essa contagem com os 19 prefixos de **tipos de canal** A/B, nem assumir que qualquer uma das contagens corresponde diretamente aos blocos PSD. O mapeamento e a equivalência de permutações de slots repetidos exigem validação conforme [05-QC-CC-FORMULATION.md](05-QC-CC-FORMULATION.md). Não usar fórmula genérica \(2^{n_{\rm hist}}\) como estimativa.

**Bloqueio de Sprint 0:** montar inventário de matrizes e contagem de variáveis escalares por etapa para FO/MIX/QC-CC e executar benchmark com fixtures pequenas; registrar memória esperada e orçamento de execução antes de permitir jobs grandes.

## 8. Fontes e compatibilidade

- [Bavaresco et al. (2025)](https://www.nature.com/articles/s41467-025-64996-6) — modelos de simulação, bases e SDPs.
- [Repositório `mtcq/switch_simulation`](https://github.com/mtcq/switch_simulation) — inclui `SDP/linkFAST.m` e exemplos com **restrições de input/outputs**. Seu `linkFAST.m` implementa o caso estado→canal \(\operatorname{Tr}_{in}[(A^{\mathsf T}\otimes I)B]\) segundo o README; a composição multi-slot aqui estabelecida exige testes de adaptação de eixos e escopo.
- [Wechs et al. (2021)](https://doi.org/10.1103/PRXQuantum.2.030335) — caracterização QC-CC. O [erratum (2023)](https://doi.org/10.1103/PRXQuantum.4.030901) é específico de QC-QC.
- [Clarabel: SDP e decomposição cordal](https://clarabel.org/stable/user_guide_chordal/) — candidato aberto, desempenho a comparar empiricamente.

## 9. Portões de aceite da convenção

- [ ] MAT-01: Choi identidade, unitário, despolarizante; CPTP, norma e aplicação a estados.
- [ ] MAT-02: composição por índices = composição direta de Kraus = fórmula do *link product* em circuitos pequenos.
- [ ] MAT-03: permutação de eixos + traço parcial no controle/alvo preservam o resultado.
- [ ] MAT-04: `A1`, `A2` (mesma caixa-preta, portas diferentes) e `B1`, `B2` testados separadamente e depois identificados.
- [ ] MAT-05: multilinearidade por slot em FO, MIX e QC-CC; teste negativo para linearidade da diagonal em geral.
- [ ] MAT-06: fórmula e normalizações do baseline acadêmico mapeadas para os rótulos da implementação, com divergências registradas.
- [ ] MAT-07: cones primal/dual formalizados por classe, e validade de certificados em fixtures independentes.
- [ ] MAT-08: condição e fatores \(\kappa\) medidos ou limitados de modo verificável antes de certificar aproximação.

**Estado nesta versão:** convenções e critérios **documentados**, testes ainda **não executados**.
