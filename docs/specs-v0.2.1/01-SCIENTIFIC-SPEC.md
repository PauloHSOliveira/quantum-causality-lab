# Quantum Causality Lab — Scientific Specification

**ID:** QCL-SCI-001  
**Versão:** 0.2.1 — pré-implementação; revisão crítica incorporada  
**Data:** 18/11/2026  
**Status:** especificação inicial, baseada nas 10 rodadas do terceiro debate; requer revisão independente antes de alegações de novidade  
**Idioma:** português (notação matemática internacional)  
**Documento vinculante:** [MATHEMATICAL-CONVENTIONS.md](MATHEMATICAL-CONVENTIONS.md). As equações aqui são especializações dessa convenção.

## 1. Objetivo, escopo e limites

**Problema principal QCS-01:** determinar se existe uma estratégia quântica determinística com controle clássico adaptativo de ordem (**QC-CC**), dispondo de no máximo **duas consultas a cada uma de duas caixas-pretas**, que reproduza exatamente o *quantum switch* para **todo** par de canais da família

\[
\mathcal A_{\eta,U}=(1-\eta)\mathcal U+\eta\mathcal D,\qquad
\mathcal B_{\lambda,V}=(1-\lambda)\mathcal V+\lambda\mathcal D,
\]

com \(U,V\in U(2)\) desconhecidos e independentes, \(\mathcal U(\rho)=U\rho U^\dagger\), \(\mathcal D(\rho)=\mathrm{Tr}(\rho)I/2\), e \(\eta,\lambda\) **conhecidos previamente** pelo simulador. O primeiro ponto de investigação será \(\eta=\lambda=1/2\), com orçamento \((q_A,q_B)=(2,2)\).

**Não é objetivo desta etapa:** provar que tempo ou causalidade são emergentes; identificar uma geometria quântica real; atribuir novidade a resultados de teoria de representações conhecidos; inferir prova a partir de status `INFEASIBLE` sem verificação de certificado.

## 2. Perguntas e hipóteses

- **QCS-01 (decisão exata):** o alvo universal pertence ao conjunto de transformações implementáveis por QC-CC(2,2)?
- **QCS-02 (hierarquia):** qual é a primeira classe entre FO, MIX e QC-CC que admite uma implementação universal, se existir?
- **QCS-03 (quantitativo):** quando a simulação exata for excluída, há limite inferior **rigoroso** para o erro em metade da norma diamante?
- **QCS-04 (estrutura):** quais setores \((\ell_A,\ell_B)\) participam de testemunhas válidas, sem presumir que projeções setoriais preservam dualidade?
- **QCS-05 (numérico):** qual a estabilidade das bases ruidosas em função de \(\eta,\lambda\), sobretudo perto de 1?

A impossibilidade para **todos os canais CPTP arbitrários** não resolve automaticamente QCS-01, pois aqui o simulador recebe uma promessa sobre a família e conhece os níveis de ruído. Os preprints de Cheng e Li (novembro de 2026) são referências importantes, mas seus resultados não devem ser transferidos sem conferir quantificadores e modelos.

## 3. Convenções matemáticas vinculantes

### 3.1 Espaços e índices

- Sistema-alvo \(T\): \(\mathbb C^2\). Controle \(C\): \(\mathbb C^2\). Referência auxiliar \(R\): dimensões conforme o teste de norma diamante.
- Cada slot \(s\) de caixa-preta tem \(A_{I_s}\simeq A_{O_s}\simeq\mathbb C^2\) ou \(B_{I_s}\simeq B_{O_s}\simeq\mathbb C^2\).
- **Ordem canônica de Choi para um slot:** \(X_{\mathrm{in}}\otimes X_{\mathrm{out}}\); **ordem física global** será uma lista explícita de rótulos, jamais inferida por posição.
- Toda transposição e permutação do *link product* deve indicar quais subsistemas são afetados.
- **Identificação dos slots:** `A1`, `A2` são portas físicas distintas para o *mesmo* canal desconhecido A, e `B1`, `B2` para o mesmo canal B. Antes de identificar os slots, a dependência é multilinear nos quatro argumentos; depois, pode ser quadrática em cada caixa-preta.

### 3.2 Choi não normalizada

Adotamos \(|\Omega\rangle=\sum_{i=0}^{1}|ii\rangle\), sem o fator \(1/\sqrt2\):

\[
J_{\mathcal E}=(\operatorname{id}\otimes\mathcal E)(|\Omega\rangle\langle\Omega|)
=\sum_{ij}|i\rangle\langle j|\otimes\mathcal E(|i\rangle\langle j|).
\]

Condições CPTP e teste de reconstrução:

\[
J_{\mathcal E}\succeq0,\qquad
\operatorname{Tr}_{\mathrm{out}}J_{\mathcal E}=I_{\mathrm{in}},\qquad
\mathcal E(\rho)=\operatorname{Tr}_{\mathrm{in}}[(\rho^\mathsf T\otimes I)J_{\mathcal E}].
\]

Consequentemente \(\operatorname{Tr}J_{\mathcal E}=2\), \(J_{\mathcal D}=I_4/2\) e \(J_{\mathcal U}=|U\rangle\rangle\langle\langle U|\) para \(|U\rangle\rangle=(I\otimes U)|\Omega\rangle\).

**Regra de implementação:** composições serão inicialmente implementadas por contração explícita de índices, comparadas com a composição direta de canais e só então substituídas por uma versão otimizada do *link product*. Não importar fórmulas cuja convenção de Choi ou ordem dos tensores seja distinta sem adaptação testada.

**Produto de ligação formalmente fixado nesta versão.** Para \(\mathcal E:X\to Y\) e \(\mathcal F:Y\to Z\), com entrada primeiro na matriz de Choi:

\[
J_{\mathcal F\circ\mathcal E}^{XZ}
=\operatorname{Tr}_{Y}\left[
\left((J_{\mathcal E}^{XY})^{\mathsf T_Y}\otimes I_Z\right)
\left(I_X\otimes J_{\mathcal F}^{YZ}\right)\right].
\]

Equivalente em índices:

\[
(J_{\mathcal F\circ\mathcal E})_{xz;x'z'}=
\sum_{y,y'}(J_{\mathcal E})_{xy;x'y'}(J_{\mathcal F})_{yz;y'z'}.
\]

No caso estado→canal, \(\mathcal E(\rho)=\operatorname{Tr}_{X}[(\rho^{\mathsf T}\otimes I)J_{\mathcal E}]\), correspondente ao caso documentado em `SDP/linkFAST.m` de Bavaresco/Quintino. **A adaptação multi-slot completa para o baseline ainda precisa ser testada na Sprint 0**; não é declarada validada por esta especificação.

### 3.3 Quantum switch

Para operadores de Kraus \(A_i,B_j\) dos dois canais desconhecidos:

\[
W_{ij}=|0\rangle\langle0|_C\otimes B_jA_i
       +|1\rangle\langle1|_C\otimes A_iB_j,
\qquad
\mathcal S(\mathcal A,\mathcal B)(\rho)=\sum_{ij}W_{ij}\rho W_{ij}^\dagger.
\]

A ordem dos ramos deve permanecer fixa nessa convenção: em `|0⟩`, A antes de B; em `|1⟩`, B antes de A. Trocar A↔B e conjugar adequadamente o controle por X antes/depois do processo é apenas uma mudança equivalente de rotulagem, que deve constar nas fixtures. O simulador é comparado como canal no sistema **controle + alvo**, incluindo entradas emaranhadas com uma referência para testes de norma diamante. O resultado deve ser invariante sob mudanças equivalentes de representação de Kraus.

### 3.4 Distância e erro

Para um simulador determinístico \(\mathcal C\) de orçamento \((2,2)\):

\[
\epsilon_{2,2}(\eta,\lambda)=
\inf_{\mathcal C\in\mathrm{QC\text{-}CC}(2,2)}
\sup_{U,V\in U(2)}
\frac12\left\|
\mathcal S(\mathcal A_{\eta,U},\mathcal B_{\lambda,V})
-\mathcal C[\mathcal A_{\eta,U},\mathcal B_{\lambda,V}]
\right\|_\diamond.
\]

- O **mesmo** \(\mathcal C\) deve funcionar para todos \(U,V\) de um dado par \((\eta,\lambda)\).
- Pode depender de \(\eta,\lambda\), mas não de \(U,V\).
- Permite operações quânticas conhecidas e memórias auxiliares, respeitando as restrições causais da classe.
- Orçamento é **máximo**, não obrigação de utilizar exatamente as quatro consultas; padding com consultas descartadas requer validação quando usado para formulações com quatro slots.
- O estado de controle e a entrada do alvo não são fixados na comparação universal.

## 4. Casos de referência já estabelecidos

1. Se \(\eta=0\) ou \(\lambda=0\), um dos canais é unitário desconhecido: a construção convencional de duas consultas ao unitário e uma ao outro canal fornece simulação exata no orçamento (2,2), conforme condições da literatura.
2. Se \(\eta=1\) ou \(\lambda=1\), uma caixa-preta torna-se um canal despolarizante **conhecido**; o switch com uma entrada conhecida pode ser implementado como supercanal de uma entrada via dilatação conhecida e pré/pós-processamento.
3. Portanto \(\epsilon_{2,2}\) se anula em todas as quatro bordas de \([0,1]^2\).
4. A distância entre \(\mathcal U\) e \(\mathcal D\) para qubit é \(\tfrac12\|\mathcal U-\mathcal D\|_\diamond=3/4\). Sob as hipóteses do argumento híbrido, a cota superior de referência é

\[
0\leq\epsilon_{2,2}(\eta,\lambda)\leq
\min\left\{\frac{9\eta}{4},\frac{9\lambda}{4},
\frac{3(1-\eta)}4,\frac{3(1-\lambda)}4\right\}.
\]

**Observação:** é uma *cota superior*, não o erro ótimo; sua validade deve ser testada independentemente nas fixtures iniciais. Nenhuma região interior foi demonstrada inviável no debate. Se não existir limite inferior certificado, a informação rigorosa em cada ponto é a **faixa** \([0,u(\eta,\lambda)]\), com \(u\) igual ao lado direito da desigualdade, e não uma curva pontual do erro ótimo.

## 5. Redução algébrica de famílias infinitas

### 5.1 Uma e duas cópias do mesmo canal

Na representação Pauli/Bloch, com \(t=1-\eta\):

\[
T_{\eta,U}=\begin{pmatrix}1&0\\0&tR(U)\end{pmatrix},\quad R(U)\in SO(3).
\]

A equivalência entre representações Choi e Pauli é uma mudança de coordenadas linear e invertível. Para \(0\leq\eta<1\), o espaço linear real de duas cópias idênticas:

\[
\mathcal V_\eta^{(2)}=\mathrm{span}_\mathbb R\{J_{\eta,U}^{\otimes2}:U\in U(2)\}
\]

possui dimensão **35**, porque os produtos de até duas entradas de \(R(U)\) abrangem coeficientes matriciais dos setores de spin \(\ell=0,1,2\):

\[
\dim\mathcal V_\eta^{(2)}=\sum_{\ell=0}^2(2\ell+1)^2=1+9+25=35.
\]

Para \(\eta=1\), a dimensão é 1. A extensão formal para \(k\) consultas repetidas, com \(\eta<1\), é:

\[
\dim\mathcal V_\eta^{(k)}=\sum_{\ell=0}^k(2\ell+1)^2
=\frac{(k+1)(2k+1)(2k+3)}3.
\]

Essas identidades provêm de teoria de representações conhecida; não são reivindicadas como resultados inéditos.

### 5.2 Construção icosaédrica exata

Seja \(G\simeq A_5\subset SO(3)\), grupo das **60 rotações** de um icosaedro. A restrição das representações de \(SO(3)\) de spins 0, 1 e 2 a \(G\) produz três representações irredutíveis, inequivalentes, de dimensões 1, 3 e 5. Por ortogonalidade de Schur, os coeficientes matriciais dessas representações são independentes quando avaliados nos 60 elementos.

Logo, para \(\eta<1\), os 60 operadores \(\{J_{\eta,U_g}^{\otimes2}:g\in G\}\) geram todo o espaço de dimensão 35. Um subconjunto de 35 forma uma base.

**A construção icosaédrica é uma base possível, suficiente e estruturada, não uma base única ou necessariamente a de melhor condicionamento numérico.** Outras bases exatas/estruturadas poderão ser comparadas.

**Algoritmo especificado, ainda não implementado:**

1. Representar os 12 vértices como \((0,\pm1,\pm\varphi)\), \((\pm1,\pm\varphi,0)\), \((\pm\varphi,0,\pm1)\), \(\varphi=(1+\sqrt5)/2\).
2. Enumerar **exatamente** as matrizes ortogonais com determinante +1 que preservam o conjunto de vértices; eliminar duplicatas e verificar fechamento, inversos e cardinalidade 60.
3. Construir os canais por sua ação de Bloch, convertendo à representação de Choi não normalizada. A fase global de qualquer levantamento \(SU(2)\) é irrelevante.
4. Trabalhar com coeficientes exatos em \(\mathbb Q(\sqrt5)\) na representação real de Pauli; se migrar para Choi em base computacional, admitir a extensão \(\mathbb Q(\sqrt5,i)\); verificar o posto 35 da matriz de coordenadas dos 60 operadores.
5. Extrair 35 colunas independentes por eliminação exata, documentando a ordem determinística dos pivôs.
6. Validar que cada operador de Choi é CPTP e que os pares de vetores permitem reconstruir toda a família.

### 5.3 Universalidade de uma base finita

Para uma estratégia admissível com duas chamadas a cada caixa-preta, a saída é **multilinear nos quatro slots independentes** \(J_{A1},J_{A2},J_{B1},J_{B2}\) e linear no tensor \(J_{A1}\otimes J_{A2}\otimes J_{B1}\otimes J_{B2}\), inclusive na descrição QC-CC após somar os históricos. **Ao identificar \(A1=A2=A\) e \(B1=B2=B\), não é em geral linear em \(J_A\) ou \(J_B\) isoladamente**: a dependência pode ser quadrática. O alvo de uma chamada por canal é embutido linearmente no domínio das cópias por traço parcial de uma cópia (com normalização \(1/2\) para cada entrada de qubit). A implementação deverá testar a multilinearidade antes da identificação e a igualdade pós-identificação.

Se um mesmo simulador coincide com o quantum switch nos 35×35 pares geradores, coincide em toda a família prometida. Testar os 60×60 pares é uma versão redundante, mas simétrica, da mesma condição.

**Assimetria metodológica:** qualquer conjunto finito pode demonstrar **impossibilidade universal**, desde que a impossibilidade para esse conjunto seja rigorosamente certificada. Apenas conjuntos completos (como a base) podem converter **viabilidade finita** em **igualdade universal** por linearidade. **A garantia direta da base 35×35 é de igualdade exata, não de erro aproximado pequeno.**

Para aproximação, fixe uma base \(E_i=J_{\eta,U_i}^{\otimes2}\), \(F_j=J_{\lambda,V_j}^{\otimes2}\) e escreva \(J_{\eta,U}^{\otimes2}=\sum_i\alpha_i(U)E_i\), \(J_{\lambda,V}^{\otimes2}=\sum_j\beta_j(V)F_j\). Defina \(\kappa_\eta=\sup_U\sum_i|\alpha_i(U)|\) e \(\kappa_\lambda=\sup_V\sum_j|\beta_j(V)|\). Se a **mesma estratégia** tiver erro \(\le\delta\) nos pares de base, a desigualdade triangular e a linearidade do **mapa diferença de canais** dão:

\[
\sup_{U,V}\tfrac12\|\mathcal S_{U,V}-\mathcal C_{U,V}\|_\diamond
\le \kappa_\eta\kappa_\lambda\,\delta.
\]

**Não usar essa expressão como certificado sem cotas rigorosas para os fatores \(\kappa\)**. A função de erro não é linear. Quando os fatores são grandes, a garantia pode ser não informativa.

**Invariância algébrica de \(\kappa\) para uma base fixa:** seja \(t=1-\eta>0\) e \(L_t(X)=tX+(1-t)\operatorname{Tr}(X)J_D/2\), na representação de Choi não normalizada de qubit. Então \(L_t(J_U)=J_{\eta,U}\), \(L_t(J_D)=J_D\) e \(L_t\) é invertível no espaço relevante para \(t>0\). Assim, \(J_{\eta,U}^{\otimes2}=(L_t\otimes L_t)(J_U^{\otimes2})\). Se **os mesmos 35 índices de rotações** forem empregados para todo \(\eta<1\), os coeficientes exatos da expansão em base são **independentes de \(\eta\)**; logo \(\kappa_\eta=\kappa_0\) como grandeza algébrica. Isso **não** garante estabilidade numérica: o condicionamento da base bruta pode piorar quando \(t\to0\). Um limite rigoroso para \(\kappa_0\) continua sendo necessário antes de certificar aproximação. No ponto \(\eta=1\), a base tem dimensão 1 e requer tratamento separado.

### 5.4 Condicionamento

O posto permanece 35 para \(\eta<1\), mas as componentes nos setores \(\ell=1,2\) são suprimidas por fatores proporcionais a potências de \(t=1-\eta\). Portanto, bases não escalonadas podem apresentar condicionamento ruim perto de \(\eta=1\).

**Política de fallback:** medir condição espectral, resíduos da reconstrução e amplificação \(\kappa\). A política será definida na Sprint 0 com um protótipo exato das 60 rotações e o posto 35; extração final e comparação de condicionamento de bases são entregas da Sprint 2. Os testes em \(\eta\in\{0.5,0.9,0.99\}\) devem verificar estabilidade **numérica** e a invariância **algébrica** dos coeficientes, não presumir que \(\kappa\) diverge. Se a precisão desejada não puder ser certificada, usar transformação de coordenadas/reescalonamento por setores \(\ell=0,1,2\), bases alternativas ou precisão arbitrária. A ortogonalidade dos coeficientes de Wigner em \(L^2(G)\) não garante, por si só, condicionamento perfeito da matriz de Choi após o reescalonamento dependente de \(t\). Não fixar limite universal arbitrário como \(\kappa_2>10^6\) sem uma análise da precisão e dos resíduos.

## 6. Classes de estratégias e programa de otimização

- **FO:** união de sequências fixas de quatro slots, incluindo AABB, ABAB, ABBA, BAAB, BABA, BBAA.
- **MIX:** combinações convexas das seis famílias de combs de ordem fixa.
- **QC-CC:** escolha adaptativa da próxima operação por controle clássico, com memória quântica. Utilizar a caracterização de Wechs–Dourdent–Abbott–Branciard (2021), especialmente as condições por históricos de operações. Não confundir com QC-QC nem transferir indevidamente o erratum de 2023.

Inclusão operacional: \(\mathrm{FO}\subseteq\mathrm{MIX}\subseteq\mathrm{QC\text{-}CC}\). FO, como união de diferentes ordens, não é necessariamente convexo; cada ordem fixa é convexa. MIX e QC-CC admitem formulações convexas no cenário finito apropriado.

**Direção das implicações:** viabilidade FO ⇒ viabilidade MIX ⇒ viabilidade QC-CC; inviabilidade QC-CC ⇒ inviabilidade MIX ⇒ inviabilidade FO, para **a mesma instância e orçamento**. Os pesos de MIX podem depender dos parâmetros conhecidos \(\eta,\lambda\), mas nunca de \(U,V\). Rotular slots repetidos `A1`, `A2`, `B1`, `B2`; essas etiquetas são interfaces físicas distintas para os mesmos canais desconhecidos, não quatro canais independentes.

### 6.1 Formulação abstrata de viabilidade

Para uma ordem \(\sigma\), introduzir comb \(C_\sigma\succeq0\) e operadores parciais \(C_\sigma^{(j)}\), com as condições causais recursivas de traço parcial para cada slot. Impor, para cada par \((g,h)\) do conjunto de testes:

\[
\operatorname{Link}_\sigma\!\left(C_\sigma,J_{A_g}^{\otimes2},J_{B_h}^{\otimes2}\right)
=J_{\mathcal S(A_g,B_h)}.
\]

A ordem dos slots no lado esquerdo deve ser definida explicitamente por \(\sigma\), e todas as permutações de entrada/saída verificadas por fixtures.

MIX: utilizar variáveis combs subnormalizadas por ordem (pesos embutidos) somadas nas condições de saída, com a normalização global correspondente.

QC-CC: utilizar variáveis PSD indexadas por históricos adaptativos e restrições lineares da caracterização publicada, conforme [05-QC-CC-FORMULATION.md](05-QC-CC-FORMULATION.md); **a transcrição completa da Proposição 5 para quatro slots etiquetados ainda é requisito P0 e não foi declarada validada**; **não** substituir pela convex hull de FO. Registrar explicitamente que cada histórico é multilinear nos slots disponíveis e que as probabilidades de ramificação resultam dos instrumentos físicos, não de um acesso não linear às caixas-pretas.

### 6.2 Níveis de conclusão

- **Construção viável universal validada:** existência de simulador para a classe; registrar sua matriz de processo e verificar explicitamente reconstrução e causalidade.
- **Inviabilidade certificada para FO:** exclui a ordem testada, ou todas as ordens se cada uma foi excluída; não exclui MIX/QC-CC.
- **Inviabilidade certificada para MIX:** exclui FO e suas misturas; não exclui QC-CC.
- **Inviabilidade certificada para QC-CC:** exclui a classe inteira no orçamento e domínio definidos.
- **Inconclusivo:** nenhum enunciado de viabilidade/inviabilidade além de fatos já provados.

Esses estados não formam um único rótulo mutuamente exclusivo para todas as subclasses: resultados por classe são armazenados separadamente.

## 7. Protocolo de certificação independente

1. Capturar problema, convenções, dimensões, base, versão de software, tolerâncias, solução primal/dual e logs do solver (logs não são a prova).
2. Verificar viabilidade primal: positividade PSD, normalizações, causalidade e igualdade em todas as instâncias da base, com limites de resíduos.
3. Para inviabilidade, construir **certificado de separação no cone dual correto**, incluindo multiplicadores das igualdades, e verificar uma margem estritamente positiva após controlar erros.
4. **Não exigir simplesmente \(W\succeq0\)** se a testemunha global pertence a outro cone dual; as condições dependem do SDP concreto.
5. Preferir aritmética algébrica exata quando viável; caso contrário, empregar intervalos verificados e limites certificados de autovalores/resíduos. Na forma conica \(\mathcal A(X)=b,\ X\in K\), um certificado suficiente é \(\mathcal A^*(y)\in K^*\), \(\langle b,y\rangle<0\). A checagem inclui todos os multiplicadores afins, não só positividade de uma matriz isolada.

| Classe | Cone primal esquemático | Verificação dual | Conclusão |
|---|---|---|---|
| Uma ordem FO | Comb PSD, causalidade e normalização lineares | Dual do operador de restrições desse comb | Inviabilidade apenas da ordem selecionada |
| MIX | Produto de cones PSD de combs subnormalizados | Dual da soma de ordens e das igualdades | Exclui FO e MIX |
| QC-CC | Produto de cones PSD \(K=\prod_h\mathbb S_+^{d_h}\) com igualdades por histórico | \(y\) para todas as igualdades; **cada** bloco \([\mathcal A^*(y)]_h\succeq0\), com margem certificada \(\langle b,y\rangle<0\) | Exclui FO/MIX/QC-CC |

**Projeções setoriais:** decompor uma testemunha em \((\ell_A,\ell_B)\) é análise exploratória. O componente projetado não pode ser apresentado como testemunha até revalidar sua pertinência ao cone dual.
6. Se o problema for inviável para um conjunto finito, a impossibilidade universal segue; para um limite inferior de erro **estritamente positivo** no problema minimax, verificar compacidade/fechamento e quantificar a margem.
7. Registrar a distinção entre certificado matemático, certificado numérico rigorosamente verificado, solução numérica plausível e ausência de conclusão.

## 8. Critérios de aceite científico

| ID | Critério verificável |
|---|---|
| SCI-01 | Reconstrução de canais a partir de Choi produz o mesmo mapa em casos de referência |
| SCI-02 | CPTP, invariância de Kraus, controle coerente e normalização passam em testes |
| SCI-03 | Casos-limite \(\eta=0,1\), \(\lambda=0,1\) e cotas de erro são consistentes |
| SCI-04 | Grupo icosaédrico tem exatamente 60 rotações próprias, fechamento e inversos exatos |
| SCI-05 | Posto de \(\mathcal V_{1/2}^{(2)}\) é 35 por verificação exata independente |
| SCI-06 | A base de 35 reproduz o span das 60 rotações, inclusive em duas entradas independentes |
| SCI-07 | Solver FO passa fixtures analíticas conhecidas antes de QCS-01 |
| SCI-08 | Resultados FO, MIX e QC-CC são identificados separadamente e não extrapolados |
| SCI-09 | Nenhuma alegação de impossibilidade depende somente de status do solver |
| SCI-10 | Relatório registra novidades apenas após revisão bibliográfica comparativa |
| SCI-11 | Teste multilinear por slot em FO/MIX/QC-CC; identificação de consultas repetidas validada |
| SCI-12 | Convenção de composição por índices e `link product` reproduz as mesmas saídas em fixtures |
| SCI-13 | Inventário dimensional por classe e histórico precede benchmarks de SDP |
| SCI-14 | Certificados aproximados têm fator de amplificação rigoroso, se usado |

## 9. Referências e status

- Bavaresco et al., *Nature Communications* 16, 10216 (2025): https://www.nature.com/articles/s41467-025-64996-6 — limites de consultas e bases/SDPs.
- Wechs, Dourdent, Abbott, Branciard, *PRX Quantum* 2, 030335 (2021): https://doi.org/10.1103/PRXQuantum.2.030335 — QC-CC/QC-QC.
- Erratum 2023: https://doi.org/10.1103/PRXQuantum.4.030901 — a correção é sobre QC-QC.
- Repositório de referência Bavaresco/Quintino: https://github.com/mtcq/switch_simulation — MATLAB e dados de bases; licença GPL-3.0.
- Cheng, preprint de 07/11/2026: https://arxiv.org/abs/2611.10615 — impossibilidade exata em modelos considerados.
- Li, preprint de 12/11/2026: https://arxiv.org/abs/2611.16229 — limites exatos/aproximados; contém referências e material de certificação formal.
- Wechs, Abbott e Branciard, preprint de setembro de 2026: https://arxiv.org/abs/2609.20774 — resultado recente sobre causal separabilidade e QC-CC, a ser revisado por impacto no projeto.

## 9.1. Validação dos identificadores e da base

A base de 35 rotações será especificada por um **artefato canônico de seleção** (`basis-selection.json`), que contém (i) versão e ordem das 60 rotações; (ii) 35 índices **ordenados**; (iii) representação exata com coeficientes de \(\mathbb Q(\sqrt5)\); (iv) algoritmo/versão de pivoteamento; (v) hash SHA-256 do JSON canônico UTF-8. O manifesto de cada experimento fará referência ao hash de **conteúdo**, além de `test_set` e versão. Nenhum hash definitivo é atribuído antes de gerar os dados na Sprint 2; o conjunto completo de 60 e a prova de posto são requisitos antecipados da Sprint 0.

**Dependência formal:** [05-QC-CC-FORMULATION.md](05-QC-CC-FORMULATION.md) define os objetos e os bloqueios da formulação por histórico; não é uma transcrição completa já validada da Proposição 5 de Wechs et al.

## 10. Itens de validação e bloqueios da Sprint 0

1. **Definição do link product: fechada neste documento.** **Correspondência com todos os arquivos de Bavaresco/Quintino: pendente de teste**, incluindo transposições, eixos, normalização e escopo dos exemplos.
2. Conferir se a construção icosaédrica e a dimensão 35 já foram aplicadas explicitamente a essas famílias (originalidade).
3. Transcrever e testar as restrições completas de FO/MIX/QC-CC de quatro slots, incluindo `A1/A2`, `B1/B2` e históricos de decisão.
4. Formalizar o certificado dual na matriz concreta de restrições de cada classe e testar em fixtures.
5. Construir inventário dimensional de variáveis PSD antes de escolher solver e alocar orçamento de RAM.
6. Registrar quais afirmações de preprints ainda carecem de revisão por pares.
7. Documentar contingência numérica da base e limite de amplificação antes de alegar universalidade aproximada.

**Controle de mudança:** consultar também [04-SPRINT-0-CHECKLIST.md](04-SPRINT-0-CHECKLIST.md) e [MATHEMATICAL-CONVENTIONS.md](MATHEMATICAL-CONVENTIONS.md).

**Decisão de escopo:** a implementação começa somente após aprovação desta especificação e revisão das convenções matemáticas.
